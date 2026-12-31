"""Is the SU2 solution converged enough, where SPARTA uses it, to hand off?

Called by handoff/handoff.py before it writes anything for SPARTA. A failed check stops the
handoff (handoff.py --force goes on anyway); warnings don't. By hand: handoff.py CASE --check.

  inlet flow      the inlet mass flow in su2.log is flat at the end of the run
  residual        the mass residual left in the gas SU2 hands over (upstream of the plane or arc),
                  as a share of the inlet mass flow
  capillary flow  the mass flow through x = const sections of the nozzle or capillary, and
                  through the plane or arc itself, equals the inlet's
  past the exit   the same just past the exit, as far as the plane or arc reaches
  residual drop   (warning only) how far rms[Rho] fell, over all the runs kept in this folder

rms[Rho] covers the whole chamber, and most of what is left of it is the thin plume that SPARTA
recomputes, so on its own it does not stop the handoff; the residual upstream of the coupling
surface does. A solution can be perfectly steady and still fail on mass flow: first order, or a
coarse mesh, makes mass along the capillary, and more iterations do not change that.

This is about the SU2 solution only. Whether one-way coupling holds at the plane or arc (is the
gas supersonic there?) is checked in report.txt.

Limits: LIMITS below; a [convergence] section in the case file overrides them.
"""
import re
from pathlib import Path

import numpy as np

from lib.common import die
from lib.massflow import BoundaryFlux, marker_names, plane, read_markers
from lib.su2_field import read_vtu

# Set from the runs of 2026-12: second-order solutions good enough for SPARTA against first-order,
# coarse and unfinished ones (docs/development_history.md, 2026-12-30).
LIMITS = dict(
    inlet_drift=0.001,      # change of the mean inlet flow across the window, share of the flow
    inlet_ripple=0.005,     # largest minus smallest inlet flow in the window, share of the flow
    residual_share=0.001,   # sum of |mass residual| upstream of the surface / inlet flow
    nozzle_mass=0.015,      # mass flow in the nozzle and through the surface vs the inlet
    exit_mass=0.05,         # mass flow just past the exit vs the inlet
    residual_drop=2.0,      # orders of magnitude of rms[Rho] (warning)
)
MIN_ITER = 2000             # a shorter run can't show that anything is flat
WINDOW = 0.2                # judge the last 20% of the run ...
MIN_WINDOW = 1000           # ... but at least this many iterations
NOZZLE_X = (0.95, 0.75, 0.5, 0.25, 0.1)   # sections in the nozzle, fractions of its length from the exit
NOZZLE_END_D = 0.25                       # and this many exit diameters before the exit
EXIT_X_D = (0.25, 1.0, 2.5, 5.0)          # sections past the exit, exit diameters


def limits(case):
    """LIMITS with the case file's [convergence] section on top."""
    user = case.get("convergence", {})
    unknown = set(user) - set(LIMITS)
    if unknown:
        die(f"[convergence] {', '.join(sorted(unknown))}: unknown; use {', '.join(LIMITS)}")
    return LIMITS | {k: float(v) for k, v in user.items()}


def read_log(path):
    """{iter, rms, inlet} from the iteration table SU2 prints to su2.log (screen columns).

    history.csv only has the sum over the analysed markers (inlet + outlet); the screen has that
    sum, then each marker in MARKER_ANALYZE order, which su2/setup.py writes as (inlet, outlet)."""
    names, rows = None, []
    with open(path, errors="replace") as f:
        for line in f:
            if not line.startswith("|"):
                continue
            c = [v.strip() for v in line.strip().strip("|").split("|")]
            if c[0] == "Inner_Iter":
                names = c
                flow = [i for i, v in enumerate(c) if v == "Avg_Massflow"]
                if "rms[Rho]" not in c or len(flow) < 3:
                    return None
                cols = (0, c.index("rms[Rho]"), flow[1])
            elif names and len(c) == len(names):
                try:
                    rows.append([float(c[i]) for i in cols])
                except ValueError:  # other tables in the log
                    continue
    if not rows:
        return None
    return dict(zip(("iter", "rms", "inlet"), np.array(rows).T))


def window(it):
    """Mask of the rows judged: the last WINDOW of the run, at least MIN_WINDOW iterations."""
    return it >= it[-1] - max(WINDOW * (it[-1] - it[0]), MIN_WINDOW)


def check_inlet(log, lim):
    """(ok, message): the inlet mass flow is flat over the end of the run."""
    n = log["iter"][-1] - log["iter"][0] + 1
    if n < MIN_ITER:
        return False, f"the last SU2 run has only {n:.0f} iterations: too few to judge (at least {MIN_ITER})"
    m = log["inlet"][window(log["iter"])]
    q = max(1, len(m) // 4)
    mean = abs(m.mean())
    drift, ripple = abs(m[-q:].mean() - m[:q].mean()) / mean, np.ptp(m) / mean
    ok = bool(m[-1] > 0 and drift <= lim["inlet_drift"] and ripple <= lim["inlet_ripple"])
    return ok, (f"{m[-1]:.5g} kg/s; over the last {np.ptp(log['iter'][window(log['iter'])]):.0f} iterations it "
                f"drifts {drift:.3%} (limit {lim['inlet_drift']:.2%}) and varies {ripple:.3%} "
                f"(limit {lim['inlet_ripple']:.2%})")


def check_drop(log, older, lim):
    """(ok, message): rms[Rho] now against its highest value in this folder's runs, since a
    restart starts from an already low residual."""
    end = float(np.median(log["rms"][window(log["iter"])]))
    top = max(float(np.nanmax(l["rms"])) for l in [log, *older])
    return bool(top - end >= lim["residual_drop"]), (
        f"rms[Rho] {top:.2f} -> {end:.2f}, {top - end:.1f} orders of magnitude over {1 + len(older)} run(s) "
        f"(want {lim['residual_drop']:g}); whole chamber, plume included")


def upstream_nodes(field, x_c, arc=None):
    """Mask of the SU2 nodes in the gas SU2 hands over: in the nozzle and up to the coupling
    surface, without the chamber gas beside an inserted nozzle. arc: build_arc()'s result, or
    None for the plane x = x_c."""
    x, r = field.xy.T
    bore = r <= np.nan_to_num(field.r_top(x)) * (1 + 1e-9)
    if arc is None:
        return bore & (x <= x_c)
    ax, ar = np.asarray(arc["pts"]).T
    if arc["end"] == "wall":  # around the core inside the nozzle: its radius along x
        k = np.argsort(ax)
        return bore & ((x < ax[k][0]) | ((x <= ax[k][-1]) & (r <= np.interp(x, ax[k], ar[k]))))
    # star-shaped about the exit centre
    th = np.arctan2(ar, ax)
    k = np.argsort(th)
    near = np.hypot(x, r) <= np.interp(np.arctan2(r, x), th[k], np.hypot(ax, ar)[k])
    return np.where(x <= 0, bore, near)


def check_residual(res, r, up, m_in, lim):
    """(ok, message): mass residual left upstream of the coupling surface. SU2's axisymmetric
    residual is per unit depth, so 2 pi r makes it a mass flow; divided by the inlet's."""
    share = np.abs(res) * 2 * np.pi * r / m_in
    s = float(share[up].sum())
    return bool(s <= lim["residual_share"]), (
        f"mass residual upstream of the coupling surface {s:.1e} of the inlet flow "
        f"(limit {lim['residual_share']:.0e}); whole chamber {share.sum():.1e}")


def sections(field, x_first):
    """(x, past_exit, judged) of the mass-flow sections; judged: upstream of the surface."""
    x0 = float(field.xy[:, 0].min())
    d = 2 * float(field.r_top([-1e-9 * abs(x0)])[0])
    xs = [(f * x0, False) for f in NOZZLE_X] + [(-NOZZLE_END_D * d, False)] + [(k * d, True) for k in EXIT_X_D]
    return [(x, past, x <= x_first) for x, past in xs if x0 < x < field.xy[:, 0].max()]


def check_mass(rows, m_surf, m_in, lim):
    """Two (name, ok, message): nozzle and surface, and past the exit (ok None: not judged). rows: (x, past_exit,
    judged, mass flow)."""
    dev = [(x, past, m / m_in - 1) for x, past, judged, m in rows if judged]
    out = []
    noz = [d for d in dev if not d[1]]
    surf = m_surf / m_in - 1
    msg = ""
    if noz:
        x, _, w = max(noz, key=lambda d: abs(d[2]))
        msg = f"largest difference from the inlet flow {w:+.2%} at x = {x * 1e3:.4g} mm; "
    ok = all(abs(d[2]) <= lim["nozzle_mass"] for d in noz) and abs(surf) <= lim["nozzle_mass"]
    out.append(("capillary flow", bool(ok), f"{msg}{surf:+.2%} through the coupling surface "
                                            f"(limit {lim['nozzle_mass']:.1%})"))
    past = [d for d in dev if d[1]]
    if past:
        x, _, w = max(past, key=lambda d: abs(d[2]))
        out.append(("past the exit", all(abs(d[2]) <= lim["exit_mass"] for d in past),
                    f"largest difference from the inlet flow {w:+.2%} at x = {x * 1e3:.4g} mm "
                    f"(limit {lim['exit_mass']:.0%})"))
    else:
        out.append(("past the exit", None, "not judged: the coupling surface is inside the nozzle, "
                                           "and SPARTA recomputes everything after it"))
    return out


def find(vtu, name):
    """A file belonging to the solution: beside flow.vtu or, for a solution in archive/<n>/ (which
    has no mesh of its own), in the folder it was archived from."""
    d = Path(vtu).parent
    for c in (d / name, d.parent.parent / name if d.parent.name == "archive" else None):
        if c and c.is_file():
            return c
    return None


def evaluate(case, vtu, field, x_c, m_surf, arc=None):
    """All checks: (results, rows). results: (level, name, message), level "ok", "skip", "warn" or "FAIL";
    rows: the mass-flow table. m_surf: SU2 net mass flow through the coupling surface."""
    lim, vtu, out, rows = limits(case), Path(vtu), [], []

    def add(name, ok, msg, bad="FAIL"):
        out.append(("skip" if ok is None else "ok" if ok else bad, name, msg))

    logf = vtu.parent / "su2.log"
    log = read_log(logf) if logf.is_file() else None
    if log is None:
        add("inlet flow", False, f"can't check: no iteration table with the inlet mass flow in {logf}")
    else:
        add("inlet flow", *check_inlet(log, lim))
    mesh, cfg = find(vtu, "mesh.su2"), find(vtu, "su2.cfg")
    problem = None
    if not (mesh and cfg):
        problem = f"no {'mesh.su2' if cfg else 'su2.cfg'} with {vtu}"
    else:
        pts, markers = read_markers(mesh)
        if len(pts) != len(field.xy):
            problem = f"{mesh} has {len(pts)} nodes, flow.vtu {len(field.xy)}: not the same mesh"
    if problem:
        for name in ("residual", "capillary flow"):
            add(name, False, f"can't check: {problem}")
    else:
        inlet, outlet = marker_names(cfg)
        n = field.nodes
        flux = np.column_stack([n["rho"] * n["u"], n["rho"] * n["v"]])
        m_in = -BoundaryFlux(field, pts, markers[inlet], flux).total()
        if not m_in > 0:
            add("capillary flow", False, f"the inlet mass flow is {m_in:.4g} kg/s: no flow into the nozzle")
        else:
            res = read_vtu(vtu).get("Residual_Density")
            if res is None:
                add("residual", False, "can't check: flow.vtu has no Residual_Density "
                                       "(VOLUME_OUTPUT must include RESIDUAL)")
            else:
                add("residual", *check_residual(np.asarray(res, float), field.xy[:, 1],
                                                upstream_nodes(field, x_c, arc), m_in, lim))
            leaving = BoundaryFlux(field, pts, markers[outlet], flux)
            rmax = float(field.xy[:, 1].max())
            x_first = float(arc["pts"][-1][0]) if arc and arc["end"] == "wall" else x_c
            # in the nozzle only the bore: beside an inserted body there is chamber gas too
            rows = [(x, past, judged,
                     plane(field, flux[:, 0], x, rmax, 20000) + leaving.upstream(x) if past
                     else plane(field, flux[:, 0], x, float(field.r_top([x])[0]), 20000))
                    for x, past, judged in sections(field, x_first)]
            for r in check_mass(rows, m_surf, m_in, lim):
                add(*r)
            rows = [(*r, r[3] / m_in - 1) for r in rows]
    if log is not None:
        older = [read_log(f) for f in sorted(vtu.parent.glob("archive/*/su2.log"))]
        add("residual drop", *check_drop(log, [o for o in older if o], lim), bad="warn")
    return out, rows


def text(results, rows, vtu):
    """convergence.txt."""
    cfg = find(vtu, "su2.cfg")
    cfg = cfg.read_text() if cfg else ""
    val = lambda k: (re.search(rf"^{k}=\s*(.*)", cfg, re.M) or ["", "?"])[1].strip()
    mark = {"ok": "[ok]", "skip": "[--]", "warn": "[warn]", "FAIL": "[!!]"}
    lines = [f"SU2 convergence check: {vtu}",
             f"scheme {val('CONV_NUM_METHOD_FLOW')}, {'second' if val('MUSCL_FLOW') == 'YES' else 'first'} order "
             f"(MUSCL_FLOW= {val('MUSCL_FLOW')}), outlet {val('MARKER_OUTLET')}", ""]
    lines += [f"{mark[lv]:<7}{name + ':':<16}{msg}" for lv, name, msg in results]
    if rows:
        lines += ["", "mass flow through x = const: the bore before the exit; past it all the gas, plus what left",
                  "through the outlet before x",
                  f"{'x [mm]':>10} {'kg/s':>12} {'vs inlet':>9}"]
        lines += [f"{x * 1e3:10.4g} {m:12.5g} {dev:+9.2%}" + ("" if judged else "   past the coupling surface, not judged")
                  for x, _, judged, m, dev in rows]
    failed = {name for lv, name, _ in results if lv == "FAIL"}
    lines += ["", "result: " + ("FAILED: not fit to hand off" if failed else
                             "passed (whether the coupling surface itself is sound: report.txt)")]
    failed -= {name for _, name, msg in results if msg.startswith("can't check")}  # no advice for these
    if failed & {"inlet flow", "residual"}:
        lines.append("  not steady: continue SU2, e.g. MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 "
                     "SU2_ITER=15000 STAGES=su2_restart bash run_case.sh")
    if failed & {"capillary flow", "past the exit"}:
        lines.append("  mass flow not conserved: if the solution is first order, continue it at second order "
                     "(MUSCL=YES); if it already is, refine the mesh. More iterations alone won't help "
                     "once the solution is steady.")
    return "\n".join(lines) + "\n"

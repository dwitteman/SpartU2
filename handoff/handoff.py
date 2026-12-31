#!/usr/bin/env python3
"""SU2 -> SPARTA handoff: place the coupling plane and write the DSMC inflow.

Usage: python handoff/handoff.py CASE.toml [--runs RUNS_DIR] [--su2 FLOW.vtu] [--check | --force]

Reads the SU2 solution (RUNS/<name>/su2/flow.vtu by default), checks that it is converged where
SPARTA uses it (handoff/convergence.py) and stops if it isn't (--force: go on anyway; --check:
only check). Writes RUNS/<name>/handoff/:
  convergence.txt  the convergence check
  handoff.toml   coupling surface, Kn_GLL there, mass flows, the SU2 file used (read by sparta/setup.py)
  inflow.sparta  plane coupling: SU2 n, v, T on the plane, for SPARTA's fix emit/face/file
  arc.csv        arc coupling: SU2 n, v, T on each line of the arc, for fix emit/surf
  kn_profile.csv x [m], x/D and the breakdown module's Kn along x, to plot or check by hand
  report.txt     sanity-check report: Kn along the jet and across the plane, mass flows, checks
  report.png     the same as plots (skipped if matplotlib is missing)

Settings go in [handoff] (older case files: [sparta]); [handoff] coupling picks the surface:
  "plane" (default)  the plane x = x_c, from x_couple_D:
      "auto" (default)  couple_margin_D throat diameters (default 1) upstream of the first point
                        where the breakdown module's Kn exceeds breakdown_thresh_kn, inside the
                        nozzle or capillary if that is where it happens (the DSMC domain then
                        includes the rest of the nozzle, with walls);
      a number          forces the plane there, in throat diameters from the nozzle exit
                        (negative inside the nozzle); refused if it is past the breakdown point.
  "arc"              the contour Kn_GLL = arc_kn_factor (default 1) x breakdown_thresh_kn from
                     the axis to the nozzle lip (handoff/arc.py); the DSMC domain is everything
                     outside it, the gas around an inserted nozzle included. If the gas at the
                     exit centre is already past it (breakdown inside the nozzle), the arc runs
                     instead around the continuum core inside the nozzle, from the core's tip on
                     the axis to where the contour meets the nozzle wall.
The plane's module is breakdown_module (handoff.breakdown_gll: axis only; handoff.breakdown_2d:
Boyd's full Kn_GLL over each plane); its options go in a [breakdown] section. The threshold
breakdown_thresh_kn (older name: kn_breakdown) defaults to the module's KN_BREAKDOWN.
"""
import argparse
import importlib
import sys
from pathlib import Path

import numpy as np

if __package__ in (None, ""):  # allow `python handoff/handoff.py` as well as `-m handoff.handoff`
    # replace (not prepend to) the script's folder, or this file would shadow the handoff package
    sys.path[0] = str(Path(__file__).resolve().parents[1])

from handoff import arc as harc
from handoff import breakdown_2d as b2d
from handoff import convergence
from handoff import report
from lib.common import die, get, get_first, load_case, log
from lib.su2_field import Su2Field
from sparta import inflow
from sparta.gas import load_gas

# Breakdown-parameter implementation, chosen by [sparta] breakdown_module. Any module
# with these names works, so different versions can sit side by side in handoff/.
DEFAULT_BREAKDOWN = "handoff.breakdown_gll"
BREAKDOWN_API = ("KN_BREAKDOWN", "knudsen_profile", "kn_at", "first_breakdown")


def hopt(case, key, default=None):
    """A handoff setting: [handoff] key, or (older case files) [sparta] key."""
    return get_first(case, ("handoff", "sparta"), key, default)


def threshold(case, module):
    """Kn_GLL threshold: [handoff] breakdown_thresh_kn, or [sparta] kn_breakdown, or the module's."""
    return float(hopt(case, "breakdown_thresh_kn", None) or hopt(case, "kn_breakdown", module.KN_BREAKDOWN))


def load_breakdown(name: str):
    """Import a breakdown module by dotted name and check it has the expected functions."""
    try:
        mod = importlib.import_module(name)
    except ModuleNotFoundError as e:
        die(f"breakdown_module '{name}' not found ({e})")
    missing = [a for a in BREAKDOWN_API if not hasattr(mod, a)]
    if missing:
        die(f"breakdown_module '{name}' is missing: {', '.join(missing)}")
    return mod


def choose_plane(x_couple_D, D, x_break, margin_D=1.0, x_max=np.inf, x_min=-np.inf):
    """Coupling plane x [m] (0 = nozzle exit, negative inside the nozzle or capillary).

    x_couple_D: "auto" or a number of throat diameters D [m]; x_break: first breakdown point
    [m] or None. "auto" puts the plane margin_D diameters upstream of x_break, wherever that
    is: inside the nozzle the DSMC domain then includes the rest of it, with walls. A forced
    plane must not be past x_break, where SU2 is no longer valid. The plane must lie in
    (x_min, x_max): after the SU2 inlet and before the end of the chamber."""
    if x_couple_D == "auto":
        if x_break is None:
            die("Kn_GLL stays below the threshold in the whole SU2 domain, so there is no breakdown "
                "point to couple at: set [sparta] x_couple_D to a number to force the plane")
        x_c = x_break - margin_D * D
    else:
        x_c = float(x_couple_D) * D
        if x_break is not None and x_c > x_break:
            die(f"x_couple_D = {x_couple_D} puts the plane at {x_c / D:.3g} D, past the breakdown point "
                f"at {x_break / D:.3g} D where SU2 is no longer valid: use x_couple_D = \"auto\" or a "
                f"value <= {x_break / D:.3g}")
    if not x_min < x_c < x_max:
        die(f"coupling plane x = {x_c * 1e3:.4g} mm ({x_c / D:.3g} D) is outside the SU2 domain "
            f"({x_min * 1e3:.4g}, {x_max * 1e3:.4g}) mm: lower couple_margin_D or set x_couple_D")
    return x_c


def read_handoff(run_root) -> dict:
    """handoff.toml written by handoff() in run_root/handoff/ (run_root = RUNS/<name>)."""
    f = Path(run_root) / "handoff" / "handoff.toml"
    if not f.is_file():
        die(f"{f} not found: run handoff/handoff.py first")
    return load_case(f)["handoff"]


def check_su2(case, vtu, field, out, x_c, m_surf, arc=None, force=False) -> bool:
    """Run the convergence check and write out/convergence.txt. True if the solution passed; a
    failure stops here, before anything for SPARTA is written, unless force."""
    results, rows = convergence.evaluate(case, vtu, field, x_c, m_surf, arc)
    txt = convergence.text(results, rows, vtu)
    (out / "convergence.txt").write_text(txt)
    print(txt, flush=True)
    failed = [name for level, name, _ in results if level == "FAIL"]
    if failed and not force:
        old = (f" {out / 'handoff.toml'} is from an earlier handoff: don't run SPARTA from it."
               if (out / "handoff.toml").is_file() else "")
        die(f"SU2 solution failed the convergence check ({', '.join(failed)}): see {out / 'convergence.txt'}.{old} "
            f"To hand it off anyway: --force (run_case.sh: FORCE=1)")
    if failed:
        log(f"WARNING: SU2 solution failed the convergence check ({', '.join(failed)}); going on (--force)")
    return not failed


def handoff(case_path, runs_dir="runs", su2_vtu=None, force=False, check_only=False) -> Path:
    """Write RUNS/<name>/handoff/ from the SU2 solution. Returns that directory.
    check_only: write only convergence.txt."""
    case_path = Path(case_path).resolve()
    case = load_case(case_path)
    name = get(case, "case", "name")
    D = get(case, "geometry", "throat_diam_mm") * 1e-3
    Lx = get(case, "geometry", "chamb_length_cm") * 1e-2
    Rext = get(case, "geometry", "chamb_height_cm") * 1e-2

    vtu = (Path(su2_vtu) if su2_vtu else Path(runs_dir) / name / "su2" / "flow.vtu").resolve()
    if not vtu.is_file():
        die(f"{vtu} not found: run SU2 first or pass --su2")
    gas = load_gas(get(case, "gas", "species_file"))
    log(f"reading SU2 solution {vtu}")
    field = Su2Field(vtu)  # whole domain: nozzle/capillary (x < 0) and chamber

    # ---- breakdown profile and the coupling plane -------------------------------
    module = hopt(case, "breakdown_module", DEFAULT_BREAKDOWN)
    bd = load_breakdown(module)
    thr = threshold(case, bd)
    opts = case.get("breakdown", {})
    try:
        xa, kn = bd.knudsen_profile(field, gas, **opts)
    except TypeError as e:
        die(f"[breakdown] options {opts} don't fit {module}: {e}")
    x_break = bd.first_breakdown(xa, kn, thr)
    coupling = hopt(case, "coupling", "plane")
    if coupling not in ("plane", "arc"):
        die(f'handoff.coupling = {coupling!r}: use "plane" or "arc"')
    margin = float(hopt(case, "couple_margin_D", 1.0))
    out = Path(runs_dir) / name / "handoff"
    out.mkdir(parents=True, exist_ok=True)
    src = f"Generated by handoff/handoff.py from {case_path.name} ({vtu})"

    if coupling == "arc":
        # ---- arc along the Kn_GLL contour, from the axis to the lip (or the nozzle wall) --
        R_exit = float(field.r_top([-1e-12 * max(D, 1e-30)])[0])
        kn_nodes, _ = b2d.kn_field(field, gas)
        kn_factor = float(hopt(case, "arc_kn_factor", 1.0))
        arc = harc.build_arc(field, kn_nodes, thr, R_exit, Lx, Rext, kn_factor,
                             float(hopt(case, "arc_axis_deg", 3.0)))
        seg = harc.segment_states(field, gas, arc["pts"])
        flows = harc.arc_flows(seg, gas.mass)
        passed = check_su2(case, vtu, field, out, float(arc["pts"][0, 0]), flows["mdot_net"], arc, force)
        if check_only:
            return out
        to = "the lip" if arc["end"] == "lip" else "the nozzle wall"
        harc.write_arc(out / "arc.csv", seg, header=f"{src}\nSU2 state at the middle of each arc line, from "
                       f"the axis to {to}: nrho [1/m3], u, v, un (into the DSMC side) [m/s], T [K], rho [kg/m3]")
        mode, x_c = "arc", float(arc["pts"][0, 0])  # x_c: where the arc crosses the axis
        kn_seg = field.interpolate(kn_nodes, seg["mid"])
        extra = (f'arc_file = "arc.csv"\n'
                 f"arc_lines = {len(seg['x1'])}\n"
                 f"r_exit_m = {R_exit:.10g}\n"
                 f'arc_end = "{arc["end"]}"     # "lip", or "wall": inside the nozzle, ending on its wall\n'
                 f"arc_end_x_m = {arc['pts'][-1, 0]:.10g}\n"
                 f"arc_end_r_m = {arc['pts'][-1, 1]:.10g}\n"
                 f"kn_arc_max = {float(np.nanmax(kn_seg)):.6g}   # largest node Kn_GLL interpolated on the arc\n")
        r_plane = float(min(Rext, field.r_top([x_c])[0]))
        plane = inflow.sample_plane(field, gas, x_c, inflow.plane_radii(field, x_c, r_plane))  # report only
        u_max = float(np.max(np.hypot(seg["u"], seg["v"])))
    else:
        # ---- plane x = x_c --------------------------------------------------------
        mode = hopt(case, "x_couple_D", "auto")
        x_c = choose_plane(mode, D, x_break, margin, Lx, x_min=float(field.xy[:, 0].min()))
        r_wall = float(min(Rext, field.r_top([x_c])[0]))  # edge of the flow on the plane
        plane = inflow.sample_plane(field, gas, x_c, inflow.plane_radii(field, x_c, r_wall))
        flows = inflow.plane_summary(plane, gas.mass)
        passed = check_su2(case, vtu, field, out, x_c, flows["mdot_net"], force=force)
        if check_only:
            return out
        inflow.write_inflow(out / "inflow.sparta", plane, rot=gas.rotdof > 0, vib=gas.vibdof > 0,
                            header=f"{src}\nSU2 state on x = {x_c:.10g} m: nrho [1/m3], v [m/s], T [K]")
        mode = "auto" if mode == "auto" else "forced"
        extra = f"r_wall_m = {r_wall:.10g}      # radius of the flow on the plane (nozzle wall, or chamber height)\n"
        u_max = float(plane["u"].max())
        arc = None
    kn_c = bd.kn_at(xa, kn, x_c)

    np.savetxt(out / "kn_profile.csv", np.column_stack([xa, xa / D, kn]), delimiter=",",
               header="x_m,x_D,kn", comments="", fmt="%.6g")
    xb = "" if x_break is None else f"x_breakdown_m = {x_break:.10g}\n"
    (out / "handoff.toml").write_text(
        f"# Written by handoff/handoff.py from {case_path.name}; read by sparta/setup.py\n"
        f"[handoff]\n"
        f'su2_vtu = "{vtu}"\n'
        f"su2_converged = {str(passed).lower()}     # convergence.txt; false: handed off with --force\n"
        f'coupling = "{coupling}"\n'
        f'mode = "{mode}"\n'
        f"x_couple_m = {x_c:.10g}{'     # where the arc meets the axis' if arc else ''}\n"
        f"x_couple_D = {x_c / D:.6g}\n"
        f"{extra}"
        f"kn_at_plane = {kn_c:.6g}\n"
        f"kn_threshold = {thr:g}\n"
        f"{xb}"
        f"mdot_net = {flows['mdot_net']:.6g}       # kg/s through the {coupling} (SU2)\n"
        f"mdot_inward = {flows['mdot_inward']:.6g}    # kg/s emitted by SPARTA (one-sided flux)\n"
        f"u_max = {u_max:.6g}\n")

    log(f"{module}: Kn first exceeds {thr} at "
        + (f"x = {x_break / D:.3g} D" + (" (inside the nozzle)" if x_break < 0 else "")
           if x_break is not None else "no point in the SU2 domain"))
    if arc:
        log(f"coupling arc: Kn_GLL = {arc['level']:g} contour ({kn_factor:g} x threshold {thr}), "
            f"{len(seg['x1'])} lines from x = {x_c * 1e3:.4g} mm = {x_c / D:.3g} D on the axis to {to}"
            + ("" if arc["end"] == "lip" else
               f" at x = {arc['pts'][-1, 0] * 1e3:.4g} mm = {arc['pts'][-1, 0] / D:.3g} D (breakdown inside the nozzle)"))
        log(f"arc: SU2 net mass flow {flows['mdot_net']:.4g} kg/s, emitted (one-sided) {flows['mdot_inward']:.4g} kg/s")
    else:
        log(f"coupling plane ({mode}): x = {x_c * 1e3:.4g} mm = "
            f"{x_c / D:.3g} D" + (f" (inside the nozzle, wall radius {r_wall * 1e3:.4g} mm)" if x_c < 0 else "")
            + f", Kn there {kn_c:.3g}")
        log(f"inflow: {len(plane['r'])} points; SU2 net mass flow {flows['mdot_net']:.4g} kg/s, "
            f"emitted (one-sided) {flows['mdot_inward']:.4g} kg/s")

    # ---- sanity-check report ---------------------------------------------------
    info = dict(case=name, gas=gas.species, vtu=vtu, module=module, thr=thr, opts=opts,
                mode=mode, D=D, x_c=x_c, x_break=x_break, profile=(xa, kn),
                arc=None if arc is None else dict(pts=arc["pts"], seg=seg, level=arc["level"], end=arc["end"]))
    txt = report.write(out, field, gas, info, plane, flows,
                       opts.get("mass_fraction", report.b2d.MASS_FRACTION))
    flagged = [l.strip() for l in txt.splitlines() if l.strip().startswith("[!!]")]
    for l in flagged:
        log(f"CHECK {l}")
    log(f"report: {out / 'report.txt'}" + (f" ({len(flagged)} checks flagged)" if flagged else " (all checks ok)"))
    log(f"wrote {out}")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", help="case file")
    ap.add_argument("--runs", default="runs", help="runs directory (default: ./runs)")
    ap.add_argument("--su2", help="SU2 flow.vtu (default: RUNS/<name>/su2/flow.vtu)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--check", action="store_true", help="only check that the SU2 solution is converged")
    g.add_argument("--force", action="store_true", help="hand off even if the convergence check fails")
    args = ap.parse_args(argv)
    handoff(args.case, args.runs, args.su2, args.force, args.check)


if __name__ == "__main__":
    main()

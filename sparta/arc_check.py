"""Check the arc coupling of a SPARTA run: the DSMC gas just outside each arc line against SU2.

    python sparta/arc_check.py runs/<name>/sparta [--from STEP] [--to STEP] [--probe-um 25]

Pools the flow dumps from --from on (all of them by default), takes the cell nearest a point
--probe-um outside the middle of each arc line, and compares its beam-gas density, temperature and
velocity across the line with SU2's at the same point (from the SU2 solution the handoff used;
without it, the SU2 state at the line's middle, from arc.csv). Prints the comparison for the
whole arc and for stretches of it from the axis to the lip (or the nozzle wall), with the SU2 mass flow through each
and what SPARTA emits for it: the one-sided flux of the SU2 state, whose excess over SU2's net
flow is SU2's own backflow, which the DSMC gas should send back to the arc (where it is removed).

What to expect (ASDEX D2 case, 2026-12-02): where the gas crosses the arc supersonically, DSMC
matches SU2 within a few percent (n 0.93-0.98, T within ~2 K). Near the lip DSMC is thinner
(n 0.3-0.7; cells there are ~60x the mean free path). A DSMC temperature far above SU2's on the
supersonic lines, flagged with !!, means the SPARTA build emits at the wrong temperature: SPARTA
before Dec 2025 (24Sep2025 and older) ignores the lines' temperature and emits at 273.15 K.

Writes arc_check.csv in the run directory, one row per arc line (axis to lip or wall).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
from scipy.special import erf
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sparta.paraview_dumps import mean as pool_dumps, read_dump, read_gas, read_names  # noqa: E402

KB = 1.380649e-23
ARC_COLUMNS = ("x1", "r1", "x2", "r2", "nrho", "u", "v", "T", "un", "rho")
HOT = 1.5  # DSMC/SU2 temperature on the supersonic lines above which the emission is suspect


def die(msg):
    sys.exit(f"arc_check.py: {msg}")


def one_sided(n, un, T, m):
    """Number flux [1/m2/s] of a Maxwellian (n, T) drifting at un through a surface, one side."""
    c = np.sqrt(2 * KB * np.asarray(T, float) / m)
    s = un / c
    return n * c * (np.exp(-s * s) + np.sqrt(np.pi) * s * (1 + erf(s))) / (2 * np.sqrt(np.pi))


def outward_normals(arc):
    """Unit normal of each arc line pointing into the DSMC gas, and the lines' middles. The lines
    run from the axis to the lip (or, for an arc inside the nozzle, to its wall) with the DSMC gas
    on the right, as handoff/arc.py writes them; the normal is the same as its un."""
    dx, dr = arc["x2"] - arc["x1"], arc["r2"] - arc["r1"]
    L = np.hypot(dx, dr)
    nrm = np.column_stack([dr, -dx]) / L[:, None]
    mid = np.column_stack([(arc["x1"] + arc["x2"]) / 2, (arc["r1"] + arc["r2"]) / 2])
    return nrm, mid


def flow_dumps(run, step_from=None, step_to=None):
    files = sorted(run.glob("flow.*.dump"), key=lambda f: int(f.name.split(".")[1]))
    files = [f for f in files if (step_from is None or int(f.name.split(".")[1]) >= step_from)
             and (step_to is None or int(f.name.split(".")[1]) <= step_to)]
    if not files:
        die(f"no flow.<step>.dump in {run}" + (" in that step range" if step_from or step_to else ""))
    return files


def pooled_field(run, files):
    """The flow dumps pooled as one averaging window: {physical name: values per cell}."""
    if not (run / "flow_columns.txt").is_file():
        die(f"{run / 'flow_columns.txt'} not found: set the run up again with sparta/setup.py")
    names = read_names(run / "flow_columns.txt")
    dumps = []
    for f in files:
        _, cols, _, data, _ = read_dump(f)
        d = {names.get(c, c): data[:, k] for k, c in enumerate(cols)}
        o = np.argsort(d["id"])
        dumps.append({c: v[o] for c, v in d.items()})
    if any(len(d["id"]) != len(dumps[0]["id"]) or (d["id"] != dumps[0]["id"]).any() for d in dumps):
        die("the flow dumps are on different grids: choose a range with --from / --to")
    return pool_dumps(dumps, list(dumps[0]), read_gas(str(run)))


def beam_species(run):
    """The beam gas's SPARTA ID: the inflow mixture in in.sparta (beam with a background gas)."""
    try:
        text = (run / "in.sparta").read_text()
        m = re.search(r"^mixture\s+beam\s+(\S+)\s*$", text, re.M) or re.search(r"^species\s+\S+\s+(\S+)", text, re.M)
        return m.group(1)
    except (OSError, AttributeError):
        return None


def su2_vtu_path(run):
    f = run.parent / "handoff" / "handoff.toml"
    if f.is_file():
        m = re.search(r'^su2_vtu\s*=\s*"([^"]+)"', f.read_text(), re.M)
        if m:
            return m.group(1)
    return str(run.parent / "su2" / "flow.vtu")


def analyse(run, step_from=None, step_to=None, probe_um=25.0):
    run = Path(run)
    if not (run / "arc.csv").is_file():
        die(f"{run / 'arc.csv'} not found: not an arc-coupled SPARTA run")
    a = np.loadtxt(run / "arc.csv", delimiter=",", ndmin=2)
    arc = {c: a[:, i] for i, c in enumerate(ARC_COLUMNS)}
    files = flow_dumps(run, step_from, step_to)
    F = pooled_field(run, files)
    beam = beam_species(run)
    sfx = f"_{beam}" if beam and f"number_density_{beam}" in F else ""
    keys = [f"{q}{sfx}" for q in ("number_density", "temperature", "axial_velocity", "radial_velocity")]
    if not all(k in F for k in keys):
        die(f"the flow dumps lack {', '.join(k for k in keys if k not in F)}")
    n_c, T_c, u_c, v_c = (F[k] for k in keys)
    gas = n_c > 0
    nrm, mid = outward_normals(arc)
    pts = mid + probe_um * 1e-6 * nrm
    _, k = cKDTree(np.column_stack([F["xc"], F["yc"]])[gas]).query(pts)
    m = arc["rho"] / arc["nrho"]  # beam molecule mass [kg]
    A = np.pi * (arc["r1"] + arc["r2"]) * np.hypot(arc["x2"] - arc["x1"], arc["r2"] - arc["r1"])
    L = dict(x=mid[:, 0], r=mid[:, 1], px=pts[:, 0], pr=pts[:, 1],
             su2_net=arc["rho"] * arc["un"] * A,
             emitted=m * one_sided(arc["nrho"], arc["un"], arc["T"], m) * A,
             n_dsmc=n_c[gas][k], T_dsmc=T_c[gas][k],
             un_dsmc=u_c[gas][k] * nrm[:, 0] + v_c[gas][k] * nrm[:, 1])
    try:
        from lib.su2_field import Su2Field
        s = Su2Field(su2_vtu_path(run)).sample(pts[:, 0], pts[:, 1])
        L.update(n_su2=s["rho"] / m, T_su2=s["T"], un_su2=s["u"] * nrm[:, 0] + s["v"] * nrm[:, 1])
        where = f"SU2 at the same points"
    except (SystemExit, OSError, ValueError):
        L.update(n_su2=arc["nrho"], T_su2=arc["T"], un_su2=arc["un"])
        where = "SU2 at the lines' middles (arc.csv; the SU2 solution was not found)"
    steps = [int(f.name.split(".")[1]) for f in files]
    return dict(lines=L, steps=steps, beam=beam or "?", probe_um=probe_um, run=run, where=where)


def _wavg(x, w):
    w = np.clip(w, 0, None)
    return float(np.average(x, weights=w)) if w.sum() > 0 else float("nan")


def report(r) -> str:
    L = r["lines"]
    net, emit = L["su2_net"].sum(), L["emitted"].sum()
    # lines the gas crosses supersonically: emission barely above the net flow (little backflow)
    sup = L["emitted"] < 1.05 * np.clip(L["su2_net"], 1e-300, None)
    out = [f"{r['run']}: {len(r['steps'])} flow dumps pooled, steps {r['steps'][0]} to {r['steps'][-1]}; "
           f"{len(L['r'])} arc lines",
           f"DSMC ({r['beam']}) in the cell nearest {r['probe_um']:g} um outside each line, against {r['where']}",
           "",
           f"SU2 mass flow through the arc       {net:.4g} kg/s",
           f"SPARTA emits for it (one-sided)     {emit:.4g} kg/s  ({emit / net:.3f} x; the excess is SU2's own "
           f"backflow, which DSMC should return)",
           ""]
    edges = np.linspace(0, len(L["r"]), min(8, len(L["r"])) + 1).astype(int)
    out.append(f"{'lines':>9} {'r [mm]':>13} {'SU2 flow':>9} {'emit/flow':>9} {'T SU2':>7} {'T DSMC':>7} "
               f"{'n DSMC/SU2':>10} {'un DSMC/SU2':>11}   (weighted by SU2 flow)")
    for i0, i1 in zip(edges[:-1], edges[1:]):
        s, w = slice(i0, i1), L["su2_net"][i0:i1]
        out.append(f"{i0:>4}-{i1 - 1:<4} {L['r'][s].min() * 1e3:6.3f}-{L['r'][s].max() * 1e3:<6.3f} "
                   f"{w.sum():9.3g} {L['emitted'][s].sum() / w.sum():9.3f} {_wavg(L['T_su2'][s], w):7.1f} "
                   f"{_wavg(L['T_dsmc'][s], w):7.1f} {_wavg(L['n_dsmc'][s] / L['n_su2'][s], w):10.3f} "
                   f"{_wavg(L['un_dsmc'][s] / L['un_su2'][s], w):11.3f}")
    out.append("")
    if sup.any():
        w = L["su2_net"][sup]
        t, n = _wavg(L["T_dsmc"][sup] / L["T_su2"][sup], w), _wavg(L["n_dsmc"][sup] / L["n_su2"][sup], w)
        u = _wavg(L["un_dsmc"][sup] / L["un_su2"][sup], w)
        out.append(f"supersonic lines ({sup.sum()} of {len(sup)}, {w.sum() / net:.0%} of the flow): DSMC/SU2 "
                   f"T {t:.3f}, n {n:.3f}, u_n {u:.3f}")
        if t > HOT:
            out.append(f"!! the DSMC gas next to the arc is {t:.1f} x hotter than SU2: this SPARTA does not emit at "
                       f"the arc lines' temperature (SPARTA before Dec 2025 emits at 273.15 K; sparta/README.md)")
    return "\n".join(out)


def write_csv(r, path):
    L = r["lines"]
    keys = ("x", "r", "su2_net", "emitted", "px", "pr", "n_su2", "n_dsmc", "T_su2", "T_dsmc", "un_su2", "un_dsmc")
    head = (f"# Written by sparta/arc_check.py: one row per arc line, axis to lip or wall; flow dumps {r['steps'][0]} to "
            f"{r['steps'][-1]}.\n# x, r: line middle [m]; su2_net, emitted: SU2 mass flow through the line and the "
            f"one-sided flux SPARTA emits [kg/s];\n# px, pr: the point outside the line where DSMC ({r['beam']}) "
            f"and SU2 are compared: n [1/m3], T [K], un [m/s].\n" + ",".join(keys))
    np.savetxt(path, np.column_stack([L[k] for k in keys]), delimiter=",", header=head, comments="", fmt="%.6g")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run", help="SPARTA run directory (runs/<name>/sparta)")
    ap.add_argument("--from", dest="step_from", type=int, help="first flow dump to pool (default: all)")
    ap.add_argument("--to", dest="step_to", type=int, help="last flow dump to pool")
    ap.add_argument("--probe-um", type=float, default=25.0,
                    help="distance outside each line where DSMC is compared with SU2 [um] (default 25)")
    args = ap.parse_args(argv)
    r = analyse(args.run, args.step_from, args.step_to, args.probe_um)
    print(report(r))
    write_csv(r, Path(args.run) / "arc_check.csv")
    print(f"\nwrote {Path(args.run) / 'arc_check.csv'}")


if __name__ == "__main__":
    main()

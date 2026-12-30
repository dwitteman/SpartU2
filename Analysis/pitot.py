#!/usr/bin/env python3
"""Synthetic Pitot-probe readings from the composite field (run composite.py first).

  python3 Analysis/pitot.py [runs/<name>] [--dp-mm 3.0] [--t-wall 300] [--subsonic fm|ideal]
                            [--stations 0 20 40 60 80] [--ref bi2023_fig14.csv]

Converts the simulated jet-gas state (p, T, u, Mach) at each point into the pressure a Pitot
probe facing upstream (along -x) would read, following Bi et al., Vacuum 214 (2023) 112228,
Section 4.2, so the result can be compared with their Fig. 14 (measurement and their DSMC):

  supersonic (M > 1)
    Eq. 4  Rayleigh-Pitot: ideal total pressure behind the probe's normal shock
           P/p = [(g+1)/2 M^2]^(g/(g-1)) / [2g/(g+1) M^2 - (g-1)/(g+1)]^(1/(g-1))
    Eq. 5  rarefaction correction (Stephenson 1981, fit at T0 = 300 K):
           log10(P*/P) = 0.20678 - 0.24018 log10(Re_p) for Re_p <= 7.26, else P* = P
    Eq. 6  Re_p = rho U D_p / mu_y, D_p the probe's inner diameter (3.0 mm in Bi et al.)
    Eq. 7  T_y/T_x, the normal-shock temperature ratio; mu_y = mu(T_y)
    Eq. 8  mu = 2.58e-5 (T / 500 K)^0.75 Pa s  (N2, as Bi et al.; used for every gas)
  subsonic (M <= 1)
    Eq. 9  ideal: isentropic total pressure P = p (1 + (g-1)/2 M^2)^(g/(g-1))
    Eq. 10 rarefaction correction: P* = p + 1/2 rho U^2 Cp(Re, S). Bi et al. take Cp from
           Sreekanth (1968) experiments, which are not reproduced here. Instead
           (--subsonic fm, the default) the free-molecular orifice-probe limit:
             P* = p sqrt(T_w / T) [exp(-S^2) + sqrt(pi) S (1 + erf S)],
           S = u_x / sqrt(2 k T / m), the probe wall at T_w (thermal transpiration).
           Valid where the probe Knudsen number Kn_p = lambda / D_p >> 1, which is the case in
           a chamber at ~0.1 Pa (lambda ~ cm). Applied where Kn_p >= --kn-fm (1); below that,
           Eq. 9 uncorrected. Neither is right in the transition range (Kn_p ~ 0.1-10), where
           Sreekanth's Cp is needed; the script prints the Kn_p range so you can see.
           --subsonic ideal uses Eq. 9 uncorrected.
    (Eq. 10 as printed reads "+ p_pitot"; with Cp defined as (P - p)/(1/2 rho U^2), the usual
    impact-probe coefficient, the static pressure p is meant, and that is used here.)

Mach and U are the full speed |u| (as Bi et al.), except S in the free-molecular formula,
which uses the axial component (the probe's orifice faces upstream). The probe is a point: no
averaging over its 3 mm face and no blockage, the same simplification as Bi et al.; near the
exit, where the jet is narrower than the probe, neither is reliable. Only the jet gas is used
(with a separate chamber gas, e.g. Ar, the probe would read the mixture: not done here).

Reference data (--ref): a CSV of points read off Bi et al. Fig. 14, columns
  line,coord_mm,p_pa,source
line = "axis" (coord = x) or "X=<mm>" (coord = radius), source e.g. "experiment" or "Bi DSMC".

Writes to runs/<name>/analysis/:
  pitot.vtr        P_pitot (corrected), P_ideal, Re_p, Kn_p on the composite grid
  pitot_lines.csv  the same along the axis and radial lines at the stations
  pitot.png        axis and radial lines, against the reference points if given
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import KB, Run, add_run_argument, read_composite, run_dir  # noqa: E402
from divergence import bilinear  # noqa: E402

MU_REF, T_REF, OMEGA = 2.58e-5, 500.0, 0.75   # Bi et al. Eq. 8 (from Boyd et al. 1992)


def mu(T):
    return MU_REF * (T / T_REF) ** OMEGA


def rayleigh_pitot(M, g):
    """Eq. 4: P_pitot / p for M > 1."""
    M2 = M * M
    return ((g + 1) / 2 * M2) ** (g / (g - 1)) / (2 * g / (g + 1) * M2 - (g - 1) / (g + 1)) ** (1 / (g - 1))


def shock_temperature_ratio(M, g):
    """Eq. 7: T_y / T_x across a normal shock."""
    M2 = M * M
    return (1 + (g - 1) / 2 * M2) * (2 * g / (g - 1) * M2 - 1) / ((g + 1) ** 2 / (2 * (g - 1)) * M2)


def free_molecular(p, T, S, T_w):
    """Pressure inside a free-molecular orifice probe facing a drifting Maxwellian."""
    erf = np.vectorize(math.erf)
    return p * np.sqrt(T_w / T) * (np.exp(-S * S) + np.sqrt(np.pi) * S * (1 + erf(S)))


def pitot(n, T, ux, ur, M, m, g, dp, T_w, subsonic, kn_fm=1.0):
    """Corrected and ideal probe pressures, probe Reynolds and Knudsen numbers (arrays)."""
    p, rho = n * KB * T, n * m
    U = np.hypot(ux, ur)
    sup = M > 1
    Ms = np.where(sup, M, 2.0)   # dummy value where subsonic, to keep the formulas finite
    ideal = np.where(sup, p * rayleigh_pitot(Ms, g), p * (1 + (g - 1) / 2 * M * M) ** (g / (g - 1)))
    Ty = np.where(sup, T * shock_temperature_ratio(Ms, g), T)
    Re = rho * U * dp / mu(Ty)                       # Eq. 6 (mu at T_y supersonic, T_x subsonic)
    with np.errstate(divide="ignore"):
        corr = np.where(Re <= 7.26, 10 ** (0.20678 - 0.24018 * np.log10(np.maximum(Re, 1e-30))), 1.0)
    # mean free path (hard-sphere estimate from the viscosity), probe Knudsen number
    lam = mu(T) / p * np.sqrt(np.pi * KB * T / (2 * m))
    Kn = lam / dp
    if subsonic == "fm":   # free-molecular where the probe is rarefied, Eq. 9 where it is not
        S = ux / np.sqrt(2 * KB * T / m)
        sub = np.where(Kn >= kn_fm, free_molecular(p, T, S, T_w), ideal)
    else:
        sub = ideal
    P = np.where(sup, ideal * corr, sub)
    return P, ideal, Re, Kn


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    add_run_argument(ap)
    ap.add_argument("--dp-mm", type=float, default=3.0, help="probe inner diameter, mm (Bi et al.: 3.0)")
    ap.add_argument("--t-wall", type=float, default=300.0, help="probe wall temperature, K (free-molecular formula)")
    ap.add_argument("--subsonic", choices=("fm", "ideal"), default="fm")
    ap.add_argument("--kn-fm", type=float, default=1.0, help="free-molecular formula where Kn_p >= this (fm only)")
    ap.add_argument("--stations", nargs="+", type=float, default=[0, 20, 40, 60, 80], help="radial lines, x in mm")
    ap.add_argument("--ref", help="CSV of points read off Bi et al. Fig. 14 (see the docstring)")
    a = ap.parse_args()

    run = Run(run_dir(a.run))
    x, r, d = read_composite(run)
    m, g = run.jet.mass, run.jet.gamma
    if run.bg:
        print(f"note: the chamber also holds {run.bg_label}; only the jet gas ({run.jet_label}) is used")
    dp = a.dp_mm * 1e-3
    print(f"{run.name}: {run.jet_label}, gamma {g:.3f}, probe D_p {a.dp_mm} mm, wall {a.t_wall} K, "
          f"subsonic correction: {'free-molecular' if a.subsonic == 'fm' else 'none (Eq. 9)'}")

    fields = ("n_jet", "T_jet", "u_x", "u_r", "Mach_jet")
    P, Pi, Re, Kn = pitot(*(d[f] for f in fields), m, g, dp, a.t_wall, a.subsonic, a.kn_fm)

    ok = np.isfinite(P)
    sub = ok & (d["Mach_jet"] <= 1)
    sup = ok & (d["Mach_jet"] > 1)
    for name, sel in (("supersonic", sup), ("subsonic", sub)):
        if sel.any():
            print(f"  {name:10s}: Re_p {np.nanmin(Re[sel]):.3g} to {np.nanmax(Re[sel]):.3g}, "
                  f"Kn_p {np.nanmin(Kn[sel]):.3g} to {np.nanmax(Kn[sel]):.3g}, "
                  f"P*/P_ideal {np.nanmin(P[sel] / Pi[sel]):.3g} to {np.nanmax(P[sel] / Pi[sel]):.3g}")

    # lines: the axis (mean over a thin band, as the DSMC axis row is noisy) and radial lines
    lines = []
    band = max(50e-6, 2 * (r[1] - r[0]))
    xa = x[x >= 0]
    axis_vals = {k: np.nanmean(v[np.ix_(x >= 0, r <= band)], axis=1)
                 for k, v in (("P_pitot", P), ("P_ideal", Pi), ("Re_p", Re), ("Kn_p", Kn), ("Mach", d["Mach_jet"]))}
    for i, xv in enumerate(xa):
        lines.append(("axis", xv * 1e3, *(axis_vals[k][i] for k in ("P_pitot", "P_ideal", "Re_p", "Kn_p", "Mach"))))
    rq = np.linspace(0, r[-1], 600)
    for X in a.stations:
        xs = max(X * 1e-3, 0.05e-3)   # X = 0: just outside the exit plane
        vals = [bilinear(x, r, v, np.full_like(rq, xs), rq) for v in (P, Pi, Re, Kn, d["Mach_jet"])]
        for k, rv in enumerate(rq):
            lines.append((f"X={X:g}", rv * 1e3, *(v[k] for v in vals)))

    os.makedirs(run.out, exist_ok=True)
    path = os.path.join(run.out, "pitot_lines.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["line", "coord_mm", "P_pitot_pa", "P_ideal_pa", "Re_p", "Kn_p", "Mach"])
        for row in lines:
            w.writerow([row[0]] + [f"{v:.6g}" for v in row[1:]])
    print(f"wrote {path}")
    for X in a.stations:   # short summary: on the axis at each station
        i = np.argmin(np.abs(xa - X * 1e-3))
        print(f"  axis x = {xa[i]*1e3:6.2f} mm: P* {axis_vals['P_pitot'][i]:.3g} Pa (ideal {axis_vals['P_ideal'][i]:.3g}), "
              f"M {axis_vals['Mach'][i]:.2f}, Re_p {axis_vals['Re_p'][i]:.3g}, Kn_p {axis_vals['Kn_p'][i]:.3g}")

    write_vtr(run, x, r, {"P_pitot": P, "P_ideal": Pi, "Re_p": Re, "Kn_p": Kn})
    plot(run, lines, a.stations, read_ref(a.ref), a.subsonic)


def write_vtr(run, x, r, arrays):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    gr = vtk.vtkRectilinearGrid()
    gr.SetDimensions(len(x), len(r), 1)
    gr.SetXCoordinates(numpy_to_vtk(x, deep=True))
    gr.SetYCoordinates(numpy_to_vtk(r, deep=True))
    gr.SetZCoordinates(numpy_to_vtk(np.zeros(1), deep=True))
    for k, v in arrays.items():
        arr = numpy_to_vtk(np.ascontiguousarray(v.T).ravel(), deep=True)   # x fastest
        arr.SetName(k)
        gr.GetPointData().AddArray(arr)
    w = vtk.vtkXMLRectilinearGridWriter()
    path = os.path.join(run.out, "pitot.vtr")
    w.SetFileName(path)
    w.SetInputData(gr)
    w.SetDataModeToAppended()
    w.SetCompressorTypeToZLib()
    w.Write()
    print(f"wrote {path}")


def read_ref(path):
    if not path:
        return []
    with open(path) as f:
        return [(row["line"].replace(" ", ""), float(row["coord_mm"]), float(row["p_pa"]), row.get("source", "reference"))
                for row in csv.DictReader(f)]


def plot(run, lines, stations, ref, subsonic):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from plots import GRID, INK, INK2, SERIES  # noqa: F401  (shared style; sets rcParams)
    names = ["axis"] + [f"X={X:g}" for X in stations]
    nc = 3
    nr = math.ceil(len(names) / nc)
    fig, axes = plt.subplots(nr, nc, figsize=(4.2 * nc, 3.4 * nr), squeeze=False)
    sources = sorted({s for *_, s in ref})
    markers = ["o", "s", "^", "D"]
    for ax, name in zip(axes.ravel(), names):
        rows = [l for l in lines if l[0] == name]
        c = np.array([l[1] for l in rows])
        ax.plot(c, [l[2] for l in rows], color=SERIES[0], lw=2, label="model, corrected (P*)")
        ax.plot(c, [l[3] for l in rows], color=SERIES[0], lw=1, ls="--", label="model, ideal")
        for k, s in enumerate(sources):
            pts = [(cc, p) for ln, cc, p, ss in ref if ln == name and ss == s]
            if pts:
                ax.plot(*zip(*pts), ls="none", marker=markers[k % 4], ms=5, mfc="none",
                        color=SERIES[1 + k], label=s)
        ax.set_yscale("log")
        ax.set_title("axis" if name == "axis" else name.replace("=", " = ") + " mm", fontsize=10)
        ax.set_xlabel("x [mm]" if name == "axis" else "r [mm]")
        ax.set_ylabel("Pitot pressure [Pa]")
    for ax in axes.ravel()[len(names):]:
        ax.set_visible(False)
    axes[0, 0].legend(fontsize=8)
    note = "subsonic: free-molecular probe" if subsonic == "fm" else "subsonic: Eq. 9, uncorrected"
    fig.suptitle(f"{run.name}: synthetic Pitot pressure (Bi et al. 2023 Eqs. 4-9; {note})", color=INK)
    fig.tight_layout()
    path = os.path.join(run.out, "pitot.png")
    fig.savefig(path)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()

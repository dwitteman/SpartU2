#!/usr/bin/env python3
"""Figures from divergence.py's output (run composite.py and divergence.py first).

  python3 Analysis/plots.py runs/<name> [--show]

Writes to runs/<name>/analysis/:
  centreline.png   n, T, u_x and Mach of the jet gas near the axis (mean over r <= 2% of x, at
                   least 50 um): composite and SU2 alone. Log x from the exit when the coupling
                   is downstream of it (an arc), linear from the box start otherwise (a plane)
  angular.png      dm/dOmega (normalised to the axis) and the cumulative mass fraction
                   against angle, for each sphere radius
  radial.png       (n(r) - n_base) / (n(axis) - n_base) of the jet gas against r / x at each
                   station (a self-similar plume collapses onto one curve; r / x = tan of the
                   angle from the exit); n_base = the chamber's jet-gas level, as divergence.py
  widths.png       half width at half maximum of the axial mass flux against x, with the
                   far-field straight-line fits
Solid lines are the composite (DSMC where SPARTA has gas, SU2 elsewhere), dashed lines
SU2 alone (continuum over the whole chamber).
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import Run  # noqa: E402

import matplotlib  # noqa: E402
if "--show" not in sys.argv:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# categorical order, fixed (dataviz reference palette, light mode)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
STYLE = {"composite": dict(ls="-", lw=2.0), "su2": dict(ls="--", lw=1.6)}
NAMES = {"composite": "composite (SU2 + DSMC)", "su2": "SU2 alone"}

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "figure.dpi": 110, "savefig.dpi": 150, "savefig.bbox": "tight"})


def read_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit(f"ERROR: {path} is empty")
    return rows


def num(v):
    try:
        return float(v)
    except ValueError:
        return np.nan


def source_legend(ax, loc="best"):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=INK2, **STYLE[s]) for s in STYLE]
    return ax.legend(h, [NAMES[s] for s in STYLE], loc=loc, fontsize=9)


def centreline(run, itf_x):
    rows = read_csv(os.path.join(run.out, "centreline.csv"))
    x = np.array([num(r["x_mm"]) for r in rows])
    g = run.jet.id
    fields = [("n_jet", f"number density {g} [1/m³]", True), ("T_jet", f"temperature {g} [K]", False),
              ("u_x", f"axial velocity {g} [m/s]", False), ("Mach_jet", f"Mach number {g}", False)]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    logx = itf_x is None or itf_x > 0
    sel = x > 0 if logx else np.isfinite(x)
    for ax, (f, label, log) in zip(axes.ravel(), fields):
        for k, (src, pre) in enumerate((("composite", ""), ("su2", "su2_"))):
            y = np.array([num(r[pre + f]) for r in rows])
            ax.plot(x[sel], y[sel], color=SERIES[k], **STYLE[src], label=NAMES[src])
        if itf_x is not None:
            ax.axvline(itf_x, color=INK2, lw=1, ls=":")
        if not logx:
            ax.axvline(0, color=INK2, lw=0.8)
        ax.set_ylabel(label)
        if logx:
            ax.set_xscale("log")
        if log:
            ax.set_yscale("log")
    for ax in axes[1]:
        ax.set_xlabel("x from the exit [mm]")
    axes[0, 0].legend(loc="lower left", fontsize=9)
    if itf_x is not None:
        axes[0, 0].annotate("coupling", (itf_x, 0.97), xycoords=("data", "axes fraction"),
                            xytext=(4, 0), textcoords="offset points", fontsize=8, color=INK2, va="top")
    fig.suptitle(f"{run.name}: centreline (mean over r ≤ max(0.02 x, 50 µm))", color=INK)
    fig.savefig(os.path.join(run.out, "centreline.png"))
    return fig


def angular(run):
    rows = read_csv(os.path.join(run.out, "divergence_sphere.csv"))
    data = defaultdict(list)
    for r in rows:
        data[(r["source"], num(r["R_mm"]))].append((num(r["theta_deg"]), num(r["dmdOmega_kg_s_sr"]),
                                                    num(r["cum_fraction"])))
    radii = sorted({R for _, R in data})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.5))
    for (src, R), v in sorted(data.items()):
        v = np.array(v)
        c = SERIES[radii.index(R)]
        lab = f"R = {R:g} mm" if src == "composite" else None
        a1.plot(v[:, 0], v[:, 1] / v[0, 1], color=c, **STYLE[src], label=lab)
        a2.plot(v[:, 0], v[:, 2], color=c, **STYLE[src], label=lab)
    th = np.linspace(0, 90, 91)
    a1.plot(th, np.cos(np.radians(th)), color=INK2, lw=1, ls=":", label="cosine (effusive)")
    a1.set_xlim(0, 120)
    a1.set_ylim(0, 1.1)
    a1.set_xlabel("angle from the axis [deg]")
    a1.set_ylabel("dṁ/dΩ, normalised to the axis")
    a1.legend(fontsize=9, loc="upper right")
    for p in (0.5, 0.9, 0.95):
        a2.axhline(p, color=INK2, lw=0.8, ls=":")
        a2.annotate(f"{p:.0%}", (1.0, p), xycoords=("axes fraction", "data"), xytext=(2, 0),
                    textcoords="offset points", fontsize=8, color=INK2, va="center")
    a2.set_xlim(0, 120)
    a2.set_ylim(0, 1.02)
    a2.set_xlabel("angle from the axis [deg]")
    a2.set_ylabel("fraction of the mass flow inside the angle")
    source_legend(a2, loc="lower right")
    fig.suptitle(f"{run.name}: angular distribution of the {run.jet.id} mass flow through spheres about the exit",
                 color=INK)
    fig.savefig(os.path.join(run.out, "angular.png"))
    return fig


def radial(run):
    rows = read_csv(os.path.join(run.out, "divergence_radial.csv"))
    data = defaultdict(list)
    for r in rows:
        data[(r["source"], num(r["x_mm"]))].append((num(r["r_mm"]), num(r["n_jet"])))
    stations = sorted({x for _, x in data})
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for (src, xs), v in sorted(data.items()):
        v = np.array(v)
        band = (v[:, 0] <= max(0.02 * xs, 0.05)) & np.isfinite(v[:, 1])
        n0, nb = v[band, 1].mean(), run.jet_background
        c = SERIES[stations.index(xs) % len(SERIES)]
        ax.plot(v[:, 0] / xs, (v[:, 1] - nb) / (n0 - nb), color=c, **STYLE[src],
                label=f"x = {xs:g} mm" if src == "composite" else None)
    ax.set_xlim(0, 2.0)
    ax.set_ylim(0, 1.15)
    ax.axhline(0.5, color=INK2, lw=0.8, ls=":")
    sec = ax.secondary_xaxis("top", functions=(lambda t: np.degrees(np.arctan(t)),
                                               lambda d: np.tan(np.radians(d))))
    sec.set_xlabel("angle from the exit centre [deg]", color=INK2)
    ax.set_xlabel("r / x")
    ax.set_ylabel(f"n {run.jet.id} / n {run.jet.id} on the axis"
                  + (" (both above the chamber fill)" if run.jet_background else ""))
    leg = ax.legend(fontsize=9, loc="upper right")
    ax.add_artist(leg)
    source_legend(ax, loc="center right")
    fig.suptitle(f"{run.name}: radial density profiles", color=INK, y=1.04)
    fig.savefig(os.path.join(run.out, "radial.png"))
    return fig


def widths(run):
    """HWHM of the axial mass flux against x, from divergence.txt's table and fit."""
    rows, fits, fit_from = defaultdict(list), {}, "?"
    with open(os.path.join(run.out, "divergence.txt")) as f:
        section = None
        for line in f:
            if line.startswith("Radial profiles"):
                section = "radial"
            elif line.startswith("Far-field fit"):
                section = "fit"
            elif line.startswith("Coupling "):
                section = None
            w = line.split()
            if section == "radial" and len(w) == 8 and w[0] in STYLE:
                rows[w[0]].append((num(w[1]), num(w[6])))
            if line.startswith("Far-field fit"):
                fit_from = line.split("x >=")[1].split("mm")[0].strip()
            elif section == "fit" and w and w[0].rstrip(":") in STYLE and "theta" in line:
                th = num(line.split("theta =")[1].split()[0])
                b = num(line.split("b =")[1].split()[0])
                fits[w[0].rstrip(":")] = (th, b)
    fig, ax = plt.subplots(figsize=(7, 4.8))
    for k, src in enumerate(STYLE):
        v = np.array(rows[src])
        ax.plot(v[:, 0], v[:, 1], color=SERIES[k], marker="o", ms=5, **STYLE[src], label=NAMES[src])
        if src in fits:
            th, b = fits[src]
            xx = np.linspace(0, v[:, 0].max(), 50)
            ax.plot(xx, xx * np.tan(np.radians(th)) + b, color=SERIES[k], lw=1, ls=":")
            ax.annotate(f"{th:.1f}°", (xx[-1], xx[-1] * np.tan(np.radians(th)) + b), xytext=(4, 0),
                        textcoords="offset points", fontsize=9, color=INK, va="center")
    ax.set_xlabel("x from the exit [mm]")
    ax.set_ylabel("HWHM of the axial mass flux [mm]")
    ax.legend(fontsize=9, loc="upper left")
    fig.suptitle(f"{run.name}: plume width (dotted: straight-line fit over x ≥ {fit_from} mm)", color=INK)
    fig.savefig(os.path.join(run.out, "widths.png"))
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="run directory, e.g. runs/ASDEX_cap_D2_Ar")
    ap.add_argument("--show", action="store_true", help="also open the figures on screen")
    a = ap.parse_args()
    run = Run(a.run)
    for need in ("centreline.csv", "divergence_sphere.csv", "divergence_radial.csv", "divergence.txt"):
        if not os.path.isfile(os.path.join(run.out, need)):
            sys.exit(f"ERROR: {run.out}/{need} not found: run Analysis/divergence.py first")
    itf = run.interface()
    itf_x = itf[np.argmin(itf[:, 1]), 0] * 1e3 if len(itf) else None   # where it meets the axis
    centreline(run, itf_x)
    angular(run)
    radial(run)
    widths(run)
    print(f"wrote {run.out}/centreline.png, angular.png, radial.png, widths.png")
    if a.show:
        plt.show()


if __name__ == "__main__":
    main()

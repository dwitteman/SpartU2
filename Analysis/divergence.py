#!/usr/bin/env python3
"""Plume divergence from the composite mean field (run composite.py first).

  python3 Analysis/divergence.py runs/<name> [--radii 5 10 20 40] [--stations 1 2 5 10 20 40 70]

Two estimates, each for the composite (DSMC where SPARTA has gas, SU2 elsewhere) and for SU2 alone
(the continuum plume over the whole chamber, for comparison):

1. Spheres of radius R about the centre of the exit (x = 0, r = 0). The jet-gas mass flux
   through the sphere, j(theta) = rho (u . n), gives
     dm/dOmega = j R^2              angular distribution of the mass flow [kg/s/sr]
     m(<theta) = int j 2 pi R^2 sin(theta) dtheta, cumulative from the axis
   and from them the half-angles holding 50 / 90 / 95 % of the flow through the sphere,
   the half-width at half maximum of dm/dOmega, and the peaking factor
   kappa = pi (dm/dOmega)(0) / m_total (1 for a cosine (effusive) source; larger is more
   forward-peaked). The sphere is followed from the axis until it leaves the domain or
   meets the nozzle body; the flow it carries is compared with the SU2 inlet mass flow
   (from handoff/report.txt) as a check that the sphere catches the whole plume.
2. Radial profiles at axial stations: half-width at half maximum of n_jet(r) and of the
   axial mass flux rho u_x, and the half-angle atan(HWHM / x) seen from the exit.

Writes to runs/<name>/analysis/:
  divergence.txt         the summary table
  divergence_sphere.csv  theta, dm/dOmega and cumulative fraction for each R and source
  divergence_radial.csv  n_jet(r), rho u_x(r) at each station and source
  centreline.csv         n_jet, T_jet, u_x, Mach_jet near the axis (mean over the axis band):
                         composite, SU2, DSMC
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import Run, read_composite  # noqa: E402


def bilinear(x, r, f, xq, rq):
    """Bilinear interpolation of f[ix, ir] on the rectilinear grid at points (xq, rq).
    NaN outside the grid or where any of the four corners is NaN."""
    xq, rq = np.asarray(xq, float), np.asarray(rq, float)
    out = np.full(xq.shape, np.nan)
    ok = (xq >= x[0]) & (xq <= x[-1]) & (rq >= r[0]) & (rq <= r[-1])
    i = np.clip(np.searchsorted(x, xq[ok]) - 1, 0, len(x) - 2)
    k = np.clip(np.searchsorted(r, rq[ok]) - 1, 0, len(r) - 2)
    tx = (xq[ok] - x[i]) / (x[i + 1] - x[i])
    tr = (rq[ok] - r[k]) / (r[k + 1] - r[k])
    out[ok] = ((1 - tx) * (1 - tr) * f[i, k] + tx * (1 - tr) * f[i + 1, k]
               + (1 - tx) * tr * f[i, k + 1] + tx * tr * f[i + 1, k + 1])
    return out


def crossing(xs, ys, level):
    """Outermost x where ys falls through `level` (linear between samples), or NaN. Taking
    the outermost crossing keeps a noisy dip near the axis from cutting the width short."""
    above = np.nonzero(ys > level)[0]
    if len(above) == 0 or above[-1] == len(ys) - 1 or not np.isfinite(ys[above[-1] + 1]):
        return np.nan
    b = above[-1]
    return xs[b] + (level - ys[b]) * (xs[b + 1] - xs[b]) / (ys[b + 1] - ys[b])


def sphere(x, r, rho, ux, ur, R, n=3601):
    """Mass flux through the sphere of radius R; returns theta, dm/dOmega, cumulative mdot."""
    th = np.linspace(0.0, np.pi, n)
    xq, rq = R * np.cos(th), R * np.sin(th)
    j = (bilinear(x, r, rho, xq, rq) * (bilinear(x, r, ux, xq, rq) * np.cos(th)
                                        + bilinear(x, r, ur, xq, rq) * np.sin(th)))
    stop = np.nonzero(~np.isfinite(j))[0]   # leaves the domain or meets the body
    end = stop[0] if len(stop) else n
    th, j = th[:end], j[:end]
    dmdo = j * R ** 2
    integrand = dmdo * 2 * np.pi * np.sin(th)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(th))])
    return th, dmdo, cum


def axis_value(r, prof, rmax):
    """Value on the axis: mean over r <= rmax (the cells next to the axis are the noisiest)."""
    sel = (r <= rmax) & np.isfinite(prof)
    return np.mean(prof[sel]) if sel.any() else np.nan


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="run directory, e.g. runs/ASDEX_cap_D2_Ar")
    ap.add_argument("--radii", type=float, nargs="+", default=[5, 10, 20, 40], help="sphere radii [mm]")
    ap.add_argument("--stations", type=float, nargs="+", default=[1, 2, 5, 10, 20, 40, 70],
                    help="axial stations for radial profiles [mm]")
    ap.add_argument("--axis-band", type=float, default=0.02,
                    help="axis value = mean over r <= this fraction of x (default 0.02, min 50 um)")
    ap.add_argument("--baseline", choices=["auto", "edge", "none"], default="auto",
                    help="density widths are taken above the chamber level of the jet gas: auto "
                         "(default) = the chamber fill density when the chamber holds the jet gas "
                         "itself, 0 with a separate chamber gas or vacuum; edge = the mean over the "
                         "outer 10%% of the radius at each station; none = 0")
    ap.add_argument("--fit-from", type=float,
                    help="far-field width fit over stations x >= this [mm] (default: max(10, 3 exit radii))")
    a = ap.parse_args()
    run = Run(a.run)
    m = run.jet.mass
    x, r, d = read_composite(run)
    mdot_in = run.inlet_mdot()
    xhi, rhi = run.box[1], run.box[3]
    notes = []
    radii = [R for R in a.radii if run.r_exit < R * 1e-3 <= xhi]
    if len(radii) < len(a.radii):
        notes.append(f"radii left out (inside the exit radius {run.r_exit * 1e3:g} mm or past the box): "
                     + " ".join(f"{R:g}" for R in a.radii if R not in radii))
    stations = [xs for xs in a.stations if 0 < xs * 1e-3 < xhi]
    if len(stations) < len(a.stations):
        notes.append("stations left out (past the box): "
                     + " ".join(f"{xs:g}" for xs in a.stations if xs not in stations))
    fit_from = a.fit_from if a.fit_from else max(10.0, 3e3 * run.r_exit)

    srcs = {"composite": (d["rho_jet"], d["u_x"], d["u_r"]),
            "su2": (d["su2_n_jet"] * m, d["su2_u_x"], d["su2_u_r"])}
    lines = [f"Plume divergence: {run.name}, jet gas {run.jet.id}"
             + (f" into {run.bg_label}" if run.bg else "") + f", from {run.composite}",
             f"SU2 inlet mass flow: {mdot_in:.4g} kg/s" if mdot_in else "SU2 inlet mass flow: not found",
             "", f"Spheres about the exit centre (theta from the axis), {run.jet.id} mass flow:",
             f"{'source':>10} {'R mm':>6} {'theta_max':>9} {'mdot kg/s':>10} {'/inlet':>7} "
             f"{'th50':>6} {'th90':>6} {'th95':>6} {'HWHM':>6} {'kappa':>6}"]
    rows = []
    for src, (rho, ux, ur) in srcs.items():
        for Rmm in radii:
            th, dmdo, cum = sphere(x, r, rho, ux, ur, Rmm * 1e-3)
            tot = cum[-1]
            frac = cum / tot
            deg = np.degrees(th)
            ang = [np.interp(p, frac, deg) for p in (0.5, 0.9, 0.95)]
            hw = np.degrees(crossing(th, dmdo / dmdo[0], 0.5))
            kappa = np.pi * dmdo[0] / tot
            ratio = f"{tot / mdot_in:7.3f}" if mdot_in else "      -"
            lines.append(f"{src:>10} {Rmm:6g} {deg[-1]:9.1f} {tot:10.4g} {ratio} "
                         f"{ang[0]:6.1f} {ang[1]:6.1f} {ang[2]:6.1f} {hw:6.1f} {kappa:6.2f}")
            rows += [(src, Rmm, t, v, f) for t, v, f in zip(deg, dmdo, frac)]
    with open(os.path.join(run.out, "divergence_sphere.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["source", "R_mm", "theta_deg", "dmdOmega_kg_s_sr", "cum_fraction"])
        w.writerows(rows)

    lines += ["", "Radial profiles (half widths at half maximum; angle = atan(HWHM / x) from the exit centre;",
              "density widths are taken above the chamber level n base: " + {
                  "auto": f"{run.jet_background:.4g} /m3, the chamber's {run.jet.id} fill"
                          if run.jet_background else f"0, the chamber holds no {run.jet.id}",
                  "edge": "the mean over the outer 10% of the radius", "none": "0"}[a.baseline] + "):",
              f"{'source':>10} {'x mm':>6} {'n axis':>10} {'n base':>10} {'HWHM n mm':>10} {'angle':>6} "
              f"{'HWHM flux':>10} {'angle':>6}"]
    rq = r[r <= rhi]
    rows, fits = [], {}
    for src, (rho, ux, ur) in srcs.items():
        n = rho / m
        for xmm in stations:
            xs = xmm * 1e-3
            pn = bilinear(x, r, n, np.full_like(rq, xs), rq)
            pf = bilinear(x, r, rho * ux, np.full_like(rq, xs), rq)
            band = max(a.axis_band * xs, 50e-6)
            n0, f0 = axis_value(rq, pn, band), axis_value(rq, pf, band)
            outer = (rq >= 0.9 * rhi) & np.isfinite(pn)
            nb = {"auto": run.jet_background, "none": 0.0,
                  "edge": np.mean(pn[outer]) if outer.any() else 0.0}[a.baseline]
            hn, hf = crossing(rq, (pn - nb) / (n0 - nb), 0.5), crossing(rq, pf / f0, 0.5)
            fits.setdefault(src, []).append((xs, hf))
            lines.append(f"{src:>10} {xmm:6g} {n0:10.3e} {nb:10.3e} {hn * 1e3:10.3f} {np.degrees(np.arctan(hn / xs)):6.1f} "
                         f"{hf * 1e3:10.3f} {np.degrees(np.arctan(hf / xs)):6.1f}")
            rows += [(src, xmm, rr * 1e3, a_, b_) for rr, a_, b_ in zip(rq, pn, pf)]
    with open(os.path.join(run.out, "divergence_radial.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["source", "x_mm", "r_mm", "n_jet", "mass_flux_x"])
        w.writerows(rows)

    # far-field spreading: straight-line fit HWHM(flux) = x tan(theta) + b
    lines += ["", f"Far-field fit of the mass-flux HWHM over stations x >= {fit_from:g} mm: "
              "HWHM = x tan(theta) + b"]
    for src, pts in fits.items():
        p = np.array([(xx, hh) for xx, hh in pts if xx >= fit_from * 1e-3 - 1e-12 and np.isfinite(hh)])
        if len(p) >= 2:
            k, b = np.polyfit(p[:, 0], p[:, 1], 1)
            lines.append(f"{src:>10}: theta = {np.degrees(np.arctan(k)):.1f} deg, "
                         f"b = {b * 1e3:+.2f} mm (virtual origin x = {-b / k * 1e3:+.1f} mm)")

    # centreline: mean over the band r <= max(axis_band x, 50 um), as for the radial profiles
    # (the single row on the axis is the noisiest part of the DSMC field); inside the nozzle
    # (x < 0) at most a quarter of the local wall radius
    cols = ["n_jet", "T_jet", "u_x", "Mach_jet"]
    with open(os.path.join(run.out, "centreline.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x_mm", "band_mm"] + [f"{p}{c}" for p in ("", "su2_", "dsmc_") for c in cols])
        for i in range(len(x)):
            band = max(a.axis_band * abs(x[i]), 50e-6)
            if x[i] < 0:
                rw = run.wall_radius_at(x[i])
                band = min(band, 0.25 * rw) if rw else band
            k = r <= band
            vals = []
            for p in ("", "su2_", "dsmc_"):
                for c in cols:
                    v = d[f"{p}{c}"][i, k]
                    vals.append(np.mean(v) if np.isfinite(v).all() else np.nan)
            w.writerow([x[i] * 1e3, band * 1e3] + vals)
    itf = run.interface()
    if len(itf):
        kind = "plane" if run.plane_inflow and not run.surf_typed else "arc"
        lines += ["", f"Coupling {kind} meets the axis at x = {itf[np.argmin(itf[:, 1]), 0] * 1e3:.3f} mm "
                  f"(SU2 upstream, DSMC downstream; centreline.csv covers x = {x[0] * 1e3:g} to {x[-1] * 1e3:g} mm)"]
    lines += [""] + [f"Note: {n}" for n in notes] + [
              "Notes: theta_max is where the sphere leaves the domain or meets the nozzle body; "
              "/inlet well below 1 means the sphere misses part of the plume.",
              "DSMC near the axis is the noisiest part of the field (radial weighting): "
              "profiles use the mean over r <= max(axis_band x, 50 um) as the axis value."]
    txt = "\n".join(lines) + "\n"
    with open(os.path.join(run.out, "divergence.txt"), "w") as f:
        f.write(txt)
    print(txt)
    print(f"wrote {run.out}/divergence.txt, divergence_sphere.csv, divergence_radial.csv, centreline.csv")


if __name__ == "__main__":
    main()

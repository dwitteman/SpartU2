#!/usr/bin/env python3
"""Mass conservation along an SU2 solution: mass flow through x = const sections.

  python3 Analysis/massflow.py [runs/<name>] [--part su2] [--x -60 -10 0.5 2 10 30]

For each station x_s the control volume runs from the inlet to the plane x = x_s. What leaves
it is the flux through that plane, int rho u 2 pi r dr over all the gas at x_s (the nozzle or
capillary bore and, beside an inserted nozzle body, the chamber gas), plus the flux out
through the outlet boundary upstream of x_s (e.g. the chamber's top edge). For a conservative
steady solution this equals the inlet mass flow at every x_s.

SU2's axisymmetric formulation adds the axisymmetric terms as a source to planar fluxes, so
it does not conserve int rho u 2 pi r dr exactly: the numerical dissipation leaks mass. The
error grows with the dissipation (first order >> second order) and shrinks with the mesh. Read
the table as discretization error (compare meshes), not as convergence (docs/
development_history.md, 2026-12-14).

Works on SU2 alone: needs runs/<name>/<part>/flow.vtu, mesh.su2 and su2.cfg (for the inlet and
outlet marker names). Values are linearly interpolated from the nodes (lib/su2_field.py); the
plane integral of the inlet itself typically differs from SU2's MARKER_ANALYZE by ~0.3%.

Writes runs/<name>/analysis/massflow_<part>.csv and prints the table.
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import add_run_argument, run_dir  # noqa: E402
from lib.massflow import BoundaryFlux, marker_names, plane, read_markers  # noqa: E402
from lib.su2_field import Su2Field  # noqa: E402


def default_stations(xmin, xmax):
    """Stations in mm: through the nozzle (x < 0) and out into the plume, finer near the exit."""
    noz = np.linspace(xmin, 0, 7)[1:-1] if xmin < 0 else []
    near = [-0.1, 0.5, 1, 2, 5, 10, 20]
    far = np.linspace(0, xmax, 6)[2:]
    xs = sorted({round(v * 1e3, 3) for v in list(noz) + [v * 1e-3 for v in near] + list(far)
                 if xmin < v < xmax})
    return xs


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    add_run_argument(ap)
    ap.add_argument("--part", default="su2", help="SU2 folder in the run (su2, su2_coarse4, ...)")
    ap.add_argument("--x", nargs="+", type=float, help="stations, mm (default: through the nozzle and plume)")
    a = ap.parse_args()
    a.run = run_dir(a.run)

    d = os.path.join(a.run, a.part)
    for f in ("flow.vtu", "mesh.su2", "su2.cfg"):
        if not os.path.isfile(os.path.join(d, f)):
            sys.exit(f"ERROR: {d}/{f} not found")
    field = Su2Field(os.path.join(d, "flow.vtu"))
    pts, markers = read_markers(os.path.join(d, "mesh.su2"))
    inlet, outlet = marker_names(os.path.join(d, "su2.cfg"))
    rho, u, v = field.nodes["rho"], field.nodes["u"], field.nodes["v"]
    flux = np.column_stack([rho * u, rho * v])

    m_in = -BoundaryFlux(field, pts, markers[inlet], flux).total()
    out = BoundaryFlux(field, pts, markers[outlet], flux)
    xmin, xmax = field.xy[:, 0].min(), field.xy[:, 0].max()
    rmax = field.xy[:, 1].max()
    xs = a.x if a.x else default_stations(xmin, xmax)

    rows = []
    print(f"{d}: inlet {m_in:.4e} kg/s, outlet {out.total():.4e} kg/s "
          f"({100 * (out.total() / m_in - 1):+.2f}%)")
    print(f"{'x [mm]':>9} {'plane':>11} {'outlet <x':>11} {'total':>11} {'vs inlet':>9}")
    for xm in xs:
        x = xm * 1e-3
        if not xmin < x < xmax:
            print(f"{xm:9.3f}  outside the domain ({xmin*1e3:.2f} to {xmax*1e3:.2f} mm), skipped")
            continue
        p, o = plane(field, flux[:, 0], x, rmax), out.upstream(x)
        rows.append((xm, p, o, p + o, 100 * ((p + o) / m_in - 1)))
        print(f"{xm:9.3f} {p:11.4e} {o:11.4e} {p + o:11.4e} {rows[-1][4]:+8.2f}%")

    os.makedirs(os.path.join(a.run, "analysis"), exist_ok=True)
    path = os.path.join(a.run, "analysis", f"massflow_{a.part}.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["x_mm", "plane_kg_s", "outlet_upstream_kg_s", "total_kg_s", "vs_inlet_pct"])
        w.writerow(["inlet", f"{m_in:.6e}", "", "", ""])
        w.writerows([[f"{c:.6g}" for c in r] for r in rows])
    print(f"wrote {path}")


if __name__ == "__main__":
    main()

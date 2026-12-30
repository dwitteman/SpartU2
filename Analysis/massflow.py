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
import re
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import add_run_argument, run_dir  # noqa: E402
from lib.su2_field import Su2Field  # noqa: E402


def read_markers(mesh_path):
    """Node coordinates (N, 2) and {marker: (E, 2) node-index edges} from an SU2 2D mesh."""
    with open(mesh_path) as f:
        lines = f.read().split("\n")
    pts, markers, i = None, {}, 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("NPOIN"):
            n = int(s.split("=")[1].split()[0])
            pts = np.array([[float(v) for v in lines[i + 1 + k].split()[:2]] for k in range(n)])
            i += n
        elif s.startswith("MARKER_TAG"):
            tag = s.split("=")[1].strip()
            ne = int(lines[i + 1].split("=")[1])
            markers[tag] = np.array([[int(v) for v in lines[i + 2 + k].split()[1:3]] for k in range(ne)])
            i += ne + 1
        i += 1
    if pts is None:
        sys.exit(f"ERROR: no NPOIN in {mesh_path}")
    return pts, markers


def marker_names(cfg_path):
    """Inlet and outlet marker names from su2.cfg (MARKER_INLET / MARKER_OUTLET)."""
    with open(cfg_path) as f:
        cfg = f.read()
    names = {}
    for key in ("MARKER_INLET", "MARKER_OUTLET"):
        m = re.search(rf"^{key}=\s*\(\s*([^,\s)]+)", cfg, re.M)
        if not m:
            sys.exit(f"ERROR: no {key} in {cfg_path}")
        names[key] = m.group(1)
    return names["MARKER_INLET"], names["MARKER_OUTLET"]


class BoundaryFlux:
    """Outward mass flux through each edge of a marker: (rho u, rho v) . n * 2 pi r * length."""

    def __init__(self, field, pts, edges, flux):
        a, b = pts[edges[:, 0]], pts[edges[:, 1]]
        mid, d = 0.5 * (a + b), b - a
        length = np.hypot(d[:, 0], d[:, 1])
        n = np.column_stack([d[:, 1], -d[:, 0]]) / length[:, None]
        # outward: a point a quarter of the edge length inside, mid - n L/4, must be in the gas
        probe = 0.25 * length[:, None]
        inside = ~np.isnan(field.interpolate(flux[:, 0], mid - probe * n))
        outside = ~np.isnan(field.interpolate(flux[:, 0], mid + probe * n))
        n[~inside & outside] *= -1
        # the flux from the edge's own end nodes (exact boundary values, no interpolation)
        node = field._near  # nearest node: rho, T, u, v
        fa, fb = node(a), node(b)
        q = 0.5 * (fa[:, [0]] * fa[:, 2:4] + fb[:, [0]] * fb[:, 2:4])
        self.x = mid[:, 0]
        self.m = np.sum(q * n, axis=1) * 2 * np.pi * mid[:, 1] * length

    def upstream(self, x):
        return float(self.m[self.x < x].sum())

    def total(self):
        return float(self.m.sum())


def plane(field, flux_x, x, rmax, n=40000):
    """int rho u 2 pi r dr over the gas at x (solids and outside contribute nothing)."""
    # uniform over the height plus geometric towards the axis, where a jet may be microns wide
    r = np.unique(np.concatenate([[0.0], np.geomspace(rmax * 1e-7, rmax * (1 - 1e-7), n // 4),
                                  np.linspace(0, rmax * (1 - 1e-7), n)]))
    q = np.nan_to_num(field.interpolate(flux_x, np.column_stack([np.full_like(r, x), r])))
    return float(np.trapezoid(q * 2 * np.pi * r, r))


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

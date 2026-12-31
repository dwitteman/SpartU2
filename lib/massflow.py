"""Mass flow through an SU2 solution: x = const planes and the mesh's boundary markers.

Used by Analysis/massflow.py (table along x) and handoff/convergence.py (check before SPARTA).
"""
import re
import sys

import numpy as np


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

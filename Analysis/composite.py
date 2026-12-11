#!/usr/bin/env python3
"""Composite NS-DSMC solution: the SPARTA mean wherever SPARTA has gas, SU2 everywhere else
it has a solution (inside a coupling arc, upstream of a coupling plane, in the capillary),
on one stretched rectilinear (x, r) grid over the SPARTA box. Any gas and nozzle: the
geometry, gases and coupling come from the run (see common.py).

  python3 Analysis/composite.py runs/<name> [--h0 UM] [--hmax UM] [--growth G]

Writes runs/<name>/analysis/composite.vtr: opens in ParaView with no filters (point data).
Arrays (jet = the gas SU2 models, the first species in sparta/in.sparta; see common.py):
  n_jet rho_jet u_x u_r T_jet p_jet Mach_jet   the composite field (NaN in solid walls)
  U_jet                    (u_x, u_r, 0), for stream tracers and glyphs
  n_bg, n_<id>             chamber gas number density, in all and per species if several
                           (DSMC; NaN in the SU2 region); only with a separate chamber gas
  source                   0 = SU2, 1 = DSMC, -1 = solid / not covered
  su2_<f>, dsmc_<f>        each solution on its own (NaN where it has no data), for f in
                           n_jet u_x u_r T_jet Mach_jet: SU2 runs over the whole chamber, so
                           su2_* gives the continuum-only plume
Field data jet_species and bg_species name the gases.

The SPARTA input is the newest sparta/paraview/flow_mean/flow_mean_<step>.vtu (to_paraview.sh;
set MEAN_FROM there to choose which dumps it pools). Grid spacing is h0 at the exit plane
(x = 0), at a coupling plane, and up to 1.25 x the narrowest flow radius, growing by a factor
G per cell up to hmax. Defaults: h0 = that radius / 40, hmax = the box's larger side / 650.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import KB, Run, inside  # noqa: E402

import vtk  # noqa: E402
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy  # noqa: E402


def stretched(a, b, h0, g, hmax):
    """Coordinates from a to b (either direction): spacing h0 at a, x g per cell, capped at hmax."""
    s, out, h, pos = np.sign(b - a), [a], h0, a
    while (b - pos) * s > 1e-12:
        pos = pos + s * h
        if (b - pos) * s < 0.3 * h:   # last cell: snap to b
            pos = b
        out.append(pos)
        h = min(h * g, hmax)
    return np.array(out)


def axis_coords(run, h0, g, hmax, r_small):
    xlo, xhi, _, rhi = run.box
    parts = []
    if xlo < 0 < xhi:
        parts += [stretched(0.0, xlo, h0, g, hmax), stretched(0.0, xhi, h0, g, hmax)]
    else:
        parts.append(stretched(xlo, xhi, h0, g, hmax))
    if run.plane_inflow:   # resolve the coupling plane too
        parts.append(stretched(xlo, xhi, h0, g, hmax))
    x = np.unique(np.concatenate(parts))
    x = x[np.concatenate([[True], np.diff(x) > 0.5 * h0])]
    r_fine = min(1.25 * r_small, rhi)
    r = np.concatenate([np.arange(0.0, r_fine, h0), stretched(r_fine, rhi, h0, g, hmax)])
    return x, r


def probe(vtu, x, r, names):
    """Interpolate point arrays `names` of SU2's unstructured grid at the (x, r) grid points.
    Returns ({name: (nx, nr) array, multi-component arrays as (nx, nr, nc)}, valid mask)."""
    rd = vtk.vtkXMLUnstructuredGridReader()
    rd.SetFileName(vtu)
    rd.Update()
    grid = vtk.vtkRectilinearGrid()
    grid.SetDimensions(len(x), len(r), 1)
    grid.SetXCoordinates(numpy_to_vtk(x, deep=True))
    grid.SetYCoordinates(numpy_to_vtk(r, deep=True))
    grid.SetZCoordinates(numpy_to_vtk(np.zeros(1), deep=True))
    pf = vtk.vtkProbeFilter()
    pf.SetInputData(grid)
    pf.SetSourceConnection(rd.GetOutputPort())
    pf.Update()
    out = pf.GetOutput().GetPointData()
    shape = (len(r), len(x))

    def get(name):
        a = out.GetArray(name)
        if a is None:
            sys.exit(f"ERROR: {vtu} has no point array {name}")
        a = vtk_to_numpy(a).astype(float)
        if a.ndim == 1:
            return a.reshape(shape).T
        return a.reshape(shape + (a.shape[1],)).transpose(1, 0, 2)

    valid = vtk_to_numpy(out.GetArray(pf.GetValidPointMaskArrayName())).reshape(shape).T.astype(bool)
    return {n: get(n) for n in names}, valid


def raster(vtu, x, r, names):
    """Cell values of the SPARTA mean at the (x, r) grid points: each point takes the value of
    the cell it lies in (cells are axis-aligned rectangles, half-open [lo, hi) except at the box
    edge). The flow_mean .vtu carries each cell's value on its own four corners, so a point
    probe cannot walk between cells; this lookup is exact and needs no search.
    Returns ({name: (nx, nr) array}, valid mask)."""
    rd = vtk.vtkXMLUnstructuredGridReader()
    rd.SetFileName(vtu)
    rd.Update()
    g = rd.GetOutput()
    pts = vtk_to_numpy(g.GetPoints().GetData()).astype(float)
    conn = vtk_to_numpy(g.GetCells().GetConnectivityArray()).reshape(-1, 4)
    cx, cr = pts[conn, 0], pts[conn, 1]
    x0, x1, r0, r1 = cx.min(1), cx.max(1), cr.min(1), cr.max(1)
    first = conn[:, 0]
    vals = {}
    for n in names:
        a = g.GetPointData().GetArray(n)
        if a is None:
            sys.exit(f"ERROR: {vtu} has no point array {n}")
        vals[n] = vtk_to_numpy(a).astype(float)[first]
    # cell edges are stored in float32: snap the grid's own coordinates to the same precision
    xs, rs = x.astype(np.float32).astype(float), r.astype(np.float32).astype(float)
    xmax, rmax = x1.max(), r1.max()
    idx = np.full((len(x), len(r)), -1)
    for c in range(len(first)):
        i0 = np.searchsorted(xs, x0[c], "left")
        i1 = np.searchsorted(xs, x1[c], "right" if x1[c] >= xmax else "left")
        k0 = np.searchsorted(rs, r0[c], "left")
        k1 = np.searchsorted(rs, r1[c], "right" if r1[c] >= rmax else "left")
        if i1 > i0 and k1 > k0:
            idx[i0:i1, k0:k1] = c
    valid = idx >= 0
    out = {n: np.where(valid, v[np.maximum(idx, 0)], np.nan) for n, v in vals.items()}
    return out, valid


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="run directory, e.g. runs/ASDEX_cap_D2_Ar")
    ap.add_argument("--h0", type=float, help="finest spacing [um] (default: narrowest flow radius / 40)")
    ap.add_argument("--hmax", type=float, help="largest spacing [um] (default: the box's larger side / 650)")
    ap.add_argument("--growth", type=float, default=1.02, help="spacing growth per cell (default 1.02)")
    a = ap.parse_args()
    run = Run(a.run)
    jet = run.jet
    m = jet.mass
    xlo, xhi, _, rhi = run.box
    r_small = min(r for r in (run.r_exit, run.wall_radius_at(xlo)) if r)
    h0 = a.h0 * 1e-6 if a.h0 else r_small / 40
    hmax = a.hmax * 1e-6 if a.hmax else max(xhi - xlo, rhi) / 650
    x, r = axis_coords(run, h0, a.growth, hmax, r_small)
    X, R = np.meshgrid(x, r, indexing="ij")
    print(f"{run.name}: jet gas {jet.id} (m = {m:.4g} kg, gamma = {jet.gamma:.4g})"
          + (f", chamber gas {run.bg_label}" if run.bg else ""))
    print(f"grid {len(x)} x {len(r)} = {X.size} points, spacing {h0 * 1e6:.3g} to {hmax * 1e6:.3g} um")

    # SU2: the jet gas only
    s, s_ok = probe(run.su2_vtu, x, r, ["Density", "Velocity", "Temperature", "Pressure", "Mach"])
    su2 = {"n_jet": s["Density"] / m, "rho_jet": s["Density"], "u_x": s["Velocity"][..., 0],
           "u_r": s["Velocity"][..., 1], "T_jet": s["Temperature"], "p_jet": s["Pressure"],
           "Mach_jet": s["Mach"]}
    print(f"SU2   {run.su2_vtu}: {s_ok.mean():.1%} of the grid covered")

    # SPARTA mean: the jet gas's columns (per species with several), chamber gas densities
    names = [run.col(q) for q in ("number_density", "axial_velocity", "radial_velocity", "temperature")]
    names += [run.col("number_density", b) for b in run.bg]
    d, d_ok = raster(run.dsmc_vtu, x, r, names)
    n, T = d[run.col("number_density")], d[run.col("temperature")]
    ux, ur = d[run.col("axial_velocity")], d[run.col("radial_velocity")]
    a2 = jet.gamma * KB * T / m
    dsmc = {"n_jet": n, "rho_jet": n * m, "u_x": ux, "u_r": ur, "T_jet": T, "p_jet": n * KB * T,
            "Mach_jet": np.where(a2 > 0, np.hypot(ux, ur) / np.sqrt(np.where(a2 > 0, a2, 1.0)), 0.0)}
    print(f"DSMC  {run.dsmc_vtu}: {d_ok.mean():.1%} of the grid covered")

    # regions: DSMC where SPARTA has cells outside its surface (the outline round the solid
    # and any SU2 region inside an arc), SU2 wherever else its mesh reaches; neither = solid
    poly, _, _ = run.surface()
    use_dsmc = d_ok & ~inside(poly, X, R)
    use_su2 = s_ok & ~use_dsmc
    source = np.full(X.shape, -1.0)
    source[use_su2], source[use_dsmc] = 0.0, 1.0

    comp = {}
    for f in su2:
        c = np.full(X.shape, np.nan)
        c[use_su2], c[use_dsmc] = su2[f][use_su2], dsmc[f][use_dsmc]
        comp[f] = c
    if run.bg:
        bgs = [d[run.col("number_density", b)] for b in run.bg]
        comp["n_bg"] = np.where(use_dsmc, sum(bgs), np.nan)
        if len(bgs) > 1:
            for b, v in zip(run.bg, bgs):
                comp[f"n_{b.id}"] = np.where(use_dsmc, v, np.nan)
    comp["source"] = source
    for f in ("n_jet", "u_x", "u_r", "T_jet", "Mach_jet"):
        comp[f"su2_{f}"] = np.where(s_ok, su2[f], np.nan)
        comp[f"dsmc_{f}"] = np.where(use_dsmc, dsmc[f], np.nan)

    g = vtk.vtkRectilinearGrid()
    g.SetDimensions(len(x), len(r), 1)
    g.SetXCoordinates(numpy_to_vtk(x, deep=True))
    g.SetYCoordinates(numpy_to_vtk(r, deep=True))
    g.SetZCoordinates(numpy_to_vtk(np.zeros(1), deep=True))
    for f, v in comp.items():
        arr = numpy_to_vtk(np.ascontiguousarray(v.T).ravel(), deep=True)   # x fastest
        arr.SetName(f)
        g.GetPointData().AddArray(arr)
    U = np.stack([comp["u_x"].T.ravel(), comp["u_r"].T.ravel(), np.zeros(X.size)], axis=1)
    arr = numpy_to_vtk(np.ascontiguousarray(U), deep=True)
    arr.SetName("U_jet")
    g.GetPointData().AddArray(arr)
    for key, val in (("jet_species", jet.id), ("bg_species", run.bg_label or "")):
        sa = vtk.vtkStringArray()
        sa.SetName(key)
        sa.InsertNextValue(val)
        g.GetFieldData().AddArray(sa)
    w = vtk.vtkXMLRectilinearGridWriter()
    w.SetFileName(run.composite)
    w.SetInputData(g)
    w.SetDataModeToAppended()
    w.SetCompressorTypeToZLib()
    w.Write()
    print(f"composite: {use_su2.sum()} SU2 points, {use_dsmc.sum()} DSMC points, "
          f"{(source < 0).sum()} blank (solid or not covered)")
    print(f"wrote {run.composite}")


if __name__ == "__main__":
    main()

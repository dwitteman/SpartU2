#!/usr/bin/env python3
"""Interpolate an SU2 binary restart onto a new mesh of the same domain.

Usage: python su2/remap_restart.py OLD_RESTART NEW_MESH [-o OUT] [--old-mesh OLD_MESH]
  OLD_RESTART  restart_flow.dat from the old mesh (SU2 binary; it holds its own x, y)
  NEW_MESH     mesh.su2 to restart on
  OUT          output restart (default: restart_flow.dat next to NEW_MESH)

Every field after x, y (the conserved variables) is interpolated linearly within the old
mesh's cells (mesh.su2 beside OLD_RESTART, or --old-mesh), so nothing is carried across a
solid region inside the domain, such as an inserted nozzle body. New nodes outside the old
mesh (round-off on the boundary) take the nearest old node. Use it when a remesh (e.g. su2.lip_relax_*) would otherwise throw away a
converged solution; the new mesh must cover the same domain.

The SU2 binary restart is: 5 int32 (535532, n_fields, n_points, 0, 0), n_fields names of
33 bytes, then n_points x n_fields float64, one row per mesh node in mesh.su2 order.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lib.common import die, log

MAGIC = 535532
NAME_LEN = 33


def read_restart(path):
    """Return (names, data[n_points, n_fields]) of an SU2 binary restart."""
    b = Path(path).read_bytes()
    head = np.frombuffer(b[:20], np.int32) if len(b) >= 20 else np.zeros(1, np.int32)
    if head[0] != MAGIC:
        die(f"{path} is not an SU2 binary restart (ASCII .csv restarts are not supported)")
    nf, npt = int(head[1]), int(head[2])
    start = 20 + NAME_LEN * nf
    if len(b) < start + 8 * nf * npt:
        die(f"{path} is truncated: {len(b)} bytes for {npt} points x {nf} fields")
    names = [b[20 + NAME_LEN * i:20 + NAME_LEN * (i + 1)].split(b"\0")[0].decode() for i in range(nf)]
    data = np.frombuffer(b, np.float64, nf * npt, start).reshape(npt, nf)
    return names, data


def write_restart(path, names, data):
    npt, nf = data.shape
    with open(path, "wb") as f:
        f.write(np.array([MAGIC, nf, npt, 0, 0], np.int32).tobytes())
        for n in names:
            f.write(n.encode()[:NAME_LEN - 1].ljust(NAME_LEN, b"\0"))
        f.write(np.ascontiguousarray(data, np.float64).tobytes())


def mesh_points(path):
    """Node coordinates of a 2D mesh.su2, in node order."""
    with open(path) as f:
        for line in f:
            if line.startswith("NDIME=") and int(line.split("=")[1]) != 2:
                die(f"{path}: only 2D meshes are supported")
            if line.startswith("NPOIN="):
                n = int(line.split("=")[1].split()[0])
                pts = np.array([next(f).split()[:2] for _ in range(n)], float)
                return pts
    die(f"{path}: no NPOIN section")


def _locate(P, tree, pts, k):
    """For each point: (found, triangle, barycentric weights) among the k nearest-centroid triangles."""
    k = min(k, len(P))
    _, cand = tree.query(pts, k=k)
    cand = cand.reshape(len(pts), k)
    a, b, c = P[cand, 0], P[cand, 1], P[cand, 2]  # (N, k, 2)
    v0, v1, v2 = b - a, c - a, pts[:, None, :] - a
    det = v0[..., 0] * v1[..., 1] - v0[..., 1] * v1[..., 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        l1 = (v2[..., 0] * v1[..., 1] - v2[..., 1] * v1[..., 0]) / det
        l2 = (v0[..., 0] * v2[..., 1] - v0[..., 1] * v2[..., 0]) / det
    l0 = 1 - l1 - l2
    eps = 1e-9
    hit = (l0 >= -eps) & (l1 >= -eps) & (l2 >= -eps) & np.isfinite(l1)
    j = np.argmax(hit, axis=1)
    rows = np.arange(len(pts))
    w = np.column_stack([l0[rows, j], l1[rows, j], l2[rows, j]])
    # a point on a cell edge can get a weight of about -eps: on a wall, where the turbulent kinetic
    # energy is 0, that made it slightly negative and SST stopped with NaN on the first iteration
    w = np.maximum(w, 0.0)
    w /= w.sum(axis=1, keepdims=True)
    return hit.any(axis=1), cand[rows, j], w


def interpolate_in_cells(xy, cells, vals, pts):
    """Linear interpolation of node values within mesh cells (quads split into two triangles),
    at points pts. Each point is looked for among the triangles with the nearest centroids,
    widening the search (24, 256, 2048, 16384 triangles) for points not found yet: next to a
    small-celled region (a capillary) the large cell holding a point can have a far centroid.
    A point in no cell (round-off on the boundary) takes the value of the nearest vertex among
    the 256 nearest triangles. Never reaches across a solid, unlike a triangulation of the bare
    nodes. Returns (values, number of points that took a vertex value)."""
    from scipy.spatial import cKDTree

    tri = np.concatenate([cells[:, [0, 1, 2]], cells[:, [0, 2, 3]]]) if cells.shape[1] == 4 else cells
    P = xy[tri]                                   # (T, 3, 2)
    tree = cKDTree(P.mean(axis=1))
    out = np.full((len(pts), vals.shape[1]), np.nan)
    todo = np.arange(len(pts))
    for k in (24, 256, 2048, 16384):
        if not len(todo):
            break
        for i in range(0, len(todo), max(1, 2_000_000 // k)):  # bound memory: N x k x 3 x 2 floats
            idx = todo[i:i + max(1, 2_000_000 // k)]
            found, t, w = _locate(P, tree, pts[idx], k)
            out[idx[found]] = np.einsum("nk,nkf->nf", w[found], vals[tri[t[found]]])
        todo = todo[np.isnan(out[todo, 0])]
    if len(todo):  # outside every cell: nearest vertex of the triangle nearest to the point itself
        q = pts[todo]
        _, cand = tree.query(q, k=min(256, len(tri)))
        cand = cand.reshape(len(q), -1)
        d = np.linalg.norm(P[cand] - q[:, None, None, :], axis=3)  # (n, k, 3) vertex distances
        flat = d.reshape(len(q), -1).argmin(axis=1)
        t, v = cand[np.arange(len(q)), flat // 3], flat % 3
        out[todo] = vals[tri[t, v]]
    return out, len(todo)


def remap(old_restart, new_mesh, out, old_mesh=None):
    """Interpolate old_restart onto the nodes of new_mesh, writing out.

    The interpolation uses the old mesh's own cells (old_mesh, default mesh.su2 beside the old
    restart): a triangulation of the bare nodes would also span solid regions inside the domain,
    such as the body of an inserted nozzle, and carry gas from one side to the other (capillary
    gas into the near-vacuum around the body). Without a matching old mesh it falls back to the
    bare triangulation, which is only right for a domain with no holes or re-entrant walls."""
    names, old = read_restart(old_restart)
    if names[:2] != ["x", "y"]:
        die(f"{old_restart}: expected x, y as the first fields, got {names[:2]}")
    new_xy = mesh_points(new_mesh)
    vals = old[:, 2:]
    old_mesh = Path(old_mesh) if old_mesh else Path(old_restart).with_name("mesh.su2")
    quads = None
    if old_mesh.is_file():
        from su2.mesh_quality import read_su2

        pts, quads, _ = read_su2(old_mesh)
        if len(quads) == 0 or pts.shape[0] != len(old) or not np.allclose(
                pts, old[:, :2], rtol=0, atol=1e-9 * np.abs(pts).max()):
            log(f"WARNING: {old_mesh} is not the mesh of {old_restart}: interpolating on the bare nodes "
                f"(pass --old-mesh if the old mesh is elsewhere)")
            quads = None
    if quads is not None:
        new, n_near = interpolate_in_cells(old[:, :2], quads, vals, new_xy)
        how = f"within the cells of {old_mesh}"
    else:
        new = LinearNDInterpolator(old[:, :2], vals)(new_xy)
        miss = np.isnan(new).any(axis=1)
        if miss.any():
            new[miss] = NearestNDInterpolator(old[:, :2], vals)(new_xy[miss])
        n_near = int(miss.sum())
        how = f"on the bare nodes (no {old_mesh}: solid regions inside the domain are not respected)"
    write_restart(out, names, np.column_stack([new_xy, new]))
    log(f"{old_restart}: {len(old)} nodes -> {out}: {len(new_xy)} nodes, interpolated {how} "
        f"({n_near} from the nearest node)")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("old_restart")
    ap.add_argument("new_mesh")
    ap.add_argument("-o", "--out", help="output restart (default: restart_flow.dat beside NEW_MESH)")
    ap.add_argument("--old-mesh", help="mesh.su2 of the old restart (default: mesh.su2 beside OLD_RESTART)")
    a = ap.parse_args(argv)
    out = Path(a.out) if a.out else Path(a.new_mesh).with_name("restart_flow.dat")
    if out.resolve() == Path(a.old_restart).resolve():
        die("the output would overwrite the old restart; pass -o or use a different directory")
    remap(a.old_restart, a.new_mesh, out, a.old_mesh)


if __name__ == "__main__":
    main()

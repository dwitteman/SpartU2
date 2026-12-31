"""Nozzle (or capillary) walls for a DSMC domain that starts inside the nozzle.

When the coupling plane x_c is upstream of the nozzle exit (x_c < 0), the SPARTA box
[x_c, Lx] x [0, R] contains a solid region: the nozzle body above the wall r_w(x) for
x_c <= x < 0. It is written as one closed 2D outline (read_surf format), extended past the
box so that `read_surf ... clip` trims it at the box edges:

    (0, R_big) <------------------- (x_c - d, R_big)      outside the box: clipped
        |                                  ^
        | faceplate (x = 0)                |              outside the box: clipped
        v                                  |
    (0, r_w(0)) --- wall, upstream ---> (x_c - d, r_w)

SPARTA's outward normal of a line p1 -> p2 is z x (p2 - p1), so walking this outline
(wall upstream, then up, across and down the faceplate) puts every normal on the flow side.
"""
from pathlib import Path

import numpy as np

from lib.common import die


def wall_profile(field, x_c):
    """(x, r) of the wall from x_c to the exit: the SU2 outline nodes in that range, plus the
    two ends, increasing in x."""
    e = field._edges
    if e is None:
        die("the SU2 field has no mesh cells, so the nozzle wall is unknown")
    nodes = np.unique(e.ravel())
    x = field.xy[nodes, 0]
    x = np.unique(np.concatenate([[x_c, 0.0], x[(x > x_c) & (x < 0)]]))
    # merge points closer than 1 nm (float32 copies of one SU2 node), keeping both ends
    keep = np.concatenate([[True], np.diff(x) > 1e-9])
    keep[-1] = True
    keep[-2] &= x[-1] - x[-2] > 1e-9
    x = x[keep]
    r = field.r_top(x)
    # at x = 0 r_top is the chamber height; the wall ends at the exit lip just before it
    r[-1] = field.r_top([-1e-12 * max(1.0, abs(x_c))])[0]
    if np.isnan(r).any():
        die(f"no nozzle wall found between x = {x_c:.4g} m and the exit")
    return x, r


def outline(x_w, r_w, box):
    """Closed outline of the nozzle body, as a list of (x, y) points (the last joins the first)."""
    xlo, xhi, ylo, yhi = box
    pad = 0.02 * max(xhi - xlo, yhi - ylo)
    # extend the wall straight past the box, along its first segment
    slope = (r_w[1] - r_w[0]) / (x_w[1] - x_w[0])
    x0 = xlo - pad
    # exit lip -> upstream; the wall point on the plane itself is left out (the extension passes
    # through it), or clipping would leave a near-zero-length line at the box edge
    pts = [(x, r) for x, r in zip(x_w[:0:-1], r_w[:0:-1])]
    pts.append((x0, r_w[0] + slope * (x0 - x_w[0])))
    pts += [(x0, yhi + pad), (0.0, yhi + pad)]                # up, across, faceplate back down
    return pts


def write_surf(path, pts, header=""):
    """Write a closed 2D outline as a read_surf file (points + lines, p_i -> p_i+1)."""
    n = len(pts)
    lines = [f"# {h}" for h in header.splitlines()] + [
        "", f"{n} points", f"{n} lines", "", "Points", ""]
    lines += [f"{i + 1} {x:.12g} {y:.12g}" for i, (x, y) in enumerate(pts)]
    lines += ["", "Lines", ""]
    lines += [f"{i + 1} {i + 1} {(i + 1) % n + 1}" for i in range(n)]
    Path(path).write_text("\n".join(lines) + "\n")


def solid_test(x_w, r_w):
    """f(x, y) -> True inside the nozzle body (x_w[0] <= x < 0 and y above the wall)."""
    def inside(x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        return (x >= x_w[0]) & (x < 0) & (y > np.interp(x, x_w, r_w))
    return inside


# ---- arc coupling: one closed body = the SU2 region inside the arc + the nozzle ------------------
WALL, ARC = 1, 2  # surface types in body.surf
ARC_CUSTOM = (("nrho", 0), ("vstream", 3), ("temp", 0))  # custom per-line columns (read_surf ... custom)


def arc_body(arc, R_exit, x_back, box, R_o=None, wall=None):
    """Closed outline of everything SPARTA must not simulate when coupling along an arc: the
    SU2 region inside the arc, the inside of the nozzle and the nozzle body. Returns
    (pts, types, custom): points (x, y), and per line (pts[i] -> pts[i+1]) its type (ARC or WALL)
    and custom values (nrho, vx, vy, vz, T; zero on walls).

    arc: handoff.arc.read_arc() rows, from the axis to the lip corner (0, R_exit). The outline
    goes clockwise around the body, so SPARTA's outward normals (z x (p2 - p1), to the left)
    point into the gas:

        lip corner (0, R_exit) -> arc, back to the axis -> below the axis (clipped) -> out past
        the backplane (clipped) -> up to the body's outer radius R_o (or above the chamber for a
        flat faceplate, clipped) -> along the outer wall to x = 0 -> down the lip face/faceplate.

    An arc inside the nozzle (breakdown before the exit) ends on the nozzle wall instead of the
    lip. Then wall = (x_w, r_w), the wall from the arc's end to the exit (wall_profile), and the
    outline also takes in the nozzle upstream of the arc; after the lip face or faceplate it runs
    from the lip back up the wall to the arc's end:

        arc's end on the wall -> arc, back to the axis -> below the axis -> out past x_back ->
        up to R_o (or above the chamber) -> across to x = 0 -> down to the lip -> up the wall.
    """
    xlo, xhi, ylo, yhi = box
    pad = 0.02 * max(xhi - xlo, yhi - ylo)
    x = np.concatenate([arc["x1"], arc["x2"][-1:]])
    r = np.concatenate([arc["r1"], arc["r2"][-1:]])
    if abs(r[0]) > 1e-12:
        die("the arc must start on the axis: rerun handoff/handoff.py")
    inner = x[-1] < -1e-12 * max(R_exit, 1e-30)
    if inner:
        if wall is None:
            die("an arc that ends on the nozzle wall needs the wall profile (sparta/surf.wall_profile)")
        x_w, r_w = (np.asarray(v, float) for v in wall)
        if abs(x_w[0] - x[-1]) > 1e-9 * R_exit or abs(r_w[0] - r[-1]) > 1e-6 * r_w[0] or abs(x_w[-1]) > 1e-12:
            die("the wall profile must run from the arc's end on the wall to the exit: rerun sparta/setup.py")
        if not x_back < x[-1]:
            die(f"the box must start upstream of where the arc meets the nozzle wall (x = {x[-1] * 1e3:.4g} mm)"
                + (f", but the backplane is at x = {x_back * 1e3:.4g} mm: an arc that reaches back past the "
                   f"backplane of an inserted nozzle (geometry.noz_depth_mm) is not supported" if R_o else ""))
    elif abs(x[-1]) > 1e-12 or abs(r[-1] - R_exit) > 1e-9 * R_exit:
        die("the arc must run from the axis to the lip corner (0, R_exit) or to the nozzle wall: "
            "rerun handoff/handoff.py")
    R_top = R_o if R_o else yhi + pad
    pts = [(float(a), float(b)) for a, b in zip(x[::-1], r[::-1])]  # arc's end (lip or wall) ... axis point
    pts += [(float(x[0]), ylo - pad), (x_back - pad, ylo - pad), (x_back - pad, R_top), (0.0, R_top)]
    if inner:  # down the faceplate to the lip, then back up the wall to the arc's end (pts[0])
        pts += [(float(a), float(b)) for a, b in zip(x_w[:0:-1], r_w[:0:-1])]
    n_arc = len(arc["x1"])
    vals = np.column_stack([arc["nrho"], arc["u"], arc["v"], np.zeros(n_arc), arc["T"]])[::-1]
    types = [ARC] * n_arc + [WALL] * (len(pts) - n_arc)
    custom = np.vstack([vals, np.zeros((len(pts) - n_arc, 5))])
    return pts, types, custom


def write_typed_surf(path, pts, types, custom, header=""):
    """Write a closed 2D outline with a type and custom values per line (read_surf ... type custom)."""
    n = len(pts)
    lines = [f"# {h}" for h in header.splitlines()] + [
        "", f"{n} points", f"{n} lines", "", "Points", ""]
    lines += [f"{i + 1} {x:.12g} {y:.12g}" for i, (x, y) in enumerate(pts)]
    lines += ["", "Lines", ""]
    lines += [f"{i + 1} {types[i]} {i + 1} {(i + 1) % n + 1} " + " ".join(f"{v:.8g}" for v in custom[i])
              for i in range(n)]
    Path(path).write_text("\n".join(lines) + "\n")


def polygon_test(pts):
    """f(x, y) -> True inside the closed polygon pts (even-odd rule)."""
    P = np.asarray(pts, float)
    a, b = P, np.roll(P, -1, axis=0)

    def inside(x, y):
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        px, py = x.ravel()[:, None], y.ravel()[:, None]
        out = np.zeros(px.shape[0], bool)
        for i in range(0, len(px), 4096):
            X, Y = px[i:i + 4096], py[i:i + 4096]
            straddle = (a[None, :, 1] > Y) != (b[None, :, 1] > Y)
            with np.errstate(divide="ignore", invalid="ignore"):
                xc = a[None, :, 0] + (Y - a[None, :, 1]) * (b[None, :, 0] - a[None, :, 0]) / (b[None, :, 1] - a[None, :, 1])
            out[i:i + 4096] = (straddle & (X < xc)).sum(axis=1) % 2 == 1
        return out.reshape(x.shape)
    return inside

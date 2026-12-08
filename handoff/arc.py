"""Curved coupling surface: hand off to DSMC along the breakdown contour instead of a plane.

A plane x = x_c is placed where the jet core first breaks down, so most of it cuts through
dense, still-continuum gas off the axis (and the DSMC grid must resolve all of it). The arc
follows the contour Kn_GLL = threshold itself, from the axis to the nozzle lip, so the DSMC
domain starts where the gas actually stops being continuum.

Construction: rays from the centre of the exit plane (x = 0, r = 0) at angles theta from the
axis (0) to the exit plane (90 deg). Along each ray, s_b(theta) is the distance to the first
point where Boyd's Kn_GLL (handoff.breakdown_2d.kn_field, at the SU2 nodes) reaches
kn_factor x threshold. kn_factor < 1 is the safety margin: it moves the arc to a lower Kn
contour, i.e. further into the continuum. (A margin in distance does not work for an arc: near
the lip the contour is a few um from the exit, and a fixed offset collapses it.)

Rays within axis_deg (default 3 deg) of the axis take the breakdown distance of the ray at
axis_deg. SU2's axisymmetric solution typically has a density spike in the node row on the axis
(8-15 % above the next row out, with T flat), and its gradient gives a spurious Kn_GLL streak a
few cells wide along the axis that would otherwise pull a notch into the arc there.

The arc is star-shaped about the exit centre, so it never crosses itself. It ends on the exit
plane at or below the lip; if it reaches x = 0 below the lip, the rest of the exit plane up to
the lip is part of it too.

Breakdown inside the nozzle: when the gas at the exit centre is already past the contour level
(a low-pressure nozzle whose boundary layer fills the diverging section), the continuum region
is a core along the axis that ends upstream of the exit. The arc then runs from the core's tip
on the axis back along it to where the contour meets the nozzle wall (build_inner_arc, traced on
radial lines, as the core is too thin for rays). The SU2 region is the core and the nozzle
upstream of it; the DSMC domain is the rest of the nozzle, with its wall, and the chamber.
"""
from pathlib import Path

import numpy as np

from lib.common import die
from sparta.inflow import inward_number_flux

N_RAYS = 181      # rays from the axis to the exit plane: 0.5 degree apart
N_ALONG = 1500    # samples along each ray (geometric, fine near the exit)
SMOOTH = 5        # median filter over this many neighbouring rays (odd; 1 = none)
COLUMNS = ("x1", "r1", "x2", "r2", "nrho", "u", "v", "T", "un", "rho")


def ray_breakdown(field, kn, thr, theta, s_max, n_along=N_ALONG, x0=0.0):
    """(s_b, hit): distance from the origin (x0, 0) (default the exit centre) along each ray to the
    first Kn_GLL >= thr (linear in log Kn between samples), and whether it was found before s_max
    (s_b = s_max if not)."""
    s_b = np.asarray(s_max, float).copy()
    hit = np.zeros(len(theta), bool)
    frac = np.concatenate([[0.0], np.geomspace(1e-4, 1.0, n_along)])
    for i, (t, sm) in enumerate(zip(theta, s_max)):
        s = frac * sm
        k = np.nan_to_num(field.interpolate(kn, np.column_stack([x0 + s * np.cos(t), s * np.sin(t)])), nan=0.0)
        over = np.nonzero(k >= thr)[0]
        if not len(over):
            continue
        j = over[0]
        hit[i] = True
        if j == 0:
            s_b[i] = 0.0
            continue
        k0, k1 = k[j - 1], k[j]
        w = np.log(thr / k0) / np.log(k1 / k0) if 0 < k0 < k1 else 1.0
        s_b[i] = s[j - 1] + float(np.clip(w, 0.0, 1.0)) * (s[j] - s[j - 1])
    return s_b, hit


def _median(a, n):
    if n <= 1:
        return a
    h = n // 2
    p = np.pad(a, h, mode="edge")
    return np.median(np.lib.stride_tricks.sliding_window_view(p, n), axis=1)


def build_arc(field, kn, thr, R_exit, Lx, Rext, kn_factor=1.0, axis_deg=3.0, n_rays=N_RAYS, smooth=SMOOTH):
    """The arc: dict with pts (M, 2) [x, r] from the axis to the lip corner (0, R_exit), the ray
    angles theta and the breakdown distances s_b along them (of the contour kn_factor * thr), and
    end = "lip". If the exit centre is already past the contour, the arc inside the nozzle instead
    (build_inner_arc: from the core's tip on the axis to the nozzle wall, end = "wall")."""
    if not 0 < kn_factor <= 1:
        die("handoff.arc_kn_factor must be in (0, 1]: the arc sits on the Kn_GLL = factor x threshold contour")
    level = kn_factor * thr
    theta = np.linspace(0.0, np.pi / 2, n_rays)
    c, s = np.cos(theta), np.sin(theta)
    with np.errstate(divide="ignore"):
        s_max = np.minimum(np.where(c > 1e-12, Lx / c, np.inf), np.where(s > 1e-12, Rext / s, np.inf))
    s_max[-1] = R_exit  # along the exit plane: up to the lip
    s_b, hit = ray_breakdown(field, kn, level, theta, s_max)
    near = theta < np.radians(axis_deg)
    if near.any() and not near.all():
        i_ref = int(np.argmax(~near))
        s_b[near], hit[near] = s_b[i_ref], hit[i_ref]
    if s_b[0] == 0:
        return build_inner_arc(field, kn, level, smooth=smooth)
    miss = ~hit[:-1]  # the exit-plane ray may reach the lip without breaking down
    if miss.any():
        die(f"Kn_GLL stays below {level:g} out to the chamber boundary along {int(miss.sum())} rays "
            f"(at {np.degrees(theta[:-1][miss]).min():.3g} to {np.degrees(theta[:-1][miss]).max():.3g} deg "
            f"from the axis): the arc would leave the domain; raise breakdown_thresh_kn or use a plane")
    s_b = _median(s_b, smooth)
    s_b[-1] = min(s_b[-1], R_exit)
    pts = np.column_stack([s_b * c, s_b * s])
    pts[0, 1] = 0.0   # on the axis
    pts[-1, 0] = 0.0  # on the exit plane
    if pts[-1, 1] < R_exit * (1 - 1e-9):
        pts = np.vstack([pts, [0.0, R_exit]])  # the rest of the exit plane, up to the lip
    keep = np.concatenate([[True], np.hypot(*np.diff(pts, axis=0).T) > 1e-9 * R_exit])
    return dict(pts=pts[keep], theta=theta, s_b=s_b, level=level, end="lip")


AXIS_FRAC = 0.05  # inner arc: radial lines start this fraction of the wall radius off the axis


def _line_breakdown(field, kn, level, x, axis_frac=AXIS_FRAC, n=600):
    """Along radial lines at each x, from axis_frac x the wall radius out to the wall: (r_b, hit,
    r_wall), the first radius where Kn_GLL >= level (linear in log Kn between samples), whether
    there is one, and the wall radius. r_b = r_wall where there is none."""
    x = np.atleast_1d(np.asarray(x, float))
    r_wall = field.r_top(x)
    f = np.unique(np.concatenate([np.linspace(axis_frac, 1, n), axis_frac + (1 - axis_frac) * np.geomspace(1e-4, 1, n // 2),
                                  1 - (1 - axis_frac) * np.geomspace(1e-6, 1, n // 2)]))
    f = np.clip(f, axis_frac, 1 - 1e-7)
    R = r_wall[:, None] * f[None, :]
    X = np.broadcast_to(x[:, None], R.shape)
    k = np.nan_to_num(field.interpolate(kn, np.column_stack([X.ravel(), R.ravel()])), nan=0.0).reshape(R.shape)
    over = k >= level
    hit = over.any(axis=1)
    r_b = r_wall.copy()
    for i in np.nonzero(hit)[0]:
        j = int(np.argmax(over[i]))
        if j == 0:
            r_b[i] = R[i, 0]
            continue
        k0, k1 = k[i, j - 1], k[i, j]
        w = np.log(level / k0) / np.log(k1 / k0) if 0 < k0 < k1 else 1.0
        r_b[i] = R[i, j - 1] + float(np.clip(w, 0.0, 1.0)) * (R[i, j] - R[i, j - 1])
    return r_b, hit, r_wall


def _bisect_x(pred, lo, hi, iters=40):
    """x in [lo, hi] where pred turns from False (at lo) to True (at hi)."""
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if pred(mid) else (mid, hi)
    return 0.5 * (lo + hi)


def build_inner_arc(field, kn, level, axis_frac=AXIS_FRAC, smooth=SMOOTH):
    """The arc when the breakdown is inside the nozzle (Kn_GLL >= level at the exit centre): the
    contour around the continuum core, from its tip on the axis back to where it meets the nozzle
    wall, traced on radial lines at the SU2 axis stations. Same dict as build_arc, end = "wall".

    The core is long and thin (a few degrees wide seen from any point on the axis), so it is
    traced along x rather than with rays. Lines start axis_frac x the wall radius off the axis, which
    skips SU2's axis density spike as the rays' axis_deg does; the tip is where Kn_GLL reaches the
    level at that radius. The contour must cross each line between the wall end and the tip once."""
    from handoff.breakdown_2d import stations
    xs = stations(field, 4000)
    xs = xs[xs < 0]
    if not len(xs):
        die("the breakdown is at the exit centre but the SU2 domain has no nozzle to trace it back into")
    r_b, hit, r_wall = _line_breakdown(field, kn, level, xs, axis_frac)
    core = r_b > axis_frac * r_wall * (1 + 1e-6)  # the line breaks down off the axis row: the core is below
    full = hit & ~core                            # broken down from the axis row out: past the core's tip
    if full[0] or hit[0]:
        die(f"Kn_GLL >= {level:g} already on the nozzle inlet section: SU2 has no continuum region to hand "
            f"off from; the DSMC domain would have to include the whole nozzle")
    i_meet = int(np.argmax(hit))                       # first line that breaks down: the wall end is before it
    i_tip = int(np.argmax(full)) if full.any() else len(xs)
    if i_tip <= i_meet:
        die(f"the Kn_GLL = {level:g} contour reaches the axis where it meets the wall: there is no core to "
            f"follow; use coupling = \"plane\"")
    if not hit[i_meet:i_tip].all():
        gap = xs[i_meet:i_tip][~hit[i_meet:i_tip]]
        die(f"the Kn_GLL = {level:g} contour leaves the core open to the wall again (x = {gap.min() * 1e3:.4g} to "
            f"{gap.max() * 1e3:.4g} mm): the arc cannot follow it; use coupling = \"plane\"")
    if i_tip == len(xs):
        die("the continuum core reaches the nozzle exit while the exit centre is broken down: check the SU2 solution")

    def breaks(x):
        return bool(_line_breakdown(field, kn, level, [x], axis_frac)[1][0])

    def past_tip(x):
        rb, h, rw = _line_breakdown(field, kn, level, [x], axis_frac)
        return bool(h[0] and rb[0] <= axis_frac * rw[0] * (1 + 1e-6))

    x_meet = _bisect_x(breaks, xs[i_meet - 1], xs[i_meet])
    x_tip = _bisect_x(past_tip, xs[i_tip - 1], xs[i_tip])
    x_in = xs[i_meet:i_tip]
    r_in = _median(r_b[i_meet:i_tip], smooth)
    rw_meet = float(field.r_top([x_meet])[0])
    # from the tip on the axis, upstream along the core, to the wall
    pts = np.vstack([[x_tip, 0.0], np.column_stack([x_in[::-1], r_in[::-1]]), [x_meet, rw_meet]])
    keep = np.concatenate([[True], np.hypot(*np.diff(pts, axis=0).T) > 1e-9 * rw_meet])
    return dict(pts=pts[keep], level=level, end="wall", x_tip=x_tip, x_meet=x_meet)


def segment_states(field, gas, pts):
    """Per arc line (pts[i] -> pts[i+1], from the axis to the lip or the nozzle wall): ends, the SU2 state at its
    middle, the normal velocity into the DSMC side and the annulus area it sweeps."""
    a, b = pts[:-1], pts[1:]
    mid = 0.5 * (a + b)
    d = b - a
    L = np.hypot(d[:, 0], d[:, 1])
    normal = np.column_stack([d[:, 1], -d[:, 0]]) / L[:, None]  # walking away from the axis, the gas is on the right
    st = field.sample(mid[:, 0], mid[:, 1])
    rho = np.maximum(st["rho"], 0.0)
    v = np.where(mid[:, 1] > 0, st["v"], 0.0)
    un = st["u"] * normal[:, 0] + v * normal[:, 1]
    return dict(x1=a[:, 0], r1=a[:, 1], x2=b[:, 0], r2=b[:, 1], nrho=rho / gas.mass, u=st["u"], v=v,
                T=np.maximum(st["T"], 1e-3), un=un, rho=rho, area=2 * np.pi * mid[:, 1] * L, mid=mid)


def arc_flows(seg, mass):
    """Mass flows [kg/s] through the arc: SU2's net rho*u.n, and the one-sided flux SPARTA emits."""
    net = float(np.sum(seg["rho"] * seg["un"] * seg["area"]))
    inward = float(np.sum(mass * inward_number_flux(seg["nrho"], seg["un"], seg["T"], mass) * seg["area"]))
    return dict(mdot_net=net, mdot_inward=inward)


def write_arc(path, seg, header=""):
    """arc.csv: one row per arc line, from the axis to the lip or the nozzle wall (read by
    sparta/setup.py)."""
    data = np.column_stack([seg[k] for k in COLUMNS])
    head = "".join(f"{h}\n" for h in header.splitlines()) + ",".join(COLUMNS)
    np.savetxt(path, data, delimiter=",", header=head, comments="# ", fmt="%.10g")


def read_arc(path) -> dict:
    """The arc lines written by write_arc, as {column: array}."""
    path = Path(path)
    if not path.is_file():
        die(f"{path} not found: rerun handoff/handoff.py")
    data = np.atleast_2d(np.loadtxt(path, delimiter=","))
    if data.shape[1] != len(COLUMNS):
        die(f"{path}: expected columns {', '.join(COLUMNS)}")
    return {k: data[:, i] for i, k in enumerate(COLUMNS)}

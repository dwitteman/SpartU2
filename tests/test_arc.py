"""handoff/arc.py and the arc coupling in sparta/surf.py and sparta/setup.py, on a synthetic field
whose Kn_GLL contour is a known quarter circle. Never runs SPARTA."""
import numpy as np
import pytest

from handoff import arc as harc
from lib.su2_field import Su2Field
from sparta import surf as ssurf
from sparta.gas import load_gas
from sparta.setup import in_continue, in_grid, in_run

D2 = load_gas("d2.species")
R, R0, THR = 0.2e-3, 1.0e-3, 0.05  # exit radius, contour radius, threshold
LX, REXT = 5e-3, 3e-3
RHO, U = 1e-3, 1500.0


def field():
    """Uniform density, radial outflow at U from the exit centre, Kn = THR * distance / R0."""
    x, y = np.meshgrid(np.linspace(0, LX, 161), np.linspace(0, REXT, 121), indexing="ij")
    xy = np.column_stack([x.ravel(), y.ravel()])
    d = np.hypot(xy[:, 0], xy[:, 1])
    ux, uy = np.where(d > 0, xy[:, 0] / np.maximum(d, 1e-30), 1.0), xy[:, 1] / np.maximum(d, 1e-30)
    f = Su2Field.from_arrays(xy, dict(rho=np.full(len(xy), RHO), T=np.full(len(xy), 50.0), u=U * ux, v=U * uy))
    return f, THR * d / R0


def test_arc_follows_the_contour_from_the_axis_to_the_lip():
    f, kn = field()
    a = harc.build_arc(f, kn, THR, R, LX, REXT, smooth=1)
    p = a["pts"]
    assert p[0] == pytest.approx([R0, 0.0], rel=2e-3)            # on the axis
    assert p[-1] == pytest.approx([0.0, R])                      # ends at the lip corner
    d = np.hypot(p[1:-2, 0], p[1:-2, 1])
    assert d == pytest.approx(R0, rel=5e-3)                      # on the contour in between
    # a lower contour (kn_factor) moves the arc inwards: Kn is linear in distance here
    half = harc.build_arc(f, kn, THR, R, LX, REXT, kn_factor=0.5, smooth=1)["pts"]
    assert half[0, 0] == pytest.approx(0.5 * R0, rel=2e-3)
    with pytest.raises(SystemExit, match="arc_kn_factor"):
        harc.build_arc(f, kn, THR, R, LX, REXT, kn_factor=1.5)


def test_axis_rays_take_the_value_off_the_axis():
    """A thin high-Kn streak on the axis (SU2's axis density spike) must not notch the arc."""
    f, kn = field()
    kn = np.where(f.xy[:, 1] < 1e-12, 4 * kn, kn)  # the node row on the axis only
    p = harc.build_arc(f, kn, THR, R, LX, REXT, smooth=1)["pts"]
    assert p[0, 0] == pytest.approx(R0, rel=0.02)


def test_mass_flow_through_the_arc(tmp_path):
    f, kn = field()
    a = harc.build_arc(f, kn, THR, R, LX, REXT, smooth=1)
    seg = harc.segment_states(f, D2, a["pts"])
    assert (seg["un"] > 0.99 * U).sum() >= len(seg["un"]) - 3   # radial flow crosses the arc normally
    fl = harc.arc_flows(seg, D2.mass)
    # a hemisphere of radius R0 (less the exit-plane strip near the lip, which the flow runs along)
    assert fl["mdot_net"] == pytest.approx(RHO * U * 2 * np.pi * R0**2, rel=0.02)
    assert fl["mdot_inward"] > fl["mdot_net"]
    harc.write_arc(tmp_path / "arc.csv", seg, header="test\nsecond line")
    back = harc.read_arc(tmp_path / "arc.csv")
    assert back["nrho"] == pytest.approx(seg["nrho"]) and back["x1"] == pytest.approx(seg["x1"])


@pytest.mark.parametrize("R_o, x_back", [(1.0e-3, -2e-3), (None, -R)])
def test_body_outline_is_closed_and_faces_the_gas(tmp_path, R_o, x_back):
    f, kn = field()
    seg = harc.segment_states(f, D2, harc.build_arc(f, kn, THR, R, LX, REXT, smooth=1)["pts"])
    box = (x_back, LX, 0.0, REXT)
    pts, types, custom = ssurf.arc_body(seg, R, x_back, box, R_o)
    P = np.asarray(pts)
    n_arc = len(seg["x1"])
    assert types[:n_arc] == [ssurf.ARC] * n_arc and set(types[n_arc:]) == {ssurf.WALL}
    assert custom[0] == pytest.approx([seg["nrho"][-1], seg["u"][-1], seg["v"][-1], 0, seg["T"][-1]])
    assert not custom[n_arc:].any()
    inside = ssurf.polygon_test(pts)
    assert inside(0.4 * R0, 0.2 * R0) and inside(-1e-4, 0.5 * R)        # SU2 core, inside the tube
    assert not inside(1.5 * R0, 0.5 * R0)                                 # DSMC gas
    if R_o:
        assert inside(-1e-3, 0.5 * (R + R_o)) and not inside(-1e-3, 2 * R_o)  # body, gas around it
    # SPARTA's outward normal z x (p2 - p1) of every arc line points away from the exit centre
    a, b = P[:n_arc], P[1:n_arc + 1]
    nrm = np.column_stack([-(b - a)[:, 1], (b - a)[:, 0]])
    mid = 0.5 * (a + b)
    on_plane = np.isclose(mid[:, 0], 0)  # the exit-plane strip faces +x
    assert ((nrm * mid).sum(1)[~on_plane] > 0).all() and (nrm[on_plane, 0] > 0).all()
    ssurf.write_typed_surf(tmp_path / "body.surf", pts, types, custom)
    rows = (tmp_path / "body.surf").read_text().split("Lines")[1].split()
    assert len(rows) == len(pts) * (4 + 5)  # id type p1 p2 + nrho vx vy vz T


def test_arc_inputs_use_the_body_surface_and_emit_from_it():
    walls = dict(arc=True, T=300.15, R_o=1e-3)
    io = dict(out_every=1000, avg_steps=500, restart_every=5000)
    box = (-2e-3, LX, 0.0, REXT)
    run = in_run("c.toml", box, "D2", "d2", 1e17, 1e-9, 2000, walls=walls, **io)
    for text in (run, in_grid("c.toml", box, "D2", "d2", 1e17, 1e-9, walls=walls)):
        assert "boundary        so ao p" in text
        assert "read_surf       body.surf type custom nrho float 0 custom vstream float 3 custom temp float 0 clip" in text
        assert "surf_collide    arc vanish" in text and "bound_modify    xlo collide wall" in text
    assert "fix             inflow emit/surf gas arc custom density s_nrho custom vstream s_vstream " \
           "custom temperature s_temp" in run
    assert "emit/face/file" not in run
    cont = in_continue("c.toml", "d2", 2000, walls=walls, **io)
    assert "read_surf" not in cont and "group" not in cont  # surfaces and groups come from the restart
    assert "surf_modify     arc collide arc" in cont and "emit/surf gas arc" in cont
    assert "compute         arcflux" not in run + cont  # no SPARTA-side arc tallies (sparta/arc_check.py instead)


# ---- breakdown inside the nozzle: the arc around the continuum core, ending on the wall ----------
RT, XM, XT, XC = 0.5e-3, -8e-3, -2e-3, 2e-3  # tube radius, contour meets the wall, its tip, chamber end


def nozzle_field():
    """A straight tube x < 0 (and a stub of chamber beyond, same radius) whose Kn_GLL = THR contour
    is the cone r = g(x) from the wall at XM to the axis at XT; broken down everywhere past XT,
    continuum across the whole section before XM. Gas flows along +x at U."""
    x, y = np.meshgrid(np.linspace(-12e-3, XC, 351), np.linspace(0, RT, 101), indexing="ij")
    xy = np.column_stack([x.ravel(), y.ravel()])
    g = RT * (XT - xy[:, 0]) / (XT - XM)
    kn = np.where(g > 0, THR * xy[:, 1] / np.maximum(g, 1e-30), 2 * THR)
    n = len(xy)
    f = Su2Field.from_arrays(xy, dict(rho=np.full(n, RHO), T=np.full(n, 50.0), u=np.full(n, U), v=np.zeros(n)))
    return f, kn


def test_inner_arc_follows_the_core_from_its_tip_to_the_wall():
    f, kn = nozzle_field()
    a = harc.build_arc(f, kn, THR, RT, XC, RT, smooth=1)   # exit centre broken down: goes inside
    p = a["pts"]
    assert a["end"] == "wall"
    # the lines start AXIS_FRAC of the radius off the axis, so the tip is where g reaches that
    x_tip = XT - harc.AXIS_FRAC * (XT - XM)
    assert p[0] == pytest.approx([x_tip, 0.0], abs=5e-3 * RT)             # tip, on the axis (grid: 0.08 RT)
    assert p[-1] == pytest.approx([XM, RT], abs=2e-3 * RT)                # on the wall where Kn reaches it
    g = RT * (XT - p[1:-1, 0]) / (XT - XM)
    assert p[1:-1, 1] == pytest.approx(g, abs=5e-3 * RT)                  # on the contour in between
    assert (np.diff(p[:, 0]) < 0).all()                                   # tip -> wall, upstream
    seg = harc.segment_states(f, D2, p)
    # the DSMC gas is outside the core: normals point away from the axis (and downstream at the tip)
    assert (seg["un"][1:] >= 0).all()
    # all the gas leaving the core crosses its sides and tip: the tube's mass flow
    fl = harc.arc_flows(seg, D2.mass)
    assert fl["mdot_net"] == pytest.approx(RHO * U * np.pi * RT**2, rel=0.02)


def test_inner_arc_refuses_a_contour_it_cannot_follow():
    f, kn = nozzle_field()
    with pytest.raises(SystemExit, match="nozzle inlet"):                  # nothing continuum to start from
        harc.build_inner_arc(f, np.full(len(kn), 2 * THR), THR)
    gap = (f.xy[:, 0] > -5e-3) & (f.xy[:, 0] < -4e-3)                      # the core opens to the wall again
    with pytest.raises(SystemExit, match="open to the wall"):
        harc.build_inner_arc(f, np.where(gap, 0.0, kn), THR)


@pytest.mark.parametrize("R_o", [None, 3 * RT])  # flat faceplate; body inserted into the chamber
def test_inner_body_outline_holds_the_core_and_the_nozzle_upstream(R_o):
    f, kn = nozzle_field()
    seg = harc.segment_states(f, D2, harc.build_arc(f, kn, THR, RT, XC, RT, smooth=1)["pts"])
    x_end = seg["x2"][-1]
    wall = (np.linspace(x_end, 0.0, 6), np.full(6, RT))
    x_back = x_end - (5 * RT if R_o else RT)  # inserted: the backplane
    box = (x_back, LX, 0.0, REXT)
    pts, types, custom = ssurf.arc_body(seg, RT, x_back, box, R_o, wall=wall)
    n_arc = len(seg["x1"])
    assert types[:n_arc] == [ssurf.ARC] * n_arc and set(types[n_arc:]) == {ssurf.WALL}
    inside = ssurf.polygon_test(pts)
    xm = 0.5 * (XM + XT)
    g = RT * (XT - xm) / (XT - XM)
    assert inside(xm, 0.5 * g) and inside(x_end - 0.2 * RT, 0.5 * RT)  # the core; the nozzle upstream of the arc
    assert inside(xm, 2 * RT)                                            # the nozzle body
    assert not inside(xm, 0.5 * (g + RT))                                # DSMC gas between the core and the wall
    assert not inside(0.5 * XT, 0.1 * RT) and not inside(1e-3, 2 * RT)   # past the tip; the chamber
    # above the body: chamber gas around an inserted nozzle, solid behind a flat faceplate
    assert inside(x_back + 0.1 * RT, 3.5 * RT) == (R_o is None)
    # SPARTA's outward normal z x (p2 - p1) of every line inside the box points into the gas
    P = np.asarray(pts)
    a, b = P, np.roll(P, -1, axis=0)
    mid, d = 0.5 * (a + b), b - a
    nrm = np.column_stack([-d[:, 1], d[:, 0]]) / np.hypot(d[:, 0], d[:, 1])[:, None]
    inbox = (mid[:, 0] > box[0]) & (mid[:, 0] < box[1]) & (mid[:, 1] > box[2]) & (mid[:, 1] < box[3])
    eps = 1e-3 * RT
    assert not inside(*(mid[inbox] + eps * nrm[inbox]).T).any()
    assert inside(*(mid[inbox] - eps * nrm[inbox]).T).all()
    with pytest.raises(SystemExit, match="wall profile"):
        ssurf.arc_body(seg, RT, x_back, box)
    with pytest.raises(SystemExit, match="past the backplane"):  # the arc reaches back past it
        ssurf.arc_body(seg, RT, 0.5 * x_end, box, R_o=3 * RT, wall=wall)


@pytest.mark.parametrize("u, flagged", [(1500.0, False), (100.0, True)])
def test_report_flags_gas_leaving_the_arc_subsonically(u, flagged):
    from handoff import report
    f, kn = field()
    a = harc.build_arc(f, kn, THR, R, LX, REXT, smooth=1)
    seg = harc.segment_states(f, D2, a["pts"])
    seg["un"] = seg["un"] * u / U  # D2 at 50 K: sound speed ~540 m/s
    flows = harc.arc_flows(seg, D2.mass)
    stub = dict(xs=np.array([0.0, 1.0]), mdot=np.full(2, flows["mdot_net"]), i0=0)
    chk = report.arc_checks(stub, dict(seg=seg, level=THR), flows, THR, np.zeros(len(seg["un"])), D2)
    sub = [(ok, m) for ok, m in chk if "normal Mach" in m]
    assert len(sub) == 1 and bool(sub[0][0]) == (not flagged), sub

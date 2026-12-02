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

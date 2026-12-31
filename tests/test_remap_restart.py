"""su2/remap_restart.py: SU2 binary restart read/write and interpolation onto a new mesh."""
import numpy as np
import pytest

from su2 import remap_restart as rr

NAMES = ["x", "y", "Density", "Momentum_x", "Momentum_y", "Energy"]


def linear(xy):
    x, y = xy.T
    return np.column_stack([1 + x, 2 * y, x - y, 3 + x + y])


def write_mesh(path, xy):
    lines = ["NDIME= 2", "NELEM= 0", f"NPOIN= {len(xy)}"]
    lines += [f"{x:.17g} {y:.17g} {i}" for i, (x, y) in enumerate(xy)]
    path.write_text("\n".join(lines) + "\n")


def test_round_trip(tmp_path):
    xy = np.random.default_rng(0).random((50, 2))
    data = np.column_stack([xy, linear(xy)])
    rr.write_restart(tmp_path / "r.dat", NAMES, data)
    names, back = rr.read_restart(tmp_path / "r.dat")
    assert names == NAMES and np.array_equal(back, data)
    assert (tmp_path / "r.dat").stat().st_size == 20 + 33 * 6 + 8 * data.size


def test_remap_is_exact_for_linear_fields(tmp_path):
    g = np.linspace(0, 1, 11)
    old = np.array([(x, y) for x in g for y in g])
    new = np.random.default_rng(1).random((200, 2))
    new[:4] = [(0, 0), (1, 1), (0, 1), (1, 0)]  # corners, on the hull
    rr.write_restart(tmp_path / "old.dat", NAMES, np.column_stack([old, linear(old)]))
    write_mesh(tmp_path / "mesh.su2", new)
    rr.remap(tmp_path / "old.dat", tmp_path / "mesh.su2", tmp_path / "new.dat")
    names, out = rr.read_restart(tmp_path / "new.dat")
    assert names == NAMES
    assert np.array_equal(out[:, :2], new)  # new node order and coordinates
    assert out[:, 2:] == pytest.approx(linear(new), abs=1e-12)


def test_rejects_non_binary(tmp_path):
    (tmp_path / "r.csv").write_text('"PointID","x","y"\n')
    with pytest.raises(SystemExit):
        rr.read_restart(tmp_path / "r.csv")


def write_quad_mesh(path, xy, quads):
    lines = ["NDIME= 2", f"NELEM= {len(quads)}"]
    lines += [f"9 {a} {b} {c} {d} {i}" for i, (a, b, c, d) in enumerate(quads)]
    lines += [f"NPOIN= {len(xy)}"] + [f"{x:.17g} {y:.17g} {i}" for i, (x, y) in enumerate(xy)]
    lines += ["NMARK= 0"]
    path.write_text("\n".join(lines) + "\n")


def block(x0, x1, y0, y1, nx, ny, start):
    """Nodes and quads of a structured block, node ids from `start`."""
    xs, ys = np.linspace(x0, x1, nx + 1), np.linspace(y0, y1, ny + 1)
    xy = np.array([(x, y) for x in xs for y in ys])
    q = [(start + i * (ny + 1) + j, start + (i + 1) * (ny + 1) + j, start + (i + 1) * (ny + 1) + j + 1,
          start + i * (ny + 1) + j + 1) for i in range(nx) for j in range(ny)]
    return xy, q


def test_remap_does_not_reach_across_a_solid(tmp_path):
    """Two gas regions either side of a solid strip 0.2 < y < 1 (an inserted nozzle body), coarse
    and long-celled above it: a triangulation of the bare nodes would mix the dense gas below
    into the near-vacuum above."""
    lo, q_lo = block(0, 10, 0, 0.2, 100, 4, 0)            # small cells, dense gas
    hi, q_hi = block(0, 10, 1.0, 3.0, 2, 2, len(lo))       # 5-long cells, vacuum
    xy = np.vstack([lo, hi])
    rho = np.where(xy[:, 1] < 0.5, 1.0, 1e-6)
    data = np.column_stack([xy, rho, np.zeros((len(xy), 3))])
    (tmp_path / "old").mkdir()
    rr.write_restart(tmp_path / "old" / "restart_flow.dat", NAMES, data)
    write_quad_mesh(tmp_path / "old" / "mesh.su2", xy, q_lo + q_hi)
    new = np.array([(x, y) for x in np.linspace(0, 10, 41) for y in (1.0, 1.1, 1.5, 0.0, 0.1, 0.2)])
    write_mesh(tmp_path / "new.su2", new)
    rr.remap(tmp_path / "old" / "restart_flow.dat", tmp_path / "new.su2", tmp_path / "new.dat")
    _, out = rr.read_restart(tmp_path / "new.dat")
    above = out[:, 1] >= 1.0
    assert np.all(out[above, 2] == pytest.approx(1e-6)) and np.all(out[~above, 2] == pytest.approx(1.0))


def test_no_negative_values_on_a_sloping_wall():
    """Points on a wall (round-off puts some just outside the cells) must not get negative values:
    the turbulent kinetic energy is 0 there, and SST stops with NaN on a negative one."""
    wall = lambda x: 0.25e-3 + np.tan(np.radians(2.5)) * x
    x = np.linspace(0, 2e-3, 9)
    xy = np.concatenate([np.column_stack([x, f * wall(x)]) for f in (0.9, 1.0)])
    quads = np.array([[i, i + 1, i + 10, i + 9] for i in range(8)])
    k = np.concatenate([np.full(9, 140.0), np.zeros(9)])[:, None]    # inner row, wall row
    xp = np.linspace(0, 2e-3, 500)
    r = wall(xp) * (1 + 5e-11 * np.where(np.arange(500) % 2, 1, -1))  # within the 1e-9 tolerance
    out, _ = rr.interpolate_in_cells(xy, quads, k, np.column_stack([xp, r]))
    assert out.min() >= 0
    assert out.max() < 1e-5

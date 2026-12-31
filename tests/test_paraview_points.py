"""sparta/paraview_points.py: cutting the nozzle body out of the display grid."""
import numpy as np
import pytest

pytest.importorskip("vtkmodules")
from sparta.paraview_points import gas_pieces, read_surf, trim  # noqa: E402
from sparta.surf import outline, write_surf, write_typed_surf  # noqa: E402

BOX = (-10.0, 20.0, 0.0, 10.0)
WALL = outline(np.array([-10.0, 0.0]), np.array([1.0, 3.0]), BOX)  # a cone to r = 3 at x = 0


def segments(pts):
    return np.hstack([np.array(pts), np.roll(pts, -1, axis=0)])


def cells(nx, ny):
    x, y = np.linspace(*BOX[:2], nx + 1), np.linspace(*BOX[2:], ny + 1)
    return np.array([[(a, c), (b, c), (b, d), (a, d)] for a, b in zip(x[:-1], x[1:]) for c, d in zip(y[:-1], y[1:])])


def area(q):
    x, y = np.asarray(q)[..., 0], np.asarray(q)[..., 1]
    return 0.5 * (x * np.roll(y, -1, -1) - np.roll(x, -1, -1) * y).sum(-1)


@pytest.mark.parametrize("nx, ny", [(30, 10), (7, 3), (1, 1), (41, 23)])
def test_trimmed_cells_are_exactly_the_gas(nx, ny):
    xy = cells(nx, ny)
    q, src = trim(xy, segments(WALL))
    assert (area(q) > 0).all()
    assert area(q).sum() == pytest.approx(200.0 + 20.0, rel=1e-9)  # chamber + cone
    # nothing sticks out past the wall or the faceplate
    x, y = q[..., 0].ravel(), q[..., 1].ravel()
    assert (y[x < -1e-9] <= 3.0 + 0.2 * x[x < -1e-9] + 1e-9).all()
    # each piece lies in the cell it takes its values from
    assert (q >= xy[src].min(1)[:, None] - 1e-9).all() and (q <= xy[src].max(1)[:, None] + 1e-9).all()


def test_body_inside_one_cell_leaves_gas_all_round():
    square = segments([(4, 4), (4, 6), (6, 6), (6, 4)])
    assert area(gas_pieces((0, 0, 10, 10), square)).sum() == pytest.approx(96.0)
    assert gas_pieces((4.5, 4.5, 5.5, 5.5), square) == []


def test_read_surf_with_and_without_types(tmp_path):
    write_surf(tmp_path / "nozzle.surf", WALL)
    write_typed_surf(tmp_path / "body.surf", WALL, [2] * len(WALL), np.ones((len(WALL), 5)))
    for f in ("nozzle.surf", "body.surf"):
        np.testing.assert_allclose(read_surf(str(tmp_path / f)), segments(WALL))

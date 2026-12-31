"""handoff/convergence.py: the SU2 convergence check and how it stops the handoff."""
from types import SimpleNamespace

import numpy as np
import pytest

from handoff import convergence as cv
from handoff import handoff as ho

HEAD = "|  Inner_Iter|    rms[Rho]|     Avg CFL|Avg_Massflow|Avg_Massflow|Avg_Massflow|Nonphysical_|\n"
LIM = cv.LIMITS


def write_log(path, inlet, rms, step=50):
    """An su2.log: the table header repeats, and other tables sit between its rows."""
    with open(path, "w") as f:
        for i, (m, r) in enumerate(zip(inlet, rms)):
            if i % 20 == 0:
                f.write("|        File Writing Summary       |              Filename             |\n" + HEAD)
            f.write(f"| {i * step} | {r} | 1.0e+02 | {-0.1 * m} | {m} | {-1.1 * m} | 0 |\n")


def log(inlet, rms=-9.0, step=50):
    inlet = np.asarray(inlet, float)
    return dict(iter=np.arange(len(inlet)) * float(step), inlet=inlet, rms=np.broadcast_to(rms, inlet.shape))


def test_read_log_takes_the_inlet_column(tmp_path):
    write_log(tmp_path / "su2.log", [2e-6] * 45, np.linspace(-7, -10, 45))
    d = cv.read_log(tmp_path / "su2.log")
    assert len(d["iter"]) == 45 and d["iter"][-1] == 2200
    assert np.allclose(d["inlet"], 2e-6) and d["rms"][-1] == -10
    (tmp_path / "empty.log").write_text("mpirun: not enough slots\n")
    assert cv.read_log(tmp_path / "empty.log") is None


def test_inlet_flat_drifting_noisy_short_and_diverged():
    n = 201  # 10,000 iterations
    transient = np.r_[np.linspace(2, 1, 100), np.ones(101)]
    assert cv.check_inlet(log(transient), LIM)[0]  # only the end counts
    assert not cv.check_inlet(log(np.linspace(1, 1.02, n)), LIM)[0]
    assert not cv.check_inlet(log(1 + 0.01 * (-1.0) ** np.arange(n)), LIM)[0]
    ok, msg = cv.check_inlet(log(np.ones(21)), LIM)
    assert not ok and "too few" in msg
    assert not cv.check_inlet(log(np.full(n, np.nan)), LIM)[0]


def test_residual_drop_counts_the_runs_before_a_restart():
    now, before = log(np.ones(201), -10.0), log(np.ones(201), np.linspace(-7, -10, 201))
    assert not cv.check_drop(now, [], LIM)[0]
    assert cv.check_drop(now, [before], LIM)[0]


def test_mass_flow_limits_and_unjudged_sections():
    good = [(-1e-3, False, True, 1.005), (1e-3, True, True, 1.03), (5e-3, True, False, 2.0)]
    assert [ok for _, ok, _ in cv.check_mass(good, 1.008, 1.0, LIM)] == [True, True]
    assert not cv.check_mass([(-1e-3, False, True, 1.08)], 1.0, 1.0, LIM)[0][1]
    assert not cv.check_mass(good, 1.05, 1.0, LIM)[0][1]
    assert not cv.check_mass([(1e-3, True, True, 0.9)], 1.0, 1.0, LIM)[1][1]
    assert cv.check_mass(good[:1], 1.0, 1.0, LIM)[1][1] is None  # surface inside the nozzle
    assert not cv.check_mass(good, np.nan, 1.0, LIM)[0][1]


def test_upstream_nodes_plane_and_both_arcs():
    # bore radius 1 for x < 0 with gas beside the body at r > 2; chamber height 5
    xy = np.array([[-2, 0.5], [-2, 3], [-0.5, 0.9], [-0.5, 0.1], [0.5, 0.5], [3, 0.5]], float)
    field = SimpleNamespace(xy=xy, r_top=lambda x: np.where(np.asarray(x) <= 0, 1.0, 5.0))
    assert cv.upstream_nodes(field, -1.0).tolist() == [True, False, False, False, False, False]
    lip = dict(end="lip", pts=np.array([[2, 0], [1.4, 1.4], [0, 1]], float))
    assert cv.upstream_nodes(field, 2.0, lip).tolist() == [True, False, True, True, True, False]
    wall = dict(end="wall", pts=np.array([[-0.1, 0], [-0.5, 0.5], [-1, 1]], float))
    assert cv.upstream_nodes(field, -0.1, wall).tolist() == [True, False, False, True, False, False]


def test_residual_is_a_share_of_the_inlet_flow():
    up, r = np.array([True, True, False]), np.full(3, 1 / (2 * np.pi))
    assert cv.check_residual(np.array([1e-4, -1e-4, 1.0]), r, up, 1.0, LIM)[0]
    assert not cv.check_residual(np.array([1e-2, -1e-2, 0.0]), r, up, 1.0, LIM)[0]
    assert not cv.check_residual(np.array([np.nan, 0.0, 0.0]), r, up, 1.0, LIM)[0]


def test_limits_from_the_case():
    assert cv.limits({"convergence": {"exit_mass": 0.1}})["exit_mass"] == 0.1
    with pytest.raises(SystemExit, match="exit_mas"):
        cv.limits({"convergence": {"exit_mas": 0.1}})


def test_missing_files_fail(tmp_path):
    results, rows = cv.evaluate({}, tmp_path / "flow.vtu", None, 0.0, 1.0)
    assert {lv for lv, _, _ in results} == {"FAIL"} and rows == []
    assert "FAILED" in cv.text(results, rows, tmp_path / "flow.vtu")


@pytest.mark.parametrize("level, stops", [("FAIL", True), ("warn", False), ("skip", False), ("ok", False)])
def test_only_a_failure_stops_the_handoff(tmp_path, monkeypatch, level, stops):
    monkeypatch.setattr(cv, "evaluate", lambda *a: ([(level, "inlet flow", "msg")], []))
    call = lambda **k: ho.check_su2({}, tmp_path / "flow.vtu", None, tmp_path, 0.0, 1.0, **k)
    if stops:
        with pytest.raises(SystemExit, match="failed the convergence check"):
            call()
        assert call(force=True) is False
    else:
        assert call() is True
    assert "msg" in (tmp_path / "convergence.txt").read_text()

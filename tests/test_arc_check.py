"""sparta/arc_check.py: the DSMC gas just outside the coupling arc against SU2, from synthetic flow
dumps (no SU2 solution, so SU2 is taken at the lines' middles). Never runs SPARTA."""
import numpy as np
import pytest

from sparta import arc_check as ac
from sparta.setup import flow_columns, flow_columns_text

M = 6.689e-27  # D2 [kg]
N = 1e22
# three arc lines on x = 2 mm from the axis outward, crossed supersonically along +x
X = 2e-3
R1 = np.array([0.0, 1e-4, 2e-4])
R2 = R1 + 1e-4
T = np.array([30.0, 60.0, 120.0])
UN = np.array([2000.0, 1500.0, 1000.0])


def write_run(d, dumps):
    """Run directory with arc.csv and flow dumps; dumps: {step: (n factor, T [K] per line)} for the
    cells just outside the lines."""
    d.mkdir(exist_ok=True)
    rows = np.column_stack([np.full(3, X), R1, np.full(3, X), R2, np.full(3, N), UN, np.zeros(3), T, UN,
                            np.full(3, N * M)])
    np.savetxt(d / "arc.csv", rows, delimiter=",", header="SU2 state\nx1,r1,x2,r2,nrho,u,v,T,un,rho")
    (d / "flow_columns.txt").write_text(flow_columns_text("c.toml", None, "D2"))
    (d / "in.sparta").write_text("species         d2.species D2\nmixture         gas D2\n")
    cols = [c for c, *_ in flow_columns(None, "D2")]
    for step, (nf, temp) in dumps.items():
        cells = [(1, X - 1e-5, 5e-5, 0, 0, 0, 0, 0, 0)]  # inside the arc: no gas
        cells += [(2 + i, X + 2.5e-5, (R1[i] + R2[i]) / 2, N * nf, N * nf * M, UN[i], 0.0, temp[i], 0.0)
                  for i in range(3)]
        cells += [(9, 5e-3, 1e-3, 1e19, 1e19 * M, 500.0, 50.0, 20.0, 0.0)]  # further out
        lines = ["ITEM: TIMESTEP", str(step), "ITEM: NUMBER OF CELLS", str(len(cells)),
                 "ITEM: BOX BOUNDS oo oo pp", "0 1", "0 1", "-0.5 0.5", "ITEM: CELLS " + " ".join(cols)]
        lines += [" ".join(f"{v:.10g}" for v in c) + " 0 0" for c in cells]  # + g_su2_nrho g_lambda
        (d / f"flow.{step}.dump").write_text("\n".join(lines) + "\n")
    return d


def test_one_sided_flux_limits():
    c = np.sqrt(2 * ac.KB * 300 / M)
    assert ac.one_sided(N, 0.0, 300, M) == pytest.approx(N * c / (2 * np.sqrt(np.pi)))  # n cbar / 4
    assert ac.one_sided(N, 50 * c, 300, M) == pytest.approx(N * 50 * c)                 # all of it: n u
    assert ac.one_sided(N, -50 * c, 300, M) == pytest.approx(0.0, abs=1e-6 * N * c)


def test_dsmc_matching_su2_next_to_the_arc(tmp_path):
    run = write_run(tmp_path / "run", {2000: (1.0, T), 4000: (1.0, T)})
    r = ac.analyse(run)
    L = r["lines"]
    assert r["steps"] == [2000, 4000] and r["beam"] == "D2"
    assert L["n_dsmc"] / L["n_su2"] == pytest.approx(1.0) and L["T_dsmc"] == pytest.approx(T)
    assert L["un_dsmc"] == pytest.approx(UN)
    assert L["su2_net"] == pytest.approx(N * M * UN * np.pi * (R1 + R2) * 1e-4)
    assert (L["emitted"] / L["su2_net"]) == pytest.approx(1.0, abs=0.01)  # supersonic: little backflow
    text = ac.report(r)
    assert "DSMC/SU2 T 1.000, n 1.000, u_n 1.000" in text and "!!" not in text


def test_flags_emission_at_the_wrong_temperature(tmp_path):
    run = write_run(tmp_path / "run", {2000: (1.0, np.full(3, 273.15))})  # SPARTA before Dec 2025
    assert "!! the DSMC gas next to the arc is" in ac.report(ac.analyse(run))


def test_pools_the_dumps_and_picks_a_range(tmp_path):
    run = write_run(tmp_path / "run", {2000: (1.0, T), 4000: (3.0, T)})
    assert ac.analyse(run)["lines"]["n_dsmc"] == pytest.approx(2 * N)
    assert ac.analyse(run, step_from=3000)["lines"]["n_dsmc"] == pytest.approx(3 * N)
    with pytest.raises(SystemExit, match="no flow"):
        ac.analyse(run, step_from=5000)

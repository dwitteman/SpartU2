"""su2/setup.py: ideal mass flow and the convergence settings in su2.cfg."""
import copy
import re
from pathlib import Path

import pytest

from lib.common import load_case
from su2.setup import ideal_massflow, su2_config

ROOT = Path(__file__).resolve().parents[1]
N2_4KPA = ROOT / "examples" / "cd_nozzle_n2.toml"


def case(p0):
    c = copy.deepcopy(load_case(N2_4KPA))
    c["gas"]["plen_pres_pa"] = p0
    return c


def test_ideal_massflow_n2():
    # 0.6847 p0 A* / sqrt(R T0) for gamma = 1.4: N2, 0.5 mm throat, 4225 Pa, 300.15 K
    assert ideal_massflow(case(4225)) == pytest.approx(1.903e-6, rel=1e-3)


def test_config_converges_on_the_density_residual():
    txt = su2_config(case(4225), "x.toml")
    conv = dict(re.findall(r"^(CONV_\w+)= (.+)$", txt, re.M))
    assert conv["CONV_FIELD"] == "RMS_DENSITY"  # SU2's name; the CSV header "rms[Rho]" is ignored
    assert float(conv["CONV_RESIDUAL_MINVAL"]) == -12  # log10 of the residual, in SI units here
    assert int(conv["CONV_STARTITER"]) > 0
    assert not any(k.startswith("CONV_CAUCHY") for k in conv)  # only for coefficient fields


def test_back_pressure_from_the_gas_section():
    c = case(4225)
    c["su2"].pop("back_pres_pa", None)
    c["gas"]["back_pres_pa"] = 0.04
    txt = su2_config(c, "x.toml")
    assert "MARKER_OUTLET= ( outlet, 0.04 )" in txt and "FREESTREAM_PRESSURE= 0.04" in txt
    c["su2"]["back_pres_pa"] = 7.0  # [gas] wins over the older [su2] key
    assert "MARKER_OUTLET= ( outlet, 0.04 )" in su2_config(c, "x.toml")


def test_init_plan_defaults_and_keys():
    from su2.setup import init_plan

    c = {"gas": {"back_pres_pa": 0.04}, "su2": {}}
    coarsen, steps = init_plan(c)
    assert coarsen == 4
    assert [p for p, _, _ in steps] == [1000, 100, 10, 1, 0.1, 0.04]  # decades above 1.5 x final
    assert [c_ for _, c_, _ in steps] == [20, 50, 100, 100, 100, 100] and {n for *_, n in steps} == {20000}
    c["su2"] = dict(init_coarsen=2, init_back_pres_pa=[500, 5], init_cfl_max=30, init_iterations=[100, 200])
    assert init_plan(c) == (2, [(500, 30, 100), (5, 30, 200), (0.04, 30, 200)])
    for bad in (dict(init_back_pres_pa=[10, 100]), dict(init_back_pres_pa=[0.01]), dict(init_cfl_max=[0]),
                dict(init_coarsen=0)):
        with pytest.raises(SystemExit):
            init_plan({"gas": {"back_pres_pa": 0.04}, "su2": bad})


def test_refine_plan_defaults_and_keys():
    from su2.setup import refine_plan

    assert refine_plan({"su2": {}}) == (100, 30000, 1000, 15000)
    assert refine_plan({"su2": dict(first_order_cfl_max=80, first_order_iterations=50000, second_order_cfl_max=50,
                                    second_order_iterations=100000)}) == (80, 50000, 50, 100000)
    for bad in (dict(second_order_cfl_max=0), dict(first_order_cfl_max="100"), dict(second_order_iterations=-1)):
        with pytest.raises(SystemExit):
            refine_plan({"su2": bad})


def test_su2_cfg_gets_the_second_order_settings():
    def cfg(**su2):
        c = case(4225)
        c["su2"] = su2
        d = dict(re.findall(r"^([A-Z_0-9]+)= (.+)$", su2_config(c, "x.toml"), re.M))
        return d["ITER"], float(d["CFL_ADAPT_PARAM"].split(",")[3].strip(" )"))

    assert cfg() == ("15000", 1000)
    assert cfg(second_order_iterations=100000, second_order_cfl_max=50) == ("100000", 50)
    assert cfg(iterations=25000) == ("25000", 1000)  # older case files
    assert cfg(iterations=25000, second_order_iterations=7) == ("7", 1000)


def test_su2_init_ramps_down_on_the_coarse_mesh(tmp_path):
    """run_case.sh su2_init with a stand-in SU2_CFD that reads stdin (as mpirun can) and records
    each run's settings: every step runs, first from rest, then restarts, each archived."""
    import shutil
    import subprocess
    import sys

    if not shutil.which("gmsh"):
        pytest.skip("gmsh not on PATH")
    fake = tmp_path / "SU2_CFD"
    fake.write_text("#!/bin/bash\ncat > /dev/null\n"
                    "grep -E '^(RESTART_SOL|MARKER_OUTLET|CFL_ADAPT_PARAM|ITER|MUSCL_FLOW|SLOPE_LIMITER_FLOW|LIMITER_ITER)=' su2.cfg"
                    " | tr '\\n' ' ' >> calls.txt; echo >> calls.txt\necho r > restart_flow.dat\n")
    fake.chmod(0o755)
    case = tmp_path / "c.toml"
    case.write_text('[case]\nname = "c"\n[geometry]\nnoz_type = "capillary"\nthroat_diam_mm = 0.4\n'
                    'throat_length_mm = 5\ndim = 2\nsymmetry = "axial"\nchamb_length_cm = 1\nchamb_height_cm = 0.5\n'
                    '[gas]\nspecies_file = "d2.species"\nplen_pres_pa = 1e5\nplen_temp_K = 300\nwall_temp_K = 300\nback_pres_pa = 0.1\n'
                    '[su2]\nfirst_cell_um = 1.0\nn_radial_tube = 8\nn_axial_tube = 40\n'
                    'n_axial_ext = 20\nn_radial_ext = 16\niterations = 10\n'
                    'init_coarsen = 2\ninit_back_pres_pa = [100, 1]\ninit_cfl_max = [20, 50]\ninit_iterations = 7\n')
    env = dict(CASE=str(case), RUNS=str(tmp_path / "runs"), PY=sys.executable, SU2_CFD=str(fake),
               MPIRUN="env", STAGES="su2_init", PATH="/usr/bin:/bin:" + str(Path(shutil.which("gmsh")).parent))
    r = subprocess.run(["bash", str(ROOT / "run_case.sh")], cwd=ROOT, env=env, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    assert r.returncode == 0, r.stdout + r.stderr
    d = tmp_path / "runs" / "c" / "su2_coarse2"
    calls = (d / "calls.txt").read_text().splitlines()
    assert len(calls) == 3
    for line, (rs, p, cfl) in zip(calls, [("NO", "100", "20"), ("YES", "1", "50"), ("YES", "0.1", "50")]):
        assert f"RESTART_SOL= {rs}" in line and f"( outlet, {p} )" in line and f"0.5, {cfl} )" in line
        assert "MUSCL_FLOW= NO" in line and "ITER= 7" in line
    assert sorted(p.name for p in (d / "archive").iterdir()) == ["1", "2"]

    # MESH=keep: the same ramp on the mesh already there, without gmsh (as on a cluster)
    stamp = (d / "mesh.su2").stat().st_mtime_ns
    keep = dict(env, MESH="keep", PATH="/usr/bin:/bin")
    r = subprocess.run(["bash", str(ROOT / "run_case.sh")], cwd=ROOT, env=keep, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "MESH=keep" in r.stdout and (d / "mesh.su2").stat().st_mtime_ns == stamp
    assert len((d / "calls.txt").read_text().splitlines()) == 6

    # a restart with the per-run limiter settings, on a su2.cfg from before LIMITER_ITER existed
    cfg = d / "su2.cfg"
    cfg.write_text("".join(l for l in cfg.read_text().splitlines(True) if not l.startswith("LIMITER_ITER=")))
    env.update(STAGES="su2_restart", COARSEN="2", MUSCL="YES", LIMITER="BARTH_JESPERSEN", LIMITER_ITER="5")
    r = subprocess.run(["bash", str(ROOT / "run_case.sh")], cwd=ROOT, env=env, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    assert r.returncode == 0, r.stdout + r.stderr
    last = (d / "calls.txt").read_text().splitlines()[-1]
    assert "MUSCL_FLOW= YES" in last and "SLOPE_LIMITER_FLOW= BARTH_JESPERSEN" in last and "LIMITER_ITER= 5" in last


def test_solver_scheme_and_limiter_settings():
    def cfg(**su2):
        c = case(4225)
        c["su2"].pop("second_order_cfl_max", None)
        c["su2"].update(su2)
        return dict(re.findall(r"^([A-Z_0-9]+)= (.+)$", su2_config(c, "x.toml"), re.M))

    d = cfg()  # defaults: laminar NS, Roe, Venkatakrishnan frozen after 1000 iterations, CFL cap 1000
    assert (d["SOLVER"], d["KIND_TURB_MODEL"], d["CONV_NUM_METHOD_FLOW"]) == ("NAVIER_STOKES", "NONE", "ROE")
    assert d["SLOPE_LIMITER_FLOW"] == "VENKATAKRISHNAN" and d["LIMITER_ITER"] == "1000"
    assert d["CFL_ADAPT_PARAM"].split(",")[3].strip(" )") == "1000.0"
    assert "LINSOL_ITER" in d["SCREEN_OUTPUT"] and "LINSOL" in d["HISTORY_OUTPUT"]
    assert "MARKER_ISOTHERMAL" in d and "MARKER_EULER" not in d and "CONV_NUM_METHOD_TURB" not in d
    assert "RESIDUAL" in d["VOLUME_OUTPUT"] and d["SCREEN_OUTPUT"].endswith("NONPHYSICAL_POINTS )")
    e = cfg(solver="Euler")
    assert e["SOLVER"] == "EULER" and e["MARKER_EULER"] == "( wall, faceplate )" and "MARKER_ISOTHERMAL" not in e
    k = cfg(solver="k-omega", scheme="hllc", limiter="barth_jespersen", limiter_freeze_iter=3000)
    assert (k["SOLVER"], k["KIND_TURB_MODEL"], k["CONV_NUM_METHOD_TURB"]) == ("RANS", "SST", "SCALAR_UPWIND")
    assert (k["CONV_NUM_METHOD_FLOW"], k["SLOPE_LIMITER_FLOW"], k["LIMITER_ITER"]) == ("HLLC", "BARTH_JESPERSEN", "3000")
    assert cfg(solver="spalart-allmaras")["KIND_TURB_MODEL"] == "SA"
    for bad in (dict(solver="les"), dict(scheme="roe2"), dict(limiter="minmod"), dict(limiter_freeze_iter=-1)):
        with pytest.raises(SystemExit):
            cfg(**bad)


def test_wall_temp_from_gas_section():
    """[gas] wall_temp_K is shared by both codes; [su2] still works; a conflict stops the setup."""
    from lib.common import wall_temp
    assert wall_temp({"gas": {"wall_temp_K": 293.15}, "su2": {}}) == 293.15
    assert wall_temp({"gas": {}, "su2": {"wall_temp_K": 300.15}}) == 300.15
    assert wall_temp({"gas": {"wall_temp_K": 300}, "su2": {"wall_temp_K": 300.0}}) == 300
    with pytest.raises(SystemExit, match="keep the one in"):
        wall_temp({"gas": {"wall_temp_K": 293.15}, "su2": {"wall_temp_K": 300.15}})
    with pytest.raises(SystemExit, match=r"missing \[gas\] wall_temp_K"):
        wall_temp({"gas": {}, "su2": {}})

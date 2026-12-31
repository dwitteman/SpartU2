"""run_hpc.sh: the jobs it submits, with ssh and rsync replaced by stand-ins (nothing is sent)."""
import os
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE = "examples/ASDEX_Cap_D2_Ar.toml"


def run_hpc(tmp_path, *args, qsub_ok=True, **env):
    cfg = tmp_path / "remote.sh"
    cfg.write_text("REMOTE=me@cluster\nREMOTE_REPO=/r/SpartU2\nREMOTE_RUNS=/r/runs\nQSUB_OPTS=''\nMAIL=''\n")
    bin_ = tmp_path / "bin"
    bin_.mkdir(exist_ok=True)
    n = tmp_path / "n"
    qsub = f'echo x >> {n}; echo "$((100 + $(wc -l < {n}))).pbs"' if qsub_ok else "exit 1"
    (bin_ / "ssh").write_text(f'#!/bin/bash\ncase "${{*: -1}}" in *qsub*) {qsub} ;; esac\n')
    (bin_ / "rsync").write_text("#!/bin/bash\n")
    for f in bin_.iterdir():
        f.chmod(0o755)
    e = {k: v for k, v in os.environ.items() if k not in ("CASE", "DRY_RUN")}
    e.update(HPC_REMOTE=str(cfg), RUNS=str(tmp_path / "runs"), PATH=f"{bin_}:{e['PATH']}", **env)
    r = subprocess.run(["bash", str(ROOT / "run_hpc.sh"), *args], capture_output=True, text=True, env=e, timeout=60)
    out = r.stdout + r.stderr
    return r.returncode, out, [l for l in out.splitlines() if l.startswith("+ ssh") and "qsub" in l]


def test_all_chains_every_job(tmp_path):
    code, out, jobs = run_hpc(tmp_path, CASE, "all")
    assert code == 0, out
    assert len(jobs) == 4 and "depend" not in jobs[0]
    for i, j in enumerate(jobs[1:], 101):
        assert f"afterok:{i}.pbs" in j
    assert "FROM=4" in out and "MUSCL=NO" in out and "MUSCL=YES" in out


def test_case_from_the_terminal_and_quoted_stages(tmp_path):
    code, out, jobs = run_hpc(tmp_path, "su2_init su2_refine", CASE=CASE)
    assert code == 0 and len(jobs) == 3, out


def test_the_case_argument_wins_over_the_terminal(tmp_path):
    code, out, jobs = run_hpc(tmp_path, CASE, "sparta", CASE="examples/cd_nozzle_n2.toml")
    assert code == 0 and len(jobs) == 1 and "case ASDEX_cap_D2_Ar" in out, out


def test_mistakes_submit_nothing(tmp_path):
    for args, env in [((CASE, "su2_init", "spart"), {}), ((CASE,), {}), (("su2_init",), {}),
                      (("nope.toml", "su2_init"), {})]:
        code, out, jobs = run_hpc(tmp_path, *args, **env)
        assert code != 0 and not jobs, out


def test_a_failed_submit_stops_the_chain(tmp_path):
    code, out, jobs = run_hpc(tmp_path, CASE, "all", qsub_ok=False)
    assert code != 0 and len(jobs) == 1, out


def test_cfl_caps_come_from_the_case_file(tmp_path):
    def settings(case):
        code, out, jobs = run_hpc(tmp_path, case, "su2_refine")
        assert code == 0 and len(jobs) == 2, out
        return [l.split("=", 1)[1] for l in out.splitlines() if l.startswith(("export CFL_MAX=", "export SU2_ITER="))]

    assert settings(CASE) == ["100", "30000", "1000", "15000"]
    text = (ROOT / CASE).read_text()
    mine = tmp_path / "mine.toml"
    new = dict(first_order_cfl_max=90, first_order_iterations=40000, second_order_cfl_max=50, second_order_iterations=90000)
    for key, v in new.items():
        text = re.sub(rf"^{key} = .*$", f"{key} = {v}", text, flags=re.M)
    mine.write_text(text)
    assert settings(str(mine)) == ["90", "40000", "50", "90000"]
    mine.write_text(text.replace("second_order_cfl_max = 50", "second_order_cfl_max = 0"))
    code, out, jobs = run_hpc(tmp_path, str(mine), "su2_refine")
    assert code != 0 and not jobs and "second_order_cfl_max" in out

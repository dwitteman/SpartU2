"""hpc.sh: the commands it would run on the cluster (DRY_RUN=1: printed, nothing sent)."""
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE = "examples/ASDEX_Cap_D2_Ar.toml"


def hpc(tmp_path, *args):
    cfg = tmp_path / "remote.sh"
    cfg.write_text('REMOTE=me@cluster\nREMOTE_REPO=/scratch/me/SpartU2\nREMOTE_RUNS="/scratch/me/my runs"\n'
                   'QSUB_OPTS="-l walltime=01:00:00"\nMAIL=me@example.org\n')
    env = dict(os.environ, DRY_RUN="1", HPC_REMOTE=str(cfg))
    r = subprocess.run(["bash", str(ROOT / "hpc.sh"), *args], cwd=ROOT, env=env, capture_output=True, text=True,
                       timeout=60)
    return r.returncode, r.stdout + r.stderr


def test_submit_sends_the_case_and_quotes_the_settings(tmp_path):
    code, out = hpc(tmp_path, "submit", CASE, "handoff sparta_setup sparta", "MUSCL=YES", "--", "-l", "ncpus=8")
    assert code == 0, out
    cmds = [l for l in out.splitlines() if l.startswith("+ ")]
    assert [c.split()[1] for c in cmds] == ["ssh", "rsync", "ssh"]  # mkdir, the case file, qsub
    assert "mkdir\\ -p" in cmds[0] and "ASDEX_cap_D2_Ar/ASDEX_Cap_D2_Ar.toml" in cmds[1]
    # what the cluster's shell receives, once ssh's argument is unquoted the way bash would
    remote = subprocess.run(["bash", "-c", "printf '%s\\n' " + cmds[2].split(" me@cluster ", 1)[1]],
                            capture_output=True, text=True).stdout
    assert remote.startswith("cd /scratch/me/SpartU2 && qsub -N ASDEX_cap_D2_Ar -l walltime=01:00:00 "
                             "-M me@example.org -m abe -l ncpus=8 -v ")
    assert ("CASE=/scratch/me/my\\ runs/ASDEX_cap_D2_Ar/ASDEX_Cap_D2_Ar.toml\\,RUNS=/scratch/me/my\\ runs\\,"
            "STAGES=handoff\\ sparta_setup\\ sparta\\,MUSCL=YES run_case.sh") in remote


def test_pull_skips_restarts_and_images_unless_asked(tmp_path):
    code, out = hpc(tmp_path, "pull", CASE, "sparta")
    assert code == 0 and "--exclude restart.\\*.sparta --exclude image.\\*.ppm" in out
    code, out = hpc(tmp_path, "pull", CASE, "sparta", "--all")
    assert code == 0 and "--exclude" not in out


def test_bad_arguments_stop(tmp_path):
    assert hpc(tmp_path, "push", CASE, "nope")[0] != 0
    assert hpc(tmp_path, "submit", CASE, "sparta", "oops")[0] != 0
    assert hpc(tmp_path, "frobnicate")[0] != 0


def test_push_makes_the_folders_first_without_mkpath(tmp_path):
    code, out = hpc(tmp_path, "push", CASE, "sparta")
    assert code == 0, out
    cmds = [l for l in out.splitlines() if l.startswith("+ ")]
    assert "mkdir\\ -p" in cmds[0] and cmds[1].startswith("+ rsync") and "--mkpath" not in out


def test_check_tests_the_python_packages_and_gmsh_there(tmp_path):
    code, out = hpc(tmp_path, "check")
    assert code == 0, out
    ssh = next(l for l in out.splitlines() if l.startswith("+ ssh"))
    remote = subprocess.run(["bash", "-c", "printf '%s\\n' " + ssh.split(" me@cluster ", 1)[1]],
                            capture_output=True, text=True).stdout
    assert "source hpc_env.sh" in remote and "import numpy, scipy" in remote and "$(gmsh --version 2>&1)" in remote
    # the remote command line is valid bash
    assert subprocess.run(["bash", "-n", "-c", remote]).returncode == 0

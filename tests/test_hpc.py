"""hpc.sh: the commands it would run on the cluster (DRY_RUN=1: printed, nothing sent)."""
import os
import re
import shlex
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE = "examples/ASDEX_Cap_D2_Ar.toml"


def hpc(tmp_path, *args):
    cfg = tmp_path / "remote.sh"
    cfg.write_text('REMOTE=me@cluster\nREMOTE_REPO=/scratch/me/SpartU2\nREMOTE_RUNS=/scratch/me/runs\n'
                   'QSUB_OPTS="-l walltime=01:00:00"\nMAIL=me@example.org\n')
    env = dict(os.environ, DRY_RUN="1", HPC_REMOTE=str(cfg))
    r = subprocess.run(["bash", str(ROOT / "hpc.sh"), *args], cwd=ROOT, env=env, capture_output=True, text=True,
                       timeout=60)
    return r.returncode, r.stdout + r.stderr


def test_submit_sends_the_case_and_the_settings_in_a_file(tmp_path):
    code, out = hpc(tmp_path, "submit", CASE, "handoff sparta_setup sparta", "MUSCL=YES", "MPIRUN=mpirun -np 4",
                    "--", "-l", "ncpus=8")
    assert code == 0, out
    cmds = [l for l in out.splitlines() if l.startswith("+ ")]
    assert [c.split()[1] for c in cmds] == ["ssh", "rsync", "ssh"]  # mkdir, case + settings files, qsub
    assert "mkdir\\ -p" in cmds[0]
    assert "/ASDEX_Cap_D2_Ar.toml " in cmds[1] and ".env me@cluster:/scratch/me/runs/ASDEX_cap_D2_Ar/" in cmds[1]
    # the settings file (printed): sourced by bash, it gives back each value, spaces and all
    env = "\n".join(l for l in out.splitlines() if l.startswith("export "))
    got = subprocess.run(["bash", "-c", env + '\nprintf "%s|" "$CASE" "$RUNS" "$STAGES" "$MUSCL" "$MPIRUN"'],
                         capture_output=True, text=True).stdout
    assert got == ("/scratch/me/runs/ASDEX_cap_D2_Ar/ASDEX_Cap_D2_Ar.toml|/scratch/me/runs|"
                   "handoff sparta_setup sparta|YES|mpirun -np 4|")
    # what the cluster's shell receives, once ssh's argument is unquoted the way bash would: qsub -v
    # carries only the settings file's path, no spaces or commas
    remote = subprocess.run(["bash", "-c", "printf '%s\\n' " + cmds[2].split(" me@cluster ", 1)[1]],
                            capture_output=True, text=True).stdout
    remote = shlex.split(remote)  # the words the cluster's shell runs
    assert remote[:13] == ["cd", "/scratch/me/SpartU2", "&&", "qsub", "-N", "ASDEX_cap_D2_Ar", "-l",
                           "walltime=01:00:00", "-M", "me@example.org", "-m", "abe", "-l"]
    assert remote[13] == "ncpus=8" and remote[14] == "-v" and remote[16] == "run_case.sh"
    assert re.fullmatch(r"JOB_ENV=/scratch/me/runs/ASDEX_cap_D2_Ar/job\.\d{8}-\d{6}\.\d+\.env", remote[15])


def test_run_case_takes_the_settings_file(tmp_path):
    env = tmp_path / "job.env"
    env.write_text("export CASE=examples/ASDEX_Cap_D2_Ar.toml RUNS=%s STAGES='bogus1 bogus2'\n" % (tmp_path / "r"))
    r = subprocess.run(["bash", str(ROOT / "run_case.sh")], cwd=ROOT, capture_output=True, text=True, timeout=60,
                       env=dict(os.environ, JOB_ENV=str(env), ENV_FILE="/nonexistent", NP="1"))
    assert "settings from" in r.stdout and "=== bogus1:" in r.stdout and "unknown stage 'bogus1'" in r.stderr


def test_submit_refuses_a_runs_path_qsub_cannot_carry(tmp_path):
    cfg = tmp_path / "remote.sh"
    cfg.write_text('REMOTE=me@cluster\nREMOTE_REPO=/x\nREMOTE_RUNS="/scratch/my runs"\n')
    r = subprocess.run(["bash", str(ROOT / "hpc.sh"), "submit", CASE, "sparta"], cwd=ROOT, capture_output=True,
                       text=True, env=dict(os.environ, DRY_RUN="1", HPC_REMOTE=str(cfg)))
    assert r.returncode != 0 and "spaces or commas" in r.stderr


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
    assert "source ./hpc_env.sh" in remote and "no hpc_env.sh there" in remote and "import numpy, scipy" in remote and "$(gmsh --version 2>&1)" in remote
    # the remote command line is valid bash
    assert subprocess.run(["bash", "-n", "-c", remote]).returncode == 0

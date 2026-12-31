# SpartU2 command reference

Every command for running SpartU2, in the order you'd use them. Run all of them from the repo
root unless a line says `cd`. `<name>` is the `[case] name` in the case file. The run folder is
`runs/<name>/`.

Why each step exists and what to look for is in the stage READMEs
([su2](../su2/README.md), [handoff](../handoff/README.md), [sparta](../sparta/README.md),
[tests](../tests/README.md)) and the top-level [README](../README.md).

- [1. Install](#1-install)
- [2. Run a case with run\_case.sh](#2-run-a-case-with-run_casesh)
- [3. Full workflow, step by step](#3-full-workflow-step-by-step)
- [4. SU2 tools](#4-su2-tools)
- [5. Handoff tools](#5-handoff-tools)
- [6. SPARTA tools](#6-sparta-tools)
- [7. Viewing results](#7-viewing-results)
- [8. Running on a PBS cluster with hpc.sh](#8-running-on-a-pbs-cluster-with-hpcsh)
- [9. Submitting run\_case.sh to PBS directly](#9-submitting-run_casesh-to-pbs-directly)
- [10. From Python](#10-from-python)
- [11. Tests](#11-tests)

---

## 1. Install

### Python environment

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt       # numpy, scipy, matplotlib, pytest
source .venv/bin/activate                       # so `python` below is the venv's
```

`run_case.sh` calls `python3` unless `PY` is set. Either activate the venv first or pass
`PY=.venv/bin/python`.

### Solvers and tools

These must be on `PATH`, or set by the variables in [Settings](#settings-environment-variables):

| Tool | Check | Notes |
|---|---|---|
| gmsh | `gmsh --version` | must write the `su2` mesh format |
| SU2 v8.5.0 | `which SU2_CFD` | or `SU2_CFD=/path/to/SU2_CFD` |
| SPARTA (commit `dc8edf99`) | `which spa_mpi spa_serial` | or `SPARTA=/path/to/spa_mpi` |
| MPI | `which mpirun` | or `MPIRUN="..."` |
| ParaView (for viewing) | `which pvpython` | or `PVPYTHON=/path/to/pvpython` |

Build SPARTA:

```bash
git clone https://github.com/sparta/sparta.git sparta
cd sparta && git checkout dc8edf99
cd src && make -j16 mpi && make -j16 serial   # on a cluster: load its MPI module first, make -j4
```

---

## 2. Run a case with run_case.sh

`run_case.sh` runs the pipeline as a list of stages. It reads its settings from environment
variables:

```bash
CASE=<case.toml> STAGES="<stage> [<stage> ...]" [SETTING=value ...] bash run_case.sh
```

Or export the case once per shell:

```bash
export CASE=examples/ASDEX_Cap_D2_Ar.toml
STAGES=su2_setup bash run_case.sh
```

With no `STAGES`, it runs `su2_setup su2 handoff sparta_setup sparta`. The stages run in the
order given, and the script stops at the first one that fails.

### Stages

| Stage | What it runs | Output |
|---|---|---|
| `su2_setup` | `python su2/setup.py CASE --runs RUNS --coarsen COARSEN` | `runs/<name>/su2/` (or `su2_coarse<N>/`): `mesh.su2`, `su2.cfg`, `mesh_quality.txt` |
| `su2` | `SU2_CFD su2.cfg`, starting from rest | `flow.vtu`, `restart_flow.dat`, `history.csv`, `su2.log` |
| `su2_restart` | `SU2_CFD` from `restart_flow.dat` (old results copied to `archive/<n>/` first) | same |
| `su2_refine` | `su2/remap_restart.py` from `su2_coarse<FROM>/`, then `SU2_CFD` from that | same |
| `su2_init` | Coarse mesh, first order, from rest, then down the `[su2] init_back_pres_pa` ramp | `su2_coarse<N>/`, each step archived |
| `handoff` | `python handoff/handoff.py CASE --runs RUNS` (stops if SU2 isn't converged; `FORCE=1` goes on) | `runs/<name>/handoff/`, including `convergence.txt`, `report.txt` and `report.png` |
| `sparta_setup` | `python sparta/setup.py CASE --runs RUNS` | `runs/<name>/sparta/`: `in.sparta`, `in.continue`, grid, `setup.log` |
| `sparta` | `spa_mpi -in in.sparta -screen none`, starting from an empty box | `log.sparta`, `flow.<step>.dump`, `restart.<step>.sparta` |
| `sparta_restart` | `spa_mpi -in in.continue` from the newest restart, up to `TARGET` | `log.<from>-<to>.sparta`, more dumps |

### Settings (environment variables)

| Variable | Used by | Meaning | Default |
|---|---|---|---|
| `CASE` | all | case file (required) | — |
| `STAGES` | all | stages to run, separated by spaces | `su2_setup su2 handoff sparta_setup sparta` |
| `NP` | all solvers | MPI ranks | PBS `$NCPUS`, else lines in `$PBS_NODEFILE`, else `nproc` |
| `MPIRUN` | all solvers | MPI launcher | `mpirun -np $NP` |
| `COARSEN` | `su2_setup`, `su2*` | use an N× coarser mesh in `su2_coarse<N>/` | `1` (full mesh in `su2/`) |
| `FROM` | `su2_refine` | start from `su2_coarse<FROM>/restart_flow.dat` | required for `su2_refine` |
| `MESH` | `su2_init` | `keep`: use the mesh already in `su2_coarse<N>/` and skip meshing | mesh with gmsh |
| `SU2_ITER` | `su2`, `su2_restart`, `su2_refine` | SU2 iterations (`ITER`) | the value in `su2.cfg` (`[su2] second_order_iterations` from setup) |
| `BACK_PRES` | `su2`, `su2_restart` | outlet back pressure [Pa] | the value in `su2.cfg` |
| `CFL_MAX` | `su2`, `su2_restart`, `su2_refine` | adaptive CFL cap | the value in `su2.cfg` (`[su2] second_order_cfl_max` from setup) |
| `MUSCL` | `su2*` | `YES` = second order, `NO` = first order | the value in `su2.cfg` (`YES` from setup) |
| `SCHEME` | `su2*`, `su2_init` | convective scheme (`ROE`, `HLLC`, `SLAU2`, …) | the value in `su2.cfg` |
| `LIMITER` | `su2*` | slope limiter (`VENKATAKRISHNAN`, `BARTH_JESPERSEN`, …) | the value in `su2.cfg` |
| `LIMITER_ITER` | `su2*` | freeze the limiter after N iterations of the run | the value in `su2.cfg` (1000 from setup) |
| `TARGET` | `sparta_restart` | last step, counted from step 0 | newest restart + `[sparta] run_steps` |
| `RUNS` | all | runs folder | `runs` |
| `PY` | all | Python | `python3` |
| `SU2_CFD` | `su2*` | SU2 executable | `SU2_CFD` |
| `SPARTA` | `sparta*` | SPARTA executable | `spa_mpi` |
| `ENV_FILE` | all | bash file sourced first (modules, venv) | `hpc_env.sh`, if it exists |
| `JOB_ENV` | all | bash file of settings sourced after `ENV_FILE` | written by `hpc.sh submit` |

The SU2 settings are written into that folder's `su2.cfg` and stay there for later runs,
until you pass another value or rerun `su2_setup`. The case file keeps its defaults.

To run two MPI jobs on one machine at the same time, stop Open MPI from binding both to the same
cores:

```bash
MPIRUN="mpirun --bind-to none -np 8" STAGES=sparta bash run_case.sh
```

---

## 3. Full workflow, step by step

This example uses the ASDEX capillary. Start from any file in `examples/`.

```bash
export CASE=examples/ASDEX_Cap_D2_Ar.toml
```

### 3.1 SU2 (continuum)

```bash
# 1. Coarse mesh, first order, back pressure ramped down to [gas] back_pres_pa
STAGES=su2_init bash run_case.sh

# 2. Full mesh, interpolated from the coarse solution, still first order
FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000 STAGES="su2_setup su2_refine" bash run_case.sh

# 3. Second order, continued from step 2 (limiter frozen, so the CFL can rise to its cap)
MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000 STAGES=su2_restart bash run_case.sh
```

`FROM=4` matches the default `[su2] init_coarsen = 4`. `su2_init` prints the exact `su2_refine`
command for your case when it finishes.

Other SU2 runs:

```bash
STAGES="su2_setup su2" bash run_case.sh                       # full mesh, from rest, no ramp
COARSEN=2 STAGES="su2_setup su2" bash run_case.sh             # 2x coarser mesh in su2_coarse2/
SU2_ITER=20000 STAGES=su2_restart bash run_case.sh            # continue for 20000 more iterations
BACK_PRES=1 CFL_MAX=20 STAGES=su2_restart bash run_case.sh    # step the back pressure down by hand
SCHEME=HLLC LIMITER=BARTH_JESPERSEN STAGES=su2_restart bash run_case.sh
python su2/setup.py $CASE --init-plan                         # print the su2_init ramp without running it
```

Follow a run in progress (when it isn't running in a terminal):

```bash
tail -f runs/<name>/su2/su2.log
```

Check convergence. Look for a flat inlet mass flow, a CFL that isn't stuck at 0.5, the linear
solver below its 50 iterations, and zero non-physical points:

```bash
L=runs/<name>/su2/su2.log
grep -m1 Inner_Iter $L; grep -E '^\| +[0-9]+\|' $L | tail -5      # header row, then the last 5 lines
```

### 3.2 Handoff and SPARTA setup

```bash
STAGES="handoff sparta_setup" bash run_case.sh
```

Then check:

```bash
grep '\[!!\]' runs/<name>/handoff/report.txt    # should print nothing
less runs/<name>/sparta/setup.log               # particle count, memory, transit time, dump steps
```

Optional: check that SPARTA reads the grid:

```bash
cd runs/<name>/sparta && spa_serial -in in.grid  # writes grid.dump
```

### 3.3 SPARTA (DSMC)

```bash
STAGES=sparta bash run_case.sh                       # hold, grid adaptation, averaged run
TARGET=2000000 STAGES=sparta_restart bash run_case.sh  # continue up to step 2000000
STAGES=sparta_restart bash run_case.sh                 # continue by another [sparta] run_steps
```

To run SPARTA by hand instead:

```bash
cd runs/<name>/sparta && mpirun -np 18 spa_mpi -in in.sparta -screen none
cd runs/<name>/sparta && mpirun -np 18 spa_mpi -in in.continue -var target 2000000 \
    -var seed 10007 -log log.continue.sparta -screen none
```

Follow it:

```bash
tail -f runs/<name>/sparta/log.sparta
```

To change output settings for a continuation, edit the case file and rerun `sparta_setup`. It
rewrites the inputs but not the restart files:

```bash
STAGES="sparta_setup sparta_restart" bash run_case.sh
```

After an SU2 update, with **plane** coupling:

```bash
STAGES="handoff sparta_setup sparta_restart" bash run_case.sh
```

With **arc** coupling, the arc comes from the restart file, so start over:

```bash
STAGES="handoff sparta_setup sparta" bash run_case.sh
```

### 3.4 Check the arc coupling

Run this after the first flow dumps (arc coupling only):

```bash
python sparta/arc_check.py runs/<name>/sparta
```

There should be no `!!` lines. For options see [6. SPARTA tools](#6-sparta-tools).

### 3.5 View

```bash
bash sparta/to_paraview.sh                    # the run of $CASE
paraview runs/<name>/sparta/paraview/flow.pvd
```

---

## 4. SU2 tools

```bash
# Mesh and su2.cfg (stage su2_setup); case defaults to config.toml
python su2/setup.py CASE [--runs RUNS] [--coarsen N]
python su2/setup.py CASE --init-plan             # print: coarsening, then "pressure cfl_max iterations" per step
python su2/setup.py CASE --refine-plan           # print: "cfl_max iterations" for first, then second order (full mesh)

# Mesh only, without su2.cfg
python su2/mesh.py CASE                          # -> runs/<name>/mesh/: mesh.geo, mesh.su2, mesh_quality.txt
python su2/mesh.py CASE --out /tmp/m --coarsen 2

# Mesh quality report for any mesh (aspect ratio, corner angle, size jump)
python su2/mesh_quality.py runs/<name>/su2/mesh.su2 [-o report.txt]

# Interpolate a restart onto a new mesh of the same domain (su2_refine does this for you)
python su2/remap_restart.py OLD_RESTART NEW_MESH [-o OUT] [--old-mesh OLD_MESH]
python su2/remap_restart.py runs/<name>/su2_coarse4/restart_flow.dat runs/<name>/su2/mesh.su2
```

---

## 5. Handoff tools

```bash
# Coupling plane or arc, plus inflow for SPARTA (stage handoff)
# Stops if the SU2 solution isn't converged; --check: only check; --force: go on anyway
python handoff/handoff.py CASE [--runs RUNS] [--su2 path/to/flow.vtu] [--check | --force]

# Print the breakdown (Kn_GLL) profile of an SU2 solution without writing anything
python handoff/breakdown_gll.py CASE [--runs RUNS] [--su2 flow.vtu]   # along the axis; case defaults to config.toml
python handoff/breakdown_2d.py  CASE [--runs RUNS] [--su2 flow.vtu]   # over each plane (Boyd, 2D)
```

`handoff.py` writes `runs/<name>/handoff/report.txt` and `report.png`. The PNG needs matplotlib.

---

## 6. SPARTA tools

```bash
# Inputs (stage sparta_setup)
python sparta/setup.py CASE [--runs RUNS]

# Compare DSMC with SU2 next to the coupling arc; writes arc_check.csv into the run folder
python sparta/arc_check.py runs/<name>/sparta                      # pool all flow dumps
python sparta/arc_check.py runs/<name>/sparta --from 1600000       # from that step on
python sparta/arc_check.py runs/<name>/sparta --from 1600000 --to 2000000 --probe-um 25
```

Convert hold images (`image.<step>.ppm`, when `[sparta] image_every` is set). Run these in the
run folder:

```bash
cd runs/<name>/sparta
magick mogrify -format png image.*.ppm && rm image.*.ppm
ffmpeg -framerate 10 -pattern_type glob -i 'image.*.png' -pix_fmt yuv420p hold.mp4
```

---

## 7. Viewing results

### SPARTA, with ParaView's converters (recommended)

```bash
bash sparta/to_paraview.sh                        # every flow.<step>.dump
bash sparta/to_paraview.sh flow.540000.dump       # only these dumps
MEAN_FROM=620000 bash sparta/to_paraview.sh       # mean from step 620000 on
```

The run is that of the case file in `$CASE` (in `$RUNS`, default `runs`). To convert another one, give its
directory first: `bash sparta/to_paraview.sh runs/<name>/sparta [DUMP ...]`.

This writes to `runs/<name>/sparta/paraview/`. Open these files:

| File | Contents |
|---|---|
| `flow.pvd` | every dump, as point data; displays correctly with any OpenGL, including WSL. Trimmed to the gas along the nozzle wall |
| `flow_mean.pvd` | the mean of the dumps, trimmed the same way |
| `nozzle.pvd` | nozzle wall and faceplate outline |
| `flow_cells.pvd`, `flow_cells_mean.pvd` | cell data, for contours (apply Cell Data to Point Data first). Not trimmed: the whole grid, 0 inside the nozzle body |

| Variable | Meaning | Default |
|---|---|---|
| `CASE`, `RUNS` | case file and runs folder, when no run directory is given | —, `runs` |
| `PVPYTHON` | ParaView's Python | `pvpython` |
| `SPARTA_TOOLS` | SPARTA's `tools/paraview` directory | found from the SPARTA binary |
| `SPA_SERIAL` | serial SPARTA, to recover the grid from a restart | `spa_serial` next to `$SPARTA`, or on `PATH` |
| `SPARTA` | as in `run_case.sh` | `spa_mpi` |
| `MEAN_FROM` | first step in `flow_mean` | the first dump converted |

`to_paraview.sh` runs these two helpers. You can also run them on their own:

```bash
pvpython sparta/paraview_dumps.py RUN_DIR OUT_DIR [--mean-from STEP] DUMP [DUMP ...]  # physical names, p, Mach, mean
pvpython sparta/paraview_points.py CELLS.pvd NAME [SURF]                               # cell data -> per-cell point data, trimmed along SURF
```

### SPARTA, without ParaView's Python

This needs only numpy:

```bash
python sparta/dump2vtk.py runs/<name>/sparta/flow.520000.dump
python sparta/dump2vtk.py runs/<name>/sparta/flow.*.dump              # + flow.pvd time series
python sparta/dump2vtk.py DUMP... --grid grid.sparta --surf nozzle.surf
```

### SU2

Open `runs/<name>/su2/flow.vtu` in ParaView. `history.csv` in the same folder has the residuals,
the CFL (column 12) and the total mass flow (column 13).

---

## 8. Running on a PBS cluster with hpc.sh

`hpc.sh` runs on your PC. It copies run folders to the cluster over ssh, submits `run_case.sh`
there with `qsub`, and copies the results back.

### Once per cluster

On the cluster:

```bash
git clone <this repo> SpartU2 && cd SpartU2
cp hpc_env.sh.example hpc_env.sh               # then edit: modules, SPARTA, SU2_CFD, runs folder
# after the module loads in hpc_env.sh:
python3 -m venv ~/venvs/spartu2 && ~/venvs/spartu2/bin/pip install -r requirements-cluster.txt
```

Then build SPARTA (and SU2, if you'll run it there) as in [1. Install](#1-install).

On your PC, create `hpc_remote.sh` in the repo root (git ignores it):

```bash
REMOTE="user@cluster.example.edu"              # ssh address
REMOTE_REPO="/srv/scratch/user/SpartU2"        # the repo on the cluster
REMOTE_RUNS="/srv/scratch/user/SpartU2_runs"   # run folders on the cluster (no spaces or commas)
QSUB_OPTS="-l select=1:ncpus=32:mpiprocs=32:mem=16gb -l walltime=12:00:00"   # default resources
MAIL=""                                        # optional: e-mail for job begin/end/abort
```

Then check the setup:

```bash
bash hpc.sh check     # cluster reachable, same commit, solvers, numpy/scipy, gmsh
```

If the commits differ, push from your PC and run `git pull` on the cluster. Both sides need the
same `run_case.sh`.

### Commands

```bash
bash hpc.sh check
bash hpc.sh push   CASE PART [PART ...]                            # copy runs/<name>/PART to the cluster
bash hpc.sh submit CASE "STAGES" [VAR=value ...] [-- qsub options]
bash hpc.sh status                                                 # qstat: Q = queued, R = running
bash hpc.sh log    CASE PART [lines]                               # end of the solver log there (default 30 lines)
bash hpc.sh pull   CASE PART [PART ...] [--all]                    # copy results back
bash hpc.sh help
```

`PART` is one of `su2`, `su2_coarse<N>`, `handoff` or `sparta`.

- `submit` sends your local case file with the job, so the cluster uses your current settings.
- `VAR=value` arguments are any [run_case.sh settings](#settings-environment-variables).
- Anything after `--` is added to `QSUB_OPTS`.
- `pull` skips SPARTA restart files and hold images unless you give `--all`.
- `push` and `pull` never overwrite a file that is newer on the other side.
- `DRY_RUN=1 bash hpc.sh ...` prints the commands without running them.

### SPARTA on the cluster

```bash
export CASE=examples/ASDEX_Cap_D2_Ar.toml
STAGES="handoff sparta_setup" bash run_case.sh                   # here: set up, read setup.log
bash hpc.sh push $CASE sparta
bash hpc.sh submit $CASE sparta -- -l walltime=06:00:00
bash hpc.sh status
bash hpc.sh log $CASE sparta
bash hpc.sh pull $CASE sparta
python sparta/arc_check.py runs/<name>/sparta                    # here, on the pulled dumps
bash sparta/to_paraview.sh                                       # needs a restart or grid_final.sparta: pull --all if missing

# continue
bash hpc.sh submit $CASE sparta_restart TARGET=3000000
```

Request at least the memory that `setup.log` gives, for example
`-- -l select=1:ncpus=32:mpiprocs=32:mem=64gb`.

### SU2 on the cluster

Any SU2 stage runs on the cluster as it does here. There are three differences:

- You start it with `bash hpc.sh submit` instead of `bash run_case.sh`.
- The run folder it works on must be on the cluster first. Create it there in an earlier job or
  stage, or make it here and `push` it.
- You `pull` the results back here to check them and to run the handoff.

#### Before the first SU2 job

`bash hpc.sh check` should show all of these:

| Line | Needed for |
|---|---|
| `SU2_CFD: <path>` | every SU2 stage (set it in the cluster's `hpc_env.sh`) |
| `numpy, scipy: OK` | `su2_init` (numpy) and `su2_refine` (numpy, scipy) |
| `gmsh: 4.14.0`, matching `gmsh here:` | meshing on the cluster: `su2_setup`, and `su2_init` without `MESH=keep`; the same version makes the same mesh as here |
| the same commit on both sides | the job runs the cluster's `run_case.sh`, `su2/setup.py` and mesher (only the case file comes from here) |

Use the same SU2 version on both sides (8.5.0). The cluster's SU2 8.6.0 wrote a `flow.vtu` with
corrupt cell types. ParaView crashes on it, and the handoff reads it. `restart_flow.dat` was not
affected (see [development_history.md](development_history.md), 2026-12-09).

#### What each stage needs on the cluster

All paths are under `runs/<name>/` on the cluster:

| Stage | Needs | Make it in a job | Or make it here and push |
|---|---|---|---|
| `su2_setup` | gmsh in the cluster venv | — | `STAGES=su2_setup bash run_case.sh`, then `push $CASE su2` |
| `su2` | `su2/mesh.su2`, `su2/su2.cfg` | `"su2_setup su2"` | as above |
| `su2_init` | gmsh, or `MESH=keep` and `su2_coarse<N>/mesh.su2` + `su2.cfg` | — (it meshes itself) | `COARSEN=4 STAGES=su2_setup bash run_case.sh`, then `push $CASE su2_coarse4` |
| `su2_refine` | `su2_coarse<FROM>/restart_flow.dat` + `mesh.su2`; `su2/mesh.su2` + `su2.cfg` | an earlier `su2_init` job, then `"su2_setup su2_refine"` | push `su2_coarse<FROM>` and `su2` |
| `su2_restart` | `su2/restart_flow.dat`, `mesh.su2`, `su2.cfg` | any earlier SU2 job | `push $CASE su2` |

`su2`, `su2_restart` and `su2_refine` work on `su2/` by default. With `COARSEN=N` they work on
`su2_coarse<N>/` instead. `su2_init` uses `su2_coarse<[su2] init_coarsen>/` unless you set
`COARSEN`.

#### Submitting each stage

```bash
export CASE=examples/ASDEX_Cap_D2_Ar.toml
```

**`su2_init`: coarse mesh, first-order ramp down to the back pressure.**

The ramp comes from `[su2] init_*` in the case file. `submit` sends your local case file, so
edit it here and preview the ramp before you submit:

```bash
python su2/setup.py $CASE --init-plan          # coarsening, then "pressure  CFL cap  iterations" per step
bash hpc.sh submit $CASE su2_init
bash hpc.sh submit $CASE su2_init SCHEME=HLLC   # another convective scheme
bash hpc.sh submit $CASE su2_init COARSEN=2     # another coarsening than [su2] init_coarsen
```

If the cluster has no gmsh, make the coarse mesh here:

```bash
COARSEN=4 STAGES=su2_setup bash run_case.sh     # 4 = [su2] init_coarsen
bash hpc.sh push $CASE su2_coarse4
bash hpc.sh submit $CASE su2_init MESH=keep
```

The results go to `su2_coarse4/`, with each ramp step copied to `su2_coarse4/archive/<n>/`.
Follow it with `bash hpc.sh log $CASE su2_coarse4`.

`su2_init` uses only `SCHEME`, `COARSEN` and `MESH` from the settings. The pressures, CFL caps and
iterations come from the ramp, and it always runs first order. It can't resume partway, because
it re-meshes and starts from rest. If a ramp step diverges, continue from the last good step with
`su2_restart` (see [Chaining jobs](#chaining-jobs)).

**`su2_refine`: full mesh, starting from the coarse solution.**

This needs `su2_init`'s result on the cluster, plus the full mesh, which `su2_setup` makes in the
same job:

```bash
bash hpc.sh submit $CASE "su2_setup su2_refine" FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000
```

If the cluster has no gmsh, make the full mesh here:

```bash
STAGES=su2_setup bash run_case.sh
bash hpc.sh push $CASE su2                      # add su2_coarse4 if su2_init ran here, not there
bash hpc.sh submit $CASE su2_refine FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000
```

**`su2_restart`: continue a solution.**

```bash
bash hpc.sh submit $CASE su2_restart MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000   # second order on su2/
bash hpc.sh submit $CASE su2_restart COARSEN=4 BACK_PRES=0.1 CFL_MAX=50 SU2_ITER=40000   # a ramp step on su2_coarse4/
```

If the solution so far is here rather than on the cluster, push it first with
`bash hpc.sh push $CASE su2`. Each `su2_restart` copies the previous results to
`archive/<n>/` before it starts.

**`su2`: start from rest, with no ramp.**

```bash
bash hpc.sh submit $CASE "su2_setup su2" SU2_ITER=50000
bash hpc.sh submit $CASE "su2_setup su2" COARSEN=2 SU2_ITER=50000     # on su2_coarse2/
```

**Several stages in one job.**

The settings apply to every stage in the job. `su2_init` ignores `MUSCL`, `CFL_MAX` and
`SU2_ITER`, so this runs the ramp and then the first-order refine:

```bash
bash hpc.sh submit $CASE "su2_init su2_setup su2_refine" FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000 \
    -- -l walltime=24:00:00
```

You can't check the ramp before the refine starts this way. The second-order run needs other
settings (`MUSCL=YES`, `LIMITER_ITER=1000`, `CFL_MAX=1000`), so submit it as a second job.

**Resources.**

`NP` is the job's `ncpus`. Anything after `--` is added to `QSUB_OPTS`:

```bash
bash hpc.sh submit $CASE su2_restart SU2_ITER=100000 -- -l select=1:ncpus=16:mpiprocs=16:mem=8gb -l walltime=24:00:00
```

#### Chaining jobs

`run_hpc.sh` chains the standard stages for you (`bash run_hpc.sh $CASE su2_init su2_refine`), with the
full-mesh CFL caps and iterations from the case file (`[su2] first_order_*`, `second_order_*`). For
anything else, `hpc.sh` doesn't chain jobs, so jobs submitted one after another can run at the same time. Two
jobs on one folder at once overwrite each other's results. Either wait until `bash hpc.sh status`
no longer lists the first job, or make PBS hold the next job until the first one ends.
`submit` prints the job ID that `qsub` returns (e.g. `1234567.<server>`). Pass it to the next
submit:

```bash
bash hpc.sh submit $CASE su2_init                                                    # -> job A
bash hpc.sh submit $CASE "su2_setup su2_refine" FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000 \
    -- -W depend=afterok:<A>                                                         # -> job B
bash hpc.sh submit $CASE su2_restart MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000 \
    -- -W depend=afterok:<B>
```

This is how a ramp that diverged was finished: one `su2_restart` per pressure on the coarse mesh.

```bash
bash hpc.sh submit $CASE su2_restart COARSEN=4 BACK_PRES=0.1   CFL_MAX=50 SU2_ITER=40000             # -> A
bash hpc.sh submit $CASE su2_restart COARSEN=4 BACK_PRES=0.01  CFL_MAX=50 SU2_ITER=50000  -- -W depend=afterok:<A>   # -> B
bash hpc.sh submit $CASE su2_restart COARSEN=4 BACK_PRES=0.001 CFL_MAX=50 SU2_ITER=100000 -- -W depend=afterok:<B>
```

`afterok` starts the next job only if the previous one succeeded. If a stage fails, `run_case.sh`
exits with an error, and PBS deletes or holds the jobs waiting on it. Check with
`bash hpc.sh status` and remove any that are left with `qdel`. SU2 stopping on a NaN
(divergence) counts as a failure. A run that only failed to converge ends normally, so the next
job still starts. Check the first results before you rely on the rest of a chain.

#### Following a job

```bash
bash hpc.sh status                              # Q = queued, R = running, nothing = finished
bash hpc.sh log $CASE su2                       # last 30 lines of su2/su2.log
bash hpc.sh log $CASE su2_coarse4 200           # su2_init's current step, 200 lines

# convergence, from the cluster's su2.log
bash hpc.sh log $CASE su2 2000 | grep -v "OSC UCX" | grep -E '^\| +[0-9]+\|' | tail -5 | \
  awk -F'|' '{print $2, "CFL", $7, "inlet", $9, "outlet", $10, "nonphysical", $11}'
```

`su2.log` holds only SU2's output. `run_case.sh`'s own output goes to the PBS job log,
`<name>.o<jobid>` in the cluster's repo folder (`<name>` is cut to 15 characters). That output
covers the solver paths, the settings file, the `su2.cfg` lines it set, each stage's start time
and any errors:

```bash
source hpc_remote.sh && ssh "$REMOTE" "tail -n 50 $REMOTE_REPO/<name>.o<jobid>"
source hpc_remote.sh && ssh "$REMOTE" "qdel <jobid>"          # cancel a job
```

#### Bringing the results back

Pull after the job has finished. A pull during a run can copy a half-written file.

```bash
bash hpc.sh pull $CASE su2              # flow.vtu, restart_flow.dat, history.csv, su2.log, su2.cfg, archive/
bash hpc.sh pull $CASE su2_coarse4      # after su2_init
```

Then check convergence here ([3.1](#31-su2-continuum)), open `flow.vtu` in ParaView to make sure
it reads, and go on to the handoff:

```bash
STAGES="handoff sparta_setup" bash run_case.sh
```

#### Things to watch

- **Settings stay in `su2.cfg`.** A setting you pass (`SU2_ITER`, `MUSCL`, `CFL_MAX`,
  `BACK_PRES`, …) is written into that folder's `su2.cfg` and stays for later jobs. It changes
  only when you pass another value or rerun `su2_setup`. Pass every setting that matters on each
  submit.
- **`su2_setup` re-meshes and rewrites `su2.cfg`, but leaves `restart_flow.dat`.** Don't put it
  before `su2_restart`, because the old restart doesn't fit the new mesh. After a re-mesh, use
  `su2_refine` (from a coarse level) or `su2` (from rest).
- **`push` never deletes or overwrites a newer file.** Files from an older mesh stay in the
  cluster's folder after you re-mesh here and push.
- **The case file travels with each submit, but the code doesn't.** After changing code here,
  commit, push to git, `git pull` on the cluster and rerun `bash hpc.sh check`.

---

## 9. Submitting run_case.sh to PBS directly

If you're logged in on the cluster, run these from the repo root:

```bash
qsub -v CASE=examples/cd_nozzle_n2.toml run_case.sh
qsub -v CASE=examples/cd_nozzle_n2.toml,STAGES=sparta run_case.sh
qsub -l select=1:ncpus=32:mpiprocs=32:mem=16gb -l walltime=04:00:00 -M <email> -m abe \
     -v CASE=examples/cd_nozzle_n2.toml,STAGES=sparta run_case.sh
```

`qsub -v` can't carry values with spaces or commas, such as `STAGES="handoff sparta_setup"`. For
those, write the settings to a file and pass `JOB_ENV`:

```bash
cat > job.env <<'EOF'
export CASE=examples/cd_nozzle_n2.toml STAGES="handoff sparta_setup sparta"
EOF
qsub -v JOB_ENV=$PWD/job.env run_case.sh
```

The `#PBS` lines in `run_case.sh` set the defaults: 16 cores, 32 GB, 12 h. They use PBS Pro syntax.
On Torque, use `-l nodes=1:ppn=16` instead.

---

## 10. From Python

```python
from su2.setup import setup as su2_setup          # remeshes: don't run it between SU2 restarts
from handoff.handoff import handoff                # needs su2/flow.vtu
from sparta.setup import setup as sparta_setup     # needs the handoff; rewrites in.sparta

su2_setup("my_case.toml"); handoff("my_case.toml"); sparta_setup("my_case.toml")
```

The solvers still run from bash (`run_case.sh`).

---

## 11. Tests

```bash
.venv/bin/python -m pytest -q                                        # everything
.venv/bin/python -m pytest -rs                                       # show why tests were skipped
.venv/bin/python -m pytest tests/test_arc.py                         # one file
RUN_SPARTA_TESTS=1 .venv/bin/python -m pytest tests/test_inflow.py   # include the SPARTA run (spa_serial, ~1 s)

# diagnostic plot for each test in tests/test_breakdown_gll.py -> tests/plots/
python tests/plot_test_breakdown_gll.py
python tests/plot_test_breakdown_gll.py --module handoff.breakdown_gll --module handoff.breakdown_2d
python tests/plot_test_breakdown_gll.py --su2 runs/<name>/su2/flow.vtu --case my_case.toml --out /tmp/plots
```

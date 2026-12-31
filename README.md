# SpartU2: NS–DSMC Coupled simulations for studying gas flows to vacuum

Developed by Daniel Witteman with assistance from Claude Opus 5.5.  This code is open to all for usage and development.  Users be warned, it is a work in progress with many bugs still emerging.  

This code couples the opensource compressible fluids code SU2 to the opensource direct simulation monte Carlo code SPARTA-DSMC.

- **SU2** (laminar Navier–Stokes) solves the dense flow in the capillary or nozzle and just past
  its exit.
- **The handoff** finds where the continuum breaks down and passes the SU2 state there, on a
  plane or along an arc, to SPARTA as its inflow.
- **SPARTA** (DSMC) simulates the rarefied plume and the chamber.

The cases are axisymmetric. Python writes the meshes and input files; `run_case.sh` runs the
steps and launches the solvers with MPI, on a workstation or under PBS. What was built and
found, and why, is in [docs/development_history.md](docs/development_history.md).

| Stage | Reference |
|---|---|
| SU2 | [su2/README.md](su2/README.md) |
| Handoff | [handoff/README.md](handoff/README.md) |
| SPARTA | [sparta/README.md](sparta/README.md) |
| Tests | [tests/README.md](tests/README.md) |

## Requirements

| Tool | Notes |
|---|---|
| Python ≥ 3.11 | with numpy and scipy (`pip install -r requirements.txt`; installed in `.venv`) |
| gmsh | on `PATH`, able to write the `su2` mesh format |
| SU2 (`SU2_CFD`) | v8.5.0; on `PATH`, or set `SU2_CFD=/path/to/SU2_CFD` |
| SPARTA (`spa_mpi`, `spa_serial`) | git commit `dc8edf99` (24 Nov 2026), built yourself, the same on every machine; arc coupling doesn't work in 24Sep2025 or older ([sparta/README.md](sparta/README.md#sparta-version)) |
| MPI (`mpirun`) | set `MPIRUN` to change the launcher |

## Running a case

From the repo root, with `CASE` set to a case file (start from one in `examples/`):

```bash
export CASE=examples/ASDEX_Cap_D2_Ar.toml

# SU2
STAGES=su2_init bash run_case.sh                                   # coarse, first order, back pressure ramped down
FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000 STAGES="su2_setup su2_refine" bash run_case.sh   # full mesh
MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000 STAGES=su2_restart bash run_case.sh   # second order

# handoff and DSMC
STAGES="handoff sparta_setup" bash run_case.sh                     # then read handoff/report.txt and sparta/setup.log
STAGES=sparta bash run_case.sh
TARGET=2000000 STAGES=sparta_restart bash run_case.sh               # continue to an absolute step

# view
bash sparta/to_paraview.sh                                       # the run of $CASE
```

### On a cluster (PBS)

Set up and check each stage on your PC; run the long solves on the cluster with `hpc.sh`, which
copies run folders there and back over ssh and submits `run_case.sh` with `qsub`.

For the standard sequence use `run_hpc.sh`, which submits the stages and chains them:

```bash
bash run_hpc.sh examples/ASDEX_Cap_D2_Ar.toml su2_init               # or export CASE and leave the file out
bash run_hpc.sh examples/ASDEX_Cap_D2_Ar.toml su2_refine sparta      # sparta waits for su2_refine
bash hpc.sh pull examples/ASDEX_Cap_D2_Ar.toml su2 handoff sparta    # results back, once the jobs are done
bash run_hpc.sh                                                      # lists the stages
```

Once per cluster:
1. Clone this repository there. Build SPARTA, and SU2 if you'll run it there
   ([sparta/README.md](sparta/README.md#sparta-version)).
2. There, `cp hpc_env.sh.example hpc_env.sh` and check it (modules, solver paths, the runs
   folder; written for UNSW Katana). `run_case.sh` sources it in every job. It activates a venv
   with numpy, scipy and gmsh (`pip install -r requirements-cluster.txt`, see the file), so
   every stage, meshing and `su2_init` included, can run on the cluster.
3. Here, put the ssh address and the cluster's repo and runs folders in `hpc_remote.sh` (ignored
   by git; or at the top of `hpc.sh`), and check: `bash hpc.sh check`.

Then, e.g. for a SPARTA run:

```bash
STAGES=sparta_setup bash run_case.sh            # here: set up, read setup.log
bash hpc.sh push $CASE sparta                   # copy runs/<name>/sparta to the cluster
bash hpc.sh submit $CASE sparta -- -l walltime=06:00:00
bash hpc.sh status                              # Q = queued, R = running
bash hpc.sh log $CASE sparta                    # the end of the solver log there
bash hpc.sh pull $CASE sparta                   # results back (not the restart files or images)
```

SU2 the same way: `push $CASE su2`, then e.g. `submit $CASE su2_restart MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000`,
`pull $CASE su2`, check convergence and run the handoff here. `submit` sends the case file with the
job, so the cluster uses your current settings; the cluster's repo must still be at the same commit
for `run_case.sh` itself (`check` compares). Defaults for `qsub` (cores, memory, walltime, e-mail)
are in `hpc_remote.sh`; anything after `--` is added to them. `DRY_RUN=1` prints the commands
without running them.

**Check before moving on:**
1. **SU2 converged:** the inlet mass flow has stopped changing and the CFL isn't stuck at 0.5
   ([su2/README.md](su2/README.md#checking-convergence)). First order is only a start.
2. **Handoff:** `runs/<name>/handoff/report.txt` has no `[!!]` lines.
3. **SPARTA memory:** `runs/<name>/sparta/setup.log` gives the particle count and memory; request
   at least that much.
4. **Arc coupling**, after the first dumps: `python sparta/arc_check.py runs/<name>/sparta`
   shows the DSMC gas next to the arc matching SU2, with no `!!` line
   ([sparta/README.md](sparta/README.md#checking-the-arc-coupling)).

## run_case.sh

| Stage | Runs | Writes |
|---|---|---|
| `su2_setup` | `python su2/setup.py CASE` | `runs/<name>/su2/` (or `su2_coarse<N>/`): mesh, `su2.cfg` |
| `su2` | SU2 from rest | `flow.vtu`, `restart_flow.dat`, `history.csv`, `su2.log` |
| `su2_restart` | SU2 from `restart_flow.dat` | same; the previous results go to `archive/<n>/` |
| `su2_refine` | SU2 from `su2_coarse<FROM>/`, interpolated onto this mesh | same |
| `su2_init` | coarse mesh, first order, from rest down the `[su2] init_*` back-pressure ramp | `su2_coarse<N>/`, each step archived |
| `handoff` | `python handoff/handoff.py CASE` | `runs/<name>/handoff/` |
| `sparta_setup` | `python sparta/setup.py CASE` | `runs/<name>/sparta/` |
| `sparta` | `spa_mpi -in in.sparta` | `log.sparta`, `flow.<step>.dump`, `restart.<step>.sparta` |
| `sparta_restart` | `spa_mpi -in in.continue` from the newest restart up to `TARGET` | `log.<from>-<to>.sparta`, more dumps |

| Setting | Meaning |
|---|---|
| `CASE`, `STAGES` | case file (required); stages to run, in order |
| `NP`, `MPIRUN` | MPI ranks (default: PBS cores, else `nproc`); launcher (default `mpirun -np $NP`) |
| `COARSEN`, `FROM` | run on an N× coarser mesh in `su2_coarse<N>/`; source level for `su2_refine` |
| `MESH` | `keep`: `su2_init` uses the mesh already in `su2_coarse<N>/` instead of meshing (a cluster without gmsh in its venv) |
| `SU2_ITER`, `BACK_PRES`, `CFL_MAX` | SU2 iterations for this run; outlet pressure [Pa]; adaptive-CFL cap |
| `MUSCL`, `SCHEME`, `LIMITER`, `LIMITER_ITER` | `YES`/`NO` second order; convective scheme; slope limiter; freeze the limiter after N iterations |
| `TARGET` | last step for `sparta_restart` (default: newest restart + `run_steps`) |
| `RUNS`, `PY`, `SU2_CFD`, `SPARTA`, `ENV_FILE` | runs folder; Python; executables; file sourced first (default `hpc_env.sh`) |

The SU2 settings change `su2.cfg` for that run only; the case file keeps the defaults.

- Every stage copies the case file into its run folder as `case.toml`. A case with the same
  `[case] name` overwrites the earlier run.
- Generated files (`su2.cfg`, `mesh.geo`, `grid.sparta`, `in.sparta`, …) say so at the top:
  change the case file and rerun setup instead of editing them.
- Don't edit `run_case.sh` while a run started from it is still going.
- Two MPI jobs at once on one machine: use `MPIRUN="mpirun --bind-to none -np 8"` (or similar),
  or Open MPI puts both on the same cores.

## Case file

One TOML file per case. The stage sections are documented with each stage:
[`[su2]`](su2/README.md#case-file-su2), [`[handoff]`](handoff/README.md#case-file),
[`[sparta]`](sparta/README.md#case-file-sparta). The shared sections:

```toml
[case]
name = "ASDEX_cap_D2_Ar"       # run folder: runs/<name>/

[geometry]
noz_type = "capillary"         # "capillary", "cd_nozzle" or "profile" (su2/README.md)
throat_diam_mm = 0.4           # capillary diameter / nozzle throat D; lengths "in D" use it
throat_length_mm = 66          # capillary length
dim = 2                        # only 2 / "axial" is implemented
symmetry = "axial"
chamb_length_cm = 10           # chamber length downstream of the exit
chamb_height_cm = 5            # chamber radius
# noz_diam_mm = 4              # inserted nozzle: outer diameter of the body
# noz_depth_mm = 30            # inserted nozzle: how far it sticks out of the backplane

[gas]
species_file = "d2.species"    # gas for both codes: "he", "ar", "d2" or "n2"
plen_pres_pa = 1.0e5           # plenum (inlet total) pressure
plen_temp_K = 300.15           # plenum (inlet total) temperature
wall_temp_K = 300.15           # all solid walls, both codes; also SU2's initial temperature
back_pres_pa = 0.04            # chamber pressure: SU2 outlet and SPARTA reservoir
# background_gas = "ar.species"  # SPARTA chamber gas (chamber = "reservoir"); default the beam gas
# background_temp_K = 300.15   # default [gas] wall_temp_K
```

| Example | Case |
|---|---|
| `examples/ASDEX_Cap_D2_Ar.toml` | D₂ capillary inserted into an argon chamber at 0.04 Pa, arc coupling |
| `examples/cd_n2_4kpa_0p125pa.toml` | N₂ CD nozzle, pumped chamber at 0.125 Pa |
| `examples/cd_nozzle_n2.toml`, `cd_nozzle_d2.toml` | CD nozzles, plane coupling |

**Adding a gas:** an entry in `GASES` in `su2/setup.py` and `sparta/data/<gas>.species` and
`.vss` (`tests/test_gases.py` checks that they agree).

## From Python

```python
from su2.setup import setup as su2_setup          # remeshes: not between SU2 restarts
from handoff.handoff import handoff                # needs su2/flow.vtu
from sparta.setup import setup as sparta_setup     # needs the handoff; rewrites in.sparta

su2_setup("my_case.toml"); handoff("my_case.toml"); sparta_setup("my_case.toml")
```

## Layout

```
run_case.sh         stages and solver launches
examples/           case files
su2/                SU2 setup, mesher (mesh.py, geom/), mesh quality, restart remapping
handoff/            breakdown criteria, coupling plane/arc, report
sparta/             SPARTA setup, grid, chamber, surfaces, ParaView export, data/
lib/                shared helpers, SU2 field reader, capillary mass-flow model
tests/              tests (pytest)
docs/               development history
runs/<name>/        su2/, su2_coarse<N>/, handoff/, sparta/
```

## Tests

```bash
.venv/bin/python -m pytest -q
```

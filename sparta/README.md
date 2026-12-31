# SPARTA stage

Builds the DSMC domain, a grid sized from the SU2 solution, and the SPARTA inputs, then runs
them. Needs the [handoff](../handoff/README.md) first. Run everything from the repo root.

## SPARTA version

Use SPARTA from GitHub at commit `dc8edf99` (24 Nov 2026), unpatched, on every machine (your PC
and the cluster), so that runs match. Build it yourself; a cluster's SPARTA module is usually older:

```bash
git clone https://github.com/sparta/sparta.git sparta
cd sparta && git checkout dc8edf99
cd src && make -j16 mpi && make -j16 serial   # on a cluster: load its MPI module first, make -j4
```

Then put `sparta/src` on `PATH` (or `export SPARTA=…/sparta/src/spa_mpi` in `hpc_env.sh`). Arc
coupling emits from the arc lines with `fix emit/surf … custom`, which older versions get wrong:

| Version | Arc coupling |
|---|---|
| 20Jan2025 | no: its `fix emit/surf` custom options are called `nrho` / `temp`, not `density` / `temperature` |
| 24Sep2025 | no: any `custom` option segfaults, and the lines' temperature is ignored (the arc emits at 273 K; ~14% too much net mass into the ASDEX D₂ chamber) |
| 27Aug2026 | yes |
| `dc8edf99` | yes, plus the Nov 2026 bug fixes (emission, `fix ave/*`, `adapt_grid`, cut cells, `surf_collide vanish`, restart files) |

`Archive/patches/` holds patches for 24Sep2025 from 2026-12-01/02; they are not used.

## Set up

```bash
python sparta/setup.py my_case.toml                         # stage sparta_setup
cd runs/<name>/sparta && spa_serial -in in.grid             # optional: check that SPARTA reads the grid (grid.dump)
```

Read `setup.log` (also printed): the domain, cells per level, fnum, **the particle count and
memory** (about 200 B per particle; request at least that), the timestep, the inflow mass flows,
the run length against one box transit, and warnings.

## Run

```bash
CASE=my_case.toml STAGES=sparta bash run_case.sh                       # in.sparta
CASE=my_case.toml TARGET=2000000 STAGES=sparta_restart bash run_case.sh  # in.continue, up to step 2000000
cd runs/<name>/sparta && mpirun -np 18 spa_mpi -in in.sparta -screen none   # by hand
```

`in.sparta` runs:
1. **Hold** (`hold_steps`): the jet fills the box; no averaging; images if `image_every` is set.
2. **Grid adaptation:** with `adapt_steps`, `adapt_cycles` blocks each ending in `adapt_grid`
   (refine cells over `adapt_refine_count` particles, merge siblings under `adapt_coarsen_count`);
   without it, one `adapt_grid` at the end of the hold. A restart file follows.
3. **Averaged run** (`run_steps`): `flow.<step>.dump` every `output_every` steps, each the mean of
   a sample every `sample_every` steps over the last `average_steps`; restart files every
   `restart_every`. Dumps fall on multiples of `output_every` counted from step 0: if the hold
   doesn't end on one, the steps up to the next one run without averaging (`setup.log` gives the
   dump steps).

Timing rules (setup stops if they're broken): `sample_every` divides `average_steps` and
`output_every`; `average_steps` ≤ `output_every`; `adapt_window` divides `hold_steps` and each
adaptation block. A run needs a few box transits; `setup.log` gives one transit in steps.

`in.continue` reads the newest restart (grid, particles, fnum, timestep, step number), redefines
the collision model, walls, inflow and output, and runs to `target`. It doesn't repeat the hold or
the adaptation. It starts averaging at the first multiple of `output_every` at or after the
restart, so a continuation can use new output settings: change the case file and rerun
`sparta_setup` (it rewrites the inputs, not the restart files). Its log goes to
`log.<from>-<to>.sparta`. With plane coupling it reads
`inflow.sparta` fresh, so after an SU2 update `handoff sparta_setup sparta_restart` continues with
the new inflow; with arc coupling the arc and its values come from the restart file, so a new SU2
state needs a fresh `sparta` run. Restart files are ~100 B per particle; only the newest is needed.

**Hold images:** `image.<step>.ppm`. Convert in the run folder:

```bash
magick mogrify -format png image.*.ppm && rm image.*.ppm
ffmpeg -framerate 10 -pattern_type glob -i 'image.*.png' -pix_fmt yuv420p hold.mp4
```

## View in ParaView

```bash
bash sparta/to_paraview.sh                        # all flow.<step>.dump
bash sparta/to_paraview.sh flow.540000.dump       # some
MEAN_FROM=620000 bash sparta/to_paraview.sh       # mean from step 620000 on
```

The run is that of the case file in `$CASE` (in `$RUNS`, default `runs`). To convert another one, give its
directory first: `bash sparta/to_paraview.sh runs/<name>/sparta [DUMP ...]`.

Writes `runs/<name>/sparta/paraview/`:

| File | Use |
|---|---|
| `flow_mean.pvd` | **the mean of the dumps** (pooled as one averaging window: use this for T, p, Mach) |
| `flow.pvd` | each dump, one time step each |
| `flow_cells.pvd`, `flow_cells_mean.pvd` | the same as cell data, for contours; not trimmed, 0 inside the nozzle body |
| `nozzle.pvd` | the nozzle and body outline |

SPARTA's grid always fills its rectangular box, so it has cells inside the nozzle body (and inside a
coupling arc) that hold no gas. `flow.pvd` and `flow_mean.pvd` leave those out, and cut the cells the
wall crosses along it.

- Open `flow_mean.pvd` and `nozzle.pvd`, colour by an array; for `number_density` use a log scale
  with a custom range (cells inside the body are 0).
- Whole jet: Reflect (Y Min). Contours: `flow_cells_mean.pvd` → Cell Data to Point Data → Contour.
- Arrays have physical names (`number_density`, `temperature`, …, plus `pressure` and
  `mach_number`), from `flow_columns.txt`; with a background gas, per-species arrays follow.
- On this WSL machine the Linux ParaView draws only point data correctly: use `flow.pvd` /
  `flow_mean.pvd`, or Windows ParaView via `\\wsl.localhost\Ubuntu\…`.
- Settings: `PVPYTHON`, `SPARTA_TOOLS`, `SPA_SERIAL` if the defaults aren't found.

## Checking the arc coupling

After the first dumps of an arc-coupled run:

```bash
python sparta/arc_check.py runs/<name>/sparta                  # pools all flow dumps
python sparta/arc_check.py runs/<name>/sparta --from 1600000   # from that step on
```

It compares the DSMC gas in the cell nearest 25 µm outside each arc line (`--probe-um`) with SU2
at the same point: density, temperature and velocity across the line, for the arc and for eight
stretches of it from the axis to the lip, with the SU2 mass flow through each and what SPARTA
emits for it. It writes `arc_check.csv`, one row per line.

- **Supersonic lines** (most of the flow): DSMC/SU2 near 1. In the ASDEX D₂ case T 1.00 and n
  0.94.
- **A `!!` line:** the DSMC gas is much hotter than SU2's, so the SPARTA build emits at the wrong
  temperature (see [SPARTA version](#sparta-version)).
- **Near the lip** DSMC is thinner than SU2 (see Known issues).

## Chamber pressure and background gas

`[sparta] chamber` sets the chamber end (`xhi`) and outer wall (`yhi`):

| `chamber` | Faces | Chamber |
|---|---|---|
| `"outflow"` (default) | remove every particle | whatever the jet leaves |
| `"pump"` | diffuse walls removing a fraction f of the hits | set by jet and pump: give `pump_fraction` (f) or `pump_pres_pa` (f is worked out from the SU2 mass flow) |
| `"reservoir"` | open, emitting still gas at `[gas] back_pres_pa`, `background_gas`, `background_temp_K` | held at that pressure and composition |

The pumped area is the end disc plus the outer wall from where the chamber gas begins along it:
the faceplate (x = 0), or the backplane around an inserted nozzle. Wall upstream of that, inside
the nozzle body, doesn't count.

Pump and reservoir start the chamber filled (`fill = false` starts it empty). A background
species that is the beam gas gets its own ID (e.g. `N2bg`); with more than one species the dumps
get per-species columns.

## Domain

| | Plane coupling | Arc coupling |
|---|---|---|
| x | coupling plane x_c → chamber end | backplane (or just inside the body) → chamber end |
| inflow | `xlo`: `fix emit/face/file` from `inflow.sparta` | arc lines: `fix emit/surf … custom` from `body.surf` |
| walls | the nozzle wall and faceplate, if x_c < 0 (`nozzle.surf`) | nozzle, exit face, outer wall, backplane (`body.surf`); particles reaching the arc are removed |

`ylo` is the axis; walls are diffuse at `[gas] wall_temp_K`.

**Arc ending inside the nozzle or capillary** (low plenum pressure): the bore wall from the arc's end
to the lip is a diffuse wall in `body.surf`, with a flat faceplate or an inserted body
(`noz_depth_mm`). Around an inserted body the box still starts at the backplane, so the arc must
end downstream of it. The gas usually crosses such an arc subsonically, and SPARTA then sets its
own mass flow: compare it with SU2's (`arc_check.py`, and the flow through the exit) before using
the results.

## Outputs (`runs/<name>/sparta/`)

| File | Contents |
|---|---|
| `setup.log` | the setup summary and warnings |
| `in.sparta`, `in.continue`, `in.grid` | inputs |
| `grid.sparta` | initial grid, with SU2 `lambda` and `su2_nrho` columns |
| `inflow.sparta` or `arc.csv` + `body.surf` | the inflow (plane / arc) |
| `nozzle.surf` | plane inside the nozzle: wall and faceplate |
| `<gas>.species`, `<gas>.vss` (`gas.*` with a background) | gas data |
| `flow.<step>.dump` | averaged cells; columns listed in `flow_columns.txt` |
| `arc_check.csv` | written by `sparta/arc_check.py`: per arc line, DSMC against SU2 just outside it |
| `restart.a.sparta`, `restart.b.sparta` | restart files, overwritten in turn every `restart_every` steps (`[sparta] restart_keep_all = true`: keep them all, as `restart.<step>.sparta`) |
| `restart.<step>.sparta` | restart at the end of the hold and adaptation, and at the end of the run |
| `grid_final.sparta`, `grid_final.<step>.dump` | the grid after adaptation (the dumps are on it) |
| `image.<step>.ppm` | hold images |
| `log.sparta`, `log.<from>-<to>.sparta` | SPARTA logs |

## Case file: `[sparta]`

```toml
[sparta]
base_grid = [200, 100]         # level-1 cells (x, r); refined 2x2 down to lambda / cells_per_mfp
cells_per_mfp = 3
ppc_target = 20                # particles per refined cell, used for fnum
fnum = "auto"                  # or a number; units 1/m2 (~1e16), NOT molecules per particle
timestep_s = "auto"            # or a number; auto = min(0.2 tau_coll, 0.5 cell transit)
# max_particles = 5e6          # cap on the steady-state count for the automatic fnum
# max_levels = 5               # cap below the cell-ID limit
# dt_tau_frac = 0.2            # timestep fractions used by "auto"
# dt_cell_frac = 0.5

hold_steps = 1000000           # transient hold; default 0
adapt_steps = 20000            # adaptation phase after the hold; default 0 (adapt once, end of hold)
adapt_cycles = 4               # blocks in the adaptation phase
# adapt = true                 # false: no adaptation
# adapt_window = 1000          # steps the particle count is averaged over before each adapt_grid
# adapt_refine_count = 80      # default 4 x ppc_target
# adapt_coarsen_count = 20     # default ppc_target
run_steps = 500000             # averaged run; default 1000 (a smoke test)
output_every = 20000           # dump interval; default gcd(hold + adapt, run_steps)
average_steps = 20000          # averaged steps per dump (<= output_every); default output_every / 2
sample_every = 10              # sample the average every 10 steps; default 1. Consecutive steps are
                               #   nearly the same sample, so 10 loses little and is cheaper
restart_every = 50000          # default run_steps

# image_every = 2000           # hold images; default 0 (off)
# image_style = "particles"    # or "density" (log10 n per cell)
# image_width = 1600           # pixels
# image_pdiam_px = 1.5         # particles: dot size
# image_avg_steps = 100        # density: steps averaged per image
# image_log_range = [18, 23]   # density: log10 n for white and navy

chamber = "reservoir"          # "outflow", "pump" or "reservoir" (see above)
# pump_fraction = 0.12         # pump: share of wall hits removed, or instead
# pump_pres_pa = 0.125         #   the target chamber pressure
# pump_temp_K = 293.15         # pump: wall temperature; default [gas] wall_temp_K
# fill = true                  # pump/reservoir: start filled
```

The coupling keys are in `[handoff]`; MPI ranks come from `run_case.sh` (`NP`).

## Known issues

- **Grid limit:** SPARTA's default 32-bit cell IDs allow 6 levels on a 200×100 base grid. If
  setup warns that cells are still too big: a coarser `base_grid`, a coupling surface further
  downstream, or SPARTA built with `-DSPARTA_BIGBIG` (then raise `ID_BITS` in `sparta/grid.py`).
- **Merged cells change particle weight:** with `global weight cell radius`, `adapt_grid`
  coarsening raises the weight of the particles in merged cells (once, until they flow out).
- **Single dumps** read low temperatures in sparse and near-axis cells: use `flow_mean`.
- **Near the axis,** particle clones (radial weighting) make density noisy; average longer.
- **Inflow on the axis row** reads ~14% high in the SPARTA inflow test (not explained yet).
- **Arc near the lip:** the arc meets the exit plane in near-sonic gas; those lines set the
  smallest cells and the timestep. Just outside them the DSMC gas is thinner than SU2's (n
  0.3–0.7 of SU2 in the ASDEX D₂ case, in cells ~60× the mean free path) and sends less back to
  the arc, so SPARTA's net inflow is ~2% above SU2's (measured 2026-12-02 with surface tallies;
  see docs/development_history.md).

## Code

| File | Contents |
|---|---|
| `setup.py` | entry point: domain, grid, fnum/dt, inputs |
| `grid.py` | refinement, SPARTA cell IDs, `read_grid` writer |
| `chamber.py` | outflow, pump or reservoir; species files for a background gas |
| `surf.py` | `nozzle.surf`, and the arc body `body.surf` |
| `inflow.py` | the plane inflow table and Maxwellian fluxes |
| `gas.py` | `.species`/`.vss` reader, mean free path, viscosity |
| `to_paraview.sh`, `paraview_dumps.py`, `paraview_points.py` | ParaView export |
| `arc_check.py` | arc coupling: the DSMC gas next to the arc against SU2 |
| `data/` | `he`, `ar`, `d2`, `n2` species and VSS files |

**New gas:** `data/<gas>.species` and `data/<gas>.vss` (one species each, matching IDs; `RotRel`
and `VibRel` are probabilities 1/Z, so Z_rot = 5 is `0.2`), plus the SU2 entry in `su2/setup.py`.

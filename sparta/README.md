# SPARTA stage

Builds the DSMC domain downstream of the coupling plane, a grid sized from the
[SU2 solution](../su2/README.md), and the SPARTA input files. The coupling plane and the
inflow come from the [handoff](../handoff/README.md), which must run first.

**Status:**
- **Inflow:** checked against SPARTA on a synthetic case (see below).
- **`in.sparta`:** run on the N₂ CD nozzle for 26,000 steps (25,000-step hold, then adaptation).

Run all commands from the repo root. For the overall workflow, see the
[main README](../README.md).

## Set up

```bash
python sparta/setup.py my_case.toml                  # stage sparta_setup in run_case.sh
python sparta/setup.py my_case.toml --runs /scratch/runs
```

This reads `runs/<name>/handoff/handoff.toml` for the coupling plane and the SU2 file, copies
the handoff's `inflow.sparta`, and needs numpy/scipy (`pip install -r requirements.txt`).
It prints a summary, also saved to `setup.log`:
- domain, cells per level and cell sizes;
- fnum, particle count and memory estimate, and timestep;
- the inflow mass flows and Kn_GLL at the plane (from the handoff);
- run length compared with one transit of the box;
- any warnings.

Then check that SPARTA reads the grid:

```bash
cd runs/<name>/sparta && spa_serial -in in.grid   # writes grid.dump
```

`grid.dump` lists each cell's bounds, with the SU2 mean free path and density. It is a quick
way to plot the grid.

## Run

```bash
CASE=my_case.toml STAGES=sparta NP=18 bash run_case.sh   # or qsub -v CASE=...,STAGES=sparta run_case.sh
cd runs/<name>/sparta && mpirun -np 18 spa_mpi -in in.sparta -screen none   # the same, by hand
```

SPARTA writes `log.sparta`, `flow.<step>.dump` and `restart.<step>.sparta` in the run directory.
At the end of `in.sparta` (and of each `in.continue`) it also writes the grid as it stands at
that point, including the refinement after the hold:

- `grid_final.sparta`: the grid in `read_grid` format (from `write_grid`). The flow dumps are on
  this grid, not on `grid.sparta`, which is the grid before adaptation.
- `grid_final.<step>.dump`: one line per cell with `id xlo ylo xhi yhi vol`. These are the same
  bounds as `grid.dump`, plus the flow volume. Plot it the same way as `grid.dump`.

## View in ParaView

```bash
bash sparta/to_paraview.sh runs/<name>/sparta            # all flow.<step>.dump files
bash sparta/to_paraview.sh runs/<name>/sparta flow.540000.dump   # or just some
MEAN_FROM=620000 bash sparta/to_paraview.sh runs/<name>/sparta   # mean from step 620000 on
```

This runs SPARTA's own converters (`tools/paraview/grid2paraview.py` and `surf2paraview.py`)
with ParaView's `pvpython`, and writes into `paraview/`:

| File | What it is |
|---|---|
| `flow.pvd` | **open this one** for the dumps, one time step each. Each cell has its own four corners, and its values are copied onto them as point data (`sparta/paraview_points.py`). The colours are exactly the cell values, with no smoothing between cells, and ParaView draws it correctly with any OpenGL, including WSL's software renderer. |
| `flow_mean.pvd` | **and this one** for the mean of the dumps, as one data set. It is labelled with the last step it includes; see "Mean of the dumps" below. |
| `flow_cells.pvd`, `flow_cells_mean.pvd` | `grid2paraview.py`'s own output: the same values as cell data, on the grid with shared corners. Use these for contours. They only draw correctly with GPU OpenGL (see WSL below). |
| `nozzle.pvd` | the nozzle wall and faceplate outline |

To look at a run: File → Open → `flow_mean.pvd` (or `flow.pvd`) and `nozzle.pvd` → Apply.
Then pick an array in the colouring list on the toolbar. For `number_density`, in the Color Map
Editor tick "Use Log Scale When Mapping Data To Colors", and use "Rescale to Custom Range" with,
say, 1e19 to 6e23 (cells inside the nozzle body are 0, which a log scale can't show). In
`flow.pvd`, use the time controls to step through the dumps.

The converters need `paraview_grid.txt`, which setup writes, and `grid_final.sparta`. If
`grid_final.sparta` is missing, for example in a run set up before it existed, the script
recovers it from the newest restart file. It does this with a zero-step `spa_serial` run.

- **Paths:** set `PVPYTHON`, `SPARTA_TOOLS` or `SPA_SERIAL` if the defaults aren't found. The
  defaults are `pvpython` and the `tools/paraview` and `spa_serial` next to `$SPARTA`.
- **Array names:** the arrays have physical names, taken from `flow_columns.txt`, which setup
  writes next to the dumps:

  | SPARTA column | ParaView array | units |
  |---|---|---|
  | `f_avg[1]` | `number_density` | 1/m³ |
  | `f_avg[2]` | `mass_density` | kg/m³ |
  | `f_avg[3]` | `axial_velocity` | m/s |
  | `f_avg[4]` | `radial_velocity` | m/s |
  | `f_avg[5]` | `temperature` (translational) | K |
  | `f_avg[6]` | `azimuthal_velocity` (runs set up after it was added; 0 on average without swirl) | m/s |
  | `g_su2_nrho` | `su2_number_density` | 1/m³ |
  | `g_lambda` | `su2_mean_free_path` | m |
  | (added) | `pressure`: n k T, from the translational temperature | Pa |
  | (added) | `mach_number`: √(u² + v²) / √(γkT/m) | – |

  With a background gas, per-species columns follow (e.g. `number_density_N2`,
  `temperature_Ar`). The two SU2 columns are 0 in cells that `adapt_grid` made. The renaming,
  and the added columns, are done in temporary copies (`sparta/paraview_dumps.py`); the dumps
  themselves keep SPARTA's names. A run set up before `flow_columns.txt` existed keeps the
  `f_avg` names, with no added columns and no mean. Rerun setup to get the file, but not while
  SPARTA is running in that directory, since SPARTA reads `in.continue` as it goes.
- **Mach number:** γ = (5 + rotational dof) / (3 + rotational dof) from the species file: 1.4 for
  N2, with vibration left out. With a background gas it is weighted by mole fraction, and m is
  `mass_density / number_density`. It uses the translational temperature, as SU2's does in
  equilibrium. In the far plume, where rotation freezes, it comes out higher than a Mach number from
  the overall temperature would. Downstream on the axis the gas is jet and chamber molecules
  mixed, so the temperature there is high and the Mach number low.
- **Mean of the dumps (`flow_mean.pvd`):** this is the mean of the dumps taken as one long
  averaging window, which is what `fix ave/grid` would give over all their steps. Densities are
  plain means, and velocities are mass-weighted. Temperature, and so pressure and Mach number,
  are taken about the pooled mean velocity. That matters: a dump's temperature is taken about that
  window's own mean velocity, so it reads low where a cell sees few independent particles in the
  window. Near the axis, where SPARTA's radial weighting clones particles, it reads very low. In
  `cd_n2_4kpa_0p125pa`, a plain average of the dumps (which is what Temporal Statistics gives)
  shows about 288 K in the chamber and 138 K on the axis downstream, against 296 K and 262 K
  pooled.
  - **Older dumps:** pooling needs each dump's azimuthal mean velocity (`f_avg[6]`). For dumps
    from before it was added, its spread between dumps is taken equal to the radial one, which
    holds near the axis by symmetry.
  - **MEAN_FROM:** every dump counts equally. Use `MEAN_FROM=<step>` to leave out dumps that
    average a different number of steps, or that come before the flow settled.
  - **Single dumps:** a few cells in a single dump see only copies of one particle. Their
    temperature is near 0, so their Mach number is huge (up to 1e5), and the colour range needs
    setting by hand. The mean has no such cells.
- **Full jet:** apply Reflect (Y Min) to show the whole jet rather than half of it.
- **Contours:** `flow.pvd` holds one value per cell, so there is nothing for Contour to cross
  inside a cell, and it draws no lines. Open `flow_cells_mean.pvd` (or `flow_cells.pvd`), hide
  it, and apply Cell Data to Point Data (which averages neighbouring cells) and then Contour, for
  example `mach_number` = 1.
- **WSL, why there are two files:** under WSL, Linux ParaView draws with Mesa's software renderer
  (llvmpipe). With ParaView 6.0.1 and Mesa 26, that renderer draws *cell* data wrongly: colouring
  `flow_cells.pvd` by a field leaves only a thin vertical line. Point data is fine, hence
  `flow.pvd`. The other ways round it:
  - **Windows ParaView:** it uses the native GPU driver and draws both files correctly. Open
    `\\wsl.localhost\Ubuntu\home\<user>\...\runs\<name>\sparta\paraview\flow.pvd`.
  - **Scripted images (`pvpython`, `pvbatch`):** `GALLIUM_DRIVER=d3d12` renders on the GPU,
    and cell data is correct.
  - **Not the Linux GUI on the GPU:** `GALLIUM_DRIVER=d3d12 paraview` aborts at startup with
    `LLVM ERROR: ... registered more than once` from Intel's WSL shader compiler (`libigc.so`).
    Preloading `libigc.so` gets past that, but then Windows removes the D3D12 device and every
    OpenGL call fails with `GL_OUT_OF_MEMORY`. Other Mesa settings (softpipe, 128-bit llvmpipe
    vectors, an older GL version) don't fix the cell drawing either.
- **Log scale:** density spans about 1e19 to 6e23 /m³, so use a log scale. Cells inside the nozzle
  body are 0, so set a custom range (e.g. 1e19 to 6e23), or use Threshold on `number_density` > 0
  first.
- **Zoom in:** the nozzle is a thin strip along the axis (r ≤ 6.5 mm of the 60 mm box), so zoom in
  on it. The outline in `nozzle.pvd` extends a little past the box, because SPARTA clips it only
  when it reads it.

> **Check `setup.log` first.** The steady-state particle count and memory estimate (about
> 200 B per particle) are printed there; request at least that much memory from PBS. The
> estimate assumes the DSMC density matches SU2's. If SU2's chamber hasn't filled yet, the
> real DSMC count will be higher. On a 16 GB WSL machine, keep `max_particles` at a few
> million. The N₂ nozzle run peaked at 3.3 M particles, about 220 MB per rank on 18 ranks.

`in.sparta`:
- **Inflow:** emits the inflow on `xlo` every step.
- **Averaging:** averages the cell density, mass density, velocity and temperature over the
  last `average_steps` of `run_steps`.
- **Output:** writes them to `flow.<run_steps>.dump`, next to SU2's density and mean free
  path for comparison.
- **Load balance:** rebalances every `run_steps`/20 steps.

### Transient hold and grid adaptation

With `hold_steps` set (for example 25000), `in.sparta` runs in three phases:

1. **Hold:** `hold_steps` steps from an empty box with no averaging or dumps, so the jet can
   fill the domain. Stats and restart files are still written. During the last
   `adapt_window` steps (default 1000), the particle count in each cell is averaged.
2. **Adapt:** a single `adapt_grid` based on that averaged count. A restart file is written
   afterwards.
   - **Refine:** cells holding more than `adapt_refine_count` particles (default
     4 × `ppc_target`) are split 2×2.
   - **Coarsen:** groups of 4 sibling cells holding fewer than `adapt_coarsen_count`
     in total (default `ppc_target`) are merged.
   - **Rebalance:** the grid is then rebalanced across processes (`balance_grid rcb part`).
3. **Run:** `run_steps` more steps with averaged output every `output_every` steps.

The total length is `hold_steps` + `run_steps`.

**Adaptation cycles (`adapt_steps`).** One `adapt_grid` call refines a cell at most one level,
and the particles need time to redistribute onto new cells before the count means anything. With
`adapt_steps` set (for example 20000), the hold runs on its own and is followed by an adaptation
phase of `adapt_cycles` blocks (default 4) of `adapt_steps / adapt_cycles` steps. Each block runs,
averages the particle count over its last `adapt_window` steps and ends in `adapt_grid` and a
rebalance; one restart file is written after the last. `adapt_window` must divide both
`hold_steps` and the block length. The total is then `hold_steps` + `adapt_steps` + `run_steps`,
and images stop at the end of the hold.

`output_every` is counted from step 0, so with a hold it must divide both `hold_steps`
(+ `adapt_steps`) and `run_steps`. That way every averaged block, including the last, is written. By default it
is their greatest common divisor, for example 5000 for a 25000-step hold and a 10000-step run.

Limits of the adaptation:
- **Refinement depth:** refinement can't go deeper than the 32-bit cell-ID limit. A
  200×100 base grid with 6 levels is already there, so cells at the finest level stay as
  they are. In practice you mainly get:
  - empty background regions coarsened;
  - coarse cells that the plume has filled refined.

  To refine further, use a coarser `base_grid` or build SPARTA with 64-bit cell IDs (see Grid).
- **SU2 columns:** new cells get 0 in the SU2 columns of the dump (`g_su2_nrho`, `g_lambda`).
- **Weights (known problem):** with `global weight cell radius`, a cell's particle weight is
  its centre radius × its axial width. SPARTA recomputes the weight of a new cell but leaves its
  particles in place, so merging four cells into one doubles the number of molecules each of
  their particles stands for. In the N₂ run, the 319,000 merged cells raised the mass flow
  downstream by about 40% and the axis density at 40–60 mm to 1.7–1.8× SU2. The excess flows out
  over a box transit or more. The fix is `global weight cell radius/only` (weight from the radius
  alone), which needs `fnum` rescaled in `setup.py`; not done yet.
- **Continuations:** `in.continue` doesn't repeat the hold or the adaptation. Continue from a
  restart written after it (the one at the end of the hold, or later).
- **Set `adapt = false`** to keep the hold without adapting.

Check in `log.sparta` after the hold:
- the `adapt_grid` summary (cells refined and coarsened, and the new cell count);
- that the particle count had levelled off before the hold ended.

### Images of the hold

With `image_every` set, `in.sparta` writes a picture of the transient every `image_every`
steps of the hold, so you can watch the jet fill the box:
- **What it shows,** chosen with `image_style`:
  - `"particles"` (default): SPARTA's stock picture, every simulated particle as a red dot
    (`image_pdiam_px`, default 1.5 pixels, across) on black, with the nozzle wall and faceplate
    in grey when the domain includes them.
  - `"density"`: log10 of the number density in each grid cell, averaged over the
    `image_avg_steps` (default 100) steps before each image. White is `image_log_range[0]`
    or less, navy is `image_log_range[1]` or more. By default the range is the five decades
    below the highest SU2 density in the domain (1e18 to 1e23 /m³ for the N₂ nozzle). Each
    cell is one flat colour, so refined and coarse cells show as blocks.
- **Files:** `image.<step>.ppm`, `image_width` (default 1600) pixels wide, with the height
  following the domain's aspect ratio. PPM because this SPARTA build has no JPEG/PNG
  library. Each is about 4 MB.
- **Sizing:** in 2D the SPARTA box is 1 m deep in z, and `dump image` scales the picture to
  that, so without a zoom the domain fills a few percent of the frame. Setup computes the
  `zoom` that makes the domain fill it.
- **Only during the hold:** the images stop before the grid adaptation (new cells would be
  blank until the next average) and are not part of the averaged run or `in.continue`.

Convert or make a movie in the run directory:

```bash
magick mogrify -format png image.*.ppm && rm image.*.ppm        # PNGs, about 10x smaller
ffmpeg -framerate 10 -pattern_type glob -i 'image.*.png' -pix_fmt yuv420p hold.mp4
```

### Continuing a run

`in.sparta` writes a restart file `restart.<step>.sparta` every `restart_every` steps and
at the end. `in.continue` picks up from the latest one and runs up to an absolute timestep:

```bash
CASE=my_case.toml STAGES=sparta_restart TARGET=50000 bash run_case.sh   # new seed from the step
mpirun -n N spa_mpi -in in.continue -var target 50000 -var seed 777     # by hand
```

Without `TARGET`, the `sparta_restart` stage runs `run_steps` past the newest restart. Its log
goes to `log.<from>-<to>.sparta`, so `log.sparta` from the first run is kept.

**Continuing after SU2 has changed:** `in.continue` reads `inflow.sparta` fresh, so you can
update the inflow and continue the DSMC rather than starting from an empty box: run the
stages `su2_restart handoff sparta_setup sparta_restart`. The DSMC keeps the grid from its
restart file; a new grid only takes effect in a fresh `sparta` run. (`sparta_setup`
rewrites `in.sparta` and `grid.sparta` but not the restart files.)

- **What carries over:** the restart file holds the grid, particles, species, mixture, global
  settings (fnum, weight, gridcut), timestep size and step number.
- **What `in.continue` redefines:** the collision model, the inflow and all output, with the
  same settings as `in.sparta`.
- **Process count:** it works with a different number of processes; `balance rcb cell`
  regroups the cells on reading.
- **Averages restart:** the `fix ave/grid` averages start again. The first dump after
  continuing comes at the next multiple of `output_every`.
- **First step:** `in.continue` takes one step before defining the dump. SPARTA always dumps on
  the first step of a run when it falls on a multiple of the dump interval, which would
  overwrite the last `flow.<step>.dump` with an empty average.
- **Disk:** each restart file is roughly 100 bytes per particle plus about 100 per cell, so
  several hundred MB for the N₂ nozzle. Delete old ones; `read_restart` only needs the latest.
- **Not portable:** restart files are binary. Continue on the same kind of machine.

The default `run_steps = 1000` is a smoke test. Steady state needs at least a few box
transits. `setup.log` gives the number of steps for one transit at the fastest inflow speed;
for large chambers it is tens of thousands.

## Outputs (`runs/<name>/sparta/`)

| File | Contents |
|---|---|
| `grid.sparta` | grid file for `read_grid`, with two extra columns: SU2 mean free path `lambda` and number density `su2_nrho` |
| `in.grid` | a small SPARTA input that loads the domain and grid and dumps them; there is no flow |
| `inflow.sparta` | copy of the handoff's SU2 state on the coupling plane, a `fix emit/face/file` table |
| `in.sparta` | the coupled DSMC run: grid, gas, inflow, averaging, dumps and restart files |
| `in.continue` | continues from the latest `restart.<step>.sparta` up to `-var target <step>` |
| `<gas>.species`, `<gas>.vss` | copied from `sparta/data/` |
| `gas.species`, `gas.vss` | with a background gas: the beam and background species together (a background species that is the beam gas gets its own ID, e.g. `N2bg`) |
| `setup.log` | setup summary and warnings |
| `paraview_grid.txt` | grid description for `grid2paraview.py` (box + `read_grid grid_final.sparta`), used by `to_paraview.sh` |
| `flow_columns.txt` | what each `flow.<step>.dump` column is: SPARTA name, physical name, units and description; `to_paraview.sh` uses it to name the ParaView arrays |
| `case.toml` | copy of the case file |

---

## How it works

### Domain

| | |
|---|---|
| x | from the coupling plane x_c (from the handoff) to `chamb_length_cm` |
| r | from 0 to `chamb_height_cm` |
| `xlo` | coupling plane: open, and carries the SU2 inflow |
| `ylo` | axis (`a`, axisymmetric) |
| `xhi`, `yhi` | the chamber end and outer wall: open by default, matching the SU2 outlet; or pumped walls, or a background-gas reservoir ([Chamber pressure](#chamber-pressure-and-background-gas)) |
| walls | only when x_c < 0 (the plane is inside the nozzle or capillary): the wall from x_c to the exit and the faceplate (x = 0, lip to chamber radius), diffuse at `[su2] wall_temp_K` |

**Plane inside the nozzle.** Setup writes the nozzle body as one closed outline,
`nozzle.surf`, taken from the SU2 mesh outline and extended past the box, and `in.sparta`
reads it with `read_surf nozzle.surf clip` (SPARTA trims it at the box edges). Cells inside
the body get no refinement and no particles (they are left out of the fnum statistics), and
the inflow table ends at the wall radius on the plane. `fix emit/face/file` emits nothing
from faces beyond the table or from cell faces touching the solid. After `read_restart`,
`in.continue` sets `surf_collide` again, since restart files don't store it.

The throat is the densest part of the flow, so a plane there sets the finest cells and the
timestep. Expect many more levels than the 6 a 32-bit SPARTA build allows (see below) and a
timestep of order 1e-10 s, with millions of steps for gas to cross the chamber.

### Chamber pressure and background gas

`chamber` sets what the chamber end (`xhi`) and outer wall (`yhi`) do:

| `chamber` | Faces | Chamber pressure |
|---|---|---|
| `"outflow"` (default) | open: every particle that reaches them leaves | whatever the jet leaves behind |
| `"pump"` | diffuse walls at `pump_temp_K` (default `[su2] wall_temp_K`) that remove a fraction f of the molecules hitting them (`surf_react global f 0`) | set by the balance of jet and pump |
| `"reservoir"` | open, and inject still background gas at `[gas] back_pres_pa`, `background_temp_K` (`fix emit/face`) | held at `back_pres_pa`, with the background's composition |

**Pumped walls** model the chamber the way Bi et al. did in OpenFOAM. At steady state the
pumped rate equals the jet's inflow Ṅ:

  f · (n c̄ / 4) · A = Ṅ,   with A = π R² + 2π R (x_hi − x_lo), the end disc plus the outer cylinder,

so the chamber pressure is p = 4 Ṅ k T / (f c̄ A). Give either `pump_fraction` (f) or
`pump_pres_pa` (p), and setup works out the other from the SU2 mass flow at the plane; both are
in `setup.log` and `in.sparta`. For the 4 kPa N₂ nozzle (Ṅ ≈ 2.4e19 /s, 12 × 6 cm chamber),
0.125 Pa needs f ≈ 0.12, Bi et al.'s value. The background is the beam gas itself, scattered
and thermalised by the walls.

**A reservoir** holds the chamber at a set pressure and composition, so the beam's interaction
with a different background gas can be studied:
- The chamber state lives in `[gas]`, shared with SU2: `back_pres_pa` (also SU2's outlet
  pressure), `background_gas` and `background_temp_K` (default `[su2] wall_temp_K`). Older
  case files with `[sparta] background_pres_pa` / `_temp_K` / `_gas` still work, and those win.
- `background_gas` is a species file (`"ar.species"`) or species (`sparta/data` stems) and mole
  fractions, e.g. `{ ar = 1.0 }` or `{ ar = 0.8, he = 0.2 }`; the default is the beam gas. SU2
  knows only the beam gas: its chamber is beam gas at `back_pres_pa`.
- The beam inflow then uses its own mixture (`beam`) and the background its own (`bg`). A
  background species that is the beam gas gets its own ID (`N2bg`), so beam and background
  molecules are counted separately even when they are the same gas.
- With more than one species the flow dumps get per-species columns after `g_lambda`:
  n, u, v for each species, then T for each (listed in a comment in `in.sparta`). The hold
  images (particle style) colour the species differently.
- The faces emit a still Maxwellian at the reservoir state and remove everything that
  reaches them. With no jet this gives exactly the reservoir's density and temperature in the
  chamber; the jet's own gas leaves freely.

**Both modes:**
- **Starting state:** they start the chamber filled at the target state (`create_particles`;
  `fill = false` starts it empty). Filling a 12 × 6 cm chamber through the pump alone takes
  about 1.7 ms, around 10⁶ steps.
- **Grid sizing:** the grid is sized for the SU2 density plus the background (pump: at least
  the chamber pressure), since a denser chamber has a shorter mean free path.
- **Continuations:** `in.continue` re-issues the wall and reservoir models, which restart
  files don't store.
- **Faceplate:** when the coupling plane is in the chamber (x_c ≥ 0), the part of `xlo`
  outside the jet is still open, so it leaks chamber gas; with the plane inside the nozzle the
  faceplate is a diffuse wall. With arc coupling `xlo` is a wall (the backplane of an inserted
  nozzle, or inside the nozzle body).

### Grid

The grid is hierarchical. Level 1 is a uniform `base_grid` mesh. A cell is split 2×2 while
it is larger than λ/`cells_per_mfp`, where λ is the smallest VSS mean free path in the cell.
λ comes from the SU2 density and temperature, read at the cell centre and corners and at every
SU2 node inside the cell, so features narrower than a cell are not missed.

The grid is written as a SPARTA `read_grid` file, using SPARTA's cell-ID encoding
(`sparta/grid.py`). SPARTA's default build stores cell IDs in 32 bits. Setup stays within 31,
because `read_grid` parses IDs with `atoi`. Each 2×2 level costs 3 bits, so a 200×100 base
grid (15 bits) allows 6 levels.

If setup warns that some cells are still too big, you can:
- **Coarsen `base_grid`:** fewer bits for level 1 leaves room for more levels.
- **Move the coupling plane downstream:** the mean free path is larger there.
- **Rebuild SPARTA with `-DSPARTA_BIGBIG`:** this gives 64-bit cell IDs. Then raise
  `ID_BITS` in `sparta/grid.py`.

### fnum, timestep and memory

The input uses `global weight cell radius`, so a particle's weight is fnum·r·Δx. The
number of particles in a cell is then 2π·n·Δr/fnum, independent of radius.

fnum therefore has units of 1/m², not "molecules per particle". In a small test box it
is still around 1e16. A value like 1e9 would ask for about 1e11 particles and exhaust
memory.

- **fnum:** chosen so that 90% of the refined cells hold at least `ppc_target` particles,
  then raised if needed so the steady-state count stays below `max_particles` (default 5e6).
  - **Memory:** setup prints the count and the memory it needs, at about 200 bytes per particle.
  - **Warnings:** setup warns when the budget costs particles per cell, or when a hand-set
    fnum exceeds the budget.
- **Timestep:** min(0.2·τ_collision, 0.5·cell transit time) over all cells.

Either can be set directly in the case file. Setup warns if a value you set is more than twice
the recommended one.

Cells in the background gas hold very few particles (≪ 1). At 0.1 Pa that region is
essentially vacuum.

### Inflow at the coupling plane

`sparta/inflow.py` samples the SU2 solution along x = x_c:
- **Radii:** the SU2 node radii of the nearest node column, plus 200 uniform points, so the
  plume edge keeps SU2's resolution.
- **Table:** writes nrho, vx, vy, vz = 0 and temp to `inflow.sparta`, plus trot and tvib
  (both = T) for gases that have those modes. SU2 assumes local equilibrium.

SPARTA (`fix emit/face/file ... xlo inflow.sparta XLO`):
- **Interpolation:** interpolates the table linearly to the midpoint of each cell face on
  `xlo`.
- **Emission:** emits the one-sided Maxwellian flux for that state through the face annulus
  π(r_hi² − r_lo²), divided by the cell weight.
- **Stagnant or slow gas** on the plane still emits its thermal flux n·c̄/4. The emitted mass
  flow is therefore larger than SU2's net ρu·2πr. The excess leaves again through `xlo`.

Setup reports both mass flows. In the N₂ nozzle case, the 0.1 Pa background over the
0.6 m plane emits about 1.5e-4 kg/s, twice the jet.

**Check** (`tests/test_inflow.py`, opt-in):
- **Case:** a hypersonic N₂ stream at 2000 m/s and 50 K, with density rising linearly in r,
  in a 2 × 1 cm axisymmetric box.
- **Result:** SPARTA reproduces the density within 1–4% from r = 1.5 to 8.5 mm. The velocity
  is exact and the temperature is within 1%.
- **Two edge effects:**
  - **Outermost row (r = 9.5 mm):** 25% low. This is expected: `yhi` is an outflow, so gas
    diffuses out and none comes back.
  - **Row on the axis (r < 1 mm):** 14% high. **Not explained yet.** Check this before
    trusting near-axis DSMC densities. Possible causes are SPARTA's axisymmetric particle
    weighting (clone/delete) or how it places emitted particles on the innermost face.

### Coupling along an arc

With `[handoff] coupling = "arc"` the SU2 → DSMC interface is the contour Kn_GLL =
`arc_kn_factor` × `breakdown_thresh_kn` from the axis to the nozzle lip (handoff/arc.py, written
to `handoff/arc.csv`), not a plane. A plane is placed where the jet core breaks down, so most of
it cuts through dense gas that is still continuum and that the DSMC grid must then resolve; the
arc leaves that gas to SU2.

- **Domain:** the box is the whole chamber: from the backplane (x = −`noz_depth_mm`) with an
  inserted nozzle, or from just inside the nozzle body (x = −R_exit) with a flat faceplate.
- **Body (`body.surf`):** one closed outline holds the SU2 region inside the arc, the inside of
  the nozzle and the nozzle body. Arc lines are type 2, walls type 1 (`group arc` / `group body`).
  Each line carries the SU2 state at its middle as custom per-surf values (`nrho`, `vstream`,
  `temp`).
- **Inflow:** `fix emit/surf <mix> arc custom density s_nrho custom vstream s_vstream custom
  temperature s_temp`: the one-sided Maxwellian through each arc line. Particles that hit the
  arc from the DSMC side are removed (`surf_collide arc vanish`), as the open `xlo` does for a plane.
- **Walls:** the nozzle, its exit face, outer wall and the backplane (`xlo`, `bound_modify xlo
  collide wall`) are diffuse at `[su2] wall_temp_K`.
- **Grid:** cells inside the body are not refined, and SU2 nodes inside the arc are ignored.

> **SPARTA 24Sep2025 needs a two-line fix for this.** `Modify::list_init_fixes()` writes into
> `list_custom_surf_changed` without allocating it, so any `fix emit/surf ... custom` segfaults
> at the first `run`. In `src/modify.cpp`, set `list_custom_surf_changed = NULL;` in the
> constructor next to `list_surf_react = NULL;`, add `delete [] list_custom_surf_changed;` after
> both `delete [] list_surf_react;` lines, and add
> `list_custom_surf_changed = new int[n_custom_surf_changed];` after
> `list_surf_react = new int[n_surf_react];` in `list_init_fixes()`; then rebuild. This is
> [patches/sparta-24Sep2025-emit-surf-custom.patch](patches/sparta-24Sep2025-emit-surf-custom.patch):
> `cd <sparta> && patch -p1 < .../sparta/patches/sparta-24Sep2025-emit-surf-custom.patch`. The doc page
> also names the attributes `nrho` and `temp`; the code wants `density` and `temperature`.

> **Near the lip the arc reaches dense gas.** Kn_GLL is high in the lip's boundary and shear
> layers, so the contour meets the exit plane a few µm below the lip, where the gas is still
> near the sonic exit state. Those few arc lines set the smallest DSMC cells and the timestep.

### Where to put the coupling plane

The handoff computes the gradient-length Knudsen number, either Kn_GLL = λ|dρ/dx|/ρ on the
SU2 axis (`breakdown_gll`) or Boyd's full 2D form over each plane (`breakdown_2d`). With
`x_couple_D = "auto"` it puts the plane `couple_margin_D` diameters upstream of where it first
goes above `kn_breakdown` (default 0.01), inside the nozzle if that is where it happens;
a number is used as given unless it is past breakdown, which the handoff refuses. Its `report.txt` always checks the plane with the 2D form. Past that point the NS solution can't be trusted as an
inflow. For the 0.4 mm He capillary at 1 bar, breakdown is at about 4.7 D, so `x_couple_D = 4`.
See [handoff/README.md](../handoff/README.md).

To look at the profile without building a grid:

```bash
python handoff/breakdown_gll.py my_case.toml       # or --su2 path/to/flow.vtu
```

> **The default criterion only looks at the axis.** In a nozzle plume, continuum breakdown
> starts off the axis (`breakdown_2d` and the handoff report cover this):
> - in the expansion around the lip;
> - in the outer boundary layer, where λ approaches the layer thickness;
> - in the near-vacuum background, where λ is centimetres at 0.1 Pa.
>
> In the N₂ nozzle (13 mm exit), the axis stays continuum well past 100 mm, but every plane
> downstream of the exit has broken-down regions at larger r: with the 2D criterion, 20–40%
> of the mass flow through every plane is over the threshold, from the exit plane on.

> Downstream of breakdown the SU2 field is outside NS validity, and the SU2 jet collapses to
> background density within a few more diameters. A real free jet stays far denser there.
> Away from the coupling plane, the grid from setup is only a first guess; the hold and
> adaptation in `in.sparta` adjust it to the DSMC density.

---

## Case file: `[sparta]`

```toml
[sparta]
base_grid = [200, 100]         # level-1 cells (x, r)
cells_per_mfp = 3              # refine until cell size <= lambda / this; optional
ppc_target = 20                # particles per refined cell, used for fnum; optional
fnum = "auto"                  # or a number; optional
timestep_s = "auto"            # or a number; optional
# dt_tau_frac = 0.2            # timestep <= this x mean collision time; optional
# dt_cell_frac = 0.5           # timestep <= this x cell transit time; optional
# max_levels = 5               # optional cap below the cell-ID bit limit
# max_particles = 5e6          # cap on steady-state particles for the automatic fnum (~200 B each); optional
# run_steps = 1000             # steps in in.sparta; optional
# hold_steps = 25000           # transient hold before averaging, then adapt the grid; optional, default 0
# adapt = true                 # adapt the grid after the hold; optional
# adapt_steps = 20000          # adaptation phase after the hold, in adapt_cycles blocks; optional, default 0 (adapt once, at the end of the hold)
# adapt_cycles = 4             # blocks in the adaptation phase, each ending in adapt_grid; must divide adapt_steps
# adapt_window = 1000          # average the particle count over the last this many steps of the hold (or of each block)
# adapt_refine_count = 80      # refine cells with more particles than this; optional, default 4 x ppc_target
# adapt_coarsen_count = 20     # merge sibling cells with fewer in total; optional, default ppc_target
# output_every = 1000          # dump the averaged flow every this many steps; optional,
#                              # default run_steps, or gcd(hold_steps, run_steps) with a hold
# average_steps = 500          # average over the last this many steps before each dump; optional, default output_every/2
# restart_every = 5000         # write restart.<step>.sparta every this many steps; optional, default run_steps
# image_every = 500            # image.<step>.ppm every this many hold steps; optional, default 0 (off)
# image_style = "particles"    # "particles" (red dots on black) or "density" (log10 n per cell); optional
# image_pdiam_px = 1.5         # particles: dot size in pixels; optional
# image_avg_steps = 100        # density: average over this many steps before each image; optional
# image_width = 1600           # pixels; the height follows the domain's aspect ratio; optional
# image_log_range = [18, 23]   # density: log10 n [1/m3] for white and navy; optional, default 5 decades below the SU2 maximum
# chamber = "outflow"          # "outflow", "pump" or "reservoir" (chamber end and outer wall); optional
# pump_fraction = 0.12         # pump: share of wall hits removed; or instead
# pump_pres_pa = 0.125         # pump: target chamber pressure, sets pump_fraction from the SU2 mass flow
# pump_temp_K = 293.15         # pump: wall temperature; optional, default [su2] wall_temp_K
#                              # reservoir: the chamber gas comes from [gas] back_pres_pa, background_gas
#                              # ("ar.species" or { ar = 1.0 }) and background_temp_K (see above)
# fill = true                  # pump/reservoir: start the chamber at the target state; optional
```

The coupling keys (`coupling`, `x_couple_D`, `couple_margin_D`, `breakdown_thresh_kn`,
`breakdown_module`, `arc_kn_factor`) are in `[handoff]` (older case files: `[sparta]`); see
[handoff/README.md](../handoff/README.md#case-file). MPI ranks come from `run_case.sh`
(`NP`), not the case file.

The `[case]`, `[geometry]` and `[gas]` sections are described in the
[main README](../README.md#case-file).

## Code

| File | Contents |
|---|---|
| `setup.py` | command-line entry point: domain, grid, fnum/dt, input files; reads the handoff |
| `inflow.py` | samples SU2 on the coupling plane, writes the `fix emit/face/file` table, Maxwellian fluxes (used by the handoff) |
| `grid.py` | refinement (`build`), SPARTA cell IDs, `read_grid` file writer |
| `surf.py` | nozzle wall + faceplate outline (`nozzle.surf`) when the plane is inside the nozzle; the arc body (`body.surf`, typed lines with the SU2 state) for arc coupling |
| `to_paraview.sh` | converts a run's flow dumps and nozzle outline to ParaView with SPARTA's `tools/paraview` scripts |
| `paraview_dumps.py` | (`pvpython`) used by `to_paraview.sh`: physical names, pressure and Mach number in copies of the dumps, and their pooled mean |
| `paraview_points.py` | (`pvpython`) used by `to_paraview.sh`: per-cell corners carrying the cell values as point data, so the flow draws correctly with software OpenGL |
| `chamber.py` | chamber end and outer wall: outflow, pumped walls (`surf_react global`) or background reservoir (`fix emit/face`); species files and per-species output for a background gas |
| `gas.py` | reads `.species`/`.vss` files; VSS mean free path, viscosity and mean thermal speed |
| `data/` | `he`, `ar`, `d2` and `n2` species and VSS files |
| `../handoff/breakdown_gll.py` | Kn_GLL breakdown parameter (default `breakdown_module`); see [handoff/README.md](../handoff/README.md) |
| `../lib/su2_field.py` | SU2 `.vtu` reader and linear interpolator (used for the grid and the inflow) |

## Extending

- **New gas:** add `data/<gas>.species` and `data/<gas>.vss`, one species per file, with
  matching IDs. Add the SU2 entry too; see [su2/README.md](../su2/README.md#extending).
  In the `.species` file, `RotRel` and `VibRel` are relaxation *probabilities* per
  collision (1/Z, so Z_rot = 5 is `0.2`), not collision numbers.
- **Weighting under adaptation (next step):** switch to `global weight cell radius/only`
  so merged cells keep the right density (see Transient hold and grid adaptation).

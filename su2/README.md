# SU2 stage

Laminar Navier–Stokes for the nozzle or capillary and the chamber, axisymmetric. The handoff and
the SPARTA setup read `runs/<name>/su2/flow.vtu`. Run everything from the repo root.

## Run

```bash
export CASE=my_case.toml
STAGES=su2_init bash run_case.sh                                                            # 1
FROM=4 MUSCL=NO CFL_MAX=100 SU2_ITER=30000 STAGES="su2_setup su2_refine" bash run_case.sh   # 2
MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000 STAGES=su2_restart bash run_case.sh # 3
```

1. **`su2_init`:** builds the 4× coarse mesh in `su2_coarse4/`, then runs first order from rest
   down the back-pressure ramp in `[su2] init_*`, one restart per pressure, each step archived.
   `python su2/setup.py CASE --init-plan` prints the steps.
2. **Full mesh,** first order, from the coarse solution (`su2_refine` interpolates it).
3. **Second order** (MUSCL) from the first-order solution. First order is only a start: in a long
   capillary its mass flow is ~14% low. Freeze the limiter (`LIMITER_ITER=1000`, the default for
   new set-ups): unfrozen, its switching holds the CFL at the 0.5 floor and a run takes
   ~400,000 iterations; frozen, the CFL rises to its cap and the ASDEX capillary settled in
   ~10,000 at `CFL_MAX=1000` (docs/development_history.md, 2026-12-10 and 12-14).

Each SU2 stage copies the previous `flow.vtu`, `history.csv`, `su2.log`, `restart_flow.dat` and
`su2.cfg` to `archive/<n>/` first. To go back, copy a `restart_flow.dat` from there and run
`su2_restart`.

| Situation | What to do |
|---|---|
| a step diverges | copy the previous step's `restart_flow.dat` back from `archive/<n>/`; rerun with a lower `CFL_MAX` or a smaller pressure step |
| second order stalls (CFL stuck at 0.5) | check `LIMITER_ITER` in `su2.cfg` (999999 = never frozen, the old default): restart with `LIMITER_ITER=1000`; failing that, `LIMITER=BARTH_JESPERSEN` |
| more iterations | `SU2_ITER=20000 STAGES=su2_restart bash run_case.sh` (SU2 counts from 0 again) |
| change the back pressure | `BACK_PRES=<Pa>` with `su2`, `su2_restart` or `su2_refine` |
| `flow.vtu` truncated (job killed while writing) | `SU2_ITER=1 STAGES=su2_restart bash run_case.sh` rewrites it |
| by hand | `cd runs/<name>/su2 && mpirun -np 8 SU2_CFD su2.cfg > su2.log 2>&1` |

`su2_setup` rewrites the mesh and `su2.cfg`. With unchanged mesh keys the mesh comes out the
same and a restart still fits; after changing them, use `su2_refine` (or
`python su2/remap_restart.py OLD_RESTART NEW_MESH [-o OUT] [--old-mesh OLD_MESH]`, which
interpolates within the old mesh's cells).

**Coarse levels by hand:** `COARSEN=N` makes `su2_setup`, `su2` and `su2_restart` work in
`su2_coarse<N>/` (cell counts ÷ N, cell sizes × N); `FROM=N` picks the source for `su2_refine`.

## Checking convergence

```bash
L=runs/<name>/su2/su2.log
grep -m1 Inner_Iter $L; grep -E '^\| +[0-9]+\|' $L | tail -5      # header row, then the last 5 lines
```

Screen columns: iteration, time per iteration, mean time, `rms[Rho]`, `rms[RhoE]`, average CFL,
linear-solver iterations and residual (log10 of its reduction; set-ups from 2026-12-14 on), mass
flow total / inlet / outlet [kg/s] (in at the inlet is positive, out at the outlet negative),
non-physical points. `history.csv` has the residuals, CFL, linear solver and the total mass flow;
read its columns by name (the header row), as they shift with the output settings.

- **Inlet mass flow flat:** the main test.
- **CFL at its cap.** Stuck at 0.5 for thousands of iterations means stalled, not converging
  (usually the limiter: see `LIMITER_ITER`). Once the solution stops changing, the CFL may cycle
  between 0.5 and the cap while the linear solver still converges: that is the end, not a stall.
- **Linear solver keeping up:** `LINSOL_ITER` below `LINEAR_SOLVER_ITER` (50). Pinned at 50 at a
  high CFL means lower `CFL_MAX`.
- **Non-physical points 0.**
- **`rms[Rho]` falling.** The run stops at −12, but in SI units that is only a backstop.
- **Outlet ≠ −inlet, even converged.** SU2's axisymmetric terms are a source added to planar
  fluxes, which doesn't conserve ∫ρu·2πr dr exactly: the numerical dissipation makes mass (ASDEX:
  +7% second order, +35% first order; the 4 kPa nozzle +32%). It is discretization error, so it
  falls with the mesh, not with more iterations. `python3 Analysis/massflow.py runs/<name>` shows
  where along x it appears; check the coupling interface is upstream of it. At high back pressure
  the outlet also carries a recirculation much larger than the jet.
- **Physical:** no temperature above the plenum value away from the lip corner; the axis
  following free-jet behaviour downstream of the exit.
- **Where it is stuck:** `flow.vtu` has each node's residual (`Residual_Density`, …).

## Outputs (`runs/<name>/su2/`)

| File | Contents |
|---|---|
| `flow.vtu` | solution for ParaView: conserved and primitive variables, residuals |
| `restart_flow.dat` | restart, written every 2000 iterations (`OUTPUT_WRT_FREQ`; `flow.vtu` too) |
| `history.csv` | residuals, CFL and total mass flow per iteration |
| `su2.log` | SU2 screen output |
| `surface_flow.csv` | values on the `wall` and `faceplate` markers |
| `mesh.geo`, `mesh.su2`, `gmsh.log` | mesh |
| `mesh_quality.txt` | aspect ratio, corner angles and size jumps by region; flags cells over 1000, outside 45–135° or over 1.5 |
| `archive/<n>/` | earlier results, one folder per restart |

## Mesh

```bash
python su2/mesh.py my_case.toml                       # runs/<name>/mesh/: mesh.geo, mesh.su2, mesh_quality.txt
python su2/mesh.py my_case.toml --out /tmp/m --coarsen 2
python su2/mesh_quality.py runs/<name>/su2/mesh.su2  # quality report for any mesh
```

Structured quad blocks: one per nozzle section, `n_radial_tube` cells from the wall to the axis;
the chamber below and above the lip radius; with an inserted nozzle (`noz_depth_mm`) also the
chamber around the body back to the backplane. Cells cluster at the walls, the exit plane and
the lip (`first_cell_um`).

| `noz_type` | Shape | Geometry keys |
|---|---|---|
| `"capillary"` | straight tube | `throat_diam_mm`, `throat_length_mm` |
| `"cd_nozzle"` | conical converging–diverging | `throat_diam_mm`, `inlet_diam_mm`, `exit_diam_mm`, `conv_half_angle_deg`, `div_half_angle_deg`, `throat_rc_D` (1), `throat_length_mm` (0) |
| `"profile"` | any single-valued wall from an (x, r) table | `profile_file` (x, r from inlet to exit; header and `#` comments allowed), `profile_units` (`"mm"` or `"m"`), `throat_diam_mm` |

**Boundary markers:**

| Marker | Condition | Value |
|---|---|---|
| `inlet` | total conditions | `plen_pres_pa`, `plen_temp_K` |
| `wall` | isothermal no-slip | `[gas] wall_temp_K` |
| `faceplate` | isothermal wall (or slip, `faceplate = "sym"`); with an inserted nozzle: exit face, outer wall, backplane | `[gas] wall_temp_K` |
| `axis` | symmetry | |
| `outlet` | static pressure | `[gas] back_pres_pa` |

The domain starts at rest at `back_pres_pa` and `wall_temp_K` (both in `[gas]`). SU2 can't take a back pressure
of 0; use the real chamber pressure.

## Case file: `[su2]`

```toml
[su2]
faceplate = "wall"             # "wall" or "sym"; optional

# mesh
first_cell_um = 1.0            # first cell at the walls, the exit plane and the lip
exit_cell_um = 10.0            # axial cell either side of the exit plane; optional, default first_cell_um
n_radial_tube = 40             # cells across the tube or nozzle radius
n_axial_tube = 800             # capillary: cells along the tube, clustered at the exit
n_axial_ext = 300              # cells from the exit to the outlet
n_radial_ext = 200             # cells from the lip to the chamber radius
lip_relax_x = [0.02, 0.1, 1.0]           # optional: stations along the chamber (fractions of its length)
lip_relax_cell_um = [1.0, 5.0, 5.0]      #   radial cell at the lip line at each station
# n_radial_lip = 40            # inserted nozzle: cells across the exit face (lip to outer radius)
# n_axial_back = 60            # inserted nozzle: cells along the outer wall to the backplane
# cd_nozzle / profile instead of n_axial_tube:
# n_axial_conv = 120           # inlet -> throat
# n_axial_div = 200            # throat -> exit, in two blocks
# throat_cell_um = 10.0        # axial cell at the throat; default R_throat / 20

# solver
solver = "navier_stokes"       # or "euler" (slip walls), "sst" (k-omega), "sa"
scheme = "ROE"                 # CONV_NUM_METHOD_FLOW: ROE, HLLC, SLAU2, AUSMPLUSUP2, ... or JST
limiter = "VENKATAKRISHNAN"    # or BARTH_JESPERSEN, VAN_ALBADA_EDGE, VENKATAKRISHNAN_WANG, ...
limiter_freeze_iter = 1000     # LIMITER_ITER: freeze the limiter after this many iterations of each run

# su2_init ramp (all optional)
init_coarsen = 4
init_back_pres_pa = [1000, 100, 10, 1]   # then [gas] back_pres_pa; default the decades from 1000 Pa
init_cfl_max = [20, 50, 100]             # per step, the last value repeats; or one number
init_iterations = 20000                  # per step, or a list

# full mesh solver settings (all optional): run_hpc.sh su2_refine uses all four; su2.cfg gets the
# second-order pair, which run_case.sh keeps unless given CFL_MAX= and SU2_ITER=
first_order_cfl_max = 100
first_order_iterations = 30000
second_order_cfl_max = 1000              # lower it if second order diverges (1 bar N2 nozzle, SST: 50)
second_order_iterations = 15000          # a lower CFL cap needs more (older case files: iterations)
```

- **Back pressure** is `[gas] back_pres_pa` (older case files: `[su2]`).
- **The chamber's thin cells:** with `exit_cell_um` and `lip_relax_*` at 1 µm all the way to the
  outlet, cells 1 µm wide and millimetres long freeze at low back pressure. 10 µm and a relaxation
  to 5 µm by 10% of the chamber suit the 0.4 mm capillary; check `mesh_quality.txt`.
- **The jet core's radial cell** is at most the tube radius / `n_radial_tube`; a larger
  `lip_relax_cell_um` only coarsens the side above the lip and leaves a size jump.
- **`euler`** can't give a capillary's mass flow (friction sets it); the capillary flows are
  laminar (Re ~ 1000), so `sst` / `sa` need a reason.
- Coarsening (`COARSEN`, `init_coarsen`) divides the counts and multiplies the sizes above.

## Extending

- **Nozzle shape:** `su2/geom/<name>.py` with `shape(case) -> su2.mesh.Shape`: the wall radius
  `r(x)` (exit at x = 0) and `Section(x0, x1, n, fine, h, straight)` blocks from the inlet to the
  exit. `profile.py` is the shortest example. Then `noz_type = "<name>"`.
- **Gas:** an entry in `GASES` in `su2/setup.py` (γ, R, Sutherland fit, Pr), keyed by the species
  file stem, plus the SPARTA files in `sparta/data/`.

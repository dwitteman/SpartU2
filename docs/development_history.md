# SpartU2 development history

SpartU2 couples a continuum solver (SU2, laminar Navier–Stokes) to DSMC (SPARTA) for gas jets
from capillaries and nozzles into low-pressure chambers. SU2 solves the dense flow in the nozzle;
the handoff picks where the continuum assumption breaks down (Boyd's gradient-length Knudsen
number, Kn_GLL) and passes the SU2 state there to SPARTA as an inflow; SPARTA simulates the
rarefied plume and the chamber.

This file records what was built, what was found and why decisions were made: the things git
history doesn't say. It is updated at milestones during Claude Code sessions, newest entry first.
Code and usage are documented in the READMEs: [README.md](../README.md),
[su2/README.md](../su2/README.md), [handoff/README.md](../handoff/README.md),
[sparta/README.md](../sparta/README.md).

---

## Current status (2026-12-02)

**Case in progress:** `examples/ASDEX_Cap_D2_Ar.toml` (runs/ASDEX_cap_D2_Ar). D₂ from a 1 bar
plenum through a 0.4 mm × 66 mm capillary whose body (4 mm outer diameter) sticks 30 mm into a
10 × 5 cm chamber held at 0.04 Pa of argon. Handoff along an arc (the Kn_GLL = 0.05 contour);
SPARTA chamber as an argon reservoir.

**Where it stands:**
- **SU2 first order** (Roe, no MUSCL) converges cleanly on the full mesh, but its mass flow is
  14% low (3.38e-6 kg/s): numerical viscosity in a tube 165 diameters long. Not publishable.
- **SU2 second order** stalls with every scheme tried. Roe: CFL pinned at its 0.5 floor after
  ~2000 iterations. HLLC: gets further, reaches the right mass flow (3.85e-6 kg/s, matching an
  earlier second-order Roe run and within 2% of the laminar-tube estimate), but leaves a train of
  numerical shocklets just upstream of the exit and ends with its CFL pinned too. Its near-field
  plume agrees with Roe second order to ~1%, and a handoff from it passes every check (arc mass
  flow 3.866e-6 vs inlet 3.855e-6 kg/s), so it is usable but not clean.
- **Prime suspect for the stalls:** the slope limiter's threshold is an absolute number in SI
  units (see Findings, SU2). A first coarse-mesh test of Venkatakrishnan vs Barth–Jespersen vs
  Barth–Jespersen frozen after 3000 iterations was inconclusive (run too slowly; see the log)
  and needs repeating.
- **SPARTA:** the DSMC run to step 1,520,000 (2026-12-01) is not physical: SPARTA 24Sep2025
  ignores the arc lines' temperature and emitted the jet at 273 K instead of SU2's 30–230 K, with
  ~14% too much net mass (log 2026-12-02). Decided: unpatched SPARTA from GitHub at commit
  `dc8edf99` (24 Nov 2026), the same build on the PC and on Katana (UNSW's cluster, whose SPARTA
  module, 20Jan2025, can't run the arc inputs). Being built on Katana (2026-12-02). With the
  upstream temperature fix, the arc emits exactly the one-sided flux of the SU2 state, and the
  net inflow is 1.02× SU2's (tested on a patched 24Sep2025).

**Next steps (proposed, not yet agreed):**
0. Build SPARTA `dc8edf99` on the PC too (PATH in ~/.bashrc), then a fresh `sparta` run of the
   ASDEX case (the grid was adapted to the hot plume) with `sample_every = 10`; check the coupling
   with `sparta/arc_check.py`.
1. Get a converged second-order solution: Barth–Jespersen limiter, frozen once the flow has
   formed (`LIMITER=BARTH_JESPERSEN LIMITER_ITER=…`), restarting from the first-order solution.
2. Restrict the SU2 domain to where Navier–Stokes is valid (the arc reaches ~2.1 mm on the axis
   and ~0.56 mm in radius) instead of the full 130 × 50 mm near-vacuum chamber; SPARTA keeps the
   whole chamber. Removes the region where the second-order runs go non-physical, is physically
   defensible, and makes a mesh study affordable.
3. Verification for publication: residuals down several orders with inlet = outlet mass flow;
   three mesh levels with a grid-convergence index on the inlet mass flow, the arc mass flow and
   centreline densities; domain-size independence of the arc state; comparison with the laminar
   isothermal-tube mass flow (`lib/capillary.py`) and with free-jet centreline scaling; the
   known artefacts (axis density row, lip-corner wall temperature) shown to shrink with the mesh.

**Uncommitted at the time of writing:** the 2026-12-02 work (`sample_every`, the output alignment,
`sparta/arc_check.py`, the SPARTA version notes, the unused patches) and this file (everything
after c8d321d).

---

## Log

### 2026-12-02: arc emission at the wrong temperature; SPARTA version; sampling every N steps

- **Question:** the arc seemed to put too much gas into the DSMC chamber. To measure it, the arc
  runs got temporary surface tallies: `compute surf arc species mflux mflux_incident norm flow`
  through `fix ave/surf` (kg/s per line, per species), compared with SU2 by a script. These were
  removed again once the cause was found (below).
- **Cause: SPARTA 24Sep2025's `fix emit/surf` ignores `custom temperature`** when it sets the
  thermal speed. Both the number emitted and the particle velocities use the mixture's
  temperature. The `beam` mixture sets none, so that was SPARTA's default of 273.15 K. The custom
  value only reached the rotational energy. In the run to step 1,520,000 the DSMC gas just
  outside the arc on the axis was at 265–268 K, where SU2 has 30 K (mean of the last 10 dumps).
  Mass emitted: 4.71e-6 kg/s, 1.22× the SU2 net flow of 3.87e-6. The one-sided flux at the
  lines' own temperatures is 4.21e-6 (1.09×). The net into the chamber was ≈4.41e-6 (1.14×).
  Upstream fixed it on 19 Dec 2025 (a6d8d5a "Custom temp should modify vscale", with b7e5d80 and
  6ef97a7), so 27Aug2026 should have it. We copied those changes into the 24Sep2025 source as
  `Archive/patches/sparta-24Sep2025-emit-surf-temp.patch`: our patch, not a SPARTA release (the
  SPARTA developers publish whole releases and the commits on GitHub, not patches).
- **Second SPARTA bug, in the diagnostics only:** `fix emit/surf` passes each new particle to
  `compute surf` before its weight is set. `add_particle()` leaves the weight alone, and
  `Particle::pre_weight()` sets it later in the step. With `global weight cell radius` the
  emission tally therefore used whatever weight the memory slot last held: +5% in total, −11% to
  +66% along the arc. The flow itself is unaffected. Upstream master still has this (Dec 2026).
  Fixed for the test with our own patch, which sets the cell's weight before the tally.
- **Verified** with 10,000-step continuations of restart.1520000 (scratch copies, 8 ranks):

  | build | emitted | removed | net (all / SU2 net) |
  |---|---|---|---|
  | installed (no fixes) | 1.32 (tally biased) | 0.079 | 1.24 (tally biased; ≈1.14 true) |
  | temperature fix | 1.15 (tally biased) | 0.066 | 1.08 (biased) |
  | temperature + weight fixes | **1.088 = expected, 0.998–1.004 per stretch** | 0.067 | **1.021** |

  With both fixes, the DSMC T 25 µm outside the arc on the axis stretches was 32, 36 and 45 K,
  against SU2's 31, 35 and 46 K. Near the lip the DSMC gas is colder and thinner (n 0.3–0.7 of
  SU2). It returns less gas to the arc than SU2's own backflow, which makes up the remaining 2%.
  That region has cells ~60× the mean free path.
- **Decided: no custom patches; SPARTA at git commit `dc8edf99` (24 Nov 2026) on every machine.**
  The user was wary of patching SPARTA, and the version comparison settled it (from each
  version's source):
  - **20Jan2025**, Katana's module, can't read our inputs: its custom options are `nrho` / `temp`.
  - **24Sep2025** has the segfault and the 273 K bug.
  - **27Aug2026** has upstream's fixes for both, and places emitted particles ∝ r in axisymmetric
    runs (Jul 2026).
  - **Master** adds a large bug-fix batch of 5 Nov 2026: `fix emit/*`, `compute surf` (emitted
    particles no longer count as impacts), `fix ave/grid`, `ave/surf`, `ave/time`, `adapt_grid`,
    balancing, Cut2d, `surf_collide vanish` (an uninitialized `reaction`) and restart reading.

  A clone pinned to one commit keeps the PC and the cluster identical. The patches are kept,
  unused, in `Archive/patches/` (README there).
- **No SPARTA-side arc diagnostics:** without the weight fix, their emitted and net numbers are
  wrong, and the cause is known. What stays is `sparta/arc_check.py`, from the flow dumps only. It
  compares the DSMC gas 25 µm outside each arc line with SU2 at the same point, and flags DSMC
  much hotter than SU2 on the supersonic lines. On the scratch runs it gives 5.3× on the
  installed 24Sep2025 and 1.001 with the temperature fix (n 0.94).
- **`sample_every`** (`[sparta]`, default 1) is `fix ave/grid`'s Nevery: each dump averages a
  sample every N steps of the last `average_steps`. Set to 10 for the ASDEX case.
- **Cluster setup:** `hpc_env.sh.example` is now a working template for UNSW Katana:
  - modules `gcc/12.2.0`, `mpi/4.1.4`, `python/3.11` (`run_case.sh` needs Python ≥ 3.11 in
    every stage, to read the case file);
  - the venv if there is one;
  - `SPARTA` from `/srv/scratch/$USER/sparta`;
  - `RUNS` on scratch;
  - `OMP_NUM_THREADS=1`;
  - a warning if a solver is missing.

  `run_case.sh` now starts its log with the runs folder, the MPI launcher and the solver paths it
  uses. The README has an "On a cluster (PBS)" section: copy the run folders over (`runs/` isn't
  in git), then `qsub -l … -v CASE=…,STAGES=sparta run_case.sh` from the repo root.
- **`hpc.sh` (2026-12-03):** set up and check each stage on the PC, run the long solves on Katana.
  `push` / `pull` copy run folders over ssh with rsync (pull skips SPARTA restart files and hold
  images unless `--all`), `submit` sends the case file along and runs `qsub run_case.sh` in the
  cluster's repo with `RUNS` set, `status` and `log` look in from the PC, and `check` compares the
  commits on both sides. One ssh login is reused for 10 minutes (ControlMaster). The address and
  paths live in `hpc_remote.sh` (ignored by git). Katana: repo and runs in /srv/scratch/<zID>
  (`SpartU2`, `SpartU2_runs`), SU2 in ~/software/su2, no gmsh module, so meshing stays on the PC.
- **gmsh in the cluster venv (2026-12-08):** `requirements-cluster.txt` adds `gmsh==4.14.0` (the
  PC's version; the pip wheel ships the executable) to the venv, so `su2_setup` and `su2_init` mesh
  on Katana and one job can run `su2_init su2_refine` from scratch. `MESH=keep` stays for a cluster
  without it. The venv is needed anyway: `su2_init` imports numpy (through `su2.mesh`) and
  `su2_refine` numpy and scipy (the README had said the cluster needed no packages). `hpc.sh check`
  now tests numpy, scipy and `gmsh --version` there and prints the PC's gmsh version beside it.
- **Job settings in a file (2026-12-08):** Katana's `qsub` printed its usage and submitted nothing
  for `STAGES="su2_init su2_setup su2_refine"`: `-v` can't carry a value with spaces. `hpc.sh
  submit` now writes the settings to `job.<time>.env` beside the case file on the cluster (a record
  of each submission) and passes only `-v JOB_ENV=<file>`; `run_case.sh` sources it after
  `hpc_env.sh`. `check` now says so plainly when the cluster has no `hpc_env.sh`.
- **Output alignment:** `output_every` no longer has to divide `hold_steps + adapt_steps` and
  `run_steps`. `in.sparta` runs to the next multiple of `output_every` before it starts averaging.
  `in.continue` does the same from whatever step it restarts at (`variable align equal
  ceil(step/N)*N`, `run ${align} upto`), so a continuation can use new output settings.

### 2026-12-01: SU2 for the inserted-nozzle argon case; initialization stage; remap fix; solver settings; SPARTA patch corrected

- **`runs/` no longer tracked:** `.gitignore` ignores the whole folder (everything in it is
  generated by `run_case.sh`); the 209 run files committed earlier were untracked. They remain
  in the git history.
- **Documentation reorganised:** the READMEs now hold only what is needed to set up, run and
  check a simulation. Case measurements, validation results, design reasoning and resolved
  problems moved to [Reference notes](#reference-notes-moved-from-the-readmes-2026-12-01) and
  [Open items](#open-items) below.

- **First attempt, full mesh:** 500k first-order iterations, then MUSCL. A non-physical plug grew
  on the axis past ~8 mm: Mach 10 → 1.2, temperature up to 600 K (twice the 300 K plenum),
  pressure ~2 Pa where a free jet is below 0.05 Pa. The CFL hit its 0.5 floor within ~2000
  iterations of switching MUSCL on.
- **Cold starts diverged** at 10 Pa back pressure with both HLLC and Roe. Cause: from rest the
  adaptive CFL grows 1.2× per iteration and reached its 5000 cap in ~150 iterations, before the
  start-up wave reached the chamber. Fix: cap the CFL (`CFL_MAX=20`), start at 1000 Pa, step the
  back pressure down a decade at a time with `SU2_ITER` per step.
- **Mass flow "not conserved" at 1000 Pa:** the jet entrains the dense chamber gas and drives a
  recirculation of ~1.6e-4 kg/s in through the chamber top and out through its end, ~65× the jet.
  SU2's outlet total is a small difference of two large flows. Converged by the inlet mass flow.
- **Coarse (4×) mesh mass flow is 35% low** (2.50e-6 vs 3.85e-6 kg/s): 10 cells across the tube
  radius under-resolve the wall boundary layer that sets a long capillary's flow. Fine as an
  initial guess only.
- **100 Pa "low-pressure region":** physical. The underexpanded core drops to ~10 Pa before a
  Mach disk at ~5 mm (estimate 0.67 D √(p₀/p_b) = 8.5 mm; the coarse mesh and low mass flow move
  it upstream). The disk moves downstream as 1/√p_b and leaves the domain below ~1 Pa.
- **"1 Pa region" in front of the exit face on the full mesh:** physical: the plume expanding
  sideways around the lip at 40–65° from the axis, 600–1700 m/s.
- **Bug: interpolating the coarse solution onto the fine mesh put capillary gas outside the
  nozzle body** (up to 0.06 kg/m³ where it should be ~1e-7). `su2/remap_restart.py` interpolated
  on a Delaunay triangulation of the bare nodes, whose triangles cross the solid body of an
  inserted nozzle. Fixed: it now interpolates within the old mesh's own cells (mesh.su2 beside
  the old restart), widening the cell search near small-celled regions. `Su2Field` had a weaker
  form of the same flaw (it only tested triangles with all three corners on the boundary); fixed.
  A test with a solid strip between dense gas and vacuum guards both.
- **New stage `su2_init`:** the coarse first-order back-pressure ramp as one command, with
  `[su2] init_coarsen`, `init_back_pres_pa`, `init_cfl_max`, `init_iterations`; each step's
  solution archived. `run_case.sh` gained `MUSCL=` and `SCHEME=` per-run overrides. A test caught
  `mpirun` reading the loop's standard input (it would have swallowed the remaining steps); the
  step list now comes in on file descriptor 3.
- **First order vs second order mass flow:** first order 3.38e-6 kg/s; second order 3.85e-6;
  laminar tube with isothermal wall and entrance loss 3.94e-6; adiabatic (Fanno) 4.11e-6;
  frictionless choked orifice 10.9e-6. First order is an initialization, never a result.
- **HLLC second order:** got past Roe's stall, but 66 places between x = −2.4 mm and the exit
  where pressure rises downstream (up to 20 kPa) inside the small supersonic pocket that forms on
  the axis just before the exit. Roe and first order are smooth there. Later its residual
  oscillated and the CFL pinned at 0.5. Not made the default.
- **Report figure's orange contour cutting back along the axis:** not unconverged. It is the
  raw Kn_GLL contour following SU2's axis density spike (below). The arc ignores rays within 3°
  of the axis and runs smoothly to it.
- **New `[su2]` settings:** `solver` (navier_stokes, euler, sst = k-ω, sa), `scheme`, `limiter`,
  `limiter_freeze_iter`; per-run `LIMITER=` and `LIMITER_ITER=`. Every su2.cfg now writes each
  node's residual to flow.vtu and the non-physical point count to the screen. All four solvers
  were run briefly in SU2 v8.5 to confirm the configs.
- **Found the limiter scaling problem** (Findings, SU2) by reading SU2's source.
- **Limiter test inconclusive:** three coarse second-order restarts (Venkatakrishnan,
  Barth–Jespersen, Barth–Jespersen frozen at 3000) were started side by side, 6 MPI ranks each.
  Open MPI's default core binding put all 18 ranks on the same 6 cores (594% CPU in total), so
  they ran ~1 iteration/s and were stopped after 500–800 iterations. All three spent most of that
  time at the CFL floor, none had non-physical points, and the inlet mass flow was still rising
  (3.24–3.33e-6 kg/s). Needs repeating one at a time, or with `mpirun --bind-to none`.
- **SPARTA crashed on the arc case** (segfault at address 0x4 in `Modify::list_init_fixes`,
  reached from `create_particles`): the local SPARTA had never been patched; the user rebuilt it
  with the repo patch. Checking upstream: SPARTA's developers fixed the same bug on
  30 Sep 2025 (commit 41cc5db "adds missing list_custom_surf_changed allocation and resets
  counter", plus two memory-freeing follow-ups), and the 27Aug2026 release has it; 24Sep2025 has
  none of it. Comparing with that fix showed the repo patch had missed one line: the counter
  reset before the list is filled, so each `custom` emit/surf fix wrote one entry past the end
  of the list (it landed in spare bytes of the allocation, so nothing crashed). Patch corrected
  to match the official fix; `…-fixup.patch` adds the missing line to sources patched earlier.
  Verified by compiling a scratch copy and running arc emission plus a restart.

### 2026-11-27: inserted nozzle, argon background, arc coupling, adaptation cycles (commit 4e3c93b)

- **Adaptation cycles:** `adapt_steps` and `adapt_cycles` after the hold; each block averages the
  particle count over `adapt_window` steps, then `adapt_grid` and a rebalance. One adapt_grid
  refines a cell at most one level, and the particles need time to settle onto new cells.
- **Shared chamber state in `[gas]`:** `back_pres_pa` (SU2 outlet and SPARTA reservoir),
  `background_gas` (`"ar.species"` or mole fractions), `background_temp_K`. Older `[su2]` /
  `[sparta]` keys still read. Argon uses the existing `reservoir` chamber mode; `pump` can't hold
  a foreign gas (nothing replaces what is pumped).
- **`[handoff]` section:** coupling keys moved out of `[sparta]`; threshold renamed
  `breakdown_thresh_kn` (old `kn_breakdown` still read).
- **Inserted nozzle:** `[geometry] noz_diam_mm` (outer diameter) and `noz_depth_mm` (how far it
  sticks out of the backplane). Mesh: chamber block B split at the outer radius (B1, B2) and a
  block C around the body back to the backplane; the exit face, outer wall and backplane are the
  `faceplate` marker. `Su2Field.r_top` now returns the first boundary above the axis.
- **Arc coupling** (`[handoff] coupling = "arc"`, handoff/arc.py): rays from the exit centre, 0–90°,
  each stopped where Kn_GLL reaches `arc_kn_factor` × threshold. SPARTA's box becomes the whole
  chamber; the SU2 region inside the arc, the inside of the nozzle and the body are one closed
  surface (`body.surf`), whose arc lines emit the SU2 state (`fix emit/surf … custom`) and remove
  particles that hit them (`surf_collide vanish`).
  - First margin design (move the arc back by `couple_margin_D`) collapsed the arc onto the exit
    plane near the lip, where the contour is only µm from the exit. Replaced by a Kn factor.
  - Tested on ASDEX_capil_d2: arc from 2.13 mm on the axis to the lip, 181 lines; arc mass flow
    3.875e-6 vs inlet 3.852e-6 kg/s. Against the previous plane setup (plane at −0.67 D inside
    the capillary): smallest mean free path 0.99 vs 0.38 µm, timestep 1.66e-10 vs 6.95e-11 s,
    far fewer finest-level cells.
  - Limitation: the arc meets the exit plane a few µm below the lip, in near-sonic gas
    (n ≈ 2.5e24 m⁻³); those lines set the smallest DSMC cells and the timestep.
- **SPARTA bug found and patched** (Findings, SPARTA). Patch in
  `Archive/patches/sparta-24Sep2025-emit-surf-custom.patch`; the local build and any cluster
  build need it for arc coupling.
- **WSL crashed** during an uncapped SPARTA test that emitted millions of particles per step.
  Since then every exploratory run uses `ulimit -v` and `timeout`.
- **Wall accommodation clarified:** `surf_collide wall diffuse T 1.0` means fully diffuse walls;
  the value is the diffuse fraction, so 0.1 would be 90% specular. The "0.1" remembered from an
  earlier case was the pump fraction (0.12), a different setting.

### 2026-11-26: SPARTA hold, repository cleanup

- **ASDEX_capil_d2 SPARTA:** the 440k-step hold was too short (particles had barely crossed the
  chamber). Continued from restart 440000 to 640000 with images, using a hand-written `in.hold`.
  Caveat noted: restart 440000 was written right after `adapt_grid`, so the grid had been adapted
  to an unfilled chamber.
- **ParaView outputs untracked** (`runs/**/paraview/`, `*.vtu`, `*.pvtu`, `*.pvd`,
  `grid_final.*` ignored; commit df7a5bd). Git history still holds ~670 MB of earlier run
  output; rewriting history was offered but not done.

### 2026-11-25: stuck axis feature in SU2; first-order restart

- **ASDEX_capil_d2 (flat faceplate, 0.1 Pa):** a pressure discontinuity on the axis downstream of
  the exit. At x = 8.16 → 8.31 mm the axis pressure fell 0.44 → 0.0067 Pa across one cell with
  Mach (10.1), temperature (14 K) and velocity (2050 m/s) unchanged: a frozen non-physical state,
  not a slow front. The CFL had sat at 0.5 since before iteration 15k; the front didn't move over
  11k iterations. Upstream of 8 mm the axis matched free-jet (Ashkenas–Sherman) scaling.
- **A first-order restart (`MUSCL_FLOW= NO`) unstuck it** (the region shrank and moved). The
  same second-order failure came back on 2026-12-01.
- **Jet-core cells:** `n_radial_tube` = 40 across the 0.2 mm radius caps the core's radial cell at
  5 µm; a larger `lip_relax_cell_um` only coarsens the block above the lip and leaves a size jump
  across the lip line.

### 2026-11-12 to 2026-11-23: earlier work (from git history and notes)

- 11-12 to 11-18: initial pipeline; SPARTA run sequence, restart files; SU2 CFL settings; SPARTA
  dump images; 2D Kn_GLL breakdown (Boyd); PBS Pro `run_case.sh` and HPC environment template.
- 11-18 to 11-20: breakdown evaluated over the whole SU2 domain, including inside the nozzle;
  mesh-quality report and faster SU2 convergence; chamber background pressure (pump and reservoir
  modes); one structured mesher for any nozzle wall shape (`su2/mesh.py`).
- 11-23 findings on `cd_n2_4kpa_0p125pa` (N₂ nozzle, 0.125 Pa pumped chamber):
  - **SPARTA near-axis "bubbles" are radial-weighting clones**, not the chamber fill: with
    `global weight cell radius` a particle moving to a lighter cell is copied exactly, and in
    collisionless gas the copies stay together. Only more particles or longer averaging help.
  - **A single SPARTA dump's temperature reads low** in sparse or clone-dominated cells
    (compute thermal/grid takes T about each window's own mean velocity). Use the pooled mean
    (`flow_mean` from `sparta/to_paraview.sh`). The chamber was at its 0.125 Pa target.
  - Open from then: DSMC pressure 10–30% below SU2 in that nozzle's diverging section.
  - **ParaView on this WSL machine:** the default software renderer draws cell data in the wrong
    place; `to_paraview.sh` writes per-cell point data (`flow.pvd`) that opens correctly.

---

## Findings worth knowing

### SU2 (v8.5)

- **Cold starts into near vacuum need a capped CFL.** The adaptive CFL multiplies by 1.2 per
  iteration while the residual looks fine; from rest it reaches 5000 in ~150 iterations and the
  start-up transient then diverges. Use `su2_init` (coarse, first order, CFL ≤ 20–100, back
  pressure ramped down).
- **The Venkatakrishnan limiter's threshold has units.** SU2 v8 sets ε² = (K · L)³ with
  K = `VENKAT_LIMITER_COEFF` = 0.05 and L fixed at 1 m in the code, compared with squared
  differences of the primitive variables. In a dimensional SI case spanning 10⁵ to 10⁻³ Pa,
  pressure is limited in the tube but not in the plume (differences below ~0.01 Pa), and density
  is never limited. `VAN_ALBADA_EDGE` has a fixed 1e-6 threshold (same issue, milder);
  `VENKATAKRISHNAN_WANG` scales by each variable's global range (so it barely limits a plume
  eight decades below the plenum). `BARTH_JESPERSEN` has no threshold. Running non-dimensionally
  would also fix the scaling, but SU2 then writes non-dimensional values to flow.vtu, which the
  handoff would have to convert.
- **Axis density spike:** the node row on the axis is denser than its neighbours by a
  discretisation artefact of the axisymmetric treatment: 11–16% above the row two out on the full
  mesh (all schemes and orders, both geometries), 31–42% on the 4× coarse mesh. It makes a false
  Kn_GLL streak along the axis; the arc skips rays within 3° of the axis.
- **Lip-corner wall nodes read 316–327 K** against a 300 K isothermal wall in every solution:
  the corner singularity. Outside the arc (whose state tops out at 285 K).
- **First order is ~14% low on capillary mass flow**; the coarse 4× mesh ~35% low. Judge the
  mass flow only at second order on the full mesh.
- **High back pressure makes outlet mass flow meaningless** (entrainment recirculates through the
  outlet). Converge on the inlet mass flow.
- **`su2_refine` remap must respect solids:** fixed 2026-12-01; restarts made with the earlier
  remap onto an inserted-nozzle mesh carry gas into the region around the body.

### SPARTA (24Sep2025)

- **`fix emit/surf … custom` segfaults in 24Sep2025:** `Modify::list_init_fixes()` writes into
  `list_custom_surf_changed` without allocating it (or resetting its counter). Fixed upstream on
  30 Sep 2025 (so in releases from 27Aug2026, going by the date); for 24Sep2025 use
  `Archive/patches/sparta-24Sep2025-emit-surf-custom.patch` (ours, same change as the official fix), or
  `…-fixup.patch` on a source patched before 2026-12-01. Also, the doc page names the custom
  attributes `nrho` and `temp`; the code wants `density` and `temperature`.
- **`fix emit/surf … custom temperature` is ignored in 24Sep2025** for the thermal speed (both
  the emitted number and the velocities use the mixture's temperature, 273.15 K by default).
  Fixed upstream Dec 2025 (a6d8d5a): use SPARTA from after that (we use commit `dc8edf99`).
- **`compute surf` and `fix emit/surf`:** each emitted particle is tallied as leaving the line
  (negative `nflux`/`mflux`) and each particle removed by `surf_collide vanish` as arriving.
  `mflux_incident` leaves the emitted ones out; in 24Sep2025 `nflux_incident` counts them too
  (fixed in master, Nov 2026). Under cell weighting, emitted particles are tallied with a stale
  weight, in master too (Dec 2026): `compute surf` on an emitting surface reports the wrong
  emission. The flow is unaffected. A fix (ours) is in `Archive/patches/`, unused.
- **SPARTA versions and the arc inputs:** 20Jan2025 names `fix emit/surf`'s custom options
  `nrho` / `temp` (24Sep2025 on: `density` / `temperature`), so the generated inputs don't run
  there.
- **Axisymmetric emission positions:** 24Sep2025 places emitted particles uniformly along each
  line within a cell, not ∝ r. Upstream fixed this in Jul 2026 (5809a27); not ported, as the
  effect is small at our cell sizes.
- **Particle counts scale with cell size under radial weighting:** with `global weight cell
  radius` the weight is r × dx, so small cells hold far more particles than a naive flux
  estimate suggests. setup.py's fnum accounts for it; hand-made test inputs must too.
- **Clones and temperature bias:** see 2026-11-23 above.
- **`surf_collide diffuse T acc`:** acc is the diffuse fraction; 1.0 = fully diffuse.

### Physics of the ASDEX capillary case

- Laminar: Re = 4ṁ/(πDμ) ≈ 1000 in the 0.4 mm tube at 1 bar, so no turbulence model.
- Choked by wall friction; a small supersonic pocket forms on the axis ~2–3 mm before the exit.
- At 0.04 Pa there's no Mach disk in the domain (estimate ~420 mm); the plume is a free jet.
- Kn_GLL = 0.05 is reached ~2.1 mm out on the axis and hugs the lip at the edge.
- Modelling caveats to state in any write-up: D₂ rotation freezes below ~50 K, where SU2's
  γ = 1.4 is no longer right (the arc gas is 30–285 K); SU2's Sutherland fit is within 7.2% of
  the DSMC (VSS) viscosity over 20–400 K; SU2 has only D₂ in the chamber, SPARTA has argon.

---

## Reference notes (moved from the READMEs, 2026-12-01)

Details that used to sit in the READMEs: how things were validated, why the code does what it
does, and measurements from particular cases.

### Validation

- **Capillary mass flow** (`tests/test_capillary_massflow.py`, `lib/capillary.py`): both models
  use an isentropic entrance, laminar friction f = 64/Re with Sutherland viscosity and a choked
  exit; Fanno (adiabatic) chokes at M = 1, isothermal at M = 1/√γ; the optional entrance loss is a
  Hagenbach factor of about 1.25. For the 0.4 mm × 66 mm He capillary at 1 bar:

  | | ṁ (kg/s) | SU2 / model |
  |---|---|---|
  | choked orifice (no friction) | 1.156e-5 | 0.25 |
  | Fanno, fully developed | 3.233e-6 | 0.90 |
  | Fanno + entrance loss | 3.093e-6 | 0.94 |
  | isothermal, fully developed | 3.074e-6 | 0.95 |
  | isothermal + entrance loss | 2.956e-6 | 0.99 |
  | SU2 (`ASDEX_capil_02`) | 2.915e-6 | |

  The test integrates ρu·2πr over 12 sections along the tube from `flow.vtu` (sections agree
  within 2%; the inlet within 1% of SU2's own inlet number), and requires the flow below the
  adiabatic limit and within 5% of the isothermal model with entrance loss.
  `capillary_100um` (a 300-iteration smoke run) and `capillary_400um` (doesn't conserve mass along
  the tube) are not references. For D₂ (0.4 mm, 1 bar): isothermal + entrance loss 3.94e-6, Fanno
  + entrance loss 4.11e-6, SU2 second order 3.85e-6 kg/s.
- **SPARTA reproduces a plane inflow** (`tests/test_inflow.py`, opt-in): hypersonic N₂ at
  2000 m/s and 50 K with density linear in r, in a 2 × 1 cm axisymmetric box. Density within 1–4%
  from r = 1.5 to 8.5 mm, velocity exact, temperature within 1%. The outermost row (r = 9.5 mm) is
  25% low, as expected (`yhi` is an outflow: gas diffuses out and none returns). The axis row
  (r < 1 mm) is 14% high: **not explained**; possible causes are the axisymmetric clone/delete
  weighting or how emitted particles are placed on the innermost face.
- **N₂ CD nozzle, first coupled run** (`cd_n2_4kpa_0p125pa`, 2026-11): 26,000 DSMC steps (a
  25,000-step hold, then adaptation); SPARTA reproduced the SU2 inflow within 1–4% away from the
  axis and the outer boundary, and the plume matched SU2 within 2–13% on the axis over the first
  25 mm. The run peaked at 3.3 M particles, about 220 MB per rank on 18 ranks.
- **Breakdown parameter** (`tests/test_breakdown_gll.py`): exponential, free-jet x⁻² and uniform
  density profiles with known answers, mean-free-path scaling with temperature, the threshold
  search, axis-node extraction; one test on `runs/ASDEX_capil_01`. `tests/plot_test_breakdown_gll.py`
  draws each test (`--su2 FILES`, `--module MODULES`, `--out DIR`, `--case FILE`).

### SU2: meshing

- **Structure:** a geometry provider (`su2/geom/<noz_type>.py`) only describes the wall r(x) and
  its axial sections; `su2/mesh.py` turns any shape into structured blocks, so the chamber options
  work for every geometry. The wall must be single-valued (no skimmers or walls folding back),
  which would need an unstructured mesh.
- **CD nozzle blocks:** converging (`n_axial_conv`, clustered at the throat, `throat_cell_um`);
  optional straight throat (length / `throat_cell_um` cells); diverging in two halves of
  `n_axial_div`/2, clustered at the throat and at the exit (`exit_cell_um`). Curved walls are
  splines through 200 samples, within ~10 nm of the profile.
- **Profile provider:** monotone cubic (PCHIP) through the points; the throat is the narrowest
  point; one section clustered at the exit if the wall narrows all the way or is straight; setup
  warns if `throat_diam_mm` differs from the narrowest diameter by more than 1%. A CAD wall can be
  exported or sampled (gmsh's OpenCASCADE reader) into such a table.
- **Why the thin-cell keys exist** (N₂ nozzle, 0.125 Pa): by default 1 µm rows continued through
  the chamber as cells millimetres long, along the lip line and up the faceplate. At that
  pressure ν ~ 10 m²/s, so SU2 hardly updates them: they froze as a pressure ridge or a trough at
  the initial pressure and the run couldn't settle. On its 39,800-cell mesh, `exit_cell_um = 10`
  and `lip_relax_x = [0.02, 0.1, 0.3, 1.0]`, `lip_relax_cell_um = [1, 10, 50, 100]` took the
  worst aspect ratio from 4341 (faceplate top) to 784, removed the ~3000 aspect ratio along the
  lip line, left no size jump above 1.5 and kept angles within 52–128°. Starting the relaxation at
  half the chamber left a frozen band upstream of it; a 50 µm exit cell brings back a 1.8× jump
  mid-way along the diverging section (the two diverging blocks meet at x ≈ −18 mm, where a
  1.69 jump was found before `exit_cell_um`).
- **Coarse levels:** 2× and 4× work for the N₂ nozzle (22,700 and 5,680 cells against 90,800);
  at 8× the nozzle has 5 radial cells and a 26× size jump at the lip. Starting the N₂ nozzle's
  half-resolution mesh from the quarter-mesh solution began at `rms[Rho]` −6.2 with the CFL
  climbing; a cold start sat at −4.9 with the CFL at its 0.5 floor.
- gmsh numbers nodes differently for each mesh, so a restart never fits another mesh as is
  (hence `su2_refine` / `remap_restart.py`).

### SU2: convergence and solver

- **`CONV_FIELD`** must be SU2's name, `RMS_DENSITY`; CSV header names (`rms[Rho]`) are ignored
  ("Ignoring Convergence Field(s)") and SU2 runs every iteration. With
  `REF_DIMENSIONALIZATION= DIMENSIONAL` the residual is in SI units, so −12 isn't a relative drop:
  a low-pressure case reaches it early, a dense one may never.
- **Stalled near-wall layer** (N₂ nozzle, cold start at 0.1 Pa): cells next to the diverging wall
  stayed at the initial pressure while the core beside them was at tens of Pa; their viscous
  local timestep Δt ≈ ρΔy²/μ ≈ 1e-13 s for 1 µm cells at 0.1 Pa (`Min DT` 1e-14–1e-13). The layer
  thinned from 20 to 13 µm over 6000 iterations. The ramp in `su2_init` (starting at 1000 Pa)
  replaces the proposed "higher initial pressure" option.
- **Core still changing:** in the N₂ nozzle the axis pressure at x = −10 mm was still rising 30%
  after 15,000 iterations; a steady inlet mass flow alone isn't convergence.
- SU2's screen output in `su2.log` is block-buffered when not on a terminal; `history.csv` is
  written every iteration.
- **`euler`:** slip walls can't give a capillary's mass flow (the frictionless choked flow is
  2.8× the real one for the 0.4 mm D₂ tube). **RANS** (`sst`, `sa`) uses freestream turbulence
  intensity 5% and eddy/laminar viscosity ratio 10.
- **Back pressure:** SU2 can't take 0; most of the outlet flow is supersonic, so the value
  matters little to the jet, but the chamber region does depend on it.

### SU2: gas model

Sutherland fits to the DSMC (VSS) viscosity (SU2's compressible solver allows only Sutherland or
constant viscosity, not the VSS power law):

| Gas | γ | Fit |
|---|---|---|
| `he`, `ar` | 5/3 | anchored at 273 K: within 6% at 250–400 K, 16% low at 100 K, up to 60% low at 20 K |
| `d2` | 1.4 | minimax over 20–400 K: within 7.2% (anchoring at room temperature, S = 57 K, would be 51% low at 20 K) |
| `n2` | 1.4 | minimax over 50–400 K: within 4.7% (below ~50 K an N₂ expansion condenses anyway) |

D₂'s γ = 1.4 assumes active rotation; below ~50 K rotation freezes and γ rises towards 5/3.

### Handoff: breakdown criteria

- `breakdown_2d` takes gradients on the SU2 mesh itself (the exact gradient of the linear
  interpolant on each triangle, area-averaged to the nodes), with triangles outside the mesh
  masked so nothing is differentiated across a wall; planes inside the nozzle run to the wall;
  dividing the speed gradient by max(V, a) keeps it finite in still gas.
- Every plume plane has some broken-down gas (lip, jet edge, background), so a plane maximum
  would always fail; the plane criterion is instead the share of the mass flow over the
  threshold (`mass_fraction`, 0.5 after Bi et al.).
- **N₂ CD nozzle (13 mm exit), threshold 0.01:** Kn_GLL ~1e-3 on the axis (continuum well past
  100 mm), but beyond r ≈ 2.9 mm the nozzle's boundary layer is hot and thin (100–200 K,
  n ~ 1e21 m⁻³, λ 0.25–0.7 mm) with Kn 0.1–0.5; 42% of the mass flow is over the threshold at
  10 D, ~20–25% even at 0.05, from the exit plane on. With `breakdown_2d` and `"auto"` there is no
  continuum plane: the outer jet would need DSMC from inside the nozzle.
- **He capillary (0.4 mm, 1 bar):** axis breakdown at ~4.7 D, so `x_couple_D = 4` was used.
- Past breakdown the SU2 jet collapses to background density within a few more diameters (a real
  free jet stays denser), so the SPARTA grid sized from SU2 is only a first guess downstream; the
  hold and adaptation correct it.

### SPARTA

- **Plane inflow:** `sparta/inflow.py` samples SU2 at the node radii of the nearest node column
  plus 200 uniform points (keeps the plume edge's resolution); trot = tvib = T (SU2 assumes
  equilibrium). `fix emit/face/file` interpolates to each face midpoint and emits the one-sided
  Maxwellian flux; slow or still gas on the plane still emits n·c̄/4, so the emitted flow exceeds
  SU2's net flow and the excess leaves through `xlo` again. In the N₂ case the 0.1 Pa background
  over the 0.6 m plane emitted ~1.5e-4 kg/s, twice the jet.
- **Plane inside the nozzle:** `nozzle.surf` is the nozzle body from the SU2 outline, extended
  past the box and clipped by `read_surf … clip`; cells inside get no refinement or particles; the
  inflow table ends at the wall. A plane at the throat sets the finest cells and a timestep of
  order 1e-10 s, with millions of steps to cross the chamber.
- **Grid cell IDs:** SPARTA's default build uses 32-bit IDs and `read_grid` parses them with
  `atoi`, so setup stays within 31 bits; each 2×2 level costs 3 bits, so a 200×100 base grid
  (15 bits) allows 6 levels. With 6 levels already used, adaptation mainly coarsens empty
  background and refines coarse cells the plume filled.
- **fnum:** with `global weight cell radius` a particle's weight is fnum·r·Δx, so particles per
  cell = 2π·n·Δr/fnum, independent of radius, and fnum has units 1/m² (~1e16 even in a small box;
  1e9 would ask for ~1e11 particles). Setup picks fnum so 90% of refined cells hold at least
  `ppc_target`, then raises it to keep under `max_particles`. Background cells at 0.1 Pa hold
  ≪ 1 particle. The memory estimate assumes the DSMC density matches SU2's; if SU2's chamber
  hadn't filled, the real count is higher. Under WSL a `memory=` limit in `.wslconfig` keeps an
  oversized run from taking Windows down.
- **Weights under adaptation (known problem):** a cell's weight is its centre radius × axial
  width; SPARTA recomputes it for new cells but leaves their particles, so merging four cells
  doubles the molecules each particle stands for. In the N₂ run, 319,000 merged cells raised the
  downstream mass flow by ~40% and the axis density at 40–60 mm to 1.7–1.8× SU2, flowing out over
  a box transit or more. Proposed fix: `global weight cell radius/only` with fnum rescaled in
  `setup.py`.
- **Pumped walls** (Bi et al.'s OpenFOAM model): at steady state f·(n c̄/4)·A = Ṅ with
  A = πR² + 2πR(x_hi − x_lo), so p = 4ṄkT/(f c̄ A). For the 4 kPa N₂ nozzle (Ṅ ≈ 2.4e19 /s,
  12 × 6 cm chamber), 0.125 Pa needs f ≈ 0.12, Bi et al.'s value. Filling that chamber through the
  pump alone takes ~1.7 ms (~10⁶ steps), hence `fill`. The grid is sized for the SU2 density plus
  the background.
- **Continuations:** the restart holds grid, particles, species, mixtures, global settings and the
  step; `in.continue` redefines the rest, works with a different rank count (`balance rcb cell`),
  restarts the averages (it runs without averaging up to the first multiple of `output_every` at
  or after the restart, since 2026-12-02, so the output settings can change), and takes one step
  before defining the dump (SPARTA dumps on a run's first step when it falls on the interval,
  which would overwrite the last dump with an empty average). Restart files are binary: same kind
  of machine only.
- **Images:** PPM because this SPARTA build has no JPEG/PNG library (~4 MB each); in 2D the box is
  1 m deep in z and `dump image` scales to that, so setup computes a `zoom`; density images are
  log10 n per cell, averaged over `image_avg_steps`, white to navy over `image_log_range`
  (default the five decades below the SU2 maximum); images stop before adaptation (new cells would
  be blank until the next average).
- **ParaView arrays and the pooled mean:** `flow_columns.txt` maps `f_avg[1..6]` to number density,
  mass density, axial, radial velocity, temperature and azimuthal velocity, plus `g_su2_nrho` and
  `g_lambda` (0 in cells adapt_grid made); `to_paraview.sh` adds pressure (n k T) and Mach number
  (γ = (5 + rot dof)/(3 + rot dof), translational T, mole-fraction weighted with a background).
  `flow_mean` pools the dumps as one window (densities plain means, velocities mass-weighted, T
  about the pooled velocity); a plain average reads low: 288 vs 296 K in the N₂ chamber and 138 vs
  262 K on the axis downstream. Dumps from before `f_avg[6]` existed take the azimuthal spread
  equal to the radial one. Single dumps have cells seeing copies of one particle (T ≈ 0, Mach up
  to 1e5). The nozzle outline extends a little past the box (SPARTA clips it when reading).
- **ParaView on this WSL machine** (ParaView 6.0.1, Mesa 26): the software renderer (llvmpipe)
  draws cell data in the wrong place, hence the per-cell point data in `flow.pvd`.
  `GALLIUM_DRIVER=d3d12` works for `pvpython`/`pvbatch` but the GUI aborts (`LLVM ERROR … registered
  more than once` from Intel's `libigc.so`; preloading it leads to GL_OUT_OF_MEMORY); softpipe,
  128-bit llvmpipe vectors and older GL versions don't help. Windows ParaView draws both files.

## Open items

- **Second-order SU2 for the argon case** (see Current status).
- **Arc near the lip:** DSMC just outside the arc is thinner than SU2 (n 0.3–0.7) and returns
  less gas, so the net inflow is 2% high. Cells there are ~60× the mean free path.
- **Particle weights under grid adaptation** (`global weight cell radius/only`; see SPARTA notes).
- **Axis row of the SPARTA plane inflow 14% high**, unexplained.
- **DSMC pressure 10–30% below SU2** in the N₂ nozzle's diverging section (x = −34 to −18 mm),
  not investigated.
- **Jets partly rarefied at the exit:** the N₂ nozzle's outer boundary layer is already
  transitional at the exit plane; coupling from inside the nozzle would be needed.
- **SU2 domain only where NS is valid** (proposed 2026-12-01).
- 3D, or geometries that are not axisymmetric.

## Working conventions

- `runs/` is not in git: keep anything worth sharing from a run (figures, numbers) in `docs/`.
- Run SU2 through `run_case.sh` (it archives every previous solution to `su2*/archive/<n>/` and
  keeps su2.log); use `.venv/bin/python` for the tests (`python -m pytest -q`).
- The user wants commands explained with brief notes on the syntax, to learn the tooling.
- Exploratory SPARTA/SU2 runs on the workstation: cap memory and time (`ulimit -v`, `timeout`).
- Several `mpirun` jobs at once: add `--bind-to none` (or run them one at a time). Open MPI binds
  each job's ranks to cores starting from core 0, so concurrent jobs share the same cores.
- Don't edit `run_case.sh` while a run started from it is still going (bash reads the script as
  it runs).

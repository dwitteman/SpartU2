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

## Current status (2026-12-02; N₂ nozzle 2026-12-14; ASDEX SU2 second order 2026-12-10)

**Also in progress (2026-12-08): the N₂ CD nozzle of Bi et al.** (`examples/cd_n2_4kpa_0p125pa.toml`).
SU2 second order converged on the fine mesh. The handoff runs along an arc inside the diverging
section, and the first full SPARTA run finished on Katana. The plume has the right form, but
SPARTA carries 47% more mass than SU2 (the arc crossing is subsonic), and the chamber sits at
0.18 Pa instead of 0.125 (that excess mass, plus a pumped-area bug). Since then (same day) the
pumped area is fixed and the case couples through a supersonic plane just past the throat
(Kn_GLL = 0.01, after Bi et al.). **That run is done (2026-12-14): mass flow within 2% of SU2,
chamber 0.12 Pa, peak u and min T match Bi et al.; Pitot comparison still to redo** (log 2026-12-14).

**Case in progress:** `examples/ASDEX_Cap_D2_Ar.toml` (runs/ASDEX_cap_D2_Ar). D₂ from a 1 bar
plenum through a 0.4 mm × 66 mm capillary whose body (4 mm outer diameter) sticks 30 mm into a
10 × 5 cm chamber held at 0.04 Pa of argon. Handoff along an arc (the Kn_GLL = 0.05 contour);
SPARTA chamber as an argon reservoir.

**Where it stands:**
- **SU2 first order** (Roe, no MUSCL) converges cleanly on the full mesh, but its mass flow is
  14% low (3.38e-6 kg/s): numerical viscosity in a tube 165 diameters long. Not publishable.
- **SU2 second order** (2026-12-10): Roe with MUSCL converged by the inlet mass flow on Katana,
  3.856e-6 kg/s (flat to 5 figures from ~400,000 iterations), even though its CFL sat at the 0.5
  floor from iteration 107. The near field the handoff uses had stopped changing. rms[Rho] stays
  at −8.65 because of ~10 nodes at the inlet/wall corner (log 2026-12-10); a restart with the
  limiter frozen after 1000 iterations cleared it (rms[Rho] −10.19) and let the CFL rise to its
  cap (log 2026-12-10, result). Earlier
  (2026-12-01), HLLC reached the same mass flow but left a train of numerical shocklets just
  upstream of the exit and ended with its CFL pinned too; a handoff from it passed every check
  (arc mass flow 3.866e-6 vs inlet 3.855e-6 kg/s).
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
1. Get a converged second-order solution. Done by the inlet mass flow (Roe, 2026-12-10). For a
   clean residual: Venkatakrishnan frozen after 1000 iterations (`LIMITER_ITER=1000`, running
   2026-12-10); if that doesn't clear the inlet corner, Barth–Jespersen frozen the same way.
2. Restrict the SU2 domain to where Navier–Stokes is valid (the arc reaches ~2.1 mm on the axis
   and ~0.56 mm in radius) instead of the full 130 × 50 mm near-vacuum chamber; SPARTA keeps the
   whole chamber. Removes the region where the second-order runs go non-physical, is physically
   defensible, and makes a mesh study affordable.
3. Verification for publication: residuals down several orders with inlet = outlet mass flow;
   three mesh levels with a grid-convergence index on the inlet mass flow, the arc mass flow and
   centreline densities; domain-size independence of the arc state; comparison with the laminar
   isothermal-tube mass flow (`lib/capillary.py`) and with free-jet centreline scaling; the
   known artefacts (axis density row, lip-corner wall temperature) shown to shrink with the mesh.

**Uncommitted at the time of writing (2026-12-11):** `Analysis/` (composite field, divergence,
ParaView views, figures) and this file's 2026-12-11 entry.

---

## Log

### 2026-12-30: wall_temp_K moved to [gas]

- `wall_temp_K` now lives in `[gas]`, since SU2 and SPARTA share it (`lib/common.py`, `wall_temp`).
  Before, only `[su2] wall_temp_K` was read, so the 293.15 K in `[gas]` of the two N₂ Bi et al. cases
  was ignored and they ran at 300.15 K. `[su2]` still works for older case files; different values in
  the two sections stop the setup. All case files were moved with the value they really used.

### 2026-12-30: arc inside an inserted capillary (0.1 bar)

- `sparta_setup` stopped on `examples/ASDEX_cap_0p1_bar.toml`: the arc runs from −0.040 mm on the
  axis to the capillary wall at −0.694 mm, and `arc_body` refused that with an inserted body. Now
  supported: the outline goes round the body (R_o) and back up the bore wall, and the box starts at
  the backplane. An arc reaching back past the backplane is still refused.
- Short local SPARTA test (the PC's build: SPARTA master `57dfb09b`, June 2026, which prints
  "24 Sep 2025"; it uses the arc's temperatures but lacks the Nov 2026 emission, vanish and cut-cell
  fixes in `dc8edf99`, so repeat the mass-flow numbers on the cluster; 4 ranks, `ppc_target` 30, 20k hold + 10k adaptation
  + 30k averaged steps, ~74k particles): runs through, no gas inside the solid. Next to the arc
  DSMC/SU2 n is 0.90–0.99 and u_n 1.14–1.54.
- **SPARTA carries ~10–15% more mass than SU2** (through the bore just before the exit 1.15x; closed
  box around the exit 1.08–1.12x per dump). 99% of the flow crosses the arc subsonically. The N₂ nozzle's
  subsonic arc gave +47%.

### 2026-12-30: convergence check in the handoff

- New `handoff/convergence.py`, called by `handoff/handoff.py` before it writes anything; a failure
  stops the handoff (`--force` / `FORCE=1` overrides, `--check` only checks). The mass-flow functions
  moved from `Analysis/massflow.py` to `lib/massflow.py`.
- Limits set from existing solutions (mass flow against the inlet; residual = sum of |mass
  residual| upstream of the coupling surface over the inlet flow):

  | Solution | bore, worst | coupling surface | past exit, worst judged | residual | result |
  |---|---|---|---|---|---|
  | 1 bar, 2nd order | +0.46% | +0.84% | +3.5% | 7e-12 | pass |
  | 0.6 bar, 2nd order | +0.47% | +0.84% | +2.2% | 2e-8 | pass |
  | 0.1 bar, 2nd order (arc inside the capillary) | +0.40% | +0.49% | – | 2e-7 | pass |
  | 1 bar, 2nd order, stalled at CFL 0.5 (`archive/2`) | +0.47% | +0.85% | +5.7% | 8e-4 | fail |
  | N₂ 4225 Pa, 2nd order, limiter not frozen | +0.72% | +0.74% | – | 5e-3 | fail |
  | 1 bar, 1st order | +7.8% | +4.9% | +23% | 5e-11 | fail |
  | 0.6 bar, 1st order | +6.8% | +7.3% | +16% | 2e-10 | fail |
  | 0.5 bar, 1st order | +6.3% | +6.8% | +22% | 2e-10 | fail |
  | 0.1 bar, 1st order | +1.9% | +2.4% | – | 6e-4 | fail |
  | N₂ 4225 Pa, 1st order | −1.2% | −2.0% | – | 4e-10 | fail |

- `Analysis/massflow.py` counts the chamber gas beside an inserted body in its x < 0 planes, so its
  numbers there (+1.8% at −0.1 mm in the 12-14 table) are not the bore alone (+0.46%).
- 0.1 bar passes, but `report.txt` flags its arc: 99% of the flow crosses it subsonically and SPARTA
  would emit 5.4x the net flow.

### 2026-12-14: new SU2 defaults from the convergence tests

- `su2/setup.py`: `limiter_freeze_iter` default 999999 → **1000**; CFL cap 5000 → **1000**;
  `LINSOL_ITER`/`LINSOL_RESIDUAL` on screen and `LINSOL` in history; `OUTPUT_WRT_FREQ` 500 → 2000.
  Test updated (`tests/test_su2_config.py`); 171 pass.
- Case files (ASDEX ×2, both N₂ nozzles, dual_cap): `iterations` 500000 → 30000,
  `limiter_freeze_iter = 1000` set explicitly. `dual_cap.toml` was already unparseable
  (`noz_file =` with no value), unchanged otherwise.
- Docs: second-order restart is now `MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000 SU2_ITER=15000`
  everywhere; convergence one-liner prints the header row (the screen columns moved);
  mass-balance and subsonic-crossing notes in `su2/README.md` and `handoff/README.md`.
- Existing `su2.cfg` files keep their old settings until those values are passed again.

### 2026-12-14: N₂ nozzle 4225 Pa, plane-coupled SPARTA run reviewed; Analysis/massflow.py

Case: `examples/cd_n2_4kpa_0p125pa.toml`, the plane-coupled run set up on 12-08 (plane at
−35.27 mm, `ppc_target = 80`, fnum 2.24e16, pump fraction 0.106), run on Katana (32 ranks,
SPARTA `dc8edf99`): 800k-step hold, adaptation, then 1.99M averaged steps in 7.6 h, 4.2M
particles; pulled to `runs/cd_n2_4kpa_0p125pa/sparta`. Mean from step 880,000
(`MEAN_FROM=880000 bash sparta/to_paraview.sh runs/cd_n2_4kpa_0p125pa/sparta`), then
`composite.py`, `divergence.py`, `plots.py` (system python3: the venv has no vtk).

- **Mass flow fixed.** N₂ through spheres about the exit: 1.011e-6 (10 mm), 1.014e-6 (20 mm),
  1.020e-6 kg/s (40 mm), against SU2's inlet 0.996e-6: +1.5–2.4%, where the arc run gave +47%.
- **Chamber pressure on target:** 0.117 Pa at r > 45 mm, 0.122 Pa at x > 100 mm and r > 30 mm,
  0.121 Pa at x = 20–80 mm, r ≥ 40 mm (target 0.125; the arc run had 0.18–0.19).
- **Centreline.** At the coupling plane DSMC and SU2 agree (n 3.20 vs 3.28e23, M 1.58 vs 1.55).
  Both expand to M ≈ 2.3, u ≈ 580 m/s, T ≈ 152 K at x ≈ −32 mm, then slow down in the long
  diverging section (the viscous layer fills it). SU2 goes subsonic on the axis from ~−22 mm
  (M 0.73 at −10 mm) and leaves the nozzle at M 0.93, n 1.13e21. DSMC stays near sonic (min M
  0.89) and leaves at M 1.33, n 6.2e20 (0.55× SU2), reaching M 2.0, u 495 m/s at x ≈ 8 mm before
  decaying to the chamber. So the open item "DSMC pressure 10–30% below SU2 in the diverging
  section" is real and is rarefaction: continuum NS over-predicts the slowdown there, which is
  why the coupling has to sit at the throat.
- **Against Bi et al.:** peak u 592 m/s (theirs ~590), min T 143 K (~140), peak Mach 2.39
  (~2.6). The Pitot comparison (Fig. 14) is still to redo: the 12-08 `pitot.py` was scratch only.
- **Divergence** (composite): mass-flux HWHM far-field angle 27.1° (SU2 alone 29.7°); 90% of
  the flow within 61–69° of the axis.
- **Pitot comparison redone with a kept script, `Analysis/pitot.py`.** Bi et al. Eqs. 4–9 as
  printed (Sec. 4.2; Eq. 5 is log10 and continuous at Re_p = 7.26). Their subsonic Eq. 10 needs
  Sreekanth's (1968) Cp(Re, S), which we don't have; the free-molecular orifice-probe limit is
  used instead where Kn_p ≥ 1 (the chamber, Kn_p ~ 15; probe wall 300 K). Eq. 10 prints
  "+ p_pitot"; taken as + static p (the usual Cp definition). Axis, against the 12-08 by-eye
  values of their DSMC (`analysis/bi2023_fig14_byeye.csv`):

  | x (mm) | 0 | 10 | 20 | 30 | 60 | 80 |
  |---|---|---|---|---|---|---|
  | ours P* (Pa) | 6.8 | 2.8 | 1.23 | 0.50 | 0.225 | 0.167 |
  | Bi DSMC | 13 | 2.6 | 1.5 | 0.75 | 0.33 | 0.22 |

  Agreement at 10–20 mm (supersonic); at 30 mm, just past M = 1, 0.66×. Low at the exit (the jet is narrower than the 3 mm probe,
  and our exit Mach is lower) and ~0.7× in the subsonic far field, where the probe correction
  dominates (P*/P_ideal 1.2–1.5) and ours is not theirs. The two corrections differ across M = 1,
  so the curves step there (×2–2.6 supersonic vs ×1.2–1.5 subsonic). Next: digitize Fig. 14
  (experiment and their DSMC, axis and X = 0–80 mm radial lines) and pass it with `--ref`;
  Sreekanth's paper would settle the subsonic correction.
- **New `Analysis/massflow.py`:** SU2 mass flow through x = const control volumes (plane plus
  the outlet upstream of it) against the inlet; needs only the SU2 solution. Results for both
  cases are in the next entry.

### 2026-12-14: SU2 mass imbalance is the axisymmetric discretization, not convergence; CFL 1000

- **CFL cap 1000 with the limiter frozen** works (details under 2026-12-10): the solution stops
  changing by ~10,000 iterations instead of 100,000+. Use `LIMITER_ITER=1000 CFL_MAX=1000` for
  second-order restarts.
- **Where the 7% extra mass appears (ASDEX, second order, new `su2/flow.vtu`).** Control volumes
  from the inlet to x = const, flux through the plane plus out through the outlet's top edge
  upstream of it (scratch script, linear interpolation of ρu, ρv):

  | x (mm) | −60 | −30 | −10 | −0.1 | +0.5 | 1 | 2 | 5 | 10 | 20 | 30 | 50–100 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|
  | vs inlet | +0.2% | +0.3 | +0.6 | +1.8 | +3.2 | +3.7 | +4.1 | +4.6 | +5.2 | +6.5 | +7.3 | +7.3 |

  The integral over the outlet reproduces SU2's MARKER_ANALYZE value (4.1299e-6 vs 4.1298e-6),
  so it is not a measurement error. The mass is made at the exit and in the expanding jet out to
  ~30 mm; beyond that it is conserved. At the arc (~1–2 mm) the jet already carries ~3–4% more
  than the inlet.
- **First order is much worse:** `archive/1` (Roe first order, rms[Rho] −10.45, "converged")
  has a 35% imbalance, and the flow grows 7.7% *inside the capillary* (3.366 → 3.626e-6 along
  the tube, node columns) against 0.4% at second order.
- **Cause: SU2's axisymmetric formulation.** `flow_sources.cpp` adds the axisymmetric terms as
  a source, yinv·Volume·ρv, to planar finite-volume fluxes. That conserves the planar integral,
  not ∫ρu·2πr dr; the numerical dissipation in the planar flux has no r-weighted counterpart.
  So the error scales with numerical dissipation (first order ≫ second order) and should
  shrink with mesh refinement. Mass balance is a discretization-error measure here (use it in
  the mesh study), not a convergence test.
- **N₂ nozzle 4225 Pa (`runs/cd_n2_4kpa_0p125pa/su2`):** SU2 log net −3.18e-7 on 9.98e-7 (32%).
  Same check, plane only (x < 0 up to the nozzle wall): +0.6% at the throat and +0.66% at the
  coupling plane (−35.27 mm), +2% at −10, +3.9% at −1 mm, +11% at 20 mm. The plane handoff is
  upstream of the gain.
- **N₂ nozzle 1 bar into vacuum (`runs/cd_n2_1bar_vac/su2_coarse4`):** the ramp finished at
  0.001 Pa (first order, SST, coarse 4×, rms[Rho] −9.24); inlet 3.69e-5, outlet −6.77e-5 kg/s
  (84% imbalance, first order on a coarse mesh). Not yet refined to the full mesh.

### 2026-12-11: ASDEX DSMC 3M-step run reviewed; Analysis scripts (composite, divergence, ParaView views)

Run: `runs/ASDEX_cap_D2_Ar/sparta`, `ppc_target = 80`, fnum 1.9e16, 1M-step hold, 2M averaged
steps (99 dumps, 1.08M to 3.04M), 2.25 h on 64 ranks on Katana.

- **D2 "hot spot" at the lip is the coupling, not a fault.** The Kn_GLL = 0.05 arc runs from
  2.1 mm downstream on the axis to within microns of the lip, so DSMC starts at near-exit
  conditions there (n 2.5e24, T 285 K). Per unit area the lip end of the arc emits about 18× the
  axis end, and the lines within ~0.2 mm of the lip inject a quarter of the D2. In a SPARTA-only
  view the core inside the arc is blank, so the lip looks like the brightest source. The DSMC/SU2
  density ratio over the 11,439 cells with SU2 n > 1e22 is 0.86 / 0.98 / 1.02 (5th/50th/95th
  percentile), largest 1.35 in one lip cell.
- **Statistics:** the run is stationary (first and second halves of the average agree to ~1%).
  The standard error of the 99-dump mean of n_D2 is 0.2–0.4% to x = 20 mm and 1.8% at 40 mm on
  the axis. T_D2 is far noisier near the axis (8–12% at 20 mm, 18% at 40 mm, 29% at 70 mm):
  sparse 650 µm base cells (~30 independent samples per dump at 40 mm), radial-weighting clones,
  and a heavy tail (a single slow chamber D2 in an 8 K, 2000 m/s beam adds hundreds of K).
  Halving the noise takes 4× the steps; continue from the restart (`STAGES=sparta_restart
  TARGET=...`) and pool with `MEAN_FROM=1080000`.
- **Analysis scripts** (`Analysis/`, see its README): `composite.py` samples SU2 inside the arc
  (and in the capillary) and the SPARTA mean outside onto one stretched rectilinear grid
  (`analysis/composite.vtr`, 927 × 438 points, 5–200 µm); `divergence.py` takes mass flux through
  spheres about the exit and radial-profile widths; `plots.py` draws them; `under_over_lay.py`
  writes a ParaView state (SU2 above the axis, DSMC below, or the composite; whole-chamber and
  near-field views) and opens it with `paraview --state`.
  - `vtkProbeFilter` misses points on the SPARTA mean: its point-based cell search can't walk
    between cells that have separate corners (as `flow_mean` has), and a cell-locator strategy
    did worse. The SPARTA cells are axis-aligned rectangles with one value each, so
    `composite.py` rasterizes them instead (exact, 1.5 s). SU2 is still probed.
  - ParaView log colour maps need `MapControlPointsToLogSpace()` after the range is set, and
    `ColorBy` resets the range, so set it last.
  - The scripts work for any gas and coupling: species from `in.sparta`, so He gets γ = 5/3.
    Per-species columns are used only with several species. The DSMC region is the SPARTA box less
    its `read_surf` outline; the interface is the arc's type-2 lines or the xlo inflow plane; walls
    come from the SU2 wall markers. Field names are gas-neutral (`n_jet`, `T_jet`, ...). Checked on
    this run and on `runs/Archive/cd_n2_4kpa_0p125pa` (N₂, one species, plane coupling, pump chamber).
    With one species, density widths are taken above the chamber fill density (`--baseline auto`).
    In that N₂ run, the jet at 40–70 mm is barely above the 0.125 Pa fill and the far field is
    noisy, so its density widths there mean little. The spheres carry 0.97–0.98 of the inlet flow.
- **Divergence (composite):** half-angles holding 50 / 90 / 95% of the D2 mass flow are 36–37° /
  62–65° / 71–73° for R = 5–40 mm, peaking factor κ = 1.5–1.6; mass-flux HWHM grows at 28.6°
  (virtual origin x = −0.6 mm). SU2 alone is narrower (48–54° for 90%) and its far plume is wrong:
  continuum shock structure, with the axis velocity falling from 2050 to 1200 m/s past x = 10 mm
  where the DSMC beam keeps going.
- **Mass flow through the spheres is 1.033–1.038× the SU2 inlet flow**, against 1.009–1.017
  for SU2 alone: the one-sided arc emission adds about 3.5% net D2 (see the lip item in Open items).

### 2026-12-10: ASDEX capillary second order converged by mass flow; inlet-corner residual; command reference

Case: `examples/ASDEX_Cap_D2_Ar.toml`, full mesh, run on Katana (SU2 8.6.0, 64 ranks,
0.0087 s per iteration) through `hpc.sh`.

- **First order (`su2_refine`, `archive/1/`):** 300,000 iterations, Roe, CFL ≤ 100 (at its cap
  throughout). rms[Rho] −10.45, inlet mass flow 3.3764e-6 kg/s and flat. Converged; 14% low, as
  expected of first order.
- **Second order (`su2_restart MUSCL=YES CFL_MAX=100`):** Roe, Venkatakrishnan limiter not frozen.
  The CFL fell to its 0.5 floor at iteration 107 and never left it. The inlet mass flow still
  converged: up from 3.376e-6 to a peak of 3.8667e-6 kg/s at ~140,000 iterations, then down to
  **3.8564e-6**, flat to 5 figures from ~400,000 (stopped at ~470,000, about 70 minutes). That
  matches the HLLC run and the earlier second-order Roe run (3.85–3.855e-6) and is 2% below the
  laminar isothermal-tube estimate (3.94e-6). No non-physical points; no temperature above
  300.8 K away from the lip corner. On the axis at x = 1 and 2 mm (inside the arc): Mach 4.82 and
  6.70, T 54.5 and 30.8 K, the same at 114,500 and 468,900 iterations. So the CFL floor slows
  Roe second order but doesn't stop it: given ~400,000 iterations it reaches the answer.
- **rms[Rho] stuck at −8.65 from ~265,000 iterations, by one corner.** `Residual_Density` in
  `flow.vtu`: 97% of the sum of squares is in 10 nodes where the inlet plane meets the capillary
  wall (x = −66 to −65.7 mm, r = 0.18–0.19 mm; |res| up to 3.3e-7 against ≤ 7.5e-9 anywhere
  else). Without that corner the rms would be −9.51. First order has nothing there (1e-17), so
  it comes from the second-order reconstruction. Suspected cause: the Venkatakrishnan limiter
  switching on and off at the corner, where the velocity drops from its inlet value to zero at the
  wall across a few cells at 96 kPa and the limiter's absolute SI threshold is far below the local
  differences (Findings, SU2). Probably also what holds the CFL at its floor. Test running:
  `su2_restart MUSCL=YES LIMITER_ITER=1000 CFL_MAX=100 SU2_ITER=100000` (limiter frozen after 1000
  iterations of the restart).
- **Result: freezing the limiter unpinned the CFL** (`su2/`, finished 2026-12-10, read 2026-12-14).
  The CFL sat at 0.5 until the limiter froze at iteration 1000, then went to its 100 cap by 1500 and
  stayed there; rms[Rho] −8.55 → −9.57 within 500 iterations, −10.19 at 100,000 (the unfrozen run
  ended at −8.62 after 527,771). Inlet mass flow 3.8573e-6 kg/s (+0.02%). So limiter chatter held
  the CFL at its floor, and the CFL cap (100) is now the limit. But inlet and outlet still don't
  balance: outlet −4.1456e-6 kg/s, 7.5% more than the inlet, shrinking only ~2× per 100k
  iterations. Not converged by mass balance.
- **CFL cap 1000** (2026-12-14, PC, 18 ranks, `su2_restart MUSCL=YES LIMITER_ITER=1000 CFL_MAX=1000
  SU2_ITER=20000`, previous run in `archive/5/`; LINSOL_ITER/LINSOL_RESIDUAL added to the output):
  stable, no non-physical points. CFL at 1000 from the limiter freeze to ~11,000, using ~20 FGMRES
  iterations (residual reduced 1e-4, within the 50 allowed); 0.13 s/iteration against ~0.026 at
  low CFL. rms[Rho] −10.31 at 20,000. Inlet 3.8581e-6 kg/s. After ~11,000 the residual is flat and
  the adaptive CFL cycles between 0.5 and the cap (the linear solver still converges, so it is the
  stalled residual, not the linear solve, that knocks it down): the solution has reached its floor.
  35 minutes in all.
- **The 7% mass imbalance is steady, not draining.** Fitting net = a + b·exp(−iter/τ): CFL ≤ 100
  run → −2.85e-7 kg/s (7.4% of the inlet), τ = 29,000 iterations; CFL ≤ 1000 → −2.72e-7 (7.0%),
  τ = 4,300; at 20,000 it is −2.718e-7. More iterations will not close it. Suspects: SU2's
  MARKER_ANALYZE mass flow (node values of ρu·2πr on a coarse, highly non-uniform outlet), or mass
  not conserved in the non-physical far chamber. The arc agreed with the inlet to 0.3% (12-01), so
  it arises downstream of the arc. Next: integrate the mass flow across x sections in flow.vtu.
- **Far chamber still changing, outside the arc.** Between 114,500 and 468,900 iterations, Mach on
  the axis at x = 12 mm went 8.6 → 10.4 and the pressure 0.195 → 0.141 Pa. Further downstream the
  jet recompresses (x = 20–40 mm: Mach 2–3.6, 0.3–0.5 Pa, 80–150 K, against a 0.04 Pa back
  pressure; first order shows it too), and the outlet mass flow (−4.54e-6 kg/s, more than the
  inlet's) is still drifting. None of it is upstream of the arc (~2 mm). Another argument for the
  smaller SU2 domain (Current status, next step 2).
- **Katana's SU2 8.6.0 `flow.vtu` was fine this time:** cell types all 9 in both the first- and
  second-order files. The 2026-12-09 corruption isn't systematic; keep checking.
- **`docs/commands.md`:** every command for running SpartU2, including each SU2 stage on the
  cluster through `hpc.sh`. Mistakes made on the way, now covered there: `hpc.sh` takes the case
  and stages as arguments (`bash hpc.sh submit $CASE su2_init`), not as `CASE=`/`STAGES=`
  variables like `run_case.sh`; `su2_refine` needs `FROM=N` and the full mesh, so on the cluster
  it goes as `"su2_setup su2_refine" FROM=4`; jobs submitted in a row don't wait for each other
  (`-- -W depend=afterok:<id>`).
- **README inaccuracy (not yet fixed):** it says the per-run SU2 settings change `su2.cfg` "for that
  run only". `run_case.sh` writes them into the folder's `su2.cfg`, where later runs keep them.

### 2026-12-09: 1 bar N₂ nozzle into vacuum: SU2 ramp diverged at 1 Pa; corrupt flow.vtu from Katana

Case: `examples/cd_n2_1bar_vac.toml` (1 bar plenum, `sst`, back pressure 0.001 Pa, A_e/A_t = 16).

- **`su2_init` diverged at the 1 Pa step**, on Katana and on the PC alike, with the old
  `init_cfl_max = [20, 20, 50, 100, 100, …]`. The 10000 → 10 Pa steps converged
  (rms[Rho] < −12). At 1 Pa the CFL climbed 1.2 → 100 in 28 iterations, 23 non-physical points
  appeared by iteration 50 and SU2 stopped with "SU2 has diverged (NaN detected)" at ~68. The
  `Interrupt signal (15)` that follows in `su2.log` is MPI killing the other ranks, not the
  cause. Same mechanism as the 2026-12-01 cold starts; the 10 Pa step had already dropped to
  the 0.5 CFL floor before recovering.
- **Capped CFL:** the 1 Pa step restarted from the 10 Pa solution at CFL ≤ 20 ran its 20,000
  iterations without diverging but levelled off at rms[Rho] ≈ −7.9 with the CFL mostly at its
  0.5 floor. `init_cfl_max` is now `[20, 20, 50, 50, 50, …]`. The remaining steps were run as a
  chain of `su2_restart` jobs on Katana (`BACK_PRES` = 0.1, 0.01, 0.001 Pa; 40k, 50k, 100k
  iterations; `qsub -W depend=afterok:<id>` through `hpc.sh submit … --`), all at CFL ≤ 50, all
  clean: rms[Rho] −8.6, −8.9, −9.2. Final state: Mach up to 12, pressure down to 0.016 Pa.
  `su2_init` can't resume partway (it re-meshes and starts from rest), so a ramp is continued
  with `su2_restart` one pressure at a time.
- **Katana's SU2 is 8.6.0, the PC's 8.5.0, and 8.6.0 wrote a corrupt `flow.vtu`.** In all three
  Katana files the `types` array was garbage for the last 1141 of 4564 cells (exactly the last
  quarter: codes 0, 21, 60, 140, 209 …); points, offsets and the set of cells in the
  connectivity were right (the cell order differs from the PC's, as expected with other rank
  counts). ParaView 6.0.1 segfaults on it ("Cell type UnknownClass(209) is not a 3D cell").
  `restart_flow.dat` is not affected. Repaired by setting every type to 9 (quad, as the mesh
  is); the originals are kept as `flow.vtu.corrupt`. Not yet reproduced or checked upstream.
  The handoff reads `flow.vtu`, so this matters beyond viewing.

### 2026-12-08: coupling inside the diverging section; first full N₂ nozzle run; comparison with Bi et al.

Case: `examples/cd_n2_4kpa_0p125pa.toml`, the conditions of Bi et al. 2023 (below), with the
second-order SU2 solution on the fine mesh. Its inlet mass flow is 1.003e-6 kg/s; Bi et al.
derived 1.026e-6 kg/s from their pumping speed.

- **Handoff inside the nozzle (commit 7e16b39).** The arc handoff stopped with "Kn_GLL ≥ 0.05
  already at the centre of the exit plane". In this nozzle the continuum core (Kn_GLL < 0.05)
  ends inside the diverging section. It is a thin "needle" along the axis, under 4° wide seen
  from any point.
  - A ray-based arc was tried first. It put the tip at −26.6 mm because the rays missed the
    needle.
  - `handoff/arc.py` `build_inner_arc` was written instead. It traces the core along radial
    lines and finds the tip and the point where the core meets the wall by bisection. The arc
    runs from the tip, upstream along the core, to the wall (`end = "wall"`, with `x_tip` and
    `x_meet`).
  - `handoff.toml` gained `arc_end`, `arc_end_x_m` and `arc_end_r_m`.
  - `sparta/surf.py` `arc_body` builds the closed body for an arc that ends on the wall. This
    is not supported for an inserted nozzle (`noz_depth_mm`).
  - `sparta/setup.py` extends the box upstream to x_end − r_end.
  - `sparta/arc_check.py` takes the outward normals from each line's direction.
  - The handoff report gained a check: the share of the outward mass flow that crosses the arc
    at a normal Mach below 1 (flagged above 10%).
  - Five tests were added in `tests/test_arc.py`.
- **The arc for this case** runs from x = −6.865 mm on the axis to the wall at −35.65 mm (about
  the throat; r = 0.25 mm), in 138 lines. All three flux checks are flagged:
  - SPARTA's one-sided emission is 8.49× the SU2 net flow (8.515e-6 against 1.003e-6 kg/s);
  - 6.24% of the flow crosses back into SU2;
  - 100% of the outward flow crosses at a normal Mach below 1.

  Lower `arc_kn_factor` values shrink the core, pull the wall end into the throat and reduce the
  backflow, but the crossing stays subsonic at every factor tried. The factor was left at 1.0.
- **SPARTA run on Katana**, 32 ranks:
  - SPARTA commit `dc8edf99`;
  - 52,058 cells, fnum 5.73e16, dt 1.34e-9 s;
  - an 800k-step hold, five adaptation cycles over 50k steps, then 2M averaged steps;
  - ~1.08M particles (~0.22 GB);
  - 2.8 h of wall time.

  Setup warned that 5,571 cells near the throat are up to 23× larger than λ/3 at the level
  limit.
- **Near-axis "bubbles" and fast spots are radial-weighting clones again** (as on 2026-11-23),
  not the arc emission.
  - From the arc to x = 0, the axis row matches its neighbours within 0.3%.
  - Downstream of ~15 mm the axis cells are base cells (600 × 779 µm) holding only 3–6
    particles, against `ppc_target` 20. Adaptation can't merge them further.
  - Each particle that enters the axis row from row 1 becomes three identical copies (weight
    ratio r_c = 900/300 µm). In the near-free-molecular far plume nothing separates the copies.
    The axis row's dump-to-dump scatter is 1.6–2.3× that of rows 1–3.
  - The plain mean of the dumps shows a one-cell streak. The pooled mean (`flow_mean`) removes
    it. Means over x = 30–60 mm, 83 dumps:

    | | axis row | row 1 | row 3 |
    |---|---|---|---|
    | u, plain mean of the dumps | 239 m/s | 207 | 189 |
    | u, pooled | 172 | 172 | 173 |
    | T, plain mean of the dumps | 212 K | 255 | 285 |
    | T, pooled | 308 | 313 | 319 |

    The pooled axis row is still ~4% denser than its neighbours (compare the open item on the
    axis row of the plane inflow).
  - Checked in SPARTA's source:
    - `fix ave/grid` accumulates the raw tallies and normalises once, so a dump's u is not an
      average of per-sample ratios;
    - `post_weight()` clones and deletes without bias on average;
    - emitted particles get their weight from `pre_weight()`, which runs after the start-of-step
      fixes.

    So clones add noise, not bias, to the pooled mean.
  - Remedy: more particles. `ppc_target = 80` gives ~12 per axis cell, ~4.3M particles
    (~0.9 GB) and ~11–12 h on 32 cores. Or average for longer.
- **Too much mass through the nozzle in SPARTA.** ∫ρu·2πr dr over the pooled field:

  | x (mm) | −6 | −3 | −1 | +0.3 | 5 | 20 | 60 | 110 |
  |---|---|---|---|---|---|---|---|---|
  | net axial flow (1e-6 kg/s) | 1.49 | 1.56 | 1.49 | 1.47 | 1.41 | 1.28 | 0.87 | 0.37 |

  The downstream fall is gas pumped at the outer wall and recirculation. At the exit this is
  ~1.47× SU2's 1.003e-6. The cause is the subsonic arc: the net flow is the emission (8.5× net)
  minus what the DSMC gas returns to the arc. A return ~6.5% smaller than SU2's own backflow
  (7.03e-6 instead of 7.51e-6 kg/s, inferred, not tallied) gives +49%. This is the
  amplification the report's emit/net check warns about. One-way coupling needs the crossing
  supersonic.
- **Bug: pumped area includes walls inside the nozzle body.** `sparta/chamber.py`
  `pumped_area()` uses the box from `xlo`. With the in-nozzle arc, xlo is −35.9 mm, and the outer
  wall for x < 0 lies inside the body (the outline goes above the box from x_back to the
  faceplate), where gas can't reach.
  - It counted 0.0701 m² against ~0.0566 m² reachable (x ≥ 0), so 1.24× too much.
  - The pump fraction came out 0.0856. For the reachable area it would be ~0.106 at SU2's mass
    flow (Bi et al. used 0.12).
  - Measured chamber static pressure: 0.181 Pa at r > 45 mm and 0.189 Pa at x > 100, r > 30 mm,
    against the 0.125 Pa target.
  - The simple wall-flux model predicts 0.125 × 1.47 × 1.24 ≈ 0.23 Pa, so it only roughly
    accounts for the measured value.
  - Fixed the same day (below).
- **Comparison with Bi et al.** (Fig. 14: Pitot pressure against measurement). Our pooled field
  was converted with their Eqs. 4–8: Rayleigh–Pitot for M > 1 with their low-Re correction
  (Re_p from the 3 mm probe), the isentropic total pressure for M < 1. Their Eq. 10 subsonic
  correction (Cp from Sreekanth 1968) is not applied, so our subsonic values are low. Their
  values were read by eye off the figure. Script: scratch only (`pitot.py`, not kept).

  | | ours | Bi et al. DSMC | ratio |
  |---|---|---|---|
  | axis, X = 0 | 8.9 Pa | 13 | 0.68 |
  | axis, X = 10 | 4.1 | 2.6 | 1.58 |
  | axis, X = 20 | 1.8 | 1.5 | 1.20 |
  | axis, X = 30–60 (subsonic) | 0.42–0.23 | 0.75–0.33 | 0.56–0.69 |
  | axis, X = 70–80 | 0.22–0.20 | 0.25–0.22 | 0.88–0.91 |
  | X = 20–40, r = 10–30 mm | | | 0.77–1.20 |
  | X = 20–80, r ≥ 40 mm (background) | 0.16–0.19 | 0.12–0.15 | 1.23–1.49 |
  | X = 0, r = 6 mm | 4.6 | < 1 | |

  - **What matches:** the plume's form. Supersonic out of the nozzle, subsonic by ~25–30 mm,
    peak u 533 m/s (Bi et al. ~590), minimum T 131 K (~140), peak Mach 2.3 (~2.6).
  - **What doesn't:** the mass flow (+47%), the background (+45–50%) and the exit profile (lower
    on the axis, broader to the lip). The geometry was checked against their Fig. 2 and matches.
  - The user judged the results "very similar"; quantitatively they are not yet.
- **Bi et al., for reference** (Vacuum 214 (2023) 112228; Zotero: `C:\Users\z5605252\Zotero\storage\KG9HUBYW\Bi et al. - 2023 - …pdf`):
  - setup: N₂, 4225 Pa plenum, 0.125 Pa chamber, 120 × 60 mm DSMC domain;
  - solvers: Fluent laminar NS coupled one-way to dsmcFoam+ through a **plane 0.45 mm downstream
    of the throat**, chosen where Kn ≤ 0.01 over more than half the radius;
  - DSMC: VHS, SBT collisions, 3e5 molecules per particle, MaxRWF 1e4, dt 1e-8 s, 50k steps plus
    10k sampling;
  - outlet: absorbing walls with f = 0.12, giving ~0.1 Pa in their DSMC (0.125 Pa measured).

  They also report noisier DSMC near the axis from radial weighting.
- **Proposed next, not yet agreed:**
  - fix `pumped_area()` to count only reachable walls;
  - use plane coupling just past the throat (`coupling = "plane"`, `x_couple_D` ≈ −70), as Bi et
    al. did, so the crossing is supersonic. The DSMC domain and cost hardly change: the arc
    already reaches the wall at the throat;
  - then rerun, with `ppc_target = 80` for a quieter axis.
- **Done (same day): pumped area fixed, plane coupling after Bi et al.**
  - `pumped_area(box, x_open)` counts the outer wall only from `x_open`, where the chamber gas
    begins along it. `setup.py` passes the backplane (`xlo`) for an inserted nozzle, otherwise
    max(xlo, 0): the faceplate, since `arc_body` and `outline` both cover `yhi` upstream of it.
    The setup log now gives that x. Test: `tests/test_sparta_chamber.py`.
  - Case file: `coupling = "plane"`, `x_couple_D = "auto"`, `breakdown_module =
    "handoff.breakdown_2d"`, `breakdown_thresh_kn = 0.01`, `[breakdown] mass_fraction = 0.5`.
    This is Bi et al.'s rule (half the section under Kn = 0.01), with two differences: Boyd's
    Kn_GLL instead of their λ / local diameter, and half the mass flow instead of half the radius.
  - **The margin matters.** The first plane over the limit is at −70.5 D (−35.24 mm). The
    default `couple_margin_D = 1` puts the plane back in the straight throat (−35.75 mm): axis
    M 1.03, 11% of the mass flow supersonic. That is the arc's problem again. With margin 0 the
    plane sits on the station that is already over the limit (Kn 0.0103), and two checks flag.
    `couple_margin_D = 0.05` (25 µm) puts it at **−35.27 mm**: Kn 0.0099, axis M ≈ 1.55, ~80% of
    the mass flow supersonic, ~0.2 mm past the straight throat (Bi et al.: 0.45 mm past the
    throat). All handoff checks pass. SPARTA's one-sided emission is 1.076e-6 against SU2's net
    1.003e-6 kg/s (1.07×; the arc's was 8.5×), so the inflow hardly depends on what the DSMC gas
    sends back.
  - **SPARTA setup** (scratch run folder; `runs/` still holds the arc run), with `ppc_target = 80`
    set by the user:
    - box from −35.27 mm;
    - 65,702 cells;
    - fnum 2.24e16, raised from 1.44e16 by the 5e6 `max_particles` cap: 52 particles per refined
      cell at the 10th percentile instead of 80;
    - ~5e6 particles (~1 GB), dt 1.91e-9 s;
    - pumped area 0.0566 m², f = 0.106.

    The setup warns that 10,604 cells exceed λ/3 by up to 19× near the throat, at the level limit.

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
  pressure ramped down). The same applies to each step of the ramp: at 1 bar into vacuum the
  10 → 1 Pa step diverged at CFL 100 and held at 50 or less (2026-12-09).
- **Check a `flow.vtu` written by Katana's SU2 8.6.0:** its cell types came out corrupt
  (2026-12-09). All types should be 9 (quad) on these meshes.
- **A second-order residual stuck at one value can be a few nodes.** In the ASDEX capillary, 10
  nodes at the inlet/wall corner held rms[Rho] at −8.65 while everything else had converged
  (2026-12-10). Before calling a run stalled, find where `Residual_Density` in `flow.vtu` is, and
  judge convergence by the inlet mass flow and the field inside the arc.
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
- **Clones and temperature bias:** see 2026-11-23 and 2026-12-08 above. Clones add noise, not
  bias, to the pooled mean; only a plain average of dumps shows axis streaks.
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
- **N₂ CD nozzle against Bi et al. 2023** (2026-12-08, log entry of that date): Pitot pressures
  from the pooled DSMC field against their Fig. 14. The plume form matches. The mass flow (+47%,
  subsonic arc crossing), the chamber background (+45–50%) and the exit-plane profile do not yet.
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
  the background. The cylinder term starts where the chamber gas does (`x_open`): the faceplate
  (x = 0) with a flat one, the backplane with an inserted nozzle. Before 2026-12-08 it started at
  the box's `xlo`, which counted wall inside the nozzle body when the coupling was inside the
  nozzle (1.24× too much area in the N₂ case, so f too small and the chamber too high).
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

- **Second-order SU2 for the argon case:** converged; limiter frozen at 1000 clears the inlet
  corner and lets the CFL rise (2026-12-10/14). Mass grows 7% from the exit to ~30 mm
  (axisymmetric source-term discretization, 2026-12-14): check it falls with mesh refinement.
- **Arc near the lip:** DSMC just outside the arc is thinner than SU2 (n 0.3–0.7) and returns
  less gas, so the net inflow is 2% high. Cells there are ~60× the mean free path. In the
  ASDEX 3M-step run (2026-12-11, ppc 80) the cells by the lip match SU2 to 0.88–1.17, but the
  D2 mass flow through spheres downstream is 3.5% above the SU2 inlet flow.
- **Particle weights under grid adaptation** (`global weight cell radius/only`; see SPARTA notes).
- **Axis row of the SPARTA plane inflow 14% high**, unexplained.
- **DSMC below SU2 in the N₂ nozzle's diverging section:** confirmed by the plane-coupled run
  (2026-12-14): rarefaction; SU2 slows to subsonic on the axis, DSMC stays near sonic.
- **Jets partly rarefied at the exit:** the N₂ nozzle's outer boundary layer is already
  transitional at the exit plane. Coupling from inside the nozzle is now possible (arc to the wall,
  2026-12-08), but there the crossing is subsonic (next item).
- **Subsonic arc crossing makes too much mass** (N₂ nozzle: +47%, 2026-12-08). One-way coupling
  needs supersonic gas across the interface. The N₂ case now couples through a plane just past
  the throat (2026-12-08); the arc stays for cases whose contour crosses supersonically. Rerun
  done (2026-12-14): mass flow +2% (was +47%), chamber 0.12 Pa; Pitot comparison with Bi et al.
  still to redo.
- **Sparse far-plume cells:** base cells downstream hold 3–6 particles at `ppc_target = 20`,
  and the axis row is noisy (clones). Use `ppc_target` ≈ 80 or longer averaging.
- **SU2 domain only where NS is valid** (proposed 2026-12-01).
- **Same SU2 on the PC and Katana:** Katana has 8.6.0 (corrupt `flow.vtu` cell types,
  2026-12-09), the PC 8.5.0. Pin one upstream release on both.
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

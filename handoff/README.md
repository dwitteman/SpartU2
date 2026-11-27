# Handoff: SU2 → SPARTA

The step between the two solvers. It reads the SU2 solution, finds where the continuum
breaks down, places the coupling plane, writes the SU2 state on that plane as the DSMC
inflow, and writes a report to sanity-check all of it. The
[SPARTA setup](../sparta/README.md) reads its output.

```bash
python handoff/handoff.py my_case.toml                     # stage "handoff" in run_case.sh
python handoff/handoff.py my_case.toml --su2 other/flow.vtu
python handoff/handoff.py my_case.toml --runs /scratch/runs
```

It reads `runs/<name>/su2/flow.vtu` (or `--su2`) and writes `runs/<name>/handoff/`:

| File | Contents |
|---|---|
| `handoff.toml` | coupling plane (m and D, auto or forced), Kn there and the breakdown point, SU2 net and emitted mass flow, the SU2 file used. `sparta/setup.py` reads it |
| `inflow.sparta` | SU2 n, velocity and T on the plane, a `fix emit/face/file` table (see [sparta/README.md](../sparta/README.md#inflow-at-the-coupling-plane)) |
| `report.txt` | the sanity-check report (below) |
| `report.png` | the same as four plots; skipped with a note if matplotlib isn't installed |
| `kn_profile.csv` | x [m], x/D and the breakdown module's Kn along x, to plot or check by hand |

It takes a few seconds on one core and never launches a solver. Run it again whenever
SU2 changes, then `sparta/setup.py`.

## Arc coupling

`coupling = "arc"` (`handoff/arc.py`) hands off along the breakdown contour instead of a plane:
- **Rays:** from the centre of the exit plane, every 0.5° from the axis (0°) to the exit plane
  (90°). Along each, the first point where Boyd's node Kn_GLL (`breakdown_2d.kn_field`) reaches
  `arc_kn_factor` × `breakdown_thresh_kn` is an arc point. The arc is star-shaped about the exit
  centre, so it can't cross itself, and it ends on the exit plane at or below the lip (the rest of
  the exit plane, up to the lip, is part of it).
- **Margin:** a lower contour (`arc_kn_factor` < 1), not a distance. Near the lip the contour is
  a few µm from the exit, and a fixed offset would collapse the arc onto the exit plane.
- **Axis:** SU2's axisymmetric solution has a density spike on the axis node row (8–15% above
  the next row, T flat), which makes a Kn_GLL streak a few cells wide along the axis. Rays within
  `arc_axis_deg` of the axis take the value of the ray at that angle.
- **Output:** `arc.csv`, one row per arc line from the axis to the lip: its ends and the SU2
  state at its middle (nrho, u, v, T, the normal velocity un into the DSMC side, rho).
  `handoff.toml` gets `coupling = "arc"`, `x_couple_m` (where the arc meets the axis), `r_exit_m`
  and the mass flows through the arc.
- **Report:** the arc is drawn on the Kn map; the plane rows describe the plane through the
  arc's axis point, for comparison. Arc checks: the mass flow through lines well over the contour
  level and the backflow into SU2 (both as shares of the arc's mass flow), the arc mass flow
  against the SU2 inlet, and the emitted/net ratio.

## Breakdown criteria

Two versions, chosen with `breakdown_module`:

| Module | Kn_GLL | One number per x, used to place the plane |
|---|---|---|
| `handoff.breakdown_gll` (default) | λ\|dρ/dx\|/ρ, density only, on the SU2 axis nodes | Kn on the axis |
| `handoff.breakdown_2d` | Boyd's full form at every SU2 node: λ·max(\|∇ρ\|/ρ, \|∇T\|/T, \|∇V\|/max(V, a)) | the Kn exceeded by `mass_fraction` (default 50%, as Bi et al.) of the mass flow through the plane |

Both cover the **whole SU2 domain**, from the nozzle or capillary inlet (x < 0) through the
chamber, so breakdown inside a diverging section or a tube is reported where it happens
(a negative x), not at the exit. The coupling plane follows it: with `"auto"` it goes
`couple_margin_D` upstream of breakdown, inside the nozzle or capillary if that is where
breakdown happens. The DSMC domain then includes the rest of the nozzle, with its wall
and the faceplate as SPARTA surfaces (see [sparta/README.md](../sparta/README.md#domain)).

In `breakdown_2d`:
- **Gradients** come from the SU2 mesh itself: the exact gradient of the linear interpolant on each
  Delaunay triangle, averaged to the nodes by area. Triangles outside the mesh (outside the
  nozzle wall, where the domain is not convex) are masked out, so nothing is differentiated
  or interpolated across a wall.
- **Planes inside the nozzle** run from the axis to the wall at that x; in the chamber, to the
  chamber height.
- **Speed term:** dividing by max(V, a), with a the speed of sound, keeps it finite in gas at rest.
- **Placing the plane:** every plume plane has some broken-down gas (the lip, the jet edge, the
  background), so a plain maximum over the plane would always fail. Instead, `first_breakdown`
  finds the first plane where more than `mass_fraction` of the jet's mass flow passes through
  gas over the threshold.

## The report

`report.txt` always uses the full 2D Kn_GLL as an independent check, whichever module placed
the plane. It contains:
- **The choice:** which module placed the plane, the threshold, the breakdown point and the plane.
- **A table along the nozzle and jet**: rows at the nozzle inlet, through the nozzle (the throat
  marked), at the exit, and at fixed x/D in the plume. Each has axis Kn (density only), axis Kn (2D),
  the largest Kn on the plane, the share of the plane's mass flow over the threshold, and the SU2
  mass flow (which should be the same on every row of a converged solution).
- **At the coupling plane:** Kn on the axis and its maximum; the radius beyond which Kn is over
  the threshold; which term (ρ, T or V) sets Kn there; the SU2 net and SPARTA emitted mass flow.
- **Checks**, each marked `[ok]` or `[!!]` (flagged ones are also printed by the handoff):
  - the plane is upstream of the breakdown point;
  - at most `mass_fraction` of the plane's mass flow is over the threshold;
  - the SU2 mass flow at the plane is within 5% of the flow at the nozzle exit;
  - SPARTA's one-sided emission is less than 1.5× the SU2 net flow (otherwise a dense background
    sits on the plane);
  - the plane state is physical (n ≥ 0, T > 1 K), with its ranges.

`report.png` has four panels:
- a Kn map of the near field, with the threshold contour and the plane;
- Kn along the jet for the axis (both versions), the plane maximum and the module's profile;
- Kn across the plane;
- the cumulative mass flow across the plane, with the part over the threshold shaded.

**The N₂ CD nozzle** (13 mm exit), with the 0.01 threshold:
- **Axis:** Kn_GLL is about 1e-3 on the axis, so the axis is continuum.
- **Outer jet:** beyond r ≈ 2.9 mm the nozzle's boundary layer is hot and thin (T 100–200 K,
  n ~ 1e21 /m³, λ 0.25–0.7 mm), with Kn 0.1–0.5 driven by the velocity and density gradients.
- **Mass flow over the threshold:** 42% at 10 D, and about 20–25% even at the 0.05 threshold.
  It is like this from the exit plane on.

So with `breakdown_2d` and `"auto"` there is no continuum plane to couple at. The outer part
of the jet would need DSMC from inside the nozzle.

## Case file

```toml
[handoff]                      # older case files: these keys in [sparta] still work
coupling = "plane"             # "plane" (default) or "arc": the Kn_GLL contour from the axis to the lip
x_couple_D = "auto"            # plane: or a number: force the plane, in throat diameters from the exit (negative inside)
couple_margin_D = 1            # plane, with "auto": plane this many D upstream of breakdown; optional
breakdown_thresh_kn = 0.01     # Kn_GLL threshold (older name: kn_breakdown); optional, default the module's KN_BREAKDOWN (0.01)
breakdown_module = "handoff.breakdown_gll"   # or "handoff.breakdown_2d"; optional
arc_kn_factor = 1.0            # arc: follow the Kn_GLL = factor x threshold contour (< 1 moves it into the continuum); optional
arc_axis_deg = 3.0             # arc: rays this close to the axis take the value at this angle; optional

[breakdown]                    # options passed to the module; optional
mass_fraction = 0.5            # breakdown_2d: share of the plane's mass flow allowed over the threshold
```

- **`"auto"`** (the default) puts the plane `couple_margin_D` throat diameters upstream of the
  module's first breakdown point, wherever that is. It stops with a message if there is none,
  or if the plane would fall before the SU2 inlet.
- **A number** forces the plane there, but not past the breakdown point: the handoff refuses
  a forced plane further downstream than where SU2 stops being valid.
- **`mass_fraction`:** the default 0.5 follows Bi et al., who put the plane where half of the
  radial mass flow is over Kn_GLL = 0.01. Use 0.01 for a stricter plane (1% of the flow over).
- **Threshold:** the default 0.01 follows Bi et al.; Boyd, Chen & Chandler (1995) used 0.05.

## Code

| File | Contents |
|---|---|
| `handoff.py` | command-line entry point: breakdown profile, coupling plane (`choose_plane`), inflow, report; `read_handoff` for the SPARTA setup |
| `breakdown_gll.py` | density-only Kn_GLL on the axis (default module) |
| `breakdown_2d.py` | Boyd's full Kn_GLL on the SU2 mesh (`kn_field`), Kn and mass flow on radial lines (`plane_lines`), mass-flow quantile |
| `report.py` | `report.txt` and `report.png` |

The plane sampling and the inflow file format are in `sparta/inflow.py`.

## Writing a new breakdown version

Copy one of the modules to a new file named after the method, change the calculation, and
select it with `breakdown_module`. A module must define:

| Name | Signature | Returns |
|---|---|---|
| `KN_BREAKDOWN` | constant | default threshold |
| `knudsen_profile` | `(field, gas, **options)` | `(x, kn)`: one value per axial station, sorted by x; options come from `[breakdown]` |
| `kn_at` | `(x, kn, x0)` | Kn at x0 |
| `first_breakdown` | `(x, kn, threshold)` | first x where Kn > threshold, or `None` |

`field` is a `lib.su2_field.Su2Field`:
- node coordinates are in `field.xy`;
- node values are in `field.nodes["rho"]`, `["T"]`, `["u"]` and `["v"]`;
- the Delaunay triangulation is `field.tri`.

`gas` is a `sparta.gas.Gas`, which provides `mean_free_path(n, T)` and `mean_speed(T)`. If a
module is missing any of the four names, the handoff stops and says which ones.

Give each version its own `tests/test_<name>.py`; see [tests/README.md](../tests/README.md).

To print a version's profile on its own:

```bash
python handoff/breakdown_gll.py my_case.toml   # axis Kn_GLL
python handoff/breakdown_2d.py my_case.toml    # mass-flow quantile of the 2D Kn_GLL per plane
```

# Handoff: SU2 → SPARTA

Reads the SU2 solution, finds where the continuum breaks down (Boyd's gradient-length Knudsen
number, Kn_GLL), and writes the SU2 state on the coupling surface, a plane or an arc, as the
DSMC inflow. Run it again whenever SU2 changes, then `sparta/setup.py`.

```bash
python handoff/handoff.py my_case.toml                    # stage "handoff" in run_case.sh
python handoff/handoff.py my_case.toml --su2 other/flow.vtu
python handoff/handoff.py my_case.toml --runs /scratch/runs
```

## Outputs (`runs/<name>/handoff/`)

| File | Contents |
|---|---|
| `handoff.toml` | the coupling surface, Kn there, SU2 net and emitted mass flows, the SU2 file used (read by `sparta/setup.py`) |
| `inflow.sparta` | plane: SU2 n, velocity and T on the plane (`fix emit/face/file` table) |
| `arc.csv` | arc: one row per arc line from the axis to the lip (or the nozzle wall), with the SU2 state at its middle |
| `report.txt`, `report.png` | checks and plots (below) |
| `kn_profile.csv` | x [m], x/D and the breakdown module's Kn along x |

## Plane or arc

- **Plane** (`coupling = "plane"`, default): the DSMC box starts at x = x_c. With
  `x_couple_D = "auto"` the plane goes `couple_margin_D` throat diameters upstream of the first
  breakdown, inside the nozzle if that is where it happens (the DSMC domain then includes the rest
  of the nozzle and its wall). A number forces the plane there, but not past breakdown.
- **Arc** (`coupling = "arc"`): the contour Kn_GLL = `arc_kn_factor` × `breakdown_thresh_kn`, found
  along rays from the exit centre, from the axis to the lip. The SU2 region inside it is left out
  of DSMC, so dense near-exit gas is not simulated twice. The DSMC box becomes the whole chamber.
  Needs a recent SPARTA ([sparta/README.md](../sparta/README.md#sparta-version)).
  - **Breakdown inside the nozzle:** if the gas at the exit centre is already past the contour
    level (a low-pressure nozzle whose boundary layer fills the diverging section), the continuum
    region is a core along the axis that ends before the exit. The arc then runs around that core,
    from its tip on the axis back to where the contour meets the nozzle wall, traced on radial
    lines (the core is too thin for rays; lines start 5% of the wall radius off the axis, which
    skips the axis density spike as `arc_axis_deg` does). The DSMC domain is the rest of the
    nozzle, with its wall, and the chamber. Expect the subsonic check below to fail there: inside
    a nozzle the core is often subsonic, and the arc runs along the flow rather than across it.

**Breakdown modules** (`breakdown_module`, for the plane):

| Module | Kn_GLL | One number per x |
|---|---|---|
| `handoff.breakdown_gll` (default) | λ\|dρ/dx\|/ρ on the axis | the axis value |
| `handoff.breakdown_2d` | λ·max(\|∇ρ\|/ρ, \|∇T\|/T, \|∇V\|/max(V, a)) at every SU2 node | the Kn exceeded by `mass_fraction` of the mass flow through the plane |

To print a module's profile: `python handoff/breakdown_gll.py my_case.toml` (or `breakdown_2d.py`).

## The report

`report.txt` checks the result with the full 2D Kn_GLL, whatever placed it; failed checks are
marked `[!!]` and printed by the handoff. `report.png` shows the Kn map near the exit (orange: the
raw Kn contour; black dotted: the plane or arc), Kn along the jet, and Kn and mass flow across the
plane.

| Check | If it fails |
|---|---|
| plane upstream of the breakdown point | SU2 isn't valid at the plane: use `"auto"` or a smaller `x_couple_D` |
| at most `mass_fraction` of the plane's mass flow over the threshold | move the plane upstream, or use the arc |
| SU2 mass flow at the plane / through the arc within 5% of the inlet (or exit) | SU2 not converged, or mass lost on the way |
| SPARTA's one-sided emission < 1.5× the SU2 net flow | a dense background sits on the plane |
| arc: ≤ 5% of its mass flow through lines over 1.5× the contour level | the arc cuts through broken-down gas: lower `arc_kn_factor` |
| arc: ≤ 2% of the net mass flow crossing back into SU2 | gas flowing back through the arc is lost in SPARTA |
| arc: ≤ 10% of the mass flow out of SU2 crossing at a normal Mach number below 1 | one-way coupling assumes the DSMC gas cannot affect SU2; across subsonic lines it can, so the SU2 state handed off there is not reliable |
| state physical (n ≥ 0, T > 1 K) | bad SU2 solution |

The orange contour may run back along the axis: that is SU2's axis density artefact, which the
arc skips (`arc_axis_deg`).

## Case file

```toml
[handoff]                      # older case files: these keys in [sparta] still work
coupling = "plane"             # "plane" or "arc"
breakdown_thresh_kn = 0.05     # Kn_GLL threshold (older name kn_breakdown); default the module's 0.01
breakdown_module = "handoff.breakdown_2d"   # plane; default handoff.breakdown_gll
x_couple_D = "auto"            # plane: "auto" or a position in throat diameters (negative = inside)
couple_margin_D = 1            # plane, "auto": this many D upstream of breakdown
arc_kn_factor = 1.0            # arc: follow the factor x threshold contour (< 1: further into the continuum)
arc_axis_deg = 3.0             # arc: rays this close to the axis take the value at this angle

[breakdown]                    # options for the module; optional
mass_fraction = 0.5            # breakdown_2d: share of the plane's mass flow allowed over the threshold
```

Thresholds in use: 0.01 (Bi et al., with `mass_fraction = 0.5`) and 0.05 (Boyd, Chen &
Chandler 1995).

**Plane inside a nozzle:** the default `couple_margin_D = 1` can put the plane back in the throat,
where the gas is still subsonic and one-way coupling doesn't hold. In the N₂ CD nozzle
(`examples/cd_n2_4kpa_0p125pa.toml`) breakdown is 0.25 mm into the diverging section, and
`couple_margin_D = 0.05` keeps the plane just inside the limit and supersonic. Margin 0 puts the
plane on the first station over the limit, and two checks flag.

**Take the subsonic flag seriously.** In that nozzle, an arc crossed subsonically gave SPARTA 47%
more mass than SU2 and a chamber at 0.18 Pa instead of 0.125. The supersonic plane gave +2% and
0.12 Pa (docs/development_history.md, 2026-12-08 and 12-14). Check every new case, the 1 bar
nozzle included, before running SPARTA.

**SU2 makes mass downstream.** SU2's axisymmetric source terms don't conserve ∫ρu·2πr dr exactly,
so its mass flow grows where the jet expands: +3–4% by the ASDEX arc, +32% to the 4 kPa
nozzle's outlet. The "within 5% of the inlet" check above catches an interface placed too far
out; `python3 Analysis/massflow.py runs/<name>` shows the growth along x.

## A new breakdown module

Copy `breakdown_gll.py` or `breakdown_2d.py`, change the calculation, and select it with
`breakdown_module`. It must define:

| Name | Signature | Returns |
|---|---|---|
| `KN_BREAKDOWN` | constant | default threshold |
| `knudsen_profile` | `(field, gas, **options)` | `(x, kn)`, sorted by x; options from `[breakdown]` |
| `kn_at` | `(x, kn, x0)` | Kn at x0 |
| `first_breakdown` | `(x, kn, threshold)` | first x with Kn > threshold, or `None` |

`field` is a `lib.su2_field.Su2Field` (`field.xy`, `field.nodes["rho" | "T" | "u" | "v"]`);
`gas` is a `sparta.gas.Gas` (`mean_free_path(n, T)`, `mean_speed(T)`). Add a
`tests/test_<name>.py`.

| File | Contents |
|---|---|
| `handoff.py` | entry point: profile, plane or arc, inflow, report; `read_handoff` |
| `arc.py` | the arc: ray search (or, inside the nozzle, the core traced on radial lines), SU2 state per line, mass flows, `arc.csv` |
| `breakdown_gll.py`, `breakdown_2d.py` | the breakdown modules |
| `report.py` | `report.txt`, `report.png` |

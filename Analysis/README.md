# Analysis

Post-processing of a finished coupled run (`runs/<name>`, with `su2/flow.vtu` and the SPARTA mean
from `sparta/to_paraview.sh`). Everything is written to `runs/<name>/analysis/`.

The scripts work for any gas, nozzle and coupling: they read what they need from the run.

| What | Where it comes from |
|---|---|
| Gases | `sparta/in.sparta`'s `species` line and its species file: the jet gas is the first species (the gas SU2 models), any others are the chamber gas. γ = (5 + rotdof)/(3 + rotdof), so 7/5 for D₂ and N₂ and 5/3 for He and Ar. |
| SPARTA columns | Per-species (`number_density_N2`) when the run has several species, mixture (`number_density`) when it has one |
| DSMC region | The SPARTA box (`create_box`) less the inside of its surface file (`read_surf`: `body.surf` for arc coupling, `nozzle.surf` for plane coupling) |
| Coupling interface | The arc's type-2 lines, or the inflow plane at the box's xlo |
| Walls | The SU2 wall markers (`MARKER_ISOTHERMAL` / `MARKER_HEATFLUX` in `su2.cfg`, edges from `mesh.su2`) |

Field names are gas-neutral: `n_jet`, `rho_jet`, `u_x`, `u_r`, `T_jet`, `p_jet`, `Mach_jet` for the
jet gas and `n_bg` for a separate chamber gas. Plot labels and ParaView titles use the species
names, and `composite.vtr` stores them as field data (`jet_species`, `bg_species`).

Run them from the repo root. The run is that of the case file in `$CASE`: `$RUNS/<name>`, with `name`
from the case file and `RUNS` defaulting to `runs`. To analyse another run, give its directory as the
first argument, e.g. `python3 Analysis/composite.py runs/<name>` (`runs/<name>/sparta` for
`to_paraview.sh`); it takes precedence over `$CASE`.

```bash
export CASE=examples/ASDEX_Cap_D2_Ar.toml   # as for run_case.sh

# 0. (if needed) SPARTA mean over the averaged dumps, from the first averaged step on
MEAN_FROM=1080000 bash sparta/to_paraview.sh

# 1. composite field: DSMC where SPARTA has gas, SU2 elsewhere -> composite.vtr
python3 Analysis/composite.py

# 2. divergence: spheres about the exit, radial profiles, centreline -> divergence.txt + CSVs
python3 Analysis/divergence.py

# 3. figures from step 2 -> centreline.png, angular.png, radial.png, widths.png
python3 Analysis/plots.py

# 4. ParaView: SU2 above the axis, DSMC below (opens the GUI)
pvpython Analysis/under_over_lay.py --field n

# 5. Spit out all the overlayed plots
for f in n T Mach p ux; do
    pvpython Analysis/under_over_lay.py --field $f --png --no-gui
done

```

Synthetic Pitot readings, to compare with Bi et al. 2023 Fig. 14 (after step 1):

```bash
python3 Analysis/pitot.py [--ref points_read_off_fig14.csv] [--subsonic fm|ideal]
```

`massflow.py` needs only the SU2 solution, so it also runs before SPARTA is set up:

```bash
# SU2 mass conservation: flow through x = const sections vs the inlet -> massflow_su2.csv
python3 Analysis/massflow.py [--part su2_coarse4] [--x -10 0.5 2 10 30]
```

| Script | Runs under | What it does |
|---|---|---|
| `composite.py` | python3 | Samples SU2 (inside the arc and in the capillary) and the SPARTA mean (everywhere else) onto one stretched rectilinear grid, finest at the exit. `composite.vtr` opens in ParaView with no filters. |
| `divergence.py` | python3 | Mass flux of the jet gas through spheres of radius R about the exit centre (half-angles for 50/90/95% of the flow, HWHM, peaking factor), radial-profile widths at axial stations, and a far-field spreading angle. Each is given for the composite and for SU2 alone. |
| `plots.py` | python3 | Figures from `divergence.py`'s CSVs. Solid lines are the composite, dashed lines SU2 alone. |
| `under_over_lay.py` | pvpython | Builds a ParaView state with two views (whole chamber, near field) and opens it in the GUI. |
| `massflow.py` | python3 | SU2 only. Mass flow through x = const sections (plus the outlet upstream of each), against the inlet. SU2's axisymmetric source-term formulation doesn't conserve ∫ρu·2πr dr exactly, so this measures discretization error: compare meshes, don't iterate longer. |
| `pitot.py` | python3 | What a 3 mm Pitot probe would read, from the composite: Bi et al.'s Eqs. 4–9 (Rayleigh–Pitot with their low-Re correction when supersonic); subsonic, the free-molecular orifice-probe limit where Kn_p ≥ 1 instead of Sreekanth's Cp (not available). The corrections differ across M = 1, so the curves step there. Optional reference points (`line,coord_mm,p_pa,source`). |
| `plume_divergence.py` | python3 | Side-view (line-of-sight) FWHM and cone angle of the D₂ plume, against the 28.4° measured by Rodriguez-Gonzalez et al. 2025. Arc-coupled runs of D₂ into another gas only. Reads the dumps itself, so it needs no `to_paraview.sh`; optional arguments `FIRST_STEP LAST_STEP` choose which. |
| `common.py` | both | Shared code: run paths, gases, SPARTA columns, the DSMC region, coupling interface and walls. |

## Options worth knowing

`composite.py`
- `--h0 --hmax --growth 1.02`: grid spacing in µm, from the finest to the largest, and the growth
  factor per cell between them. The finest spacing applies at the exit plane, at a coupling
  plane, and out to 1.25× the narrowest flow radius. Defaults: h0 = that radius / 40 (5 µm for
  the ASDEX capillary); hmax = the box's larger side / 650.

`divergence.py`
- `--radii 5 10 20 40`: sphere radii in mm. Radii inside the exit radius or past the box are
  left out, with a note.
- `--stations 1 2 5 10 20 40 70`: axial stations for the radial profiles, in mm.
- `--baseline auto|edge|none`: density widths are taken above the chamber's level of the jet gas.
  - `auto` (the default) uses the chamber fill density from `in.sparta` when the chamber holds
    the jet gas itself (one-species runs, e.g. N₂ into N₂). It uses 0 with a separate chamber
    gas (D₂ into Ar) or a vacuum.
  - Mass-flux widths need no baseline, since gas at rest carries no flux.
- `--fit-from MM`: the far-field width fit uses stations from here on (default: the larger of
  10 mm and 3 exit radii).
- `--axis-band 0.02`: on-axis values are the mean over r ≤ max(0.02 x, 50 µm). The single row on
  the axis is the noisiest part of the DSMC field.

`under_over_lay.py`
- `--field n|T|Mach|p|ux|nbg`: jet-gas density (log), temperature, Mach number, partial pressure
  (log), axial velocity, chamber-gas density (log).
- `--top` / `--bottom` `su2|dsmc|composite`: what goes above and below the axis.
  `--top composite --bottom composite` shows the composite mirrored.
- `--range LO HI`: fixed colour range, for example to match several pictures.
- `--near X R`: centre the near-field view at x = X mm, showing r = ±R mm. By default it frames
  the exit and the coupling interface.
- `--png`: also save `<top>_<bottom>_<field>_full.png` and `_near.png`.
- `--no-gui`: write the state (and PNGs) only.

The state file `analysis/<top>_<bottom>_<field>.pvsm` can be reopened later without the script:
`paraview --state=runs/<name>/analysis/su2_dsmc_n.pvsm`, or File > Load State.

## Notes

- All inputs are point data, so the GUI's default renderer (llvmpipe) on WSL draws them
  correctly. llvmpipe misplaces *cell* data; see `docs/development_history.md`.
- SU2 models only the jet gas. In the composite, a separate chamber gas (`n_bg`) is DSMC only
  and NaN in the SU2 region.
- With one species, jet and chamber gas can't be told apart. In the far plume of a run whose
  chamber is filled with the jet gas, the jet may be barely above the fill (N₂ at 0.125 Pa:
  3.6e19 against 3.1e19 at 40–70 mm). There, the sphere mass-flux numbers mean more than the
  density widths.
- Plane coupling: the SPARTA box starts at the plane, so the composite there is all DSMC. SU2
  upstream of the plane is outside it.
- The SPARTA mean is not probed but rasterized: each composite point takes the value of the DSMC
  cell it lies in. `vtkProbeFilter` misses many points on the mean `.vtu`, because each cell
  there has its own corners.
- The DSMC temperature near the axis in the far plume is noisy: radial-weighting clones, sparse
  base cells, and a heavy tail from slow chamber molecules mixing into the cold beam. Density and
  mass flux converge much faster, so the divergence numbers rest on them.

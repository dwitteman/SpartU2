# Tests

```bash
.venv/bin/python -m pytest -q                 # everything (pytest.ini: testpaths = tests, repo root on the path)
.venv/bin/python -m pytest -rs                # show why tests were skipped
.venv/bin/python -m pytest tests/test_arc.py  # one file
RUN_SPARTA_TESTS=1 .venv/bin/python -m pytest tests/test_inflow.py   # include the SPARTA run (spa_serial, ~1 s)
```

- Tests that need gmsh skip without it; tests on real runs (`runs/ASDEX_capil_01`, the N₂
  nozzle, `REFERENCE_RUNS` in `test_capillary_massflow.py`) skip when those runs are missing.
- Only `RUN_SPARTA_TESTS=1` launches SPARTA (`SPA_SERIAL`, default
  `~/code/sparta-24Sep2025/src/spa_serial`); it runs under a 2 GB `ulimit -v`.
- `test_su2_config.py` runs `run_case.sh su2_init` with a stand-in for SU2.

| File | Covers |
|---|---|
| `test_su2_config.py` | `su2.cfg`: mass flow, convergence settings, solver/scheme/limiter keys, `su2_init` ramp and stage |
| `test_su2_coarsen.py` | `--coarsen`, `su2_refine` checks |
| `test_mesh_profile.py`, `test_cd_nozzle.py` | the mesher, geometry providers, inserted nozzle |
| `test_mesh_quality.py` | `mesh_quality.txt` metrics and checks |
| `test_remap_restart.py` | restart file round trip, interpolation (no leaking across solids) |
| `test_capillary_massflow.py` | `lib/capillary.py` models; SU2 capillary mass flow against them |
| `test_gases.py` | SU2 and SPARTA gas data agree |
| `test_breakdown_gll.py`, `test_breakdown_2d.py` | breakdown modules, the report |
| `test_handoff.py` | coupling plane choice, `handoff.toml`, `run_case.sh` parses |
| `test_arc.py` | the arc, its mass flow, `body.surf`, arc inputs |
| `test_arc_check.py` | `sparta/arc_check.py`: DSMC against SU2 next to the arc from flow dumps; the hot-emission flag |
| `test_inflow.py` | plane inflow fluxes and file; opt-in SPARTA check |
| `test_sparta_inputs.py`, `test_sparta_chamber.py` | `in.sparta` / `in.continue`: hold, adaptation cycles, images, sampling, when the averaging starts, chamber modes |
| `test_surf.py`, `test_paraview_dumps.py` | nozzle outline; ParaView dump pooling |
| `plot_test_breakdown_gll.py` | not a test: one plot per breakdown test (`python tests/plot_test_breakdown_gll.py`) |

**Naming:** test files `test_<module>.py`; helpers and plot scripts must not match
`test_*.py` / `*_test.py`, or pytest imports them.

#!/usr/bin/env python3
"""Build an SU2 run directory from a case file: mesh + config.

Usage: python su2/setup.py [CASE.toml] [--runs RUNS_DIR] [--coarsen N]
Creates RUNS_DIR/<case name>/su2/ (CASE defaults to config.toml, RUNS_DIR to ./runs).
--coarsen N builds an N-times coarser copy in RUNS_DIR/<case name>/su2_coarse<N>/ instead: a
cheap first solution to start the full mesh from (run_case.sh stage su2_refine).
"""
import argparse
import copy
import math
import shutil
import sys
from pathlib import Path

if __package__ in (None, ""):  # allow `python su2/setup.py` as well as `-m su2.setup`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lib.common import die, fmt, get, get_first, load_case, log, wall_temp
from su2 import mesh

# Continuum gas properties, keyed by the species file stem (sparta/data/<key>.species/.vss).
# he, ar: Sutherland matched to the DSMC VSS viscosity at 273 K only. It is 16-60% low
#   below ~100 K, where the VSS power law and Sutherland's law diverge.
# d2: Sutherland minimax-fitted to the d2.vss viscosity over 20-400 K (max error 7.2%
#   anywhere in that range), since nozzle expansions reach those temperatures. Anchoring
#   at room temperature instead (S = 57 K) would be <1% there but 51% low at 20 K. SU2 only allows Sutherland or
#   constant viscosity with the compressible solver, so a power law can't be matched exactly.
#   gamma = 1.4 assumes active rotation (D2 theta_rot = 43 K); below ~50 K rotation freezes
#   and the real gamma rises towards 5/3. Pr ~ 0.71 (hydrogen-like diatomic).
# n2: Sutherland minimax-fitted to the n2.vss viscosity over 50-400 K (max error 4.7%).
#   Below ~50 K an N2 expansion is supersaturated/condensing and the ideal-gas model fails
#   anyway; fitting down to 20 K would cost 9.3%. (Literature S = 107 K follows real N2 but
#   not the VSS power law below ~150 K.) gamma = 1.4 (theta_rot = 2.9 K, vibration frozen).
GASES = {
    #     gamma     R [J/kg/K] mu_ref    T_ref   S      Pr
    "he": dict(gamma=1.666667, R=2077.1, mu_ref=1.865e-5, T_ref=273.15, S=79.4, Pr=0.667),
    "ar": dict(gamma=1.666667, R=208.13, mu_ref=2.125e-5, T_ref=273.15, S=144.0, Pr=0.667),
    "d2": dict(gamma=1.4, R=2064.06, mu_ref=1.1716e-5, T_ref=273.15, S=14.5, Pr=0.71),
    "n2": dict(gamma=1.4, R=296.80, mu_ref=1.6616e-5, T_ref=273.15, S=40.75, Pr=0.71),
}


def ideal_massflow(case: dict) -> float:
    """Isentropic choked mass flow [kg/s] through the throat (diameter throat_diam_mm) from the
    plenum state: p0 A* sqrt(gamma / (R T0)) (2 / (gamma + 1))^((gamma + 1) / (2 (gamma - 1)))."""
    g = GASES[Path(get(case, "gas", "species_file")).stem]
    gam, R = g["gamma"], g["R"]
    area = math.pi * (get(case, "geometry", "throat_diam_mm") * 1e-3 / 2) ** 2
    p0, T0 = get(case, "gas", "plen_pres_pa"), get(case, "gas", "plen_temp_K")
    return p0 * area * math.sqrt(gam / (R * T0)) * (2 / (gam + 1)) ** ((gam + 1) / (2 * (gam - 1)))


# [su2] solver: (SOLVER, KIND_TURB_MODEL) in su2.cfg, and the accepted spellings
SOLVERS = {"navier_stokes": ("NAVIER_STOKES", "NONE"), "euler": ("EULER", "NONE"),
           "sst": ("RANS", "SST"), "sa": ("RANS", "SA")}
SOLVER_ALIASES = {"ns": "navier_stokes", "laminar": "navier_stokes", "navier-stokes": "navier_stokes",
                  "k-omega": "sst", "komega": "sst", "k_omega": "sst", "k-omega-sst": "sst",
                  "spalart-allmaras": "sa", "spalart_allmaras": "sa"}
# [su2] scheme: SU2 v8 convective schemes (CONV_NUM_METHOD_FLOW); the centred ones take no MUSCL
UPWIND_SCHEMES = ("ROE", "HLLC", "AUSM", "AUSMPLUSUP", "AUSMPLUSUP2", "AUSMPLUSM", "SLAU", "SLAU2",
                  "MSW", "L2ROE", "LMROE", "FDS")
CENTERED_SCHEMES = ("JST", "LAX-FRIEDRICH")
# [su2] limiter: SLOPE_LIMITER_FLOW. In SU2 v8 the VENKATAKRISHNAN threshold is absolute,
# eps^2 = (0.05 x 1 m)^3 in SI units, so in a dimensional case it limits pressure in the tube but
# not in a low-pressure plume, and never density; BARTH_JESPERSEN has no threshold (scale-free).
LIMITERS = ("VENKATAKRISHNAN", "VENKATAKRISHNAN_WANG", "BARTH_JESPERSEN", "VAN_ALBADA_EDGE",
            "NISHIKAWA_R3", "NISHIKAWA_R4", "NISHIKAWA_R5", "NONE")


def numerics(case: dict) -> dict:
    """[su2] solver, scheme, limiter and limiter_freeze_iter, checked: the SU2 names."""
    sol = str(get(case, "su2", "solver", "navier_stokes")).lower()
    sol = SOLVER_ALIASES.get(sol, sol)
    if sol not in SOLVERS:
        die(f"su2.solver = {sol!r}: use one of {', '.join(SOLVERS)} (or ns, laminar, k-omega, spalart-allmaras)")
    scheme = str(get(case, "su2", "scheme", "ROE")).upper()
    if scheme not in UPWIND_SCHEMES + CENTERED_SCHEMES:
        die(f"su2.scheme = {scheme!r}: use one of {', '.join(UPWIND_SCHEMES + CENTERED_SCHEMES)}")
    limiter = str(get(case, "su2", "limiter", "VENKATAKRISHNAN")).upper()
    if limiter not in LIMITERS:
        die(f"su2.limiter = {limiter!r}: use one of {', '.join(LIMITERS)}")
    # 1000: the limiter switching on and off held second-order runs at the 0.5 CFL floor; frozen,
    # the CFL rises to its cap (docs/development_history.md, 2026-12-10 and 12-14). SU2's own
    # default is 999999 (never). The freeze counts from the start of each run, restarts included.
    freeze = int(get(case, "su2", "limiter_freeze_iter", 1000))
    if freeze < 0:
        die("su2.limiter_freeze_iter must be >= 0")
    solver, turb = SOLVERS[sol]
    return dict(name=sol, solver=solver, turb=turb, scheme=scheme, limiter=limiter, freeze=freeze)


def su2_config(case: dict, case_name: str) -> str:
    """Return the su2.cfg text for this case."""
    name = get(case, "case", "name")
    noz = get(case, "geometry", "noz_type")
    p0 = fmt(get(case, "gas", "plen_pres_pa"))
    T0 = fmt(get(case, "gas", "plen_temp_K"))
    pb = fmt(get_first(case, ("gas", "su2"), "back_pres_pa"))  # [gas] (shared with SPARTA), or [su2]
    Tw = fmt(wall_temp(case))  # [gas] (shared with SPARTA), or [su2]
    _, _, cfl_max, iters = refine_plan(case)
    if "second_order_iterations" not in case["su2"]:
        iters = get(case, "su2", "iterations", iters)  # case files from before 2026-12-31

    species = Path(get(case, "gas", "species_file")).stem
    if species not in GASES:
        die(f"no continuum gas properties for species '{species}'")
    gas = {k: fmt(v) for k, v in GASES[species].items()}

    num = numerics(case)
    match get(case, "su2", "faceplate", "wall"):
        case "wall":
            walls, syms, plot = ["wall", "faceplate"], "axis", "wall, faceplate"
        case "sym":
            walls, syms, plot = ["wall"], "axis, faceplate", "wall"
        case _:
            die("su2.faceplate must be 'wall' or 'sym'")
    if num["solver"] == "EULER":  # inviscid: slip walls, no wall temperature
        wall_bc = f"MARKER_EULER= ( {', '.join(walls)} )"
    else:
        wall_bc = f"MARKER_ISOTHERMAL= ( {', '.join(f'{w}, {Tw}' for w in walls)} )"
    turb = "" if num["turb"] == "NONE" else f"""
% ---- turbulence ({num['turb']}) ----------------------------------------------------
FREESTREAM_TURBULENCEINTENSITY= 0.05
FREESTREAM_TURB2LAMVISCRATIO= 10.0
CONV_NUM_METHOD_TURB= SCALAR_UPWIND
MUSCL_TURB= NO
TIME_DISCRE_TURB= EULER_IMPLICIT
"""

    return f"""\
% Generated by su2/setup.py from {case_name} -- edit the case file, not this.
% Case: {name}, {noz}, {species}, p0 = {p0} Pa, T0 = {T0} K, p_back = {pb} Pa
% Solver: {num["name"]} ({num["solver"]}, turbulence {num["turb"]}), {num["scheme"]}, limiter {num["limiter"]}

% ---- problem ----------------------------------------------------------------
SOLVER= {num['solver']}
KIND_TURB_MODEL= {num['turb']}
MATH_PROBLEM= DIRECT
AXISYMMETRIC= YES
RESTART_SOL= NO

% ---- freestream = initial state (quiescent chamber gas at back pressure) ------
REF_DIMENSIONALIZATION= DIMENSIONAL
INIT_OPTION= TD_CONDITIONS
FREESTREAM_OPTION= TEMPERATURE_FS
MACH_NUMBER= 0.01
AOA= 0.0
FREESTREAM_PRESSURE= {pb}
FREESTREAM_TEMPERATURE= {Tw}

% ---- gas --------------------------------------------------------------------
FLUID_MODEL= IDEAL_GAS
GAMMA_VALUE= {gas['gamma']}
GAS_CONSTANT= {gas['R']}
VISCOSITY_MODEL= SUTHERLAND
MU_REF= {gas['mu_ref']}
MU_T_REF= {gas['T_ref']}
SUTHERLAND_CONSTANT= {gas['S']}
CONDUCTIVITY_MODEL= CONSTANT_PRANDTL
PRANDTL_LAM= {gas['Pr']}

% ---- boundaries -------------------------------------------------------------
{wall_bc}
MARKER_SYM= ( {syms} )
INLET_TYPE= TOTAL_CONDITIONS
MARKER_INLET= ( inlet, {T0}, {p0}, 1.0, 0.0, 0.0 )
MARKER_OUTLET= ( outlet, {pb} )
MARKER_PLOTTING= ( {plot} )
MARKER_MONITORING= ( {plot} )
MARKER_ANALYZE= ( inlet, outlet )
MARKER_ANALYZE_AVERAGE= MASSFLUX

% ---- numerics ---------------------------------------------------------------
NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES
CONV_NUM_METHOD_FLOW= {num['scheme']}
ENTROPY_FIX_COEFF= 0.05
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW= {num['limiter']}
VENKAT_LIMITER_COEFF= 0.05
LIMITER_ITER= {num['freeze']}
TIME_DISCRE_FLOW= EULER_IMPLICIT
CFL_NUMBER= 1.0
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.5, 1.2, 0.5, {cfl_max} )
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= ILU
LINEAR_SOLVER_ERROR= 1E-4
LINEAR_SOLVER_ITER= 50
{turb}
% ---- convergence ------------------------------------------------------------
ITER= {iters}

CONV_FIELD= RMS_DENSITY
CONV_RESIDUAL_MINVAL= -12
CONV_STARTITER= 10000

% ---- I/O --------------------------------------------------------------------
MESH_FILENAME= mesh.su2
MESH_FORMAT= SU2
SOLUTION_FILENAME= restart_flow.dat
RESTART_FILENAME= restart_flow.dat
OUTPUT_FILES= ( RESTART, PARAVIEW, SURFACE_CSV )
VOLUME_FILENAME= flow
SURFACE_FILENAME= surface_flow
CONV_FILENAME= history
VOLUME_OUTPUT= ( COORDINATES, SOLUTION, PRIMITIVE, RESIDUAL )
SCREEN_OUTPUT= ( INNER_ITER, WALL_TIME, RMS_DENSITY, RMS_ENERGY, AVG_CFL, LINSOL_ITER, LINSOL_RESIDUAL, SURFACE_MASSFLOW, NONPHYSICAL_POINTS )
HISTORY_OUTPUT= ( ITER, RMS_RES, CFL_NUMBER, LINSOL, FLOW_COEFF )
OUTPUT_WRT_FREQ= 2000
SCREEN_WRT_FREQ_INNER= 50
"""


# [su2] mesh keys scaled by --coarsen: cell counts are divided by N, cell sizes multiplied
COUNT_KEYS = ("n_radial_tube", "n_axial_tube", "n_axial_conv", "n_axial_div", "n_axial_ext", "n_radial_ext",
              "n_radial_lip", "n_axial_back")
SIZE_KEYS = ("first_cell_um", "exit_cell_um", "throat_cell_um", "lip_relax_cell_um")


def coarsen_case(case: dict, n: int) -> dict:
    """A copy of the case with an n-times coarser mesh: every cell count / n (at least 2), every
    cell size x n, so the grading and block layout match the full mesh."""
    if n < 1:
        die("--coarsen must be a positive integer")
    case = copy.deepcopy(case)
    s = case["su2"]
    if case.get("geometry", {}).get("noz_type") == "cd_nozzle" and "throat_cell_um" not in s:
        s["throat_cell_um"] = get(case, "geometry", "throat_diam_mm") * 1e3 / 40  # su2/geom default R_t/20
    for k in COUNT_KEYS:
        if k in s:
            s[k] = max(2, round(s[k] / n))
    for k in SIZE_KEYS:
        if k in s:
            s[k] = [v * n for v in s[k]] if isinstance(s[k], list) else s[k] * n
    return case


def init_plan(case: dict):
    """The [su2] initialization ramp for run_case.sh stage su2_init: (coarsen, steps), steps a list
    of (back pressure [Pa], CFL cap, iterations) from a cold start down to back_pres_pa.

    Keys (all optional):
      init_coarsen = 4                    mesh coarsening for the ramp
      init_back_pres_pa = [1000, 100, 10, 1]  pressures before the final back_pres_pa (decreasing,
                                          all above it); default the decades from 1000 Pa down
      init_cfl_max = [20, 50, 100]        CFL cap per step (the last value repeats); a number for all
      init_iterations = 20000             iterations per step (or a list, the last value repeats)
    """
    final = float(get_first(case, ("gas", "su2"), "back_pres_pa"))
    coarsen = int(get(case, "su2", "init_coarsen", 4))
    default = [10.0 ** k for k in range(3, -3, -1) if 10.0 ** k > final * 1.5]
    ps = [float(p) for p in get(case, "su2", "init_back_pres_pa", default)] + [final]
    if coarsen < 1:
        die("su2.init_coarsen must be a positive integer")
    if any(a <= b for a, b in zip(ps, ps[1:])):
        die(f"su2.init_back_pres_pa must decrease and stay above back_pres_pa = {final:g}: got {ps[:-1]}")

    def per_step(key, default):
        v = get(case, "su2", key, default)
        v = [v] if isinstance(v, (int, float)) else list(v)
        if not v or any(x <= 0 for x in v):
            die(f"su2.{key} must be positive (a number or a list)")
        return [v[min(i, len(v) - 1)] for i in range(len(ps))]

    cfl, its = per_step("init_cfl_max", [20, 50, 100]), per_step("init_iterations", 20000)
    return coarsen, [(p, float(c), int(n)) for p, c, n in zip(ps, cfl, its)]


def refine_plan(case: dict):
    """The [su2] full-mesh solver settings: (first-order CFL cap, first-order iterations,
    second-order CFL cap, second-order iterations). run_hpc.sh passes them to its two su2_refine
    jobs; su2.cfg (written as second order) gets the second-order pair.

    Keys (all optional):
      first_order_cfl_max = 100         first order, from the coarse solution
      first_order_iterations = 30000
      second_order_cfl_max = 1000       second order; lower it if SU2 diverges (1 bar N2, SST: 50)
      second_order_iterations = 15000   a lower CFL cap needs more
    """
    out = []
    for key, default in (("first_order_cfl_max", 100), ("first_order_iterations", 30000),
                         ("second_order_cfl_max", 1000), ("second_order_iterations", 15000)):
        v = get(case, "su2", key, default)
        if isinstance(v, bool) or not isinstance(v, (int, float)) or v <= 0:
            die(f"su2.{key} must be a positive number: got {v!r}")
        out.append(int(v) if key.endswith("iterations") else float(v))
    return tuple(out)


def run_dir_name(coarsen: int = 1) -> str:
    """SU2 run directory name under runs/<case name>/: su2, or su2_coarse<N>."""
    return "su2" if coarsen == 1 else f"su2_coarse{coarsen}"


def setup(case_path, runs_dir="runs", coarsen=1) -> Path:
    """Create runs_dir/<case name>/su2/ (su2_coarse<N>/ with coarsen=N) with mesh and su2.cfg.
    Returns the run dir."""
    case_path = Path(case_path).resolve()
    case = load_case(case_path)

    name = get(case, "case", "name")
    if (get(case, "geometry", "dim"), get(case, "geometry", "symmetry")) != (2, "axial"):
        die("only dim=2, symmetry=axial is implemented so far")

    run_dir = Path(runs_dir) / name / run_dir_name(coarsen)
    run_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy(case_path, run_dir / "case.toml")  # provenance: run dir records its inputs
    log(f"case {name} -> {run_dir}")
    if coarsen != 1:
        case = coarsen_case(case, coarsen)
        log(f"coarsened {coarsen}x: " + ", ".join(f"{k} = {case['su2'][k]}"
                                                for k in COUNT_KEYS + SIZE_KEYS if k in case["su2"]))

    mesh.write_mesh(case, case_path, run_dir)  # mesh.geo, mesh.su2, gmsh.log, mesh_quality.txt
    (run_dir / "su2.cfg").write_text(su2_config(case, case_path.name))
    log(f"wrote {run_dir / 'su2.cfg'}")
    return run_dir


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", nargs="?", default="config.toml", help="case file (default: config.toml)")
    ap.add_argument("--runs", default="runs", help="runs directory (default: ./runs)")
    ap.add_argument("--coarsen", type=int, default=1,
                    help="build an N-times coarser mesh in su2_coarse<N>/ (default: 1, the full mesh)")
    ap.add_argument("--init-plan", action="store_true",
                    help="print the su2_init ramp (coarsening, then 'pressure cfl_max iterations' per step) and exit")
    ap.add_argument("--refine-plan", action="store_true",
                    help="print the full-mesh settings, 'cfl_max iterations' for first then second order, and exit")
    args = ap.parse_args(argv)
    if args.init_plan:
        coarsen, steps = init_plan(load_case(args.case))
        print(coarsen)
        for p, c, n in steps:
            print(f"{p:g} {c:g} {n}")
        return
    if args.refine_plan:
        print("{:g} {} {:g} {}".format(*refine_plan(load_case(args.case))))
        return
    setup(args.case, args.runs, args.coarsen)


if __name__ == "__main__":
    main()

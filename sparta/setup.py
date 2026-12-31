#!/usr/bin/env python3
"""Build a SPARTA run directory: DSMC domain and a grid sized from the SU2 solution.

Usage: python sparta/setup.py CASE.toml [--runs RUNS_DIR]
Needs the handoff (RUNS_DIR/<name>/handoff/, from handoff/handoff.py) and writes
RUNS_DIR/<name>/sparta/.

The DSMC domain starts at the coupling plane chosen by the handoff and fills the
rest of the chamber. If the plane is inside the nozzle or capillary (x_c < 0), the
domain includes the rest of it: the nozzle wall and the faceplate are written to
nozzle.surf, read with `read_surf ... clip`, and are diffuse walls at
[su2] wall_temp_K. Its grid is refined so that every cell is smaller than the
local mean free path / cells_per_mfp, using the SU2 solution the handoff read.
The handoff's inflow.sparta is copied in; in.sparta runs the coupled DSMC case,
in.continue continues it from a restart file, in.grid only loads the grid.
"""
import argparse
import math
import shutil
import sys
from pathlib import Path

import numpy as np

if __package__ in (None, ""):  # allow `python sparta/setup.py` as well as `-m sparta.setup`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from handoff.handoff import read_handoff
from lib.common import die, get, load_case, log
from lib.su2_field import Su2Field
from sparta import chamber as schamber
from sparta import grid as sgrid
from sparta import surf as ssurf
from handoff.arc import read_arc
from sparta.gas import DATA, load_gas
from su2.mesh import outer_body


def _auto(case, key, default="auto"):
    """[sparta] key that may be a number or "auto"; returns None for auto."""
    v = get(case, "sparta", key, default)
    return None if v == "auto" else float(v)


def setup(case_path, runs_dir="runs") -> Path:
    case_path = Path(case_path).resolve()
    case = load_case(case_path)
    name = get(case, "case", "name")
    if (get(case, "geometry", "dim"), get(case, "geometry", "symmetry")) != (2, "axial"):
        die("only dim=2, symmetry=axial is implemented so far")

    D = get(case, "geometry", "throat_diam_mm") * 1e-3
    Lx = get(case, "geometry", "chamb_length_cm") * 1e-2
    Rext = get(case, "geometry", "chamb_height_cm") * 1e-2
    ho = read_handoff(Path(runs_dir) / name)
    x_c = ho["x_couple_m"]
    nx, ny = get(case, "sparta", "base_grid")[:2]
    k = get(case, "sparta", "cells_per_mfp", 3)
    ppc_target = get(case, "sparta", "ppc_target", 20)
    tau_frac = get(case, "sparta", "dt_tau_frac", 0.2)
    cell_frac = get(case, "sparta", "dt_cell_frac", 0.5)
    if not x_c < Lx:
        die(f"handoff coupling plane x = {x_c*1e3:.3g} mm is past the chamber: rerun handoff/handoff.py")

    vtu = Path(ho["su2_vtu"])
    arc_mode = ho.get("coupling", "plane") == "arc"
    hdir = Path(runs_dir) / name / "handoff"
    inflow_file = hdir / ("arc.csv" if arc_mode else "inflow.sparta")
    if not vtu.is_file() or not inflow_file.is_file():
        die(f"{vtu} or {inflow_file} is missing: rerun handoff/handoff.py")

    gas = load_gas(get(case, "gas", "species_file"))
    T_wall = float(get(case, "su2", "wall_temp_K"))
    log(f"reading SU2 solution {vtu}")
    field = Su2Field(vtu)  # whole SU2 domain: the nozzle wall comes from its outline

    # nozzle walls inside the box: the solid region gets no refinement and no particles
    walls = None
    solid = lambda x, y: np.zeros(np.shape(x), bool)
    if arc_mode:
        # the box spans the whole chamber, from the backplane (an inserted nozzle) or from just
        # inside the nozzle body (a flat faceplate at x = 0); the SU2 region inside the arc, the
        # inside of the nozzle and the nozzle body are one closed surface (sparta/surf.arc_body)
        R_e = float(ho["r_exit_m"])
        R_o, L_d = outer_body(case, R_e)
        x_back = -L_d if R_o else -R_e
        arc = read_arc(inflow_file)
        wall = None
        x_end = float(arc["x2"][-1])
        if x_end < 0:
            # breakdown inside the nozzle: the arc ends on the nozzle wall, and the wall from there to
            # the exit is a wall. With a flat faceplate the box starts just upstream of the arc's end,
            # inside the nozzle body; around an inserted nozzle it still starts at the backplane
            wall = ssurf.wall_profile(field, x_end)
            wall[1][0] = float(arc["r2"][-1])  # the arc's own end point
            if not R_o:
                x_back = x_end - float(arc["r2"][-1])
        box = (x_back, Lx, 0.0, Rext)
        pts, types, custom = ssurf.arc_body(arc, R_e, x_back, box, R_o, wall=wall)
        walls = dict(T=T_wall, arc=True, pts=pts, types=types, custom=custom, n_arc=len(arc["x1"]),
                     r_exit=R_e, R_o=R_o, L_d=L_d, x_end=x_end)
        solid = ssurf.polygon_test(pts)
    else:
        box = (x_c, Lx, 0.0, Rext)
        if x_c < 0:
            if outer_body(case, field.r_top([x_c])[0])[0]:
                die("a coupling plane inside an inserted nozzle (geometry.noz_depth_mm) is not supported: "
                    "use [handoff] coupling = \"arc\", or a plane downstream of the exit")
            x_w, r_w = ssurf.wall_profile(field, x_c)
            walls = dict(T=T_wall, pts=ssurf.outline(x_w, r_w, box),
                         r_plane=float(r_w[0]), r_exit=float(r_w[-1]), n_wall=len(x_w) - 1)
            solid = ssurf.solid_test(x_w, r_w)
    # the outer wall (yhi) is in the gas from the backplane around an inserted nozzle, or from the
    # faceplate (x = 0) with a flat one: upstream of it the nozzle body covers yhi (surf.arc_body,
    # surf.outline), and those walls can't pump
    inserted = bool(walls and walls.get("R_o"))
    x_open = box[0] if inserted else max(box[0], 0.0)
    ch = schamber.chamber_model(case, gas, ho["mdot_net"], box, x_open)

    def props(rho, T, u, v):
        n = rho / gas.mass
        # chamber gas the SU2 solution doesn't have: the grid must resolve it too
        if ch["mode"] == "pump":
            n = np.maximum(n, ch["n_bg"])
        elif ch["mode"] == "reservoir":
            n = n + ch["n_bg"]
        lam = gas.mean_free_path(n, T)
        cbar = gas.mean_speed(T)
        return dict(n=n, T=T, lam=lam, tau=lam / cbar, speed=np.hypot(u, v) + cbar)

    def sampler(x, y):
        p = props(**field.sample(x, y))
        s = solid(x, y)  # inside the nozzle body: no gas
        if s.any():
            p.update(n=np.where(s, 0.0, p["n"]), T=np.where(s, 0.0, p["T"]),
                     lam=np.where(s, np.inf, p["lam"]), tau=np.where(s, np.inf, p["tau"]),
                     speed=np.where(s, 0.0, p["speed"]))
        return p

    # SU2 nodes in the DSMC gas (not inside the arc, where the dense core would refine the body)
    inside = (field.xy[:, 0] >= box[0]) & ~solid(field.xy[:, 0], field.xy[:, 1])
    nodes = props(**{q: a[inside] for q, a in field.nodes.items()})
    nodes.update(x=field.xy[inside, 0], y=field.xy[inside, 1])

    depth = sgrid.max_depth(nx, ny)
    if "max_levels" in case["sparta"]:
        depth = min(depth, get(case, "sparta", "max_levels"))
    log(f"refining {nx} x {ny} base grid to dx <= lambda/{k}, at most {depth} levels")
    g = sgrid.build(box, nx, ny, sampler, nodes, k, depth)

    # ---- particles and timestep ---------------------------------------------
    dx, dy = g.size()
    d = g.data
    # with `global weight cell radius`, particles per cell = 2 pi n dy / fnum
    ndy = 2 * np.pi * d["n"] * dy
    gas_cell = d["n"] > 0  # cells whose centre is in the flow (not inside the nozzle body)
    ref = gas_cell & (g.level > 1) if (gas_cell & (g.level > 1)).any() else gas_cell
    fnum_ppc = np.percentile(ndy[ref], 10) / ppc_target
    # memory budget: never more than max_particles at steady state (~100-200 bytes each)
    max_particles = float(get(case, "sparta", "max_particles", 5e6))
    fnum_mem = ndy.sum() / max_particles
    fnum_rec = max(fnum_ppc, fnum_mem)
    with np.errstate(divide="ignore"):
        dt_rec = float(np.min(np.minimum(tau_frac * d["tau"],
                                         cell_frac * np.minimum(dx, dy) / d["speed"])))
    fnum = _auto(case, "fnum") or fnum_rec
    dt = _auto(case, "timestep_s") or dt_rec
    ppc = ndy / fnum

    # ---- run length and output ---------------------------------------------
    run_steps = int(get(case, "sparta", "run_steps", 1000))
    hold = adapt_hold(case)
    hold["images"] = hold_images(case, box, hold["steps"], float(d["n"].max()))
    pre = pre_run_steps(hold)
    io = output_settings(case, pre, run_steps)
    out_every, avg_steps, sample_every, restart_every = (
        io[k] for k in ("out_every", "avg_steps", "sample_every", "restart_every"))
    out = output_steps(pre, run_steps, out_every)

    # ---- write run directory ------------------------------------------------
    run_dir = Path(runs_dir) / name / "sparta"
    run_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy(case_path, run_dir / "case.toml")
    stem = Path(get(case, "gas", "species_file")).stem
    for ext in ("species", "vss"):
        shutil.copy(DATA / f"{stem}.{ext}", run_dir / f"{stem}.{ext}")
    if schamber.multi(ch):  # beam + background species
        for fname, text in schamber.species_files(ch, stem).items():
            (run_dir / fname).write_text(text)
    # cells inside the nozzle body have no gas: lambda 0 there (SPARTA cannot read inf)
    g.write(run_dir / "grid.sparta", {"lambda": np.where(np.isfinite(d["lam"]), d["lam"], 0.0), "su2_nrho": d["n"]})
    for stale in ("nozzle.surf", "body.surf", "inflow.sparta", "arc.csv"):  # from an earlier setup
        if (run_dir / stale).exists():
            (run_dir / stale).unlink()
    if walls and walls.get("arc"):
        ssurf.write_typed_surf(run_dir / "body.surf", walls["pts"], walls["types"], walls["custom"],
                               header=f"Generated by sparta/setup.py from {case_path.name}: the SU2 region inside "
                                      f"the coupling arc (type {ssurf.ARC}), the nozzle and its body (type "
                                      f"{ssurf.WALL}).\nClosed outline, clipped to the box by read_surf ... clip. "
                                      f"Custom columns per line: nrho [1/m3], vstream (3) [m/s], temp [K].")
        shutil.copy(inflow_file, run_dir / "arc.csv")
    else:
        if walls:
            ssurf.write_surf(run_dir / "nozzle.surf", walls["pts"],
                             header=f"Generated by sparta/setup.py from {case_path.name}: nozzle wall from the "
                                    f"coupling plane to the exit, and the faceplate.\nClosed outline, clipped "
                                    f"to the box by read_surf ... clip.")
        shutil.copy(inflow_file, run_dir / "inflow.sparta")
    (run_dir / "in.grid").write_text(in_grid(case_path.name, box, gas.species, stem, fnum, dt, walls, ch))
    (run_dir / "in.sparta").write_text(in_run(case_path.name, box, gas.species, stem, fnum, dt,
                                              run_steps, hold=hold, walls=walls, chamber=ch, **io))
    (run_dir / "in.continue").write_text(in_continue(case_path.name, stem, run_steps, walls=walls,
                                                     chamber=ch, species=gas.species, **io))
    (run_dir / "paraview_grid.txt").write_text(paraview_grid(case_path.name, box))
    (run_dir / "flow_columns.txt").write_text(flow_columns_text(case_path.name, ch, gas.species))

    # ---- report -------------------------------------------------------------
    per_level = np.bincount(g.level)[1:]
    rep = [
        f"case {name}: {gas.species}, D = {D*1e3:g} mm",
        f"domain x = [{box[0]*1e3:.4g}, {Lx*1e3:.4g}] mm, r = [0, {Rext*1e3:.4g}] mm; "
        + (f"coupling arc from x = {x_c*1e3:.4g} mm ({x_c/D:.4g} D) on the axis to "
           + ("the lip" if walls["x_end"] >= 0 else
              f"the nozzle wall at x = {walls['x_end']*1e3:.4g} mm ({walls['x_end']/D:.4g} D)")
           + f", {walls['n_arc']} lines"
           if arc_mode else f"coupling plane at x = {x_c/D:.4g} D"),
        (f"walls: the SU2 region inside the arc (removes particles that reach it) and the nozzle "
         + (f"body, outer radius {walls['R_o']*1e3:.4g} mm, {walls['L_d']*1e3:.4g} mm out of the backplane "
            f"(xlo, a wall)" if walls["R_o"] else "with a flat faceplate at the exit")
         + ("" if walls["x_end"] >= 0 else ", its bore wall from the arc's end to the lip")
         + f"; diffuse at {walls['T']:g} K (body.surf)" if arc_mode else
         f"walls: nozzle from r = {walls['r_plane']*1e3:.4g} mm at the plane to {walls['r_exit']*1e3:.4g} mm "
         f"at the exit ({walls['n_wall']} lines), and the faceplate; diffuse at {walls['T']:g} K (nozzle.surf)"
         if walls else "walls: none (the plane is in the chamber; xlo is open)"),
        schamber.report(ch),
        f"grid: {len(g.level)} cells over {g.nlevels} levels "
        f"({', '.join(f'L{i+1}:{c}' for i, c in enumerate(per_level))})",
        f"  cell size {np.min(dx)*1e6:.3g} um (finest) to {np.max(dx)*1e6:.3g} um (base)",
        f"  mean free path in domain {d["lam"].min()*1e6:.3g} um to {d["lam"][gas_cell].max()*1e3:.3g} mm",
        f"fnum     {fnum:.3g}" + ("" if fnum == fnum_rec else f"  (recommended {fnum_rec:.3g})")
        + (f"  [raised from {fnum_ppc:.3g} to keep <= {max_particles:.3g} particles]"
           if fnum_mem > fnum_ppc else ""),
        f"  particles/cell: refined cells median {np.median(ppc[ref]):.3g}, "
        f"10th pct {np.percentile(ppc[ref], 10):.3g}; all gas cells min {ppc[gas_cell].min():.3g}"
        + (f"; {int((~gas_cell).sum())} cells inside the {'arc or ' if arc_mode else ''}nozzle body" if walls else ""),
        f"  steady-state particles ~ {ppc.sum():.3g} (~{ppc.sum() * 200 / 1e9:.2g} GB at 200 B each)",
        f"timestep {dt:.3g} s" + ("" if dt == dt_rec else f"  (recommended {dt_rec:.3g})"),
        f"inflow (from the handoff, {ho['mode']} {'' if arc_mode else 'plane'}): SU2 net mass flow {ho['mdot_net']:.4g} kg/s, "
        f"emitted (one-sided) {ho['mdot_inward']:.4g} kg/s; axis Kn_GLL {'where the arc meets the axis' if arc_mode else 'at the plane'} {ho['kn_at_plane']:.3g}",
        (f"hold: {hold['steps']} steps ({hold['steps'] * dt:.3g} s) without output, then "
         + ((f"{hold['cycles']} adaptation cycles over {hold['adapt_steps']} steps, each adapting the grid "
             if hold["adapt_steps"] else "adapt the grid ")
            + f"to the particle count averaged over the last {hold['window']} steps "
            f"(refine > {hold['refine']:g}, coarsen < {hold['coarsen']:g} particles)"
            if hold["adapt"] else "no grid adaptation")
         if pre else "hold: none"),
        (f"images: image.<step>.ppm every {hold['images']['every']} steps of the hold, "
         f"{hold['images']['width']} x {hold['images']['height']} px, "
         + ("particles (red on black)" if hold["images"]["style"] == "particles" else
            f"log10 n from {hold['images']['lo']:g} to {hold['images']['hi']:g}")
         if hold["images"] else "images: none"),
        f"run: {run_steps} steps ({run_steps * dt:.3g} s); output every {out_every} (averaged over the "
        f"last {avg_steps}, sampled every {sample_every}); restart file every {restart_every}"
        + ("" if io["restart_keep_all"] else " (two files, overwritten in turn)") + f"; "
        f"one transit of the box at the max inflow speed takes {(Lx - max(x_c, 0.0)) / max(ho['u_max'], 1.0) / dt:.3g} steps",
        f"  {out['dumps']} averaged dumps, steps {out['start'] + out_every} to {out['last']}"
        + (f"; steps {pre} to {out['start']} run without averaging to reach a multiple of output_every"
           if out["start"] > pre else "")
        + (f"; the last {out['tail']} steps are in no dump" if out["tail"] else ""),
    ]
    if arc_mode:
        rep.append(f"arc check, after the first dumps: python sparta/arc_check.py {run_dir} (the DSMC gas "
                   f"next to the arc against SU2)")
    for line in rep:
        log(line)
    warn = []
    if g.unresolved:
        warn.append(f"{g.unresolved} cells still exceed lambda/{k} at the level limit "
                    f"(worst by {g.worst:.2g}x): use a finer base_grid, or a SPARTA build with "
                    f"64-bit cell IDs (-DSPARTA_BIGBIG) and a higher max_levels")
    if not arc_mode and "x_breakdown_m" in ho and x_c > ho["x_breakdown_m"]:
        warn.append(f"Kn_GLL first exceeds {ho['kn_threshold']} at {ho['x_breakdown_m']/D:.3g} D, "
                    f"upstream of the coupling plane: SU2 is not reliable there, use "
                    f"x_couple_D < {ho['x_breakdown_m']/D:.3g} or \"auto\"")
    if ppc.sum() > 1.01 * max_particles:
        warn.append(f"fnum = {fnum:.3g} gives ~{ppc.sum():.3g} particles, over max_particles = "
                    f"{max_particles:.3g}: this may not fit in memory")
    if fnum_mem > fnum_ppc:
        warn.append(f"the particle budget (max_particles = {max_particles:.3g}) leaves the refined "
                    f"cells {np.percentile(ppc[ref], 10):.2g} particles (10th pct) instead of "
                    f"{ppc_target}: results will be noisier; shrink the domain or raise max_particles")
    if fnum > 2 * fnum_rec or dt > 2 * dt_rec:
        warn.append("fnum/timestep are well above the recommended values")
    for w in warn:
        log(f"WARNING: {w}")
    (run_dir / "setup.log").write_text("\n".join(rep + [f"WARNING: {w}" for w in warn]) + "\n")
    log(f"wrote {run_dir}")
    return run_dir


_ARC_READ = ("type custom nrho float 0 custom vstream float 3 custom temp float 0")
# fix emit/surf names the custom attributes density / vstream / temperature (since 24Sep2025;
# 20Jan2025 calls them nrho / temp). Needs SPARTA from Dec 2025 or later: 24Sep2025 segfaults on
# any `custom` option and ignores the custom temperature (sparta/README.md#sparta-version).
_ARC_EMIT = "custom density s_nrho custom vstream s_vstream custom temperature s_temp"


def _arc_collide(walls) -> str:
    """Collision models of the body's two kinds of lines and of the box face behind it."""
    return f"""group           arc surf type 2
group           body surf type 1
surf_collide    wall diffuse {walls['T']:g} 1.0
surf_collide    arc vanish
surf_modify     body collide wall
surf_modify     arc collide arc
bound_modify    xlo collide wall
"""


def _walls(walls) -> str:
    """Nozzle wall + faceplate surface and its collision model (empty without walls)."""
    if not walls:
        return ""
    if walls.get("arc"):
        return f"""
# the SU2 region inside the coupling arc (type 2: emits the SU2 state, removes particles that
# reach it) and the nozzle with its body (type 1: diffuse walls at the SU2 wall temperature).
# xlo is {"the backplane" if walls.get("R_o") else "inside the nozzle body"}: a wall too.
read_surf       body.surf {_ARC_READ} clip
{_arc_collide(walls)}"""
    return f"""
# nozzle wall (coupling plane -> exit) and faceplate, diffuse at the SU2 wall temperature
read_surf       nozzle.surf clip
surf_collide    wall diffuse {walls['T']:g} 1.0
surf_modify     all collide wall
"""


def _walls_restart(walls) -> str:
    """After read_restart: the surfaces (with their groups and custom values) are in the restart
    file, their collision models are not."""
    if not walls:
        return ""
    if walls.get("arc"):
        return "\n".join(l for l in _arc_collide(walls).splitlines() if not l.startswith("group")) + "\n"
    return f"""surf_collide    wall diffuse {walls['T']:g} 1.0
surf_modify     all collide wall
"""


def _inflow(walls, chamber) -> str:
    """The SU2 inflow: from the arc lines (fix emit/surf), or from the xlo face (emit/face/file)."""
    mix = schamber.inflow_mixture(chamber)
    if walls and walls.get("arc"):
        return ("# each arc line emits the SU2 state at its middle (custom values from body.surf). Needs a\n"
                "# SPARTA that uses the custom temperature for the thermal speed (sparta/README.md).\n"
                f"fix             inflow emit/surf {mix} arc {_ARC_EMIT}\n")
    return f"fix             inflow emit/face/file {mix} xlo inflow.sparta XLO\n"


def _boundary(chamber, walls) -> str:
    """boundary styles: xlo open (the coupling plane) or a wall (arc coupling); the rest from the chamber."""
    bnd = (chamber["boundary"] if chamber else "o ao p").split()
    if walls and walls.get("arc"):
        bnd[0] = "s" + (bnd[0][-1])
    return " ".join(bnd)


def in_grid(case_name, box, species, stem, fnum, dt, walls=None, chamber=None) -> str:
    xlo, xhi, ylo, yhi = box
    bnd = _boundary(chamber, walls)
    return f"""\
# Generated by sparta/setup.py from {case_name} -- edit the case file, not this.
# Mesh check: loads the DSMC domain and grid, no flow yet. The inflow from SU2 at
# the coupling plane (xlo) still needs to be added.
#   mpirun -n N spa_mpi -in in.grid    ->  grid.dump (cells, SU2 mean free path)

seed            12345
dimension       2

# xlo = coupling plane (inflow + outflow), ylo = axis, xhi/yhi = chamber end and outer wall
boundary        {bnd}
create_box      {xlo:.10g} {xhi:.10g} {ylo:.10g} {yhi:.10g} -0.5 0.5
# gridcut 0: each rank keeps only its own cells and their neighbours, not a copy of the
# whole grid (the default -1). Needs the clumped assignment that balance_grid rcb gives:
# SPARTA (Nov 2026 on) warns after read_grid that it could not acquire ghost cells because the
# partition is not clumped; the balance_grid right after it fixes that.
global          gridcut 0.0
read_grid       grid.sparta custom lambda float 0 custom su2_nrho float 0
balance_grid    rcb cell
{_walls(walls)}
global          weight cell radius
global          fnum {fnum:.4g}
{schamber.gas_block(chamber, species, stem)}timestep        {dt:.4g}
{schamber.boundary_cmds(chamber)}
dump            cells grid all 1 grid.dump id xlo ylo xhi yhi g_lambda g_su2_nrho
run             0
"""


def paraview_grid(case_name, box) -> str:
    """Grid description for SPARTA's tools/paraview/grid2paraview.py (see sparta/to_paraview.sh):
    the box, and the final grid that in.sparta / in.continue write with write_grid."""
    xlo, xhi, ylo, yhi = box
    return f"""\
# Generated by sparta/setup.py from {case_name}: grid description for grid2paraview.py.
# grid_final.sparta is written at the end of in.sparta and in.continue (the adapted grid the
# flow dumps are on); sparta/to_paraview.sh recovers it from a restart file if it is missing.
dimension       2
create_box      {xlo:.10g} {xhi:.10g} {ylo:.10g} {yhi:.10g} -0.5 0.5
read_grid       grid_final.sparta
"""


def adapt_hold(case) -> dict:
    """[sparta] hold/adapt settings: a transient hold of hold_steps, then grid adaptation to the
    particle count averaged over adapt_window steps.

    With adapt_steps > 0, the adaptation is a phase of its own after the hold: adapt_cycles
    (default 4) blocks of adapt_steps / adapt_cycles steps, each ending with adapt_grid, so the
    particles settle onto each new grid before the next adaptation. Without it, adapt_grid runs
    once, over the last adapt_window steps of the hold."""
    ppc = get(case, "sparta", "ppc_target", 20)
    h = dict(steps=int(get(case, "sparta", "hold_steps", 0)),
             adapt=bool(get(case, "sparta", "adapt", True)),
             window=int(get(case, "sparta", "adapt_window", 1000)),
             refine=float(get(case, "sparta", "adapt_refine_count", 4 * ppc)),
             coarsen=float(get(case, "sparta", "adapt_coarsen_count", ppc)),
             adapt_steps=int(get(case, "sparta", "adapt_steps", 0)),
             cycles=int(get(case, "sparta", "adapt_cycles", 4)))
    if h["steps"] < 0 or h["adapt_steps"] < 0:
        die("sparta.hold_steps and adapt_steps must be >= 0")
    if h["adapt_steps"] and not h["adapt"]:
        die("sparta.adapt_steps needs adapt = true")
    if h["adapt_steps"]:
        if h["cycles"] < 1 or h["adapt_steps"] % h["cycles"]:
            die(f"sparta.adapt_cycles = {h['cycles']} must be positive and divide adapt_steps = {h['adapt_steps']}")
        cycle = h["adapt_steps"] // h["cycles"]
        # the averaging fix writes on multiples of the window, counted from step 0
        if not 0 < h["window"] <= cycle or cycle % h["window"] or h["steps"] % h["window"]:
            die(f"sparta.adapt_window = {h['window']} must divide hold_steps and each adaptation cycle "
                f"(adapt_steps / adapt_cycles = {cycle})")
    elif h["steps"] and h["adapt"]:
        if not 0 < h["window"] <= h["steps"] or h["steps"] % h["window"]:
            die("sparta.adapt_window must be positive and divide hold_steps")
    if h["adapt"] and (h["steps"] or h["adapt_steps"]) and not h["coarsen"] < h["refine"]:
        die("sparta.adapt_coarsen_count must be below adapt_refine_count")
    if not h["adapt"]:
        h["adapt_steps"] = 0
    return h


def pre_run_steps(hold) -> int:
    """Steps before the averaged run starts: the hold plus any adaptation phase."""
    return hold["steps"] + hold.get("adapt_steps", 0)


def output_settings(case, pre, run_steps) -> dict:
    """[sparta] output settings of the averaged run, checked: out_every (output_every), avg_steps
    (average_steps), sample_every, restart_every. pre: steps before the averaged run."""
    out_every = int(get(case, "sparta", "output_every", math.gcd(pre, run_steps) if pre else run_steps))
    avg_steps = int(get(case, "sparta", "average_steps", max(out_every // 2, 1)))
    sample_every = int(get(case, "sparta", "sample_every", 1))
    restart_every = int(get(case, "sparta", "restart_every", run_steps))
    if restart_every <= 0 or out_every <= 0:
        die("sparta.output_every and restart_every must be positive")
    if not 0 < avg_steps <= out_every:
        die("sparta.average_steps must be between 1 and output_every")
    if sample_every < 1 or avg_steps % sample_every or out_every % sample_every:
        die(f"sparta.sample_every = {sample_every} must divide average_steps = {avg_steps} and "
            f"output_every = {out_every}")
    if run_steps < 2:
        die("sparta.run_steps must be at least 2")
    if output_steps(pre, run_steps, out_every)["dumps"] < 1:
        die(f"sparta.run_steps = {run_steps} ends before the first averaged output: dumps fall on "
            f"multiples of output_every = {out_every}, and the averaging starts at the first one after "
            f"the hold (step {output_steps(pre, run_steps, out_every)['start']})")
    return dict(out_every=out_every, avg_steps=avg_steps, sample_every=sample_every, restart_every=restart_every,
                restart_keep_all=bool(get(case, "sparta", "restart_keep_all", False)))


def output_steps(pre, run_steps, out_every) -> dict:
    """When in.sparta's averaged output falls. Dumps are on multiples of output_every counted from
    step 0, so the averaging starts at the first multiple at or after the hold and adaptation (pre
    steps); the run ends at pre + run_steps. start: step the averaging starts from; dumps: number
    of complete averaged windows; last: step of the last dump; tail: steps after it."""
    start = -(-pre // out_every) * out_every
    end = pre + run_steps
    dumps = max((end - start) // out_every, 0)
    last = start + dumps * out_every
    return dict(start=start, end=end, dumps=dumps, last=last, tail=end - last if dumps else 0)


def hold_images(case, box, hold_steps, n_max):
    """[sparta] image_* settings for snapshots of the transient hold, or None.

    Picture size: in 2D the SPARTA box is 1 m deep in z, and dump image scales the picture to
    2 x the largest box dimension, so without a zoom the domain fills a few % of the frame.
    zoom = 2 max(Lx, Ly, 1 m) / (height of the picture in metres) makes the box fill it."""
    every = int(get(case, "sparta", "image_every", 0))
    if not every:
        return None
    style = get(case, "sparta", "image_style", "particles")
    if style not in ("particles", "density"):
        die('sparta.image_style must be "particles" or "density"')
    if every < 0 or not hold_steps:
        die("sparta.image_every needs a positive value and a transient hold (hold_steps > 0)")
    xlo, xhi, ylo, yhi = box
    Lx, Ly = xhi - xlo, yhi - ylo
    width = int(get(case, "sparta", "image_width", 1600))
    height = 2 * round(width * Ly / Lx / 2)  # even, for movie encoders
    zoom = 0.99 * 2 * max(Lx, Ly, 1.0) / max(Ly, Lx * height / width)
    avg = int(get(case, "sparta", "image_avg_steps", min(100, every)))
    if not 0 < avg <= every:
        die("sparta.image_avg_steps must be between 1 and image_every")
    hi_auto = math.ceil(math.log10(max(n_max, 1.0)))
    lo, hi = (float(v) for v in get(case, "sparta", "image_log_range", [hi_auto - 5, hi_auto]))
    if not lo < hi:
        die("sparta.image_log_range must be [low, high] with low < high (log10 of 1/m3)")
    # particles: one dot each, image_pdiam_px pixels across (pdiam is in metres)
    px = Ly / height
    pdiam = float(get(case, "sparta", "image_pdiam_px", 1.5)) * px
    return dict(style=style, every=every, avg=avg, width=width, height=height, zoom=zoom, lo=lo, hi=hi,
                pdiam=pdiam, sdiam=2 * px / min(Lx, Ly))


def _images_on(img, walls=None) -> str:
    """Start the hold snapshots as PPM images: the particles (stock SPARTA look: red dots on
    black, walls grey), or log10 number density per cell, averaged."""
    if img.get("style", "particles") == "particles":
        surf = f" &\n                surf one {img['sdiam']:.3g}" if walls else ""
        return f"""# ---- images of the transient hold -------------------------------------------------------
# image.<step>.ppm every {img['every']} steps: every particle as a red dot ({img['pdiam']:.3g} m across) on black{", nozzle wall grey" if walls else ""}.
# PPM because this SPARTA build has no JPEG/PNG; convert with ImageMagick (sparta/README.md).
# zoom: the 2D box is 1 m deep in z and the picture is scaled to that, so zoom fits it to the domain.
dump            img image all {img['every']} image.*.ppm type type pdiam {img['pdiam']:.4g} &
                size {img['width']} {img['height']} zoom {img['zoom']:.6g} box no 0.0{surf}
dump_modify     img pad 7 backcolor black

"""
    return f"""# ---- images of the transient hold -------------------------------------------------------
# image.<step>.ppm every {img['every']} steps: log10 number density per cell, averaged over the
# {img['avg']} steps before each image, white = 1e{img['lo']:g} /m3 or less, navy = 1e{img['hi']:g} /m3 or more.
# PPM because this SPARTA build has no JPEG/PNG; convert with ImageMagick (sparta/README.md).
# zoom: the 2D box is 1 m deep in z and the picture is scaled to that, so zoom fits it to the domain.
compute         img grid all gas nrho
variable        img_lgn grid log(c_img[1]+{10 ** img['lo']:.4g})
fix             img ave/grid all 1 {img['avg']} {img['every']} v_img_lgn
dump            img image all {img['every']} image.*.ppm type type particle no grid f_img &
                size {img['width']} {img['height']} zoom {img['zoom']:.6g} box no 0.0
dump_modify     img pad 7 backcolor white &
                cmap grid {img['lo']:g} {img['hi']:g} cf 0.0 5 min white 0.25 lightsteelblue 0.5 cornflowerblue 0.75 royalblue max navy

"""


def _images_off(img) -> str:
    """End of the hold: stop the images (before the grid changes)."""
    if img.get("style", "particles") == "particles":
        return "# end of the hold: stop the images\nundump          img\n\n"
    return """# end of the hold: stop the images (before the grid changes)
undump          img
unfix           img
variable        img_lgn delete
uncompute       img

"""


# The columns of flow.<step>.dump: (SPARTA column, name in ParaView, units, description).
# f_avg[1-6] are, in this order (_averaging): compute g nrho massrho u v, compute th temp, then
# compute g w. w comes last so that runs set up before it existed keep f_avg[1-5].
_FLOW_COLUMNS = [
    ("id", "id", "-", "SPARTA cell ID"),
    ("xc", "xc", "m", "cell centre, axial (x = 0 at the nozzle exit)"),
    ("yc", "yc", "m", "cell centre, radius"),
    ("f_avg[1]", "number_density", "1/m3", "number density"),
    ("f_avg[2]", "mass_density", "kg/m3", "mass density"),
    ("f_avg[3]", "axial_velocity", "m/s", "mass-averaged x velocity"),
    ("f_avg[4]", "radial_velocity", "m/s", "mass-averaged y (radial) velocity"),
    ("f_avg[5]", "temperature", "K", "translational temperature, about the mean velocity"),
    ("f_avg[6]", "azimuthal_velocity", "m/s",
     "mass-averaged z (azimuthal) velocity: 0 on average without swirl; to_paraview.sh needs it "
     "to pool the dump temperatures exactly"),
    ("g_su2_nrho", "su2_number_density", "1/m3",
     "SU2 number density the grid was sized with (with the chamber gas); 0 in cells adapt_grid made"),
    ("g_lambda", "su2_mean_free_path", "m",
     "mean free path from it; 0 in the nozzle body and in cells adapt_grid made"),
]
# per-species columns with a background gas: chamber.species_columns labels them <q>_<species>
_SPECIES_COLUMNS = {"nrho": ("number_density", "1/m3", "number density"),
                    "u": ("axial_velocity", "m/s", "mass-averaged x velocity"),
                    "v": ("radial_velocity", "m/s", "mass-averaged y (radial) velocity"),
                    "w": ("azimuthal_velocity", "m/s", "mass-averaged z (azimuthal) velocity"),
                    "T": ("temperature", "K", "translational temperature")}


def flow_columns(chamber=None, species=None) -> list:
    """Columns of flow.<step>.dump in order: (SPARTA name, physical name, units, description).
    Both the dump command and flow_columns.txt (the names sparta/to_paraview.sh gives the
    columns in ParaView) come from this list."""
    cols = list(_FLOW_COLUMNS)
    first = 1 + sum(c.startswith("f_avg[") for c, *_ in _FLOW_COLUMNS)  # per-species f_avg follow
    _, _, labels = schamber.species_columns(chamber, species)
    for i, label in enumerate(labels):
        q, sid = label.split("_", 1)
        name, unit, what = _SPECIES_COLUMNS[q]
        cols.append((f"f_avg[{first + i}]", f"{name}_{sid}", unit, f"{what} of {sid}"))
    return cols


def flow_columns_text(case_name, chamber=None, species=None) -> str:
    """flow_columns.txt: what each column of flow.<step>.dump is. sparta/to_paraview.sh renames
    each column (first field) to its physical name (second field) in the ParaView files."""
    rows = [("# dump column", "ParaView name", "units", "description")] + flow_columns(chamber, species)
    return (f"# Generated by sparta/setup.py from {case_name}: the columns of flow.<step>.dump.\n"
            "# The f_avg columns are time averages over the average_steps before each dump.\n"
            "# sparta/to_paraview.sh gives each column its ParaView name (second field).\n"
            + "".join(f"{c:<16}{n:<30}{u:<7}{d}\n" for c, n, u, d in rows))


def _averaging(out_every, avg_steps, chamber=None, species=None, sample_every=1) -> str:
    """Time-averaged flow field and its dump. With several species, per-species n, u, v, w and T
    follow the existing columns. Samples every sample_every steps of the last avg_steps."""
    computes, refs, labels = schamber.species_columns(chamber, species)
    cols = " ".join(c for c, *_ in flow_columns(chamber, species))
    note = ("# flow.*.dump columns after g_lambda: " + " ".join(labels) + "\n") if labels else ""
    sampling = (f"# each dump: the mean of {avg_steps // sample_every} samples, one every {sample_every} steps of the "
                f"last {avg_steps}\n" if sample_every > 1 else "")
    return f"""\
compute         g grid all gas nrho massrho u v w
compute         th thermal/grid all gas temp
{computes}{note}{sampling}fix             avg ave/grid all {sample_every} {avg_steps // sample_every} {out_every} c_g[1] c_g[2] c_g[3] c_g[4] c_th[1] c_g[5]{refs}
dump            flow grid all {out_every} flow.*.dump {cols}
"""


def _housekeeping(restart_every, nlog, keep_all=False) -> str:
    """Stats, load balancing and restart files: two that overwrite each other in turn (one is
    always complete if the job dies while writing), or with keep_all one per restart step."""
    files = "restart.*.sparta" if keep_all else "restart.a.sparta restart.b.sparta"
    return f"""\
stats           {nlog}
stats_style     step cpu np nattempt ncoll
stats_modify    flush yes          # write each stats line to the log at once (tail -f shows progress)
fix             lb balance {max(nlog * 2, 1)} 1.1 rcb part
restart         {restart_every} {files}
"""


_FINAL_GRID = """\

# ---- final grid: the cells as they stand at the end (after any adaptation) ---------------
# grid_final.sparta: the grid in read_grid format; with paraview_grid.txt it is what
# sparta/to_paraview.sh hands grid2paraview.py (grid.sparta is the grid before adaptation).
# grid_final.<step>.dump: one line per cell, bounds as in grid.dump, plus the flow volume
# (axisymmetric weighting). run 0 writes it without moving the particles; the flow dump is
# removed first so run 0 does not write it again at this step.
write_grid      grid_final.sparta
undump          flow
dump            gridfinal grid all 1 grid_final.*.dump id xlo ylo xhi yhi vol
run             0
undump          gridfinal
"""


_FIRST_STEP_NOTE = """\
# One step before the averaged output is defined: SPARTA always dumps on the first step of
# a run that falls on a multiple of the dump interval, which would write an empty average.
run             1
"""


def _average_count(hold, window_note) -> str:
    """Particle count per cell, averaged over the next adapt_window steps."""
    return f"""\
# particle count per cell, averaged over {window_note}
compute         hold_n grid all gas n
fix             hold_n ave/grid all 1 {hold['window']} {hold['window']} c_hold_n[1]
run             {hold['window']}
"""


def _adapt(hold) -> str:
    """adapt_grid on the averaged count, then rebalance."""
    return f"""\
adapt_grid      all refine coarsen value f_hold_n {hold['refine']:g} {hold['coarsen']:g} combine sum
unfix           hold_n
uncompute       hold_n
balance_grid    rcb part
"""


_ADAPT_NOTE = """\
# refine cells holding > {refine:g} particles, merge sibling cells holding < {coarsen:g} in total.
# Refinement stops at the cell-ID bit limit (cells already at the finest level stay);
# new cells get 0 in the SU2 columns g_su2_nrho, g_lambda.
"""


def _hold_block(hold, walls=None) -> str:
    """Transient hold, then grid adaptation to where the particles are: once at the end of the
    hold, or (adapt_steps) in adapt_cycles blocks after it."""
    if not hold["steps"] and not hold.get("adapt_steps"):
        return ""
    img = hold.get("images")
    on, off = (_images_on(img, walls), _images_off(img)) if img else ("", "")
    txt = f"""\
{on}# ---- transient hold: let the jet fill the box before averaging -------------------------
"""
    if not hold["adapt"]:
        return txt + f"run             {hold['steps']}\n\n{off}"
    note = _ADAPT_NOTE.format(**hold)
    if not hold.get("adapt_steps"):  # once, at the end of the hold
        return (txt + f"run             {hold['steps'] - hold['window']}\n\n"
                + _average_count(hold, f"the last {hold['window']} steps of the hold") + "\n"
                + off
                + "# ---- adapt the grid to the particles ----------------------------------------------------\n"
                + note + _adapt(hold) + "write_restart   restart.*.sparta\n\n")
    # adaptation phase after the hold: adapt_cycles blocks, each ending in adapt_grid
    cycle = hold["adapt_steps"] // hold["cycles"]
    txt += (f"run             {hold['steps']}\n\n" if hold["steps"] else "") + off
    txt += (f"# ---- adapt the grid to the particles: {hold['cycles']} cycles of {cycle} steps -----------------\n"
            f"# each cycle lets the particles settle on the current grid, then adapts it to the particle\n"
            f"# count averaged over the cycle's last {hold['window']} steps.\n{note}")
    for i in range(1, hold["cycles"] + 1):
        txt += f"\n# adaptation cycle {i} of {hold['cycles']}\n"
        if cycle > hold["window"]:
            txt += f"run             {cycle - hold['window']}\n"
        txt += _average_count(hold, f"the last {hold['window']} steps of cycle {i}") + _adapt(hold)
    return txt + "write_restart   restart.*.sparta\n\n"


def in_run(case_name, box, species, stem, fnum, dt, run_steps, out_every, avg_steps, restart_every,
           hold=None, walls=None, chamber=None, sample_every=1, restart_keep_all=False) -> str:
    """Coupled DSMC run from an empty box: SU2 inflow on xlo; an optional transient hold
    with grid adaptation; then run_steps with averaged output every out_every steps (from the
    first multiple of out_every after the hold); restart files every restart_every steps and at
    the end."""
    hold = hold or dict(steps=0, adapt=False)
    xlo, xhi, ylo, yhi = box
    bnd = _boundary(chamber, walls)
    pre = pre_run_steps(hold)
    out = output_steps(pre, run_steps, out_every)
    align = (f"# averaged windows end on multiples of output_every ({out_every}) counted from step 0: run\n"
             f"# without averaging up to the first one after the hold\n"
             f"run             {out['start'] - pre}\n" if out["start"] > pre else "")
    return f"""\
# Generated by sparta/setup.py from {case_name} -- edit the case file, not this.
# DSMC downstream of the coupling plane (xlo), fed by the SU2 state there.
#   mpirun -n N spa_mpi -in in.sparta   ->  log.sparta, flow.<step>.dump, restart.<step>.sparta,
#                                           grid_final.<step>.dump
# Continue later with in.continue.

seed            12345
dimension       2

# xlo = coupling plane (inflow + outflow), ylo = axis, xhi/yhi = chamber end and outer wall
boundary        {bnd}
create_box      {xlo:.10g} {xhi:.10g} {ylo:.10g} {yhi:.10g} -0.5 0.5
# gridcut 0: each rank keeps only its own cells and their neighbours, not a copy of the
# whole grid (the default -1). Needs the clumped assignment that balance_grid rcb gives:
# SPARTA (Nov 2026 on) warns after read_grid that it could not acquire ghost cells because the
# partition is not clumped; the balance_grid right after it fixes that.
global          gridcut 0.0
read_grid       grid.sparta custom lambda float 0 custom su2_nrho float 0
balance_grid    rcb cell
{_walls(walls)}
global          weight cell radius
global          fnum {fnum:.4g}
{schamber.gas_block(chamber, species, stem)}timestep        {dt:.4g}

{_inflow(walls, chamber)}{schamber.boundary_cmds(chamber)}{schamber.fill_cmds(chamber)}{_housekeeping(restart_every, max(out_every // 10, 1), restart_keep_all)}
{_hold_block(hold, walls)}# ---- run with averaged output ------------------------------------------------------------
{align}{_FIRST_STEP_NOTE}
{_averaging(out_every, avg_steps, chamber, species, sample_every)}
run             {out['end'] - out['start'] - 1}
write_restart   restart.*.sparta
{_FINAL_GRID}"""


def in_continue(case_name, stem, run_steps, out_every, avg_steps, restart_every, walls=None,
                chamber=None, species=None, sample_every=1, restart_keep_all=False) -> str:
    """Continue a run from its latest restart file, up to timestep `target`. The averaging starts
    at the first multiple of out_every at or after the restart, so the output settings may differ
    from the run being continued."""
    return f"""\
# Generated by sparta/setup.py from {case_name} -- edit the case file, not this.
# Continue the DSMC run from a restart file, up to timestep `target`:
#   mpirun -n N spa_mpi -in in.continue -var target 30000 -var restart restart.a.sparta
# (run_case.sh's sparta_restart picks the newest file; the default here is the highest-numbered one)
# Works with a different N than the original run. The restart file holds the grid (as
# adapted after the hold), particles, species, mixture, global settings (fnum, weight,
# gridcut), timestep size and step number; everything else is defined again here.
# A continuation does not repeat the hold or the grid adaptation: continue from a restart
# written after the adaptation (the one at the end of the hold or later).

variable        target index {2 * run_steps}
variable        restart index restart.*.sparta
variable        seed index 23456      # use a new seed for each continuation
seed            ${{seed}}

read_restart    ${{restart}} balance rcb cell
collide         vss gas {"gas.vss" if schamber.multi(chamber) else f"{stem}.vss"}
{_walls_restart(walls)}{_inflow(walls, chamber)}{schamber.boundary_cmds(chamber)}{_housekeeping(restart_every, max(out_every // 10, 1), restart_keep_all)}
# averaged windows end on multiples of output_every ({out_every}) counted from step 0: run without
# averaging up to the first one at or after the restart (no steps if the restart is on one)
variable        align equal ceil(step/{out_every})*{out_every}
run             ${{align}} upto
{_FIRST_STEP_NOTE}
{_averaging(out_every, avg_steps, chamber, species, sample_every)}
run             ${{target}} upto
write_restart   restart.*.sparta
{_FINAL_GRID}"""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("case", help="case file")
    ap.add_argument("--runs", default="runs", help="runs directory (default: ./runs)")
    args = ap.parse_args(argv)
    setup(args.case, args.runs)


if __name__ == "__main__":
    main()

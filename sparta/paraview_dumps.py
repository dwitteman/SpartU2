"""Prepare a run's flow dumps for grid2paraview.py: physical names, pressure, Mach number and
the mean of the dumps.

    pvpython sparta/paraview_dumps.py RUN OUT [--mean-from STEP] DUMP ...

RUN is the run directory: flow_columns.txt, in.sparta and its species file are read from there,
and the DUMP names are relative to it. For each dump this writes OUT/<dump name> with the ITEM:
CELLS header renamed by flow_columns.txt and two columns added. It also writes OUT/flow_mean.dump,
the mean of the dumps from step --mean-from on (by default all of them), labelled with the last
step. The dumps in RUN are not changed.

Added columns, per dump and in the mean:
  pressure      n k T [Pa], the scalar pressure from the translational temperature
  mach_number   sqrt(u^2 + v^2) / sqrt(gamma k T / m), with m = mass_density / number_density.
                gamma = (5 + rotdof) / (3 + rotdof) from the species file (1.4 for N2;
                vibration is left out), weighted by mole fraction with a background gas. It uses
                the translational temperature, so where rotation freezes in the far plume it is
                higher than a Mach number from the overall temperature. 0 where n or T is 0.

The mean pools the dumps as one long averaging window, which is what SPARTA's fix ave/grid gives
over all their steps:
  densities     the mean
  velocities    weighted by mass density (by number density for one species' velocities)
  temperatures  about the pooled mean velocity U:
                T = [sum(3k n T + rho |U_dump|^2) - |sum(rho U_dump)|^2 / sum(rho)] / (3k sum(n))
                A dump's temperature is taken about that window's own mean velocity. Where a
                cell sees few independent particles in the window, as near the axis, where
                particles are cloned, that reads low. Pooling removes the error. U includes the
                azimuthal velocity, which runs set up after it was added have; for older dumps
                its spread between dumps is taken equal to the radial one.
Every dump counts equally, so the mean is right when they all average the same number of steps.
"""
import argparse
import os
import re
import sys

import numpy as np

KB = 1.380649e-23
VEL = ("axial_velocity", "radial_velocity", "azimuthal_velocity")


def die(msg):
    sys.exit(f"paraview_dumps.py: {msg}")


def read_names(path):
    """SPARTA column -> physical name, from flow_columns.txt."""
    names = {}
    with open(path) as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith("#"):
                c, n = line.split()[:2]
                names[c] = n
    return names


def read_gas(run):
    """{species ID: (mass kg, rotational dof)} for the species that in.sparta loads, or {}."""
    try:
        with open(os.path.join(run, "in.sparta")) as f:
            m = re.search(r"^species\s+(\S+)\s+(.+)$", f.read(), re.M)
        table = {}
        with open(os.path.join(run, m.group(1))) as f:
            for line in f:
                t = line.split("#", 1)[0].split()
                if t:
                    table[t[0]] = (float(t[2]), int(t[3]))
        return {s: table[s] for s in m.group(2).split() if s in table}
    except (OSError, AttributeError, IndexError, ValueError):
        return {}


def read_dump(path):
    with open(path) as f:
        lines = f.read().splitlines()
    try:
        i = next(k for k, l in enumerate(lines) if l.startswith("ITEM: CELLS"))
        step = int(lines[lines.index("ITEM: TIMESTEP") + 1])
        ncell = int(lines[lines.index("ITEM: NUMBER OF CELLS") + 1])
    except (StopIteration, ValueError, IndexError):
        die(f"{path} is not a SPARTA grid dump")
    rows = lines[i + 1:]
    if len(rows) != ncell:
        die(f"{path} has {len(rows)} cells, its header says {ncell} (still being written?)")
    return lines[:i], lines[i].split()[2:], rows, np.loadtxt(rows, ndmin=2), step


def ratio(a, b):
    out = np.zeros_like(a)
    np.divide(a, b, out=out, where=b > 0)
    return out


def derived(C, gas):
    """[(name, values)]: pressure and Mach number, where the columns and gas allow."""
    if "number_density" not in C or "temperature" not in C:
        return []
    n, T = C["number_density"], C["temperature"]
    out = [("pressure", n * KB * T)]
    if len(gas) == 1:
        (mass, rot), = gas.values()
        gamma, m = (5 + rot) / (3 + rot), np.full_like(n, mass)
    elif gas and all(f"number_density_{s}" in C for s in gas):
        ns = {s: C[f"number_density_{s}"] for s in gas}
        gamma = ratio(sum(ns[s] * (5 + r) for s, (_, r) in gas.items()),
                      sum(ns[s] * (3 + r) for s, (_, r) in gas.items()))
        m = ratio(C["mass_density"], n)
    else:
        return out
    if not all(c in C for c in VEL[:2]):
        return out
    a2 = gamma * KB * T * ratio(np.ones_like(m), m)
    speed = np.hypot(C["axial_velocity"], C["radial_velocity"])
    out.append(("mach_number", np.where((n > 0) & (a2 > 0), speed / np.sqrt(np.where(a2 > 0, a2, 1)), 0.0)))
    return out


def spread(w, x, W):
    """sum_k w_k (x_k - xbar)^2 with xbar the w-weighted mean (rows are dumps)."""
    xbar = ratio((w * x).sum(0), W)
    return (w * (x - xbar) ** 2).sum(0)


def pooled_temperature(T, n, w, vel, mass=None):
    """One-window temperature from per-dump T, number density n, weights w (mass density, or
    number density for one species with its mass) and the velocity components vel {name: rows}."""
    N, W = n.sum(0), w.sum(0)
    s = sum(spread(w, v, W) for v in vel.values())
    if "azimuthal_velocity" not in vel and "radial_velocity" in vel:
        s = s + spread(w, vel["radial_velocity"], W)  # the azimuthal spread, taken as the radial
    if mass is not None:
        s = s * mass
    return ratio((n * T).sum(0) + s / (3 * KB), N)


def mean(dumps, cols, gas):
    """Pooled mean of aligned dumps ({column: values} with the same cells in the same order)."""
    S = {c: np.array([d[c] for d in dumps]) for c in cols}
    out = {}
    for c in cols:
        sid = next((c[len(v) + 1:] for v in VEL + ("number_density", "temperature")
                    if c.startswith(v + "_")), None)
        if c == "id":
            out[c] = S[c][0]
        elif c in VEL and "mass_density" in S:
            out[c] = ratio((S["mass_density"] * S[c]).sum(0), S["mass_density"].sum(0))
        elif sid is not None and c.startswith(VEL) and f"number_density_{sid}" in S:
            w = S[f"number_density_{sid}"]
            out[c] = ratio((w * S[c]).sum(0), w.sum(0))
        elif c == "temperature" and "mass_density" in S and "number_density" in S:
            vel = {v: S[v] for v in VEL if v in S}
            out[c] = pooled_temperature(S[c], S["number_density"], S["mass_density"], vel)
        elif sid is not None and c.startswith("temperature_") and f"number_density_{sid}" in S:
            n = S[f"number_density_{sid}"]
            vel = {v: S[f"{v}_{sid}"] for v in VEL if f"{v}_{sid}" in S}
            out[c] = pooled_temperature(S[c], n, n, vel, gas[sid][0]) if sid in gas \
                else ratio((n * S[c]).sum(0), n.sum(0))
        else:  # densities, and the columns that are the same in every dump
            out[c] = S[c].mean(0)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--mean-from", type=int, default=None)
    ap.add_argument("dumps", nargs="+")
    a = ap.parse_args()

    names = read_names(os.path.join(a.run, "flow_columns.txt"))
    gas = read_gas(a.run)
    pool, header = [], None
    for name in a.dumps:
        head, raw, rows, data, step = read_dump(os.path.join(a.run, name))
        cols = [names.get(x, x) for x in raw]
        C = {x: data[:, j] for j, x in enumerate(cols)}
        extra = derived(C, gas)
        text = [f"{r} {' '.join(f'{v:.6g}' for v in vals)}" for r, *vals in
                zip(rows, *(v for _, v in extra))] if extra else rows
        with open(os.path.join(a.out, os.path.basename(name)), "w") as f:
            f.write("\n".join(head + ["ITEM: CELLS " + " ".join(cols + [x for x, _ in extra])] + text) + "\n")
        if a.mean_from is None or step >= a.mean_from:
            order = np.argsort(C["id"], kind="stable")
            pool.append((step, cols, {x: v[order] for x, v in C.items()}))
            header = head
    print("arrays:", " ".join(cols + [x for x, _ in extra]))
    if "mach_number" not in [x for x, _ in extra]:
        print("note: no mach_number (the gas in in.sparta or its species file could not be read)")

    if len(pool) < 2:
        print("note: fewer than two dumps from MEAN_FROM on, so no flow_mean")
        return
    ids = pool[0][2]["id"]
    for step, _, d in pool[1:]:
        if not np.array_equal(d["id"], ids):
            die(f"the dump at step {step} is on a different grid from the one at step {pool[0][0]}")
    # columns every pooled dump has (a run continued after setup gained a column keeps the old ones)
    cols = [x for x in pool[-1][1] if all(x in c for _, c, _ in pool)]
    M = mean([d for _, _, d in pool], cols, gas)
    extra = derived(M, gas)
    allc = cols + [x for x, _ in extra]
    vals = [M[x] for x in cols] + [v for _, v in extra]
    fmt = ["%d" if x == "id" else "%.7g" for x in allc]
    body = "\n".join(" ".join(f % v for f, v in zip(fmt, row)) for row in zip(*vals))
    head = list(header)
    head[head.index("ITEM: TIMESTEP") + 1] = str(pool[-1][0])
    with open(os.path.join(a.out, "flow_mean.dump"), "w") as f:
        f.write("\n".join(head + ["ITEM: CELLS " + " ".join(allc)]) + "\n" + body + "\n")
    exact = "azimuthal_velocity" in cols
    print(f"mean: {len(pool)} dumps, steps {pool[0][0]} to {pool[-1][0]}, each counting equally; "
          f"temperature pooled as one window"
          + ("" if exact else " (no azimuthal_velocity in these dumps: its spread taken as the radial one)"))


if __name__ == "__main__":
    main()

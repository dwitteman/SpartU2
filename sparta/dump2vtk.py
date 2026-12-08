"""Convert SPARTA 2D grid dumps (flow.<step>.dump) to ParaView .vtu files.

    python sparta/dump2vtk.py runs/<name>/sparta/flow.520000.dump
    python sparta/dump2vtk.py runs/<name>/sparta/flow.*.dump      # + flow.pvd time series

Each output cell is a quad with the cell's true extent (the dump only gives centres): the
bounds come from the SPARTA cell ID decoded with the level layout in grid.sparta (read from
the dump's directory, or --grid). The nozzle outline (nozzle.surf) is written once as
nozzle.vtp for overlay. Only numpy is needed, so it runs outside pvpython.

Fields: the dump columns, renamed (f_avg[1..5] -> nrho, massrho, u, v, T as in in.sparta),
plus derived p = n k T, speed, Mach (gamma = 1.4, diatomic), nrho/su2_nrho, Kn-ish
lambda/cell size, and the refinement level.
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

KB = 1.380649e-23
GAMMA = 1.4

# names for the in.sparta output columns: compute g = nrho massrho u v, compute th = temp
RENAME = {"f_avg[1]": "nrho", "f_avg[2]": "massrho", "f_avg[3]": "u", "f_avg[4]": "v",
          "f_avg[5]": "T", "g_su2_nrho": "su2_nrho", "g_lambda": "su2_lambda"}


def read_levels(grid_file):
    """[(nx, ny), ...] for each level, from the header of a SPARTA grid file."""
    levels = []
    for line in open(grid_file):
        m = re.match(r"\s*(\d+)\s+(\d+)\s+(\d+)\s+level-(\d+)", line)
        if m:
            levels.append((int(m.group(1)), int(m.group(2))))
        elif line.strip() == "Cells":
            break
    if not levels:
        sys.exit(f"no 'level-N' lines in {grid_file}")
    return levels


def read_dump(path):
    """(step, box [[xlo,xhi],[ylo,yhi]], column names, data array) of one grid dump."""
    with open(path) as f:
        f.readline(); step = int(f.readline())
        f.readline(); n = int(f.readline())
        f.readline(); box = [[float(v) for v in f.readline().split()] for _ in range(3)]
        cols = f.readline().split()[2:]
        data = np.loadtxt(f, max_rows=n, ndmin=2)
    return step, np.array(box[:2]), cols, data


def cell_bounds(ids, box, levels):
    """(xlo, ylo, dx, dy, level) per cell from its SPARTA ID: level-1 local index (1-based,
    x fastest) in the low bits, then each child index above it (see grid2paraview.py)."""
    ids = ids.astype(np.int64)
    xlo = np.full(ids.shape, box[0, 0]); ylo = np.full(ids.shape, box[1, 0])
    dx = np.full(ids.shape, box[0, 1] - box[0, 0]); dy = np.full(ids.shape, box[1, 1] - box[1, 0])
    lev = np.zeros(ids.shape, dtype=np.int32)
    shift = 0
    for nx, ny in levels:
        bits = int(math.floor(math.log2(nx * ny))) + 1
        local = (ids >> shift) & ((1 << bits) - 1)
        on = local > 0
        k = np.where(on, local - 1, 0)
        dx = np.where(on, dx / nx, dx); dy = np.where(on, dy / ny, dy)
        xlo = np.where(on, xlo + (k % nx) * dx, xlo)
        ylo = np.where(on, ylo + (k // nx) * dy, ylo)
        lev += on
        shift += bits
    if np.any(ids >> shift):
        sys.exit("cell IDs use more levels than grid.sparta lists; pass the grid file of this run")
    return xlo, ylo, dx, dy, lev


def fields(cols, data, dx, dy, lev):
    """Ordered {name: array} of output cell fields."""
    out = {RENAME.get(c, re.sub(r"\W", "_", c)): data[:, i] for i, c in enumerate(cols)
           if c not in ("id", "xc", "yc")}
    n, rho, T = out.get("nrho"), out.get("massrho"), out.get("T")
    with np.errstate(divide="ignore", invalid="ignore"):
        if n is not None and T is not None:
            out["p"] = n * KB * T
        if "u" in out and "v" in out:
            out["speed"] = np.hypot(out["u"], out["v"])
            if n is not None and rho is not None and T is not None:
                m = np.where(n > 0, rho / n, np.nan)
                a = np.sqrt(GAMMA * KB * T / m)
                out["Mach"] = np.where(T > 1.0, out["speed"] / a, 0.0)  # T ~ 0: empty cells
        if n is not None and "su2_nrho" in out:
            out["nrho_over_su2"] = np.where(out["su2_nrho"] > 0, n / out["su2_nrho"], np.nan)
        if "su2_lambda" in out:
            out["su2_lambda_over_dx"] = out["su2_lambda"] / np.minimum(dx, dy)
    out["level"] = lev.astype(np.float64)
    return {k: np.nan_to_num(v, nan=0.0, posinf=0.0, neginf=0.0) for k, v in out.items()}


def _arr(a, fmt="%.7g"):
    return " ".join(fmt % v for v in np.ravel(a))


def write_vtu(path, xlo, ylo, dx, dy, cfields, step):
    n = len(xlo)
    x = np.stack([xlo, xlo + dx, xlo + dx, xlo], axis=1)
    y = np.stack([ylo, ylo, ylo + dy, ylo + dy], axis=1)
    pts = np.stack([x.ravel(), y.ravel(), np.zeros(4 * n)], axis=1)
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" '
                'byte_order="LittleEndian" header_type="UInt64">\n<UnstructuredGrid>\n')
        f.write(f'<FieldData><DataArray type="Int64" Name="TimeStep" NumberOfTuples="1" '
                f'format="ascii">{step}</DataArray></FieldData>\n')
        f.write(f'<Piece NumberOfPoints="{4 * n}" NumberOfCells="{n}">\n')
        f.write('<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">\n'
                f'{_arr(pts, "%.9g")}\n</DataArray></Points>\n<Cells>\n')
        f.write(f'<DataArray type="Int64" Name="connectivity" format="ascii">\n'
                f'{_arr(np.arange(4 * n), "%d")}\n</DataArray>\n')
        f.write(f'<DataArray type="Int64" Name="offsets" format="ascii">\n'
                f'{_arr(4 * np.arange(1, n + 1), "%d")}\n</DataArray>\n')
        f.write(f'<DataArray type="UInt8" Name="types" format="ascii">\n'
                f'{_arr(np.full(n, 9), "%d")}\n</DataArray>\n</Cells>\n<CellData>\n')
        for name, v in cfields.items():
            f.write(f'<DataArray type="Float64" Name="{name}" format="ascii">\n{_arr(v)}\n'
                    '</DataArray>\n')
        f.write('</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n')


def write_surf_vtp(surf_file, path):
    """nozzle.surf (read_surf format: Points, Lines) as VTK line segments."""
    pts, lines, sec = {}, [], None
    for line in open(surf_file):
        s = line.split("#")[0].split()
        if not s:
            continue
        if s[0] in ("Points", "Lines"):
            sec = s[0]
        elif sec == "Points" and len(s) >= 3:
            pts[int(s[0])] = (float(s[1]), float(s[2]))
        elif sec == "Lines" and len(s) >= 3:
            lines.append((int(s[1]), int(s[2])))
    order = sorted(pts)
    index = {pid: i for i, pid in enumerate(order)}
    xyz = np.array([(*pts[p], 0.0) for p in order])
    conn = np.array([(index[a], index[b]) for a, b in lines])
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="PolyData" version="1.0" '
                'byte_order="LittleEndian" header_type="UInt64">\n<PolyData>\n')
        f.write(f'<Piece NumberOfPoints="{len(xyz)}" NumberOfLines="{len(conn)}">\n')
        f.write('<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">\n'
                f'{_arr(xyz, "%.9g")}\n</DataArray></Points>\n<Lines>\n')
        f.write(f'<DataArray type="Int64" Name="connectivity" format="ascii">\n'
                f'{_arr(conn, "%d")}\n</DataArray>\n')
        f.write(f'<DataArray type="Int64" Name="offsets" format="ascii">\n'
                f'{_arr(2 * np.arange(1, len(conn) + 1), "%d")}\n</DataArray>\n')
        f.write('</Lines>\n</Piece>\n</PolyData>\n</VTKFile>\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dumps", nargs="+", type=Path, help="flow.<step>.dump file(s)")
    ap.add_argument("--grid", type=Path, help="grid file (default: grid.sparta next to the dump)")
    ap.add_argument("--surf", type=Path, help="surface file (default: nozzle.surf next to the dump, if any)")
    args = ap.parse_args()

    dumps = sorted(args.dumps, key=lambda p: read_dump_step(p))
    rundir = dumps[0].parent
    levels = read_levels(args.grid or rundir / "grid.sparta")
    written = []
    for d in dumps:
        step, box, cols, data = read_dump(d)
        xlo, ylo, dx, dy, lev = cell_bounds(data[:, cols.index("id")], box, levels)
        # check the decoded cells against the dumped centres
        err = max(np.abs(xlo + dx / 2 - data[:, cols.index("xc")]).max() / dx.min(),
                  np.abs(ylo + dy / 2 - data[:, cols.index("yc")]).max() / dy.min())
        if err > 0.1:  # dump centres carry 6 significant digits
            sys.exit(f"{d}: decoded cell centres are off by {err:.2g} cells; wrong grid file?")
        out = d.with_suffix(".vtu")
        write_vtu(out, xlo, ylo, dx, dy, fields(cols, data, dx, dy, lev), step)
        written.append((step, out))
        print(f"{out}  ({len(xlo)} cells, levels {lev.min()}-{lev.max()})")

    if len(written) > 1:
        pvd = rundir / "flow.pvd"
        with open(pvd, "w") as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="1.0">\n<Collection>\n')
            for step, out in written:
                f.write(f'<DataSet timestep="{step}" file="{out.name}"/>\n')
            f.write('</Collection>\n</VTKFile>\n')
        print(pvd)

    surf = args.surf or (rundir / "nozzle.surf")
    if surf.exists():
        write_surf_vtp(surf, rundir / "nozzle.vtp")
        print(rundir / "nozzle.vtp")


def read_dump_step(path):
    with open(path) as f:
        f.readline()
        return int(f.readline())


if __name__ == "__main__":
    main()

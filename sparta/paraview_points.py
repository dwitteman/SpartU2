"""Per-cell point data for ParaView, from SPARTA's grid2paraview.py output.

    pvpython sparta/paraview_points.py CELLS.pvd NAME [SURF]

CELLS.pvd is what SPARTA's tools/paraview/grid2paraview.py writes: the grid as quads, each flow
value as cell data. This writes NAME.pvd and NAME/NAME_<step>.vtu in the current directory. Each
cell gets its own four corners (vtkShrinkFilter, factor 1), and each cell value is copied to them
as point data (vtkCellDataToPointData: a corner that belongs to one cell takes that cell's value).
Colouring by these arrays shows every cell's value exactly, with no smoothing between cells.

Why: ParaView 6.0 draws cell-data colouring wrongly with Mesa's software renderer (llvmpipe, the
default under WSL) but draws point data correctly. These are the same numbers as point data, so
this version opens correctly in any ParaView. Contours need values shared between neighbouring
cells: use CELLS.pvd with Cell Data to Point Data for those.

With SURF (the run's nozzle.surf or body.surf) only the gas is drawn: SPARTA's grid fills the whole
box, so cells inside the surface are left out, and a cell the surface crosses is replaced by
pieces that follow the wall. Every piece is a quad with the cell's id and values, so an id can
appear more than once.

Values are stored as Float32, since the dumps hold 6 significant digits. id stays Float64 because
SPARTA cell IDs go beyond 2^24.
"""
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonCore import VTK_DOUBLE, VTK_ID_TYPE, vtkPoints
from vtkmodules.vtkCommonDataModel import VTK_QUAD, vtkCellArray, vtkUnstructuredGrid
from vtkmodules.vtkFiltersCore import vtkCellDataToPointData
from vtkmodules.vtkFiltersGeneral import vtkShrinkFilter
from vtkmodules.vtkIOXML import (vtkXMLPUnstructuredGridReader, vtkXMLUnstructuredGridReader,
                                 vtkXMLUnstructuredGridWriter)

KEEP_DOUBLE = {"id"}  # integers past 2^24


def datasets(pvd):
    """(timestep, file) for each DataSet in a .pvd; file paths relative to the .pvd's directory."""
    base = os.path.dirname(os.path.abspath(pvd))
    return [(d.get("timestep"), os.path.join(base, d.get("file")))
            for d in ET.parse(pvd).getroot().iter("DataSet")]


def per_cell_points(path):
    """The grid in path (.vtu or .pvtu) with unshared corners carrying the cell values."""
    reader = vtkXMLPUnstructuredGridReader() if path.endswith(".pvtu") else vtkXMLUnstructuredGridReader()
    reader.SetFileName(path)
    shrink = vtkShrinkFilter()
    shrink.SetShrinkFactor(1.0)
    shrink.SetInputConnection(reader.GetOutputPort())
    c2p = vtkCellDataToPointData()  # cell data is not passed on: point data only
    c2p.SetInputConnection(shrink.GetOutputPort())
    c2p.Update()
    grid = c2p.GetOutput()
    if grid.GetNumberOfPoints() != 4 * grid.GetNumberOfCells():
        sys.exit(f"{path}: expected 4 corners per cell, got {grid.GetNumberOfPoints()} points "
                 f"for {grid.GetNumberOfCells()} cells")
    pd = grid.GetPointData()
    arrays = [pd.GetArray(i) for i in range(pd.GetNumberOfArrays())]
    pd.Initialize()
    for a in arrays:
        if a.GetDataType() == VTK_DOUBLE and a.GetName() not in KEEP_DOUBLE:
            f = numpy_to_vtk(vtk_to_numpy(a).astype(np.float32), deep=1)
            f.SetName(a.GetName())
            a = f
        pd.AddArray(a)
    return grid


def read_surf(path):
    """Line segments (N, 4) x1, y1, x2, y2 of a SPARTA 2D surface file, lines with or without a type."""
    pts, lines, sec, typed = {}, [], None, os.path.basename(path) == "body.surf"
    with open(path) as f:
        for line in f:
            w = line.split("#")[0].split()
            if not w:
                continue
            if w[0] in ("Points", "Lines"):
                sec = w[0]
            elif sec == "Points":
                pts[w[0]] = (float(w[1]), float(w[2]))
            elif sec == "Lines":  # id [type] p1 p2 [custom values]
                lines.append(w[2:4] if typed else w[1:3])
    if not lines:
        sys.exit(f"no lines in {path}")
    return np.array([pts[a] + pts[b] for a, b in lines])


def gas_pieces(cell, seg, tol=1e-6):
    """The part of a cell (x0, y0, x1, y1) outside the closed outline(s) seg, as quads: a list of
    4 corners (x, y) each, counter-clockwise. Cut into vertical strips at every outline corner in
    the cell and wherever the outline crosses the cell's bottom or top, so that in each strip the
    outline is a stack of straight lines that don't meet, and gas and body alternate (even-odd
    rule). Strips and pieces thinner than tol of the cell are dropped."""
    x0, y0, x1, y1 = (float(v) for v in cell)
    # lines beside the cell don't matter, but those above and below it do (even-odd)
    s = seg[(np.minimum(seg[:, 0], seg[:, 2]) < x1) & (np.maximum(seg[:, 0], seg[:, 2]) > x0)]
    ax, ay, bx, by = s.T
    slope = (by - ay) / np.where(bx == ax, 1.0, bx - ax)
    cuts = [np.array([x0, x1]), ax, bx]
    for y in (y0, y1):
        c = (ay < y) != (by < y)
        cuts.append(ax[c] + (y - ay[c]) * (bx[c] - ax[c]) / (by[c] - ay[c]))
    cuts = np.unique(np.concatenate(cuts))
    cuts = cuts[(cuts >= x0) & (cuts <= x1)]
    out = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b - a <= tol * (x1 - x0):
            continue
        mid = 0.5 * (a + b)
        c = (ax < mid) != (bx < mid)
        ya, ym, yb = (ay[c] + (x - ax[c]) * slope[c] for x in (a, mid, b))
        i = np.argsort(ym)
        # gas from below everything to the first line, between the 2nd and 3rd, ...
        ends = [np.concatenate([[-np.inf], v[i], [np.inf]]).clip(y0, y1) for v in (ya, yb)]
        for k in range(0, len(i) + 1, 2):
            (la, ha), (lb, hb) = (e[k:k + 2] for e in ends)
            if max(ha - la, hb - lb) > tol * (y1 - y0):
                out.append([(a, la), (b, lb), (b, hb), (a, ha)])
    return out


def trim(xy, seg):
    """The gas part of the cells xy (n, 4 corners, 2) outside the outline(s) seg: (corners of the
    pieces (m, 4, 2), the cell each piece comes from (m,)). Cells clear of the outline are unchanged."""
    lo, hi = xy.min(1), xy.max(1)
    # cells whose rectangle meets a line's bounding box, or whose centre is in the body
    slo, shi = np.minimum(seg[:, :2], seg[:, 2:]), np.maximum(seg[:, :2], seg[:, 2:])
    check = np.zeros(len(xy), bool)
    odd = np.zeros(len(xy), bool)
    xm, ym = (0.5 * (lo + hi)).T
    for (ax, ay, bx, by), a, b in zip(seg, slo, shi):
        check |= ((lo <= b) & (hi >= a)).all(1)
        if ax != bx:
            odd ^= ((ax < xm) != (bx < xm)) & (ay + (xm - ax) * (by - ay) / (bx - ax) < ym)
    corners, src = [xy[~(check | odd)]], [np.flatnonzero(~(check | odd))]
    for i in np.flatnonzero(check):
        p = gas_pieces((*lo[i], *hi[i]), seg)
        if p:
            corners.append(np.array(p))
            src.append(np.full(len(p), i))
    return np.concatenate(corners), np.concatenate(src)


class Trimmer:
    """Cuts the body out of per_cell_points() grids; the cut is reused while the cells stay the same."""

    def __init__(self, surf):
        self.seg, self.xy = read_surf(surf), None

    def __call__(self, grid):
        conn = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, 4)
        xyz = vtk_to_numpy(grid.GetPoints().GetData())
        xy = xyz[conn][:, :, :2].astype(float)
        if self.xy is None or not np.array_equal(xy, self.xy):
            self.xy = xy
            self.corners, self.src = trim(xy, self.seg)
        n = 4 * len(self.src)
        p = np.zeros((n, 3), xyz.dtype)
        p[:, :2] = self.corners.reshape(-1, 2)
        points = vtkPoints()
        points.SetData(numpy_to_vtk(p, deep=1))
        cells = vtkCellArray()
        cells.SetData(4, numpy_to_vtk(np.arange(n, dtype=np.int64), deep=1, array_type=VTK_ID_TYPE))
        out = vtkUnstructuredGrid()
        out.SetPoints(points)
        out.SetCells(VTK_QUAD, cells)
        first = conn[self.src, 0]  # the four corners of a cell carry the same values
        pd = grid.GetPointData()
        for i in range(pd.GetNumberOfArrays()):
            a = numpy_to_vtk(np.repeat(vtk_to_numpy(pd.GetArray(i))[first], 4, axis=0), deep=1)
            a.SetName(pd.GetArrayName(i))
            out.GetPointData().AddArray(a)
        return out


def write_vtu(grid, path):
    w = vtkXMLUnstructuredGridWriter()
    w.SetFileName(path)
    w.SetInputData(grid)
    w.SetDataModeToAppended()
    w.EncodeAppendedDataOff()
    w.SetCompressorTypeToZLib()
    if not w.Write():
        sys.exit(f"failed to write {path}")


def main(argv):
    if len(argv) not in (3, 4):
        sys.exit(__doc__)
    cells_pvd, name = argv[1], argv[2]
    cut = Trimmer(argv[3]) if len(argv) == 4 else (lambda grid: grid)
    entries = datasets(cells_pvd)
    if not entries:
        sys.exit(f"no DataSet in {cells_pvd}")
    os.makedirs(name, exist_ok=True)
    out = []
    for t, path in entries:
        fn = f"{name}/{name}_{t.split('.')[0]}.vtu"
        write_vtu(cut(per_cell_points(path)), fn)
        out.append((t, fn))
    with open(f"{name}.pvd", "w") as f:
        f.write('<?xml version="1.0"?>\n'
                '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">\n'
                '  <Collection>\n')
        for t, fn in out:
            f.write(f'    <DataSet timestep="{t}" part="0" file="{fn}"/>\n')
        f.write('  </Collection>\n</VTKFile>\n')


if __name__ == "__main__":
    main(sys.argv)

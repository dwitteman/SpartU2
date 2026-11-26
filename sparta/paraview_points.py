"""Per-cell point data for ParaView, from SPARTA's grid2paraview.py output.

    pvpython sparta/paraview_points.py CELLS.pvd NAME

CELLS.pvd is what SPARTA's tools/paraview/grid2paraview.py writes: the grid as quads, each flow
value as cell data. This writes NAME.pvd and NAME/NAME_<step>.vtu in the current directory. Each
cell gets its own four corners (vtkShrinkFilter, factor 1), and each cell value is copied to them
as point data (vtkCellDataToPointData: a corner that belongs to one cell takes that cell's value).
Colouring by these arrays shows every cell's value exactly, with no smoothing between cells.

Why: ParaView 6.0 draws cell-data colouring wrongly with Mesa's software renderer (llvmpipe, the
default under WSL) but draws point data correctly. These are the same numbers as point data, so
this version opens correctly in any ParaView. Contours need values shared between neighbouring
cells: use CELLS.pvd with Cell Data to Point Data for those.

Values are stored as Float32, since the dumps hold 6 significant digits. id stays Float64 because
SPARTA cell IDs go beyond 2^24.
"""
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonCore import VTK_DOUBLE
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
    if len(argv) != 3:
        sys.exit(__doc__)
    cells_pvd, name = argv[1], argv[2]
    entries = datasets(cells_pvd)
    if not entries:
        sys.exit(f"no DataSet in {cells_pvd}")
    os.makedirs(name, exist_ok=True)
    out = []
    for t, path in entries:
        fn = f"{name}/{name}_{t.split('.')[0]}.vtu"
        write_vtu(per_cell_points(path), fn)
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

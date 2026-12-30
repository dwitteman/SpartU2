"""Shared helpers for the Analysis scripts: run paths, gases, geometry and the SU2 / DSMC
region boundaries, read from the run itself so that any gas and nozzle work.

Both python3 and ParaView's pvpython import this module, so it needs only numpy and the
standard library at import time (vtk is imported inside the functions that need it).

Conventions, as in the rest of SpartU2: x is axial with x = 0 at the nozzle exit, r (the
dataset's y) is the radius, lengths are in metres.

Gases. The jet gas is the first species in sparta/in.sparta's `species` line (the gas SU2
models); any further species are the chamber gas (a reservoir's background, e.g. Ar, or N2bg
when it is the jet gas again). A run with one species has no per-species dump columns, and
its chamber gas, if any, can't be told apart from the jet.

Field names, used by composite.vtr, the CSVs and the ParaView views (the species names are
in the labels and in composite.vtr's field data):
  n_jet    number density of the jet gas [1/m3]
  rho_jet  its mass density [kg/m3]
  u_x u_r  its axial and radial velocity [m/s]
  T_jet    its translational temperature [K] (SU2: the one temperature)
  p_jet    its partial pressure n k T [Pa]
  Mach_jet |u| / sqrt(gamma k T / m), gamma = (5 + rotdof) / (3 + rotdof) from the species file
  n_bg     number density of the chamber gas, all its species [1/m3] (DSMC only)
"""
import glob
import os
import re
import sys
import tomllib
from dataclasses import dataclass

import numpy as np

KB = 1.380649e-23


@dataclass
class Species:
    id: str        # SPARTA species ID
    mass: float    # kg
    rotdof: int

    @property
    def gamma(self):
        return (5 + self.rotdof) / (3 + self.rotdof)


def run_from_case():
    """The run directory of the case file in $CASE: $RUNS/<[case] name> (RUNS defaults to runs),
    as in run_case.sh."""
    case = os.environ.get("CASE")
    if not case:
        sys.exit("ERROR: no run directory: export CASE=<case file>, or give runs/<name>")
    if not os.path.isfile(case):
        sys.exit(f"ERROR: case file CASE={case} not found (relative paths start from the current directory)")
    with open(case, "rb") as f:
        name = tomllib.load(f).get("case", {}).get("name")
    if not name:
        sys.exit(f"ERROR: no [case] name in {case}")
    path = os.path.join(os.environ.get("RUNS") or "runs", name)
    if not os.path.isdir(path):
        sys.exit(f"ERROR: no run directory {path} (from CASE={case})")
    print(f"run: {path} (from CASE={case})", flush=True)
    return path


def add_run_argument(ap):
    """The optional run directory argument; pass its value (None if left out) to run_dir()."""
    ap.add_argument("run", nargs="?", help="run directory, runs/<name> (default: the run of the case file in $CASE)")


def run_dir(path):
    """`path` if given, else the run directory from $CASE."""
    return path or run_from_case()


class Run:
    """One run directory, runs/<name>, and what the analysis needs from it."""

    def __init__(self, path):
        self.dir = os.path.abspath(path)
        self.sparta = os.path.join(self.dir, "sparta")
        self.su2 = os.path.join(self.dir, "su2")
        self.out = os.path.join(self.dir, "analysis")
        for need in (self.su2_vtu, os.path.join(self.su2, "mesh.su2"), os.path.join(self.su2, "su2.cfg"),
                     os.path.join(self.sparta, "case.toml"), os.path.join(self.sparta, "in.sparta")):
            if not os.path.isfile(need):
                sys.exit(f"ERROR: {need} not found (is {path} a run directory with SU2 and SPARTA set up?)")
        with open(os.path.join(self.sparta, "case.toml"), "rb") as f:
            self.case = tomllib.load(f)
        self.name = self.case["case"]["name"]
        g = self.case["geometry"]
        self.r_exit = 0.5e-3 * g.get("exit_diam_mm", g["throat_diam_mm"])
        self._read_in_sparta()
        self._walls = None
        os.makedirs(self.out, exist_ok=True)

    # ---- files -------------------------------------------------------------------------
    @property
    def su2_vtu(self):
        return os.path.join(self.su2, "flow.vtu")

    @property
    def dsmc_vtu(self):
        """The newest SPARTA mean (paraview/flow_mean/flow_mean_<step>.vtu, from to_paraview.sh)."""
        files = glob.glob(os.path.join(self.sparta, "paraview", "flow_mean", "flow_mean_*.vtu"))
        if not files:
            sys.exit(f"ERROR: no flow_mean in {self.sparta}/paraview: run sparta/to_paraview.sh first")
        return max(files, key=lambda f: int(re.findall(r"(\d+)\.vtu$", f)[0]))

    @property
    def composite(self):
        return os.path.join(self.out, "composite.vtr")

    # ---- in.sparta: box, species, surface, inflow ---------------------------------------
    def _read_in_sparta(self):
        self.box = self.species_file = self.surf_file = None
        ids, self.surf_typed, self.plane_inflow = [], False, False
        self.fill_nrho = None   # number density SPARTA fills the chamber with (mixture ... nrho)
        with open(os.path.join(self.sparta, "in.sparta")) as f:
            for line in f:
                w = line.split("#")[0].split()
                if not w:
                    continue
                if w[0] == "create_box":
                    self.box = tuple(float(v) for v in w[1:5])   # xlo xhi rlo rhi
                elif w[0] == "species" and not ids:
                    self.species_file, ids = w[1], w[2:]
                elif w[0] == "read_surf" and self.surf_file is None:
                    self.surf_file, self.surf_typed = w[1], "type" in w[2:]
                elif w[0] == "mixture" and "nrho" in w and self.fill_nrho is None:
                    self.fill_nrho = float(w[w.index("nrho") + 1])
                elif w[0] == "fix" and len(w) > 4 and w[2].startswith("emit/face") and "xlo" in w[4:]:
                    self.plane_inflow = True
        if self.box is None or not ids:
            sys.exit("ERROR: could not read create_box and species from sparta/in.sparta")
        table = {}
        with open(os.path.join(self.sparta, self.species_file)) as f:
            for line in f:
                w = line.split("#")[0].split()
                if len(w) >= 4:
                    table[w[0]] = Species(w[0], float(w[2]), int(float(w[3])))
        missing = [i for i in ids if i not in table]
        if missing:
            sys.exit(f"ERROR: species {missing} not in sparta/{self.species_file}")
        self.jet = table[ids[0]]
        self.bg = [table[i] for i in ids[1:]]
        self.multi = len(ids) > 1

    def col(self, quantity, species=None):
        """Name of a SPARTA mean column for the jet gas (or `species`): per-species columns
        (`<quantity>_<id>`) when the run has several species, the mixture columns otherwise."""
        return f"{quantity}_{(species or self.jet).id}" if self.multi else quantity

    @property
    def jet_label(self):
        return self.jet.id

    @property
    def bg_label(self):
        return "+".join(s.id for s in self.bg) if self.bg else None

    @property
    def jet_background(self):
        """Chamber level of the jet gas's density [1/m3]: 0 with a separate chamber gas or into
        vacuum, the chamber fill density when the chamber holds the jet gas itself."""
        return 0.0 if self.bg else (self.fill_nrho or 0.0)

    def inlet_mdot(self):
        """SU2 mass flow at the nozzle inlet [kg/s] from handoff/report.txt, or None."""
        try:
            with open(os.path.join(self.dir, "handoff", "report.txt")) as f:
                m = re.search(r"([0-9.eE+-]+) kg/s at the nozzle inlet", f.read())
            return float(m.group(1)) if m else None
        except OSError:
            return None

    # ---- geometry ------------------------------------------------------------------------
    def surface(self):
        """(polygon (N,2), line types or None) of the surface SPARTA reads: a closed outline
        round everything that is not DSMC gas (nozzle body, SU2 region inside an arc, ...)."""
        pts, lines, sec = {}, [], None
        with open(os.path.join(self.sparta, self.surf_file)) as f:
            for line in f:
                w = line.split("#")[0].split()
                if not w:
                    continue
                if w[0] in ("Points", "Lines"):
                    sec = w[0]
                elif sec == "Points" and len(w) >= 3:
                    pts[int(w[0])] = (float(w[1]), float(w[2]))
                elif sec == "Lines" and len(w) >= 3:
                    lines.append((int(w[1]), int(w[2]), int(w[3])) if self.surf_typed
                                 else (1, int(w[1]), int(w[2])))
        poly = np.array([pts[a] for _, a, _ in lines])
        types = np.array([t for t, _, _ in lines]) if self.surf_typed else None
        return poly, types, [(pts[a], pts[b], t) for t, a, b in lines]

    def walls(self):
        """Wall segments (N, 2, 2) [[x1, r1], [x2, r2]] from the SU2 mesh: the markers that
        su2.cfg makes walls (MARKER_ISOTHERMAL, MARKER_HEATFLUX, MARKER_HEATTRANSFER, MARKER_EULER)."""
        if self._walls is not None:
            return self._walls
        names = set()
        with open(os.path.join(self.su2, "su2.cfg")) as f:
            for line in f:
                m = re.match(r"\s*(MARKER_ISOTHERMAL|MARKER_HEATFLUX|MARKER_HEATTRANSFER|MARKER_EULER)\s*=\s*\((.*)\)", line)
                if m:
                    items = [s.strip() for s in m.group(2).split(",")]
                    step = 1 if m.group(1) == "MARKER_EULER" else 2   # name, value pairs
                    names.update(items[::step])
        xy, segs = None, []
        with open(os.path.join(self.su2, "mesh.su2")) as f:
            it = iter(f)
            for line in it:
                if line.startswith("NPOIN="):
                    n = int(line.split("=")[1].split()[0])
                    xy = np.array([[float(v) for v in next(it).split()[:2]] for _ in range(n)])
                elif line.startswith("MARKER_TAG="):
                    tag = line.split("=")[1].strip()
                    ne = int(next(it).split("=")[1])
                    rows = [next(it).split() for _ in range(ne)]
                    if tag in names:
                        segs += [(int(r[1]), int(r[2])) for r in rows if r[0] == "3"]
        if xy is None:
            sys.exit("ERROR: no points in su2/mesh.su2")
        self._walls = xy[np.array(segs, dtype=int)] if segs else np.zeros((0, 2, 2))
        return self._walls

    def wall_radius_at(self, x):
        """Smallest wall radius at axial position x (the flow passage there), or None."""
        w = self.walls()
        if not len(w):
            return None
        x1, r1, x2, r2 = w[:, 0, 0], w[:, 0, 1], w[:, 1, 0], w[:, 1, 1]
        sel = (np.minimum(x1, x2) <= x) & (np.maximum(x1, x2) >= x) & (x1 != x2)
        if not sel.any():
            return None
        r = r1[sel] + (x - x1[sel]) * (r2[sel] - r1[sel]) / (x2[sel] - x1[sel])
        r = r[r > 0]
        return float(r.min()) if len(r) else None

    def interface(self):
        """The coupling interface (N, 2): the arc (type-2 lines of a typed surface), or the
        inflow plane x = xlo from the axis to the wall (plane coupling)."""
        _, types, segs = self.surface()
        if types is not None and (types == 2).any():
            arc = [a for a, b, t in segs if t == 2] + [[b for a, b, t in segs if t == 2][-1]]
            return np.array(arc)
        if self.plane_inflow:
            xlo = self.box[0]
            r = self.wall_radius_at(xlo) or self.box[3]
            return np.array([(xlo, 0.0), (xlo, r)])
        return np.zeros((0, 2))

    def near_field(self):
        """(x centre, half height) of a near-field view: the exit and the coupling interface."""
        itf = self.interface()
        ext = [4 * self.r_exit]
        if len(itf):
            ext += [2.5 * max(itf[:, 0].max(), 0.0), 2.5 * itf[:, 1].max()]
        half = min(max(ext), 0.5 * self.box[3])
        return 0.85 * half, half


def inside(poly, x, y):
    """Even-odd point-in-polygon test, vectorised over x, y (any equal shapes)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    res = np.zeros(x.shape, bool)
    px, py = poly[:, 0], poly[:, 1]
    qx, qy = np.roll(px, -1), np.roll(py, -1)
    for x1, y1, x2, y2 in zip(px, py, qx, qy):
        if y1 == y2:
            continue
        cross = ((y1 > y) != (y2 > y)) & (x < x1 + (y - y1) * (x2 - x1) / (y2 - y1))
        res ^= cross
    return res


def write_outline_vtp(run, path, mirror=False, z=2e-6):
    """Write the coupling interface (cell data 'kind' 0) and the SU2 walls (kind 1) as lines
    at height z, so they draw over the flow field in a 2D view; mirror=True adds the r < 0 copy."""
    import vtk
    points, cells = vtk.vtkPoints(), vtk.vtkCellArray()
    kind = vtk.vtkIntArray()
    kind.SetName("kind")
    signs = (1, -1) if mirror else (1,)
    itf = run.interface()
    for s in signs:
        if len(itf):
            ids = [points.InsertNextPoint(x, s * r, z) for x, r in itf]
            cells.InsertNextCell(len(ids), ids)
            kind.InsertNextValue(0)
        for (x1, r1), (x2, r2) in run.walls():
            ids = [points.InsertNextPoint(x1, s * r1, z), points.InsertNextPoint(x2, s * r2, z)]
            cells.InsertNextCell(2, ids)
            kind.InsertNextValue(1)
    pd = vtk.vtkPolyData()
    pd.SetPoints(points)
    pd.SetLines(cells)
    pd.GetCellData().AddArray(kind)
    w = vtk.vtkXMLPolyDataWriter()
    w.SetFileName(path)
    w.SetInputData(pd)
    w.Write()
    return path


def read_composite(run):
    """composite.vtr as (x, r, {name: array (nx, nr)}), arrays indexed [ix, ir]."""
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    if not os.path.isfile(run.composite):
        sys.exit(f"ERROR: {run.composite} not found: run Analysis/composite.py first")
    rd = vtk.vtkXMLRectilinearGridReader()
    rd.SetFileName(run.composite)
    rd.Update()
    g = rd.GetOutput()
    x = vtk_to_numpy(g.GetXCoordinates()).astype(float)
    r = vtk_to_numpy(g.GetYCoordinates()).astype(float)
    pd = g.GetPointData()
    data = {}
    for i in range(pd.GetNumberOfArrays()):
        a = vtk_to_numpy(pd.GetArray(i))
        if a.ndim == 1:   # VTK orders points with x fastest: (nr, nx) -> [ix, ir]
            data[pd.GetArrayName(i)] = a.reshape(len(r), len(x)).T.astype(float)
    if "n_jet" not in data:
        sys.exit(f"ERROR: {run.composite} is from an older composite.py: run it again")
    return x, r, data

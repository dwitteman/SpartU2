"""Open ParaView with two solutions mirrored about the axis: one above (r > 0), one below.

  pvpython Analysis/under_over_lay.py [runs/<name>] [--field n] [--top su2] [--bottom dsmc]
                                      [--range LO HI] [--png] [--no-gui]

  --field   n (jet-gas number density, log scale), T, Mach, p (jet-gas partial pressure,
            log), ux (axial velocity), nbg (density of a separate chamber gas, log; DSMC and
            composite only). The jet gas is the first species in sparta/in.sparta.
  --top / --bottom   su2 (SU2 flow.vtu), dsmc (newest SPARTA flow_mean), composite
            (analysis/composite.vtr from composite.py). Default: SU2 above, DSMC below;
            --top composite --bottom composite gives the composite mirrored.
  --range   colour range (default: from the data in the near field and the chamber)
  --png     also save analysis/<view>_<field>_full.png and _near.png (no GUI needed)
  --no-gui  write the state file (and PNGs) without opening ParaView

The layout has two views: the whole chamber (top) and the near field round the exit and
the coupling interface (bottom; --near X R moves it). Both show the coupling interface
(white: arc or plane) and the SU2 walls (grey); the solid is filled grey when
analysis/composite.vtr exists (composite.py). The script writes analysis/<top>_<bottom>_<field>.pvsm and opens it with `paraview --state`;
reopen that file later to get the same views without running this again.

All three inputs are point data, so the GUI's default renderer (llvmpipe) draws them
correctly on WSL.
"""
import argparse
import math
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import KB, Run, add_run_argument, run_dir, write_outline_vtp  # noqa: E402

from paraview.simple import (AssignViewToLayout, Calculator, ColorBy, CreateLayout,  # noqa: E402
                             CreateView, GetColorTransferFunction, GetOpacityTransferFunction, GetScalarBar, SaveScreenshot,
                             SaveState, Show, Text, Threshold, Transform, XMLPolyDataReader,
                             XMLRectilinearGridReader, XMLUnstructuredGridReader)

LOG = {"n", "p", "nbg"}
TITLES = {"n": "n {jet} [1/m3]", "T": "T {jet} [K]", "Mach": "Mach {jet}", "p": "p {jet} [Pa]",
          "ux": "u_x {jet} [m/s]", "nbg": "n {bg} [1/m3]"}
LABELS = {"su2": "SU2 (Navier-Stokes)", "dsmc": "SPARTA (DSMC mean)", "composite": "composite (SU2 + DSMC)"}


def expression(src, field, run):
    """Calculator expression giving `field` for one source, or None if the source lacks it."""
    m, gamma = run.jet.mass, run.jet.gamma
    if src == "su2":
        return {"n": f"Density/{m:.6e}", "T": "Temperature", "Mach": "Mach", "p": "Pressure",
                "ux": "Velocity_X"}.get(field)
    if src == "composite":
        return {"n": "n_jet", "T": "T_jet", "Mach": "Mach_jet", "p": "p_jet", "ux": "u_x",
                "nbg": "n_bg" if run.bg else None}.get(field)
    n, T = run.col("number_density"), run.col("temperature")
    u, v = run.col("axial_velocity"), run.col("radial_velocity")
    return {"n": n, "T": T,
            "Mach": f"mag({u}*iHat+{v}*jHat)/sqrt({gamma:.6g}*{KB:.6e}*{T}/{m:.6e})",
            "p": f"{n}*{KB:.6e}*{T}", "ux": u,
            "nbg": "+".join(run.col("number_density", b) for b in run.bg) if run.bg else None}.get(field)


def reader(src, run):
    if src == "su2":
        return XMLUnstructuredGridReader(FileName=[run.su2_vtu])
    if src == "dsmc":
        return XMLUnstructuredGridReader(FileName=[run.dsmc_vtu])
    if not os.path.isfile(run.composite):
        sys.exit(f"ERROR: {run.composite} not found: run python3 Analysis/composite.py {run.dir} first")
    return XMLRectilinearGridReader(FileName=[run.composite])


def data_range(proxies, name, log):
    lo, hi = float("inf"), float("-inf")
    for p in proxies:
        a = p.PointData[name]
        if a is None:
            continue
        r = a.GetRange()
        lo, hi = min(lo, r[0]), max(hi, r[1])
    if log:
        lo = max(lo, hi * 1e-7)
    elif abs(lo) < 1e-6 * abs(hi):   # interpolation round-off just below zero
        lo = 0.0
    return lo, hi


def camera(view, cx, cy, half_height):
    view.InteractionMode = "2D"
    view.CameraPosition = [cx, cy, 1.0]
    view.CameraFocalPoint = [cx, cy, 0.0]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = half_height


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_run_argument(ap)
    ap.add_argument("--field", default="n", choices=sorted(TITLES))
    ap.add_argument("--top", default="su2", choices=sorted(LABELS))
    ap.add_argument("--bottom", default="dsmc", choices=sorted(LABELS))
    ap.add_argument("--range", type=float, nargs=2, metavar=("LO", "HI"))
    ap.add_argument("--near", type=float, nargs=2, metavar=("X", "R"),
                    help="near-field view centred at x = X mm with r = +-R mm (default: from the "
                         "exit radius and the coupling interface)")
    ap.add_argument("--png", action="store_true")
    ap.add_argument("--no-gui", action="store_true")
    a = ap.parse_args()
    run = Run(run_dir(a.run))
    jet = run.jet.id
    field, name = a.field, f"view_{a.field}"
    log = field in LOG

    halves = []
    for side, src in (("top", a.top), ("bottom", a.bottom)):
        expr = expression(src, field, run)
        if expr is None:
            sys.exit(f"ERROR: {LABELS[src]} has no field '{field}'")
        inp = reader(src, run)
        if src == "dsmc":   # cells inside the arc and the nozzle body hold no gas: leave them blank
            inp = Threshold(registrationName=f"{side}: dsmc cells with gas", Input=inp)
            inp.Scalars = ["POINTS", "number_density"]
            inp.LowerThreshold = 1e-30
            inp.UpperThreshold = 1e40
        calc = Calculator(registrationName=f"{side}: {src} {field}", Input=inp)
        calc.ResultArrayName = name
        calc.Function = expr
        calc.UpdatePipeline()
        if side == "bottom":
            mir = Transform(registrationName=f"{side}: mirrored", Input=calc)
            mir.Transform.Scale = [1.0, -1.0, 1.0]
            calc = mir
        halves.append((calc, src, side))
    lo, hi = a.range if a.range else data_range([h[0] for h in halves], name, log)

    outline = XMLPolyDataReader(registrationName="coupling interface and walls", FileName=[
        write_outline_vtp(run, os.path.join(run.out, "outline.vtp"), mirror=True, z=2e-6)])
    body = None
    if os.path.isfile(run.composite):   # the solid: composite points that neither code covers
        comp = XMLRectilinearGridReader(registrationName="composite (solid)", FileName=[run.composite])
        solid = Threshold(registrationName="solid", Input=comp)
        solid.Scalars = ["POINTS", "source"]
        solid.LowerThreshold, solid.UpperThreshold = -1.5, -0.5
        solid_m = Transform(registrationName="solid mirrored", Input=solid)
        solid_m.Transform.Scale = [1.0, -1.0, 1.0]
        body = [solid, solid_m]

    lut = GetColorTransferFunction(name)
    lut.AutomaticRescaleRangeMode = "Never"

    layout = CreateLayout(f"{a.top} above, {a.bottom} below: {field}")
    views = {}
    for which in ("full", "near"):
        v = CreateView("RenderView")
        v.OrientationAxesVisibility = 0
        v.Background = [0.12, 0.12, 0.12]
        try:
            v.UseColorPaletteForBackground = 0
        except AttributeError:
            pass
        for proxy, src, side in halves:
            disp = Show(proxy, v)
            ColorBy(disp, ("POINTS", name))
        od = Show(outline, v)
        ColorBy(od, ("CELLS", "kind"))
        olut = GetColorTransferFunction("kind")
        olut.InterpretValuesAsCategories = 1
        olut.Annotations = ["0", "coupling", "1", "wall"]
        olut.IndexedColors = [1.0, 1.0, 1.0, 0.7, 0.7, 0.7]
        od.LineWidth = 2.0
        for b in body or []:
            bd = Show(b, v)
            bd.ColorArrayName = ["POINTS", ""]
            bd.AmbientColor = bd.DiffuseColor = [0.42, 0.42, 0.42]
            bd.Translation = [0.0, 0.0, 1e-6]   # over the flow field
        od.SetScalarBarVisibility(v, False)
        bar = GetScalarBar(lut, v)
        bar.Title = TITLES[field].format(jet=jet, bg=run.bg_label)
        bar.ComponentTitle = ""
        bar.TitleColor = bar.LabelColor = [0.95, 0.95, 0.95]
        bar.TitleFontSize = bar.LabelFontSize = 12
        bar.WindowLocation = "Any Location"
        bar.Position = [0.84, 0.08]
        bar.ScalarBarLength = 0.75
        bar.HorizontalTitle = 1
        bar.AutomaticLabelFormat = 0
        bar.LabelFormat = bar.RangeLabelFormat = "{:.0e}" if log else "{:#.4g}"
        if log:   # one label per decade (ParaView's own log ticks label every 1-2-5 step)
            bar.UseCustomLabels = 1
            bar.CustomLabels = [10.0 ** k for k in range(math.ceil(math.log10(lo)), math.floor(math.log10(hi)) + 1)]
            bar.AddRangeLabels = 0
        bar.Visibility = 1
        for (proxy, src, side), loc in zip(halves, ("Upper Left Corner", "Lower Left Corner")):
            t = Text(registrationName=f"label {side} {which}")
            t.Text = f"{'above' if side == 'top' else 'below'}: {LABELS[src]}"
            td = Show(t, v)
            td.WindowLocation = loc
            td.FontSize = 14
            td.Color = [0.95, 0.95, 0.95]
        views[which] = v
    # colour range last: ColorBy rescales the transfer function to the data
    lut.ApplyPreset("Inferno" if log else "Viridis", True)
    lut.NanColor = [0.45, 0.45, 0.45]
    lut.RescaleTransferFunction(lo, hi)
    if log:   # spread the preset's colours evenly over the decades, not linearly
        lut.MapControlPointsToLogSpace()
        lut.UseLogScale = 1
    GetOpacityTransferFunction(name).RescaleTransferFunction(lo, hi)
    xlo, xhi, _, rhi = run.box
    camera(views["full"], 0.5 * (xlo + xhi), 0.0, 1.05 * rhi)
    cx, half = (a.near[0] * 1e-3, a.near[1] * 1e-3) if a.near else run.near_field()
    camera(views["near"], cx, 0.0, half)
    AssignViewToLayout(view=views["full"], layout=layout, hint=0)
    layout.SplitVertical(0, 0.5)
    AssignViewToLayout(view=views["near"], layout=layout, hint=2)

    stem = os.path.join(run.out, f"{a.top}_{a.bottom}_{field}")
    if a.png:
        for which, v in views.items():
            SaveScreenshot(f"{stem}_{which}.png", v, ImageResolution=[1600, 900])
            print(f"wrote {stem}_{which}.png")
    SaveState(f"{stem}.pvsm")
    print(f"wrote {stem}.pvsm  (colour range {lo:.3g} to {hi:.3g}{', log' if log else ''})")
    if not a.no_gui:
        exe = shutil.which("paraview")
        if not exe:
            sys.exit("ERROR: paraview not found on PATH; open the .pvsm with File > Load State")
        sys.stdout.flush()
        os.execv(exe, [exe, f"--state={stem}.pvsm"])


if __name__ == "__main__":
    main()

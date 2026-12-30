"""Side-view (line-of-sight) D2 plume width from a SpartU2 run, for comparison with the
28.4 +/- 0.6 deg cone measured by Rodriguez-Gonzalez et al., Rev. Sci. Instrum. 96, 013506 (2025).

Usage: python3 Analysis/plume_divergence.py [RUN_FOLDER] [FIRST_STEP] [LAST_STEP]
RUN_FOLDER defaults to the run of the case file in $CASE (steps can be given without it);
it must hold sparta/flow.*.dump, sparta/grid_final.*.dump, sparta/arc.csv and su2/flow.vtu.
For arc-coupled runs of D2 into a separate chamber gas (the experiment's setup).

Writes to runs/<name>/analysis/: plume_divergence_vs_gonzalez.png and plume_fwhm.csv.

Steps:
1. Pool the D2 density (plain mean of the dumps in the step range).
2. Inside the coupling arc (SPARTA has no gas there) take SU2's density.
3. Integrate along the camera's line of sight (exact Abel projection of piecewise-constant n(r)).
4. FWHM at each x (direct half maximum and a Gaussian fit within |Y| <= 17 mm);
   cone half-angle theta from FWHM = 2 x tan(theta), fitted over x = 2.25-11.5 mm.
5. Compare with an ideal free jet (Ashkenas-Sherman, gamma = 1.4 and 5/3) projected the same way.
"""
import glob
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.path import Path as MPath
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import curve_fit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import Run, run_dir  # noqa: E402

args = sys.argv[1:]
RUN = Path(run_dir(args.pop(0) if args and not args[0].isdigit() else None))
S0 = int(args[0]) if len(args) > 0 else 0
S1 = int(args[1]) if len(args) > 1 else 10**12
SP = RUN / "sparta"
run = Run(RUN)
OUT = Path(run.out)
if run.jet.id != "D2" or not run.multi:
    sys.exit(f"ERROR: {RUN} is not D2 into a separate chamber gas, which this comparison is for")
if not (SP / "arc.csv").is_file():
    sys.exit(f"ERROR: no {SP}/arc.csv: this script needs an arc-coupled run")
M_D2 = 1.380649e-23 / 2064.06
THETA_MEAS, THETA_ERR = 28.4, 0.6

# ---- 1. pooled D2 density on the final grid ----
gfiles = sorted(glob.glob(str(SP / "grid_final.*.dump")), key=lambda f: int(f.split(".")[-2]))
if not gfiles:
    sys.exit(f"ERROR: no grid_final.<step>.dump in {SP}")
gfile = gfiles[-1]
g = pd.read_csv(gfile, sep=r"\s+", skiprows=9, header=None,
                names=["id", "xlo", "ylo", "xhi", "yhi", "vol"], index_col=False).set_index("id").sort_index()
files = [f for f in sorted(glob.glob(str(SP / "flow.*.dump")), key=lambda f: int(f.split(".")[-2]))
         if S0 <= int(f.split(".")[-2]) <= S1]
if not files:
    sys.exit(f"ERROR: no flow.<step>.dump in {SP} for steps {S0} to {S1}")
acc = None
for f in files:
    a = pd.read_csv(f, sep=r"\s+", skiprows=9, header=None, usecols=[0, 11], names=["id", "nD"],
                    index_col=False).set_index("id").sort_index()
    if not (a.index == g.index).all():
        sys.exit(f"{f} is on a different grid from {gfile}: dumps from another run?")
    acc = a.nD.values if acc is None else acc + a.nD.values
nm = acc / len(files)
xlo, xhi, ylo, yhi, vol = (g[c].values for c in ["xlo", "xhi", "ylo", "yhi", "vol"])
print(f"{len(files)} dumps, steps {files[0].split('.')[-2]}-{files[-1].split('.')[-2]}")

# ---- 2. SU2 density inside the arc ----
raw = (RUN / "su2" / "flow.vtu").read_bytes()
hdr = raw[:raw.index(b"<AppendedData")].decode()
offs = {m.group(1): (int(m.group(3)), int(m.group(2)))
        for m in re.finditer(r'Name="(\w*)" NumberOfComponents= "(\d+)" offset="(\d+)"', hdr)}
types = {m.group(2): m.group(1) for m in re.finditer(r'type="(\w+)" Name="(\w*)"', hdr)}
i0 = raw.index(b"_", raw.index(b"<AppendedData")) + 1


def vtu_array(name):
    off, nc = offs[name]
    dt = {"Float32": np.float32, "Float64": np.float64}[types[name]]
    p = i0 + off
    nb = int(np.frombuffer(raw[p:p + 8], np.uint64)[0])
    a = np.frombuffer(raw[p + 8:p + 8 + nb], dt)
    return a.reshape(-1, nc) if nc > 1 else a


pts = vtu_array("").astype(float)
rho = vtu_array("Density").astype(float)
X, Y = pts[:, 0], pts[:, 1]
near = (X > -0.2e-3) & (X < 3e-3) & (Y < 1e-3)
su2 = LinearNDInterpolator(np.c_[X[near], Y[near]], np.log(rho[near] / M_D2))
arc = pd.read_csv(SP / "arc.csv", comment="#", header=None,
                  names=["x1", "r1", "x2", "r2", "n", "u", "v", "T", "un", "rho"])
arcpath = MPath(np.vstack([[0, 0], np.c_[arc.x1, arc.r1], [arc.x2.iloc[-1], arc.r2.iloc[-1]],
                           [0, arc.r2.iloc[-1]]]))

# ---- 3. line-of-sight projection ----
rg = np.unique(np.r_[np.arange(0, 5e-3, 5e-6), np.arange(5e-3, 0.05 + 1e-9, 5e-5)])
rc = 0.5 * (rg[1:] + rg[:-1])
yy = np.linspace(0, 0.05, 5001)
SEG = 2 * (np.sqrt(np.maximum(rg[1:, None] ** 2 - yy[None, :] ** 2, 0))
           - np.sqrt(np.maximum(rg[:-1, None] ** 2 - yy[None, :] ** 2, 0)))


def n_of_r(n, x):
    m = (xlo <= x) & (xhi > x) & (vol > 0)
    lo, hi, val = ylo[m], yhi[m], n[m]
    o = np.argsort(lo)
    lo, hi, val = lo[o], hi[o], val[o]
    k = np.searchsorted(lo, rc, side="right") - 1
    ok = (k >= 0) & (rc < hi[np.clip(k, 0, None)])
    out = np.zeros_like(rc)
    out[ok] = val[k[ok]]
    ins = arcpath.contains_points(np.c_[np.full_like(rc, x), rc])
    if ins.any():
        out[ins] = np.exp(su2(np.full(ins.sum(), x), rc[ins]))
    return out


def abel(nr):
    return (nr[:, None] * SEG).sum(0)


def fwhm_direct(prof):
    h = prof[0] / 2
    k = np.argmax(prof < h)
    return 2 * (yy[k - 1] + (h - prof[k - 1]) * (yy[k] - yy[k - 1]) / (prof[k] - prof[k - 1]))


def fwhm_gauss(prof):
    win = yy <= 17e-3
    p, _ = curve_fit(lambda y, A, s: A * np.exp(-y ** 2 / (2 * s ** 2)), yy[win], prof[win],
                     p0=[prof[0], fwhm_direct(prof) / 2.3548])
    return 2.3548 * abs(p[1])


xs = np.arange(0.25e-3, 30.01e-3, 0.25e-3)
P = np.array([abel(n_of_r(nm, x)) for x in xs])
Fd = np.array([fwhm_direct(p) for p in P])
Fg = np.array([fwhm_gauss(p) for p in P])

# ---- 4. cone half-angle ----
xm = xs * 1e3
fit = (xm >= 2.25) & (xm <= 11.5)
for name, F in [("direct half maximum", Fd), ("Gaussian fit", Fg)]:
    sl, b = np.polyfit(xm[fit], F[fit] * 1e3, 1)
    print(f"{name:20s}: theta {np.degrees(np.arctan(sl / 2)):.2f} deg (intercept {b:.2f} mm)")
theta_sim = np.degrees(np.arctan(np.polyfit(xm[fit], Fd[fit] * 1e3, 1)[0] / 2))

# ---- 5. ideal free jet: Ashkenas & Sherman (1966), rho ~ cos^2(pi theta / (2 Phi)) / R^2,
#         Phi = 1.662 for gamma = 1.4 (rotation active), 1.365 for gamma = 5/3 (rotation frozen)
def as_rho(x, r, phi):
    th = np.arctan2(r, x)
    return np.where(th < phi, np.cos(np.pi * th / (2 * phi)) ** 2, 0) / (x ** 2 + r ** 2)


Fas = {}
theta_as = {}
for lab, phi in [("1.4", 1.662), ("5/3", 1.365)]:
    Fas[lab] = np.array([fwhm_direct(abel(as_rho(x, rc, phi))) for x in xs])
    theta_as[lab] = np.degrees(np.arctan(np.polyfit(xm[fit], Fas[lab][fit] * 1e3, 1)[0] / 2))
    print(f"ideal free jet (Ashkenas-Sherman, gamma {lab}), projected: theta {theta_as[lab]:.1f} deg")

# ---- figure ----
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.titlelocation": "left", "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), constrained_layout=True,
                        gridspec_kw={"width_ratios": [1.25, 1]})
ax = axs[0]
sel = yy * 1e3 <= 20
img = np.vstack([P[:, sel][:, ::-1].T, P[:, sel][:, 1:].T])
im = ax.imshow(img, origin="lower", extent=[xm[0] - 0.125, xm[-1] + 0.125, -20, 20], aspect="auto",
               cmap="viridis", norm=LogNorm(img.max() / 1e3, img.max()))
fig.colorbar(im, ax=ax, pad=0.01).set_label("D$_2$ column density (m$^{-2}$)")
ax.plot(xm, Fd * 1e3 / 2, color="white", lw=1)
ax.plot(xm, -Fd * 1e3 / 2, color="white", lw=1)
t = np.tan(np.radians(THETA_MEAS))
ax.plot([0, 30], [0, 30 * t], color="#E8743B", lw=1, ls="--")
ax.plot([0, 30], [0, -30 * t], color="#E8743B", lw=1, ls="--")
ax.text(29, -17.5, "white: SpartU2 half maximum\ndashed: measured 28.4° cone", color="white",
        ha="right", va="bottom", fontsize=7)
ax.set_xlim(0, 30)
ax.set_ylim(-20, 20)
ax.set_xlabel("x from capillary exit (mm)")
ax.set_ylabel("Y (mm)")
ax.set_title("Side view of the simulated D$_2$ plume")
ax = axs[1]
xe = np.linspace(0, 12, 50)
ax.fill_between(xe, 2 * xe * np.tan(np.radians(THETA_MEAS - THETA_ERR)),
                2 * xe * np.tan(np.radians(THETA_MEAS + THETA_ERR)), color="#E8743B", alpha=0.25, lw=0)
ax.plot(xe, 2 * xe * t, color="#E8743B", lw=1.5)
ax.plot(xm, Fas["1.4"] * 1e3, color="0.45", lw=1.2, ls=":",
        label=f"ideal free jet, γ 1.4 ({theta_as['1.4']:.1f}°)")
ax.plot(xm, Fas["5/3"] * 1e3, color="0.45", lw=1.2, ls="--",
        label=f"ideal free jet, γ 5/3 ({theta_as['5/3']:.1f}°)")
ax.plot(xm, Fd * 1e3, color="#1f4e79", lw=1.8)
ax.legend(loc="upper left", handlelength=2.2, frameon=False, fontsize=8)
ax.text(12.4, 2 * 12 * t, "measured,\n28.4°", color="#E8743B", ha="left", va="center", fontsize=7)
ax.text(9, 2 * 9 * np.tan(np.radians(theta_sim)) + 1.5, f"SpartU2, {theta_sim:.1f}°", color="#1f4e79",
        ha="right", va="bottom", fontsize=7)
ax.set_xlim(0, 20)
ax.set_ylim(0, 40)
ax.set_xlabel("x from capillary exit (mm)")
ax.set_ylabel("FWHM of side-view profile (mm)")
side = ("wider than" if theta_sim > THETA_MEAS + THETA_ERR else
        "narrower than" if theta_sim < THETA_MEAS - THETA_ERR else "as wide as")
ax.set_title(f"Simulated plume is {side} measured")
for a_, letter in zip(axs, "ab"):
    a_.text(-0.16 if letter == "a" else -0.2, 1.02, letter, transform=a_.transAxes, fontweight="bold",
            fontsize=10)
fig.savefig(OUT / "plume_divergence_vs_gonzalez.png")
pd.DataFrame({"x_mm": xm, "fwhm_direct_mm": Fd * 1e3, "fwhm_gauss_mm": Fg * 1e3,
              "fwhm_free_jet_gamma1.4_mm": Fas["1.4"] * 1e3,
              "fwhm_free_jet_gamma5_3_mm": Fas["5/3"] * 1e3}).to_csv(OUT / "plume_fwhm.csv", index=False)
print("saved", OUT / "plume_divergence_vs_gonzalez.png", "and", OUT / "plume_fwhm.csv")

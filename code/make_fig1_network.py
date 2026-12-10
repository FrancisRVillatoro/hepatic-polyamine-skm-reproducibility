#!/usr/bin/env python3
"""Network schematic (Fig. 1).

(a) Eleven-state polyamine module (BIOMD0000000190): seven metabolites and four
    dynamic regulatory variables.
(b) Integrated hepatic network (BIOMD0000000674 and BIOMD0000000450), the three
    proliferative controls M, F and H, and the regulatory extension Y.

The figure is a box-and-arrow drawing written from the balance equations, reaction
lists and rate rules of the three SBML files. It uses no numerical data.

Usage: python code/make_fig1_network.py [output.pdf]
(default output: build/article_figures/Fig1.pdf in the repository)

The drawing uses the Liberation Sans font; Matplotlib falls back to another
sans-serif font if it is not installed.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, ArrowStyle, Polygon
from matplotlib.path import Path
from matplotlib.patches import PathPatch

FS, FS_S = 10.5, 9.6                 # node text and reaction labels (points)
plt.rcParams.update({
    "font.family": "Liberation Sans",
    "font.size": FS,
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

W, H = 493.228 / 72.0, 6.84          # inches; same width as the other figures
INK = "#1a1a1a"
BLUE_F, BLUE_E = "#e4eef8", "#1f5f99"
ORNG_F, ORNG_E = "#fde9d3", "#b85400"
GREY_F, GREY_E = "#eeeeee", "#555555"
DASH = (0, (3.6, 2.4))
LW = 1.1

fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(0, H); ax.set_aspect("equal"); ax.axis("off")


def box(x, y, text, kind="met", w=1.30, h=0.36, fs=FS):
    """Node centred at (x, y). kind: met (metabolite), bnd (boundary species),
    reg (dynamic regulatory variable), mod (module)."""
    style = dict(
        met=dict(fc=BLUE_F, ec=BLUE_E, ls="-", lw=1.1, bs="round,pad=0.0,rounding_size=0.08"),
        bnd=dict(fc="white", ec=GREY_E, ls=(0, (3, 2)), lw=1.1, bs="round,pad=0.0,rounding_size=0.08"),
        reg=dict(fc=ORNG_F, ec=ORNG_E, ls="-", lw=1.2, bs="square,pad=0.0"),
        mod=dict(fc=GREY_F, ec=GREY_E, ls="-", lw=1.2, bs="round,pad=0.0,rounding_size=0.11"),
    )[kind]
    p = FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle=style["bs"], fc=style["fc"],
                       ec=style["ec"], ls=style["ls"], lw=style["lw"], zorder=3)
    ax.add_patch(p)
    ax.text(x, y - 0.005, text, ha="center", va="center", fontsize=fs, color=INK, zorder=4,
            linespacing=1.0)
    return p


def flux(a, b, pa=None, pb=None, sa=1.5, sb=1.5):
    """Metabolic conversion or transport: solid line, filled head."""
    p = FancyArrowPatch(a, b, arrowstyle=ArrowStyle("-|>", head_length=5.4, head_width=2.6),
                        color=INK, lw=LW, patchA=pa, patchB=pb, shrinkA=sa, shrinkB=sb,
                        mutation_scale=1.0, zorder=2, capstyle="butt", joinstyle="miter")
    ax.add_patch(p)


def head(tip, t, kind):
    """Head of a regulatory line ending at `tip` with unit direction `t`."""
    n = np.array([-t[1], t[0]])
    if kind == "act":
        tri = np.array([tip, tip - 0.125 * t + 0.050 * n, tip - 0.125 * t - 0.050 * n])
        ax.add_patch(Polygon(tri, closed=True, fc=ORNG_E, ec=ORNG_E, lw=0.6, zorder=3.5))
    else:
        s = np.array([tip + 0.092 * n, tip - 0.092 * n])
        ax.plot(s[:, 0], s[:, 1], color=ORNG_E, lw=1.9, solid_capstyle="butt", zorder=3.5)


def reg(a, b, kind, rad=0.0):
    """Regulatory influence from a to b: dashed line; kind 'act' ends in a filled
    head and kind 'inh' in a transverse bar. Returns the apex of the curve."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = b - a
    c = (a + b) / 2 + rad * np.array([d[1], -d[0]])          # as in matplotlib arc3
    t = (b - c) if rad != 0 else d
    t = t / np.hypot(*t)
    end = b - (0.105 * t if kind == "act" else 0.0)
    path = Path([a, c, end], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
    ax.add_patch(PathPatch(path, fc="none", ec=ORNG_E, lw=1.2, ls=DASH, zorder=2,
                           capstyle="butt"))
    head(b, t, kind)
    return 0.25 * a + 0.5 * c + 0.25 * b


def lab(x, y, text, ha="center", va="center", fs=FS_S, boxed=False):
    kw = {}
    if boxed:  # enzyme whose capacity is a dynamic variable
        kw["bbox"] = dict(boxstyle="square,pad=0.20", fc=ORNG_F, ec=ORNG_E, lw=0.9)
    ax.text(x, y, text, ha=ha, va=va, fontsize=fs, color=INK, zorder=5, **kw)


def tag(x, y, letter):
    """Circled letter marking one of the three proliferative controls."""
    ax.add_patch(Circle((x, y), 0.125, fc="white", ec=INK, lw=0.9, zorder=6))
    ax.text(x, y - 0.006, letter, ha="center", va="center", fontsize=9.4, style="italic",
            color=INK, zorder=7)


# ----------------------------------------------------------------------------
# Panel a: eleven-state polyamine module
# ----------------------------------------------------------------------------
ax.text(0.05, H - 0.13, "a", ha="left", va="center", fontsize=11)

xb, x1, x2, x3 = 0.64, 2.30, 4.04, 5.78        # columns
y1 = H - 0.60; y2 = y1 - 0.92; y3 = y2 - 0.88    # rows
xa1, xa2 = (x1 + x2) / 2, (x2 + x3) / 2          # acetylated species
wb, hb = 1.30, 0.36

MET = box(xb, y1, "Methionine", "bnd", w=1.10)
SAM = box(x1, y1, "SAM")
DCS = box(x2, y1, r"dcSAM ($A$)")
ORN = box(xb, y2, "Ornithine", "bnd", w=1.10)
PUT = box(x1, y2, r"Putrescine ($P$)")
SPD = box(x2, y2, r"Spermidine ($D$)")
SPM = box(x3, y2, r"Spermine ($S$)")
ASD = box(xa1, y3, "Acetylspermidine\n" + r"($aD$)", w=1.50, h=0.52)
ASM = box(xa2, y3, "Acetylspermine\n" + r"($aS$)", w=1.50, h=0.52)

flux((xb, y1), (x1, y1), MET, SAM);  lab((xb + x1) / 2 + 0.035, y1 + 0.15, "MAT")
flux((x1, y1), (x2, y1), SAM, DCS);  lab((x1 + x2) / 2, y1 + 0.29, "SAMDC", boxed=True)
flux((xb, y2), (x1, y2), ORN, PUT);  lab((xb + x1) / 2 + 0.035, y2 + 0.25, "ODC", boxed=True)
flux((x1, y2), (x2, y2), PUT, SPD);  lab(xa1, y2 - 0.15, "SpdS")
flux((x2, y2), (x3, y2), SPD, SPM);  lab(xa2, y2 - 0.15, "SpmS")

# dcSAM supplies the aminopropyl group of both synthase reactions
ybus = y2 + 0.44
ax.plot([x2, x2], [y1 - hb / 2, ybus], color=INK, lw=LW, zorder=2, solid_capstyle="butt")
ax.plot([xa1, xa2], [ybus, ybus], color=INK, lw=LW, zorder=2, solid_capstyle="projecting")
flux((xa1, ybus), (xa1, y2 + 0.014), sa=0, sb=0)
flux((xa2, ybus), (xa2, y2 + 0.014), sa=0, sb=0)

# acetylation (SSAT) and back-conversion (PAO)
dy2, dy3 = hb / 2, 0.26
flux((x2 - 0.36, y2 - dy2), (xa1 + 0.46, y3 + dy3), sa=1, sb=1)
flux((xa1 - 0.46, y3 + dy3), (x1 + 0.36, y2 - dy2), sa=1, sb=1)
flux((x3 - 0.36, y2 - dy2), (xa2 + 0.46, y3 + dy3), sa=1, sb=1)
flux((xa2 - 0.46, y3 + dy3), (x2 + 0.36, y2 - dy2), sa=1, sb=1)
ymid = (y2 - dy2 + y3 + dy3) / 2
lab(xa1 + 0.57, ymid - 0.06, "SSAT", ha="left", boxed=True)
lab(xa2 + 0.57, ymid - 0.06, "SSAT", ha="left", boxed=True)
lab(xa1 - 0.33, ymid - 0.06, "PAO", ha="left")
lab(xa2 - 0.33, ymid - 0.06, "PAO", ha="left")

# effluxes of putrescine and acetylspermidine
xe = x1 - 0.86
lab(xe, y3, "efflux")
flux((x1 - 0.46, y2 - dy2), (xe + 0.10, y3 + 0.13), sa=1, sb=0)
flux((xa1 - 0.75, y3), (xe + 0.30, y3), sa=1, sb=0)

# regulatory layer: four dynamic regulatory variables driven by Spd + Spm
ybr = y3 - 0.62; yr = ybr - 0.50
xs, xz, xo, xd, xt = 0.66, 2.10, 3.42, 4.74, 6.06
wr = 1.04
box(xs, ybr, "Spd + Spm", "met", w=1.14)
box(xz, yr, "Antizyme", "reg", w=wr)
box(xo, yr, r"$V_{\max}^{\mathrm{ODC}}$", "reg", w=wr, fs=11)
box(xd, yr, r"$V_{\max}^{\mathrm{SAMDC}}$", "reg", w=wr, fs=11)
box(xt, yr, r"$V_{\max}^{\mathrm{SSAT}}$", "reg", w=wr, fs=11)
ax.plot([xs + 0.57, xt], [ybr, ybr], color=ORNG_E, lw=1.2, ls=DASH, zorder=2)
top = yr + hb / 2
reg((xz, ybr), (xz, top + 0.02), "act")
reg((xo, ybr), (xo, top + 0.055), "inh")
reg((xd, ybr), (xd, top + 0.055), "inh")
reg((xt, ybr), (xt, top + 0.02), "act")
reg((xz + wr / 2 + 0.02, yr), (xo - wr / 2 - 0.055, yr), "inh")
ya_bottom = yr - hb / 2

# ----------------------------------------------------------------------------
# Panel b: integrated hepatic network, proliferative controls, extension
# ----------------------------------------------------------------------------
yb_top = ya_bottom - 0.30
ax.text(0.05, yb_top - 0.02, "b", ha="left", va="center", fontsize=11)

ym = yb_top - 0.60; yh = ym - 0.90; yc = yh - 1.05
xbl, xme, xsa = 0.72, 2.14, 4.02
xgs, xgg = 3.47, 4.77
wm = 0.76
BME = box(xbl, ym, "Met (blood)", "bnd", w=1.24)
CME = box(xme, ym, "Met", w=wm)
CSA = box(xsa, ym, "SAM", w=wm)
SAH = box(xsa, yh, "SAH", w=wm)
HCY = box(xme, yh, "Hcy", w=wm)
yq = (ym + yh) / 2
FOL = box(xbl, yh + 0.30, "Folate cycle", "mod", w=1.24)
BAA = box(xbl, yc + 0.30, "Ser, Gly, Cys,\nGlu (blood)", "bnd", w=1.24, h=0.54)
CYS = box(xme, yc, "Cys", w=wm)
GSH = box(xgs, yc, "GSH", w=wm)
GSG = box(xgg, yc, "GSSG", w=wm)
xpo = 6.04
POL = box(xpo, ym, "Polyamine\nmodule (a)", "mod", w=1.30, h=0.56)

flux((xbl, ym), (xme, ym), BME, CME)
flux((xme, ym), (xsa, ym), CME, CSA)
xmm = (xme + xsa) / 2
lab(xmm + 0.16, ym + 0.16, "MAT"); tag(xmm - 0.26, ym + 0.18, "M")
flux((xsa, ym), (xsa, yh), CSA, SAH);   lab(xsa - 0.09, yq - 0.13, "GNMT, DNMT", ha="right")
flux((xsa, yh), (xme, yh), SAH, HCY)
flux((xme, yh), (xme, ym), HCY, CME);   lab(xme + 0.09, yq + 0.13, "remethylation", ha="left")
flux((xbl + 0.62, yh + 0.36), (xme - 0.012, yq + 0.02), sa=1, sb=0)
lab((xbl + 0.62 + xme) / 2 - 0.02, yq + 0.16, "5mTHF", fs=9.0)
flux((xme, yh), (xme, yc), HCY, CYS);   lab(xme + 0.09, (yh + yc) / 2 + 0.06, "transsulfuration", ha="left")
flux((xme, yc), (xgs, yc), CYS, GSH)
flux((xgs + wm / 2, yc + 0.075), (xgg - wm / 2, yc + 0.075), sa=1, sb=1)
flux((xgg - wm / 2, yc - 0.075), (xgs + wm / 2, yc - 0.075), sa=1, sb=1)
xh = (xgs + xgg) / 2; yhp = yc + 0.57
box(xh, yhp, r"H$_2$O$_2$", "bnd", w=0.70, h=0.32)
flux((xh, yhp - 0.16), (xh, yc + 0.09), sa=0, sb=0); tag(xh + 0.53, yhp, "H")
flux((xbl, yc + 0.57), (xbl, yh + 0.12), sa=0, sb=1)
flux((xbl + 0.62, yc + 0.17), (xme, yc), pb=CYS, sa=1)

flux((xsa, ym), (xpo, ym), CSA, POL);  lab((xsa + wm / 2 + xpo - 0.65) / 2, ym - 0.16, "SAMDC")
apex = reg((xsa + 0.12, ym + 0.21), (xpo - 0.42, ym + 0.335), "inh", rad=-0.36)
tag(apex[0], apex[1], "F")

# regulatory extension: Y is repressed by SAM, reinforces itself and sets rho(Y)
xY, yY, rY = 5.30, yh - 0.02, 0.215
cY = np.array([xY, yY])
ax.add_patch(Circle(cY, rY, fc=ORNG_F, ec=ORNG_E, lw=1.2, zorder=3))
ax.text(xY, yY - 0.006, r"$Y$", ha="center", va="center", fontsize=11.5, zorder=4)
a0 = np.array([xsa + wm / 2 + 0.02, ym - 0.16])
u = (cY - a0) / np.hypot(*(cY - a0))
reg(a0, cY - (rY + 0.055) * u, "inh")
# self-reinforcement loop below Y
rl = 0.185
cl = cY + (rY + 0.62 * rl) * np.array([np.cos(np.deg2rad(-78)), np.sin(np.deg2rad(-78))])
ths = np.deg2rad(np.linspace(0, 360, 721))
pts = cl + rl * np.c_[np.cos(ths), np.sin(ths)]
out_ = np.hypot(*(pts - cY).T) > rY + 0.014
i0 = np.where(out_ & ~np.roll(out_, 1))[0][0]            # first point outside the node
pts = np.roll(pts, -i0, axis=0)[: out_.sum()]            # counter-clockwise arc outside the node
tip = pts[-1]; tt = pts[-1] - pts[-6]; tt = tt / np.hypot(*tt)
keep = np.hypot(*(pts - tip).T) > 0.105
ax.plot(pts[keep][:, 0], pts[keep][:, 1], color=ORNG_E, lw=1.2, ls=DASH, zorder=2)
head(tip, tt, "act")
xr = 6.26
box(xr, yY, r"$\rho(Y)$", "reg", w=0.84, h=0.36, fs=11)
reg((xY + rY + 0.02, yY), (xr - 0.42 - 0.02, yY), "act")
ytag = yY - 0.78
reg((xr, yY - 0.18 - 0.02), (xr, ytag + 0.15), "act")
tag(xr - 0.29, ytag, "M"); tag(xr, ytag, "F"); tag(xr + 0.29, ytag, "H")

if len(sys.argv) > 1:
    out = sys.argv[1]
else:
    from pathlib import Path
    out = Path(__file__).resolve().parent.parent / "build" / "article_figures" / "Fig1.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, metadata={"Title": "Fig1; network schematic", "Author": "Francisco R. Villatoro"})
print("saved", out)

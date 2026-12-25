#!/usr/bin/env python3
"""Draw the figures from results/segments. Usage: python3 make_figures.py   (needs numpy, matplotlib)"""
import glob, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "..", "figures")
plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans", "mathtext.fontset": "cm",
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 220})
BLUE, ORANGE, GREY, RED = "#1f5fa8", "#d9730d", "#666666", "#b3261e"
AMAX = 1.0223758   # numerical value of the extremal spin, used for the horizontal axis only
rx = re.compile(r"a=\[([\d.]+),([\d.]+)\] beta in \[([\d.]+),([\d.]+)\] \|W\|>([\d.e+-]+)")
segs = []
for f in sorted(glob.glob(os.path.join(here, "..", "results", "segments", "[0-9][0-9].txt"))):
    segs.append(np.array([[float(v) for v in m.groups()] for m in rx.finditer(open(f).read())]))
segs.sort(key=lambda s: s[:, 0].min())
allp = np.vstack(segs); allp = allp[np.argsort(allp[:, 0])]
assert len(segs) == 24 and len(allp) == 252


def beta(path, ylabel, border):
    fig, ax = plt.subplots(figsize=(8, 4.6))
    def draw(ax, lw):
        for a0, a1, b0, b1, _ in allp:
            ax.fill([a0, a1, a1, a0], [b0, b0, b1, b1], color=BLUE, lw=lw, ec=BLUE)
        ax.axhline(0.5, color=RED, ls="--", lw=1.4)
    draw(ax, 0.8)
    ax.set_xlim(0.22, 1.06); ax.set_ylim(0, 0.56)
    ax.set_xlabel("spin" if "intro" in path else r"spin $a/M$"); ax.set_ylabel(ylabel)
    ax.text(0.235, 0.512, border, color=RED)
    ins = ax.inset_axes([0.13, 0.33, 0.47, 0.46])
    draw(ins, 0.8)
    ins.set_xlim(1.0195, 1.0226); ins.set_ylim(0.40, 0.51)
    ins.axvline(AMAX, color=GREY, ls=":", lw=1.2)
    ins.text(AMAX - 0.00005, 0.408, "extremal spin", ha="right", color=GREY, fontsize=9)
    ins.set_xticks([1.020, 1.021, 1.022]); ins.tick_params(labelsize=9)
    ins.set_title("last part of the interval", fontsize=9.5)
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def wbound():
    fig, ax = plt.subplots(figsize=(8, 4.4))
    for i, s in enumerate(segs):
        ax.plot(AMAX - 0.5 * (s[:, 0] + s[:, 1]), s[:, 4], ls="none", marker="os"[i % 2], ms=4.2,
                color=[BLUE, ORANGE][i % 2], mec="none")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.invert_xaxis()
    ax.set_xlabel(r"distance to the extremal spin, $(a_{\max}-a)/M$")
    ax.set_ylabel(r"certified lower bound of $|W(a)|$")
    ax.axhline(9.92e-8, color=GREY, ls=":", lw=1.2)
    ax.text(0.9, 1.35e-7, r"$9.92\times10^{-8}$", color=GREY)
    fig.tight_layout(); fig.savefig(os.path.join(out, "w_bound.png")); plt.close(fig)


def causal():
    fig, ax = plt.subplots(figsize=(8, 5.6))
    f = lambda x: 0.30 + 0.12 * x * x
    L = lambda p, q, **k: ax.plot([p[0], q[0]], [p[1], q[1]], **k)
    q = (-0.30, 1.21); p = (-0.30, 1.30); xl, xr, x1 = -1.55, 0.92, -1.40
    xs = np.linspace(-1.6, 1.0, 26001)
    sl = xs[np.argmin(abs(q[1] - q[0] + xs - f(xs)))]; sr = xs[np.argmin(abs(q[1] + q[0] - xs - f(xs)))]
    g = np.linspace(sl, sr, 200)
    ax.add_patch(Polygon([q] + list(zip(g, f(g))), color="#cfe0f3", lw=0))
    solid = dict(color="black", lw=1.5); dash = dict(color=GREY, lw=1.2, ls="--")
    L((-1, 0), (0, 1), **solid); L((0, 1), (1, 0), **solid)
    L((-1, 0), (-0.72, -0.28), **dash); L((1, 0), (0.72, -0.28), **dash)
    L((-1, 0), (-2, 1), **dash); L((-2, 1), (-1, 2), **dash)
    L((1, 0), (1.45, 0.45), **dash)
    x0 = (1 - (f(x1) - x1)) / 2                       # end of CH_0: outgoing ray from the end of Sigma_1
    L((-1, 2), (x0, 1 - x0), color=RED, lw=1.6); L((x0, 1 - x0), (0, 1), color=RED, lw=4.2)
    L((x1, f(x1)), (x0, 1 - x0), color=GREY, lw=1.0, ls=":")
    g = np.linspace(xl, xr, 300); ax.plot(g, f(g), color=ORANGE, lw=1.8)
    xc = 1 - f(0.67); g = np.linspace(x1, xc, 300); ax.plot(g, f(g), color=ORANGE, lw=4.4)
    ax.plot(*p, "o", color=RED, ms=6); ax.plot(*q, "o", color=BLUE, ms=5)
    ax.plot(0, 1, "o", mfc="white", mec="black", ms=6)
    ax.add_patch(Polygon([(p[0], p[1] - .17), (p[0] + .085, p[1] - .085), (p[0] - .085, p[1] + .085),
                          (p[0] - .17, p[1])], fill=False, ec=BLUE, lw=1.3))
    T = lambda x, y, s, **k: ax.text(x, y, s, **{"fontsize": 13, "ha": "center", "va": "center", **k})
    T(-0.20, 1.40, r"$p$", color=RED); T(-0.36, 1.10, r"$q$", color=BLUE); T(-0.58, 1.24, r"$U$", color=BLUE)
    T(-0.02, 1.19, r"$\mathcal{CH}_0$", color=RED); T(-0.62, 1.80, r"$\mathcal{CH}_R^+$", color=RED)
    T(-0.80, 0.07, r"$\mathcal{H}_R^+$"); T(0.80, 0.07, r"$\mathcal{H}_c^+$")
    T(-0.05, 0.21, r"$\Sigma_1$ (thick)", color=ORANGE); T(1.05, 0.44, r"$\Sigma_0$", color=ORANGE)
    T(-1.35, 1.15, "interior", fontsize=11, color=GREY); T(0.0, 0.0, "exterior", fontsize=11, color=GREY)
    T(1.02, 0.80, "beyond the\ncosmological horizon", fontsize=11, color=GREY)
    T(0.05, 0.50, "past of $q$", fontsize=11, color=BLUE)
    ax.set_xlim(-2.1, 1.6); ax.set_ylim(-0.32, 2.05); ax.set_aspect("equal"); ax.axis("off")
    fig.tight_layout(pad=0.2); fig.savefig(os.path.join(out, "causal.png")); plt.close(fig)


beta(os.path.join(out, "beta.png"), r"certified range of $\beta(a)$", r"$\beta=1/2$, threshold for $H^1$")
beta(os.path.join(here, "..", "intro", "figures", "beta.png"), "quotient (decay rate / surface gravity)", "border: one half")
wbound(); causal()

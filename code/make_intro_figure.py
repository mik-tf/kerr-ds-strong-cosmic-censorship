"""Draw intro/figures/edge.png: the waves y^0.25 and y^0.75 and the energy in their slopes."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 11, "font.family": "serif", "mathtext.fontset": "cm"})
blue, red = "#1f4e8c", "#b5392b"
fig, (left, right) = plt.subplots(1, 2, figsize=(8.6, 3.5))
y = np.linspace(0, 1, 4001) ** 3
left.plot(y, y ** 0.75, color=blue, lw=2)
left.plot(y, y ** 0.25, color=red, lw=2, ls="--")
left.text(0.52, 0.50, "exponent 0.75", color=blue)
left.text(0.10, 0.90, "exponent 0.25", color=red)
left.set_xlabel("distance to the Cauchy horizon")
left.set_ylabel("height of the wave")
left.set_xlim(0, 1); left.set_ylim(0, 1.03)
d = np.logspace(-5, 0, 400)
for b, c, s in ((0.75, blue, "-"), (0.25, red, "--")):
    # integral from d to 1 of (b*y^(b-1))^2
    right.plot(d, b * b * (1 - d ** (2 * b - 1)) / (2 * b - 1), color=c, lw=2, ls=s)
right.set_xscale("log"); right.set_xlim(1, 1e-5); right.set_ylim(0, 20)
right.text(2e-3, 11.5, "exponent 0.25", color=red, ha="right")
right.text(1.5e-3, 2.0, "exponent 0.75", color=blue, ha="left")
right.set_xlabel("distance to the Cauchy horizon")
right.set_ylabel("energy in the slope")
for ax in (left, right):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(here, "..", "intro", "figures", "edge.png"), dpi=220)

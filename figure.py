"""Show the contact geometry and the reflection signs of the perturbation."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
from signals import point, weight, R

ink = "#152f49"
teal = "#006a63"
rust = "#b04724"
mpl.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.labelcolor": ink,
    }
)
fig, (a, b) = plt.subplots(
    1, 2, figsize=(10.8, 3.75), gridspec_kw={"width_ratios": [1.45, 1]}
)
fig.subplots_adjust(left=0.02, right=0.955, bottom=0.18, top=0.8, wspace=0.18)
a.axis("off")
a.set_aspect("equal")
a.set_title("A   Contact times for a single point", weight="bold", loc="left", pad=13)
a.annotate(
    "",
    xy=(1.28, 0),
    xytext=(-1.23, 0),
    arrowprops=dict(arrowstyle="-|>", lw=1.3, color=ink),
)
a.text(1.26, -0.12, "t", style="italic")
for pos, label in [(-0.8, "entry   u"), (0.8, "exit   v")]:
    side = -np.sign(pos)
    t = np.linspace(-0.08, np.pi / 2, 260)
    a.plot(pos + side * np.cos(t), np.sin(t), color="#68849b", lw=1.4)
    a.plot([pos, 0], [0, 0.6], ls="--", color=teal)
    a.text(pos / 2, 0.21, "1", color=teal)
    a.scatter([pos], [0], color=ink, zorder=3, s=30)
    a.text(pos, -0.14, label, ha="center")
a.scatter([0], [0.6], s=65, c=rust, zorder=4)
a.text(0, 0.96, r"$(x,y)=(0,0.6)$", ha="center")
a.set(xlim=(-1.3, 1.34), ylim=(-0.23, 1.07))
a.text(0.5, -0.17, "Stellar radius = 1", ha="center", transform=a.transAxes)
b.set_title("B   Four paired patches", weight="bold", loc="left", pad=13)
t = np.linspace(0, 2 * np.pi, 4001)
u, v = point(t)
w = weight(u, v)
b.set_aspect("equal")
b.plot(u, v, color="#6b8295", lw=1.25)
b.axhline(0.8, ls=":", color="#c4cfd8")
b.axvline(-0.8, ls=":", color="#c4cfd8")
# Show the unmodulated support envelopes with reflection signs
shift = np.sign(np.sin(2 * t)) * np.maximum(-np.cos(4 * t), 0) ** 6 / w
for sign, col in [(1, teal), (-1, rust)]:
    r = R + 0.006 * shift
    x, y = point(t, r)
    for i in range(4):
        region = (
            (t > (i * np.pi / 2 + np.pi / 8))
            & (t < (i * np.pi / 2 + 3 * np.pi / 8))
            & (sign * shift > 0)
        )
        if not np.any(region):
            continue
        b.fill(
            np.r_[u[region], x[region][::-1]],
            np.r_[v[region], y[region][::-1]],
            color=col,
            alpha=0.72,
        )
        b.plot(x[region], y[region], color=col, lw=1.4)
        ang = (2 * i + 1) * np.pi / 4
        b.text(
            -0.8 + 0.039 * np.cos(ang),
            0.8 + 0.039 * np.sin(ang),
            "+" if sign > 0 else "−",
            color=col,
            weight="bold",
            ha="center",
            va="center",
        )
b.set(
    xlim=(-0.833, -0.767),
    ylim=(0.767, 0.833),
    xticks=[-0.825, -0.8, -0.775],
    yticks=[0.775, 0.8, 0.825],
    xlabel="Entry time  u",
    ylabel="Exit time  v",
)
b.spines[["top", "right"]].set_visible(False)
fig.savefig(Path(__file__).with_name("contacts.png"), dpi=215, facecolor="white")

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import colors
from sage.all import Polyhedron, QQ, latex


PLOT_PATH = Path(__file__).resolve().parent.parent / "figures"
PLOT_PATH.mkdir(exist_ok=True)
FIGURE_PATH = PLOT_PATH / "RSlices.png"
print(f"Writing plot to {FIGURE_PATH} ...")


W = (QQ(0), QQ(1) / 3, QQ(2) / 3, QQ(1))

A = (
    (1, 1, 1),
    (0, 1, 1),
    (1, 0, 1),
    (1, 1, 0),
    (-1, 0, 1),
    (-1, 1, 0),
)


def R(u, v, w):
    return 2 - u**2 - v**2 - w**2 + u * v * w


def boundary(P):
    """Cyclically order a polygon's vertices for Matplotlib."""
    points = np.array(P.vertices_list(), dtype=float)
    centered = points - points.mean(axis=0)
    angles = np.arctan2(centered[:, 1], centered[:, 0])
    points = points[np.argsort(angles)]
    return np.vstack((points, points[0]))


D = Polyhedron(
    ieqs=(
        (1, 1, 0, 0),
        (1, -1, 0, 0),
        (0, 0, 1, 0),
        (1, 0, -1, 0),
        (0, 0, 0, 1),
        (1, 0, 0, -1),
        (2, 1, -1, -1),
    ),
    base_ring=QQ,
)

assert D.dim() == 3 and D.n_vertices() == 8
assert all(D.contains(a) for a in A)
assert all(R(*a) == 0 for a in A)

u = np.linspace(-1, 1, 401)
v = np.linspace(0, 1, 241)
U, V = np.meshgrid(u, v)
normalization = colors.Normalize(0, 2)
color_map = colors.LinearSegmentedColormap.from_list(
    "near_perfect_blue",
    ("#FCFDFE", "#E5F1F7", "#A8D2E8", "#3E8FC3"),
)

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 11.5,
        "text.usetex": True,
    }
)
figure, axes = plt.subplots(2, 2, figsize=(8.4, 4.4), sharex=True, sharey=True)

for axis, w in zip(axes.flat, W):
    values = np.ma.masked_where(V + float(w) - U > 2 + 1e-12, R(U, V, float(w)))
    axis.contourf(
        U,
        V,
        values,
        levels=np.linspace(0, 2, 13),
        cmap=color_map,
        norm=normalization,
    )
    axis.contour(
        U,
        V,
        values,
        levels=(0.5, 1, 1.5),
        colors="#245B82",
        linewidths=0.5,
        alpha=0.4,
    )

    D_w = Polyhedron(
        ieqs=(
            (1, 1, 0),
            (1, -1, 0),
            (0, 0, 1),
            (1, 0, -1),
            (2 - w, 1, -1),
        ),
        base_ring=QQ,
    )
    points = boundary(D_w)
    axis.plot(points[:, 0], points[:, 1], color="#2A6F9B", linewidth=1.1)

    for i, a in enumerate(A, 1):
        if a[2] != w:
            continue
        dx = -0.035 if a[0] == 1 else 0.035
        dy = -0.055 if a[1] == 1 else 0.045
        axis.scatter(
            a[0],
            a[1],
            s=29,
            color="#C62828",
            edgecolor="white",
            linewidth=0.6,
            zorder=7,
        )
        axis.text(
            a[0] + dx,
            a[1] + dy,
            rf"$a_{{{i}}}$",
            color="#A21717",
            fontsize=9.5,
            fontweight="semibold",
            ha="right" if a[0] == 1 else "left",
            va="center",
            zorder=8,
        )

    axis.set_title(rf"$w={latex(w)}$", fontsize=10.5, pad=4)
    axis.set(xlim=(-1.04, 1.04), ylim=(-0.025, 1.025), aspect="equal")
    axis.set_xticks((-1, 0, 1))
    axis.set_yticks((0, 1))
    axis.tick_params(axis="both", labelsize=8, width=0.8, length=3)
    for spine in axis.spines.values():
        spine.set_color("0.32")
        spine.set_linewidth(0.7)

for axis in axes[:, 0]:
    axis.set_ylabel(r"$v$")
for axis in axes[-1, :]:
    axis.set_xlabel(r"$u$")

colorbar_axis = figure.add_axes((0.902, 0.135, 0.014, 0.78))
colorbar = figure.colorbar(
    matplotlib.cm.ScalarMappable(norm=normalization, cmap=color_map),
    cax=colorbar_axis,
    ticks=(0, 0.5, 1, 1.5, 2),
)
colorbar.set_label(r"$R(u,v,w)$", labelpad=6, fontsize=10.5)
colorbar.ax.tick_params(labelsize=8, width=0.8, length=3)
colorbar.outline.set_linewidth(0.75)

figure.subplots_adjust(
    left=0.07,
    right=0.875,
    bottom=0.11,
    top=0.95,
    wspace=0.09,
    hspace=0.11,
)
figure.savefig(FIGURE_PATH, dpi=360, facecolor="white")
plt.close(figure)

print("Done!")

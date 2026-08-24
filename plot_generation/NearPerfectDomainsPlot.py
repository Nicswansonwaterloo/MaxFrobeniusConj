from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
from sage.all import Polyhedron, QQ


PLOT_PATH = Path(__file__).resolve().parent.parent / "figures"
PLOT_PATH.mkdir(exist_ok=True)
FIGURE_PATH = PLOT_PATH / "EisensteinNormalizedDomain.png"
print(f"Writing plot to {FIGURE_PATH} ...")


epsilon = QQ(3) / 50

A = (
    (1, 1, 1),
    (0, 1, 1),
    (1, 0, 1),
    (1, 1, 0),
    (-1, 0, 1),
    (-1, 1, 0),
)


def domain(epsilon=0):
    return Polyhedron(
        ieqs=(
            (1 + epsilon, 1, 0, 0),
            (1 + epsilon, -1, 0, 0),
            (0, 0, 1, 0),
            (1, 0, -1, 0),
            (0, 0, 0, 1),
            (1, 0, 0, -1),
            (2 + epsilon, 1, -1, -1),
        ),
        base_ring=QQ,
    )


def facet_polygons(P):
    """Cyclically order each facet's vertices for Matplotlib."""
    polygons = []
    for facet in P.facets():
        points = np.array([vertex.vector() for vertex in facet.vertices()], dtype=float)
        center = points.mean(axis=0)
        centered = points - center
        _, _, basis = np.linalg.svd(centered)
        angles = np.arctan2(centered @ basis[1], centered @ basis[0])
        polygons.append(points[np.argsort(angles)])
    return polygons


def edges(P):
    return [
        [list(map(float, vertex.vector())) for vertex in edge.vertices()]
        for edge in P.faces(1)
    ]


D = domain()
D_epsilon = domain(epsilon)

assert D.dim() == D_epsilon.dim() == 3
assert D.n_vertices() == D_epsilon.n_vertices() == 8
assert all(D.contains(a) for a in A)
assert all(D_epsilon.contains(a) for a in A)

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 12,
        "text.usetex": True,
    }
)
figure = plt.figure(figsize=(8.4, 5.7))
axis = figure.add_subplot(111, projection="3d", computed_zorder=False)

# The dashed wireframe makes the small displacement from D visible at print size.
axis.add_collection3d(
    Line3DCollection(
        edges(D_epsilon),
        colors="#174D74",
        linewidths=1.1,
        linestyles=(0, (3, 2)),
        alpha=0.78,
        zorder=2,
    )
)
axis.add_collection3d(
    Poly3DCollection(
        facet_polygons(D),
        facecolors="#78B7DB",
        edgecolors="none",
        alpha=0.17,
        zorder=3,
    )
)
axis.add_collection3d(
    Line3DCollection(
        edges(D), colors="#2A6F9B", linewidths=1.05, alpha=0.9, zorder=4
    )
)

# This is the facet of D cut out by v+w-u=2.
axis.add_collection3d(
    Poly3DCollection(
        [[(-1, 1, 0), (-1, 0, 1), (0, 1, 1)]],
        facecolors="#3E8FC3",
        edgecolors="#174D74",
        linewidths=1.75,
        alpha=0.32,
        zorder=5,
    )
)

points = np.array(A)
axis.scatter(
    *points.T,
    s=38,
    color="#C62828",
    edgecolor="white",
    linewidth=0.6,
    depthshade=False,
    zorder=8,
)

offsets = (
    (0.035, 0.025, 0.035),
    (-0.14, 0.025, 0.035),
    (-0.06, -0.04, -0.04),
    (0.05, 0.025, -0.065),
    (-0.12, -0.035, 0.035),
    (-0.10, 0.02, 0.06),
)
for i, (point, offset) in enumerate(zip(A, offsets), 1):
    axis.text(
        *(x + dx for x, dx in zip(point, offset)),
        rf"$a_{{{i}}}$",
        color="#A71919",
        fontsize=9.5,
        fontweight="semibold",
        zorder=10,
    )

axis.set_xlabel(r"$u$", labelpad=5)
# Projected 3D labels move between Matplotlib versions, so place these in 2D.
figure.text(0.82, 0.075, r"$v$", fontsize=12, ha="center", va="center")
figure.text(0.955, 0.55, r"$w$", fontsize=12, ha="left", va="center")
axis.set(xlim=(-1.14, 1.14), ylim=(-0.055, 1.08), zlim=(-0.055, 1.08))
axis.set_xticks((-1, 0, 1))
axis.set_yticks((0, 1))
axis.set_zticks((0, 1))
axis.tick_params(axis="both", which="major", labelsize=8, pad=0)
axis.set_box_aspect((2.28, 1.14, 1.14))
axis.view_init(elev=25, azim=-53)
axis.grid(False)

for pane in (axis.xaxis.pane, axis.yaxis.pane, axis.zaxis.pane):
    pane.set_visible(False)

axis.set_position((-0.04, -0.06, 1.08, 1.30))
figure.savefig(FIGURE_PATH, dpi=360, facecolor="white")
plt.close(figure)

print(f"Done!")

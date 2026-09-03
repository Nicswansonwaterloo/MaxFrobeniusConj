from math import floor
from pathlib import Path
from sys import argv, path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from sage.all import ZZ, polygen


COMPUTATIONS_PATH = Path(__file__).resolve().parent.parent
path.insert(0, str(COMPUTATIONS_PATH))
from FixedDeficitCubics import enumerate_cubics, filter_BH


PLOT_PATH = COMPUTATIONS_PATH / "figures"
PLOT_PATH.mkdir(exist_ok=True)

COLORS = (
    "#173F5F",
    "#205A78",
    "#28758A",
    "#2F8F88",
    "#3AA375",
    "#62B66A",
)
SAMPLES = 240
MAX_CURVES_PER_CLASS = 72
m = polygen(ZZ, "m")


def normalized_height(coefficients, x):
    c2, c1, c0 = coefficients
    return c2 + c1 / x + c0 / x**2


def curve_extrema(coefficients, n_min, n_max):
    c2, c1, c0 = coefficients
    points = [n_min, n_max]
    if c1 and n_min < -2 * c0 / c1 < n_max:
        points.append(-2 * c0 / c1)
    return [normalized_height(coefficients, x) for x in points]


def plotting_range(coefficients):
    def fits(n_min):
        # Extreme families enter through the frame instead of forcing the plot
        # so far to the right that every visible curve is nearly horizontal.
        values = np.array([
            value
            for triple in coefficients
            for value in curve_extrema(triple, n_min, 4 * n_min)
        ], dtype=float)
        return np.quantile(values, 0.08) >= 0 and np.quantile(values, 0.92) <= 6.7

    critical_points = [
        -2 * c0 / c1
        for _, c1, c0 in coefficients
        if c1 and -2 * c0 / c1 > 0
    ]
    monotone_start = max(6, floor(max(critical_points, default=0)) + 1)
    for n_min in range(6, monotone_start + 1):
        if fits(n_min):
            return n_min, 4 * n_min

    lower, upper = monotone_start, 2 * monotone_start
    while not fits(upper):
        lower, upper = upper, 2 * upper
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if fits(middle):
            upper = middle
        else:
            lower = middle
    return upper, 4 * upper


def representative_triples(triples):
    """Sample each limiting-height band evenly and deterministically."""
    representatives = []
    for c2 in range(1, 7):
        band = sorted(triple for triple in triples if triple[0] == c2)
        count = min(len(band), MAX_CURVES_PER_CLASS // 6)
        if count == len(band):
            representatives.extend(band)
        elif count:
            indices = np.linspace(0, len(band) - 1, count, dtype=int)
            representatives.extend(band[i] for i in indices)
    return representatives


D = ZZ(argv[1]) if len(argv) > 1 else ZZ(1)
assert D >= 0
deficit_colors = {
    d: COLORS[d] if d < len(COLORS) else plt.get_cmap("tab20")(d % 20)
    for d in range(D + 1)
}

families = []
orbit_count = 0
for d in range(D + 1):
    cubics = enumerate_cubics(d)
    BH = filter_BH(cubics)
    orbit_count += sum(map(len, cubics.values()))
    for P in cubics:
        ambient = P(m - d)
        triple = tuple(ambient[i] for i in (2, 1, 0))
        assert 1 <= triple[0] <= 6
        families.append((d, triple, P in BH))
    assert {triple[0] for deficit, triple, _ in families if deficit == d} == set(range(1, 7))
    print(f"d = {d}: {len(cubics)} distinct cubics; {len(BH)} Bateman--Horn")

n_min, n_max = plotting_range([
    triple for _, triple, is_BH in families if is_BH
])
FIGURE_PATH = PLOT_PATH / f"cubic_families_D_{D}.png"
print(f"Writing plot to {FIGURE_PATH} ...")

sample = np.linspace(n_min, n_max, SAMPLES)
width = 6 * sample**2 + 6 * sample + 2
curves = {}

for d in range(D + 1):
    triples = representative_triples([
        triple
        for deficit, triple, is_BH in families
        if deficit == d and is_BH
    ])
    curves[d] = []
    for c2, c1, c0 in triples:
        height = c2 + float(c1) / sample + float(c0) / sample**2
        phase = sample + height * sample**2 / width
        curves[d].append(np.column_stack((phase, height)))

plt.rcParams.update(
    {
        "font.family": "serif",
        # Slightly oversize source text so it matches the 11 pt manuscript
        # after the tightly cropped raster is fitted to the text block.
        "font.size": 12.5,
        "text.usetex": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
    }
)
figure, axis = plt.subplots(figsize=(6.55, 3.45))
for d in reversed(range(D + 1)):
    axis.add_collection(
        LineCollection(
            curves[d],
            colors=deficit_colors[d],
            alpha=0.72,
            linewidths=0.78,
            zorder=2,
        )
    )

legend = [
    Line2D([0], [0], color=deficit_colors[d], lw=1.8, label=rf"$d={d}$")
    for d in range(D + 1)
]
axis.legend(
    handles=legend,
    loc="upper right",
    frameon=False,
    ncol=D + 1,
    fontsize=12.5,
    handlelength=1.4,
    columnspacing=0.7,
    borderaxespad=0.45,
)
cubic_count = len({triple for _, triple, _ in families})
BH_count = len({triple for _, triple, is_BH in families if is_BH})
axis.set(xlim=(n_min, n_max + 1), ylim=(0, 6.85))
axis.tick_params(length=3.5, pad=3)
axis.grid(color="#AEB4B9", alpha=0.22, linewidth=0.55)

figure.tight_layout(pad=0.45)
figure.savefig(FIGURE_PATH, dpi=450, facecolor="white", bbox_inches="tight")
plt.close(figure)

print(f"0 <= d <= {D}; m in [{n_min}, {n_max}]")
print(f"S_4-orbits = {orbit_count}")
print(f"cubic instances = {len(families)}")
print(f"distinct ambient cubics = {cubic_count}")
print(f"Bateman--Horn cubics = {BH_count}")
print("Done!")

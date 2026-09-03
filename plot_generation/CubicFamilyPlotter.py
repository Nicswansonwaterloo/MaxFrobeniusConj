from math import floor
from pathlib import Path
from sys import argv, path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from sage.all import ZZ, polygen


COMPUTATIONS_PATH = Path(__file__).resolve().parent.parent
path.insert(0, str(COMPUTATIONS_PATH))
from FixedDeficitCubics import (
    certifies_no_prime_values_from,
    enumerate_cubics,
    enumerate_large_weight,
    filter_BH,
)


PLOT_PATH = COMPUTATIONS_PATH / "figures"
PLOT_PATH.mkdir(exist_ok=True)

BH_COLOR = "#0072B2"
PRIME_COLOR = "#E69F00"
GRAY_COLOR = "#A1A7AD"
EXCEPTIONAL_COLOR = "#A14B3F"
SAMPLES = 320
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
        values = [
            value
            for triple in coefficients
            for value in curve_extrema(triple, n_min, 8 * n_min)
        ]
        return min(values) >= 0 and max(values) <= 6.7

    critical_points = [
        -2 * c0 / c1
        for _, c1, c0 in coefficients
        if c1 and -2 * c0 / c1 > 0
    ]
    monotone_start = max(6, floor(max(critical_points, default=0)) + 1)
    for n_min in range(6, monotone_start + 1):
        if fits(n_min):
            return n_min, 8 * n_min

    lower, upper = monotone_start, 2 * monotone_start
    while not fits(upper):
        lower, upper = upper, 2 * upper
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if fits(middle):
            upper = middle
        else:
            lower = middle
    return upper, 8 * upper


d = ZZ(argv[1]) if len(argv) > 1 else ZZ(0)
assert d >= 0

cubics = enumerate_cubics(d)
BH = filter_BH(cubics)
if d == 0:
    assert all(
        certifies_no_prime_values_from(P, 27)
        for P in set(cubics) - set(BH)
    )

# The manuscript writes n for the minimum and m=n+d for the ambient interval.
ambient_cubics = {P(m - d): representatives for P, representatives in cubics.items()}
ambient_BH = {P(m - d) for P in BH}
coefficients = {
    P: tuple(P[i] for i in (2, 1, 0))
    for P in ambient_cubics
}
assert all(1 <= triple[0] <= 6 for triple in coefficients.values())

n_min, n_max = plotting_range(list(coefficients.values()))
FIGURE_PATH = PLOT_PATH / f"cubic_families_d_{d}.png"
print(f"Writing plot to {FIGURE_PATH} ...")

sample = np.linspace(n_min, n_max, SAMPLES)
width = 6 * sample**2 + 6 * sample + 2
gray_curves = []
BH_curves = []
prime_points = {color: [] for color in (PRIME_COLOR, "#71777D")}
cubic_prime_pairs = set()

for P, triple in coefficients.items():
    c2, c1, c0 = map(float, triple)
    height = c2 + c1 / sample + c0 / sample**2
    phase = sample + height * sample**2 / width
    curve = np.column_stack((phase, height))
    if P in ambient_BH:
        BH_curves.append(curve)
        point_color = PRIME_COLOR
    else:
        gray_curves.append(curve)
        point_color = "#666D75"

    for integer in range(n_min, n_max + 1):
        p = ZZ(P(integer))
        if 2 * integer**3 <= p < 2 * (integer + 1) ** 3 and p.is_prime():
            cubic_prime_pairs.add((p, integer))
            height = float(normalized_height(triple, integer))
            phase = integer + height * integer**2 / (6 * integer**2 + 6 * integer + 2)
            prime_points[point_color].append((phase, height))

exceptional_points = []
if d <= 1:
    large_weight_pairs = enumerate_large_weight(d, n_min - d, n_max - d)
    for p, minimum in large_weight_pairs:
        integer = minimum + d
        if (p, integer) in cubic_prime_pairs:
            continue
        height = float((p - 2 * integer**3) / integer**2)
        phase = integer + (p - 2 * integer**3) / (6 * integer**2 + 6 * integer + 2)
        exceptional_points.append((phase, height))

scale = float(d + 1)
gray_alpha = 0.48 / scale**2.2
BH_alpha = 0.92 / scale**1.6
gray_thickness = 0.55 / scale**0.30
BH_thickness = 1.65 / scale**0.45
point_size = (3.90 / scale**0.12) ** 2
point_alpha = 0.94 / scale**0.30

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.5,
        "text.usetex": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.7,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
    }
)
figure, axis = plt.subplots(figsize=(6.55, 3.72))
axis.add_collection(
    LineCollection(
        gray_curves,
        colors=GRAY_COLOR,
        alpha=gray_alpha,
        linewidths=gray_thickness,
        zorder=1,
    )
)
axis.add_collection(
    LineCollection(
        BH_curves,
        colors=BH_COLOR,
        alpha=BH_alpha,
        linewidths=BH_thickness,
        zorder=2,
    )
)
for color, points in prime_points.items():
    if points:
        axis.scatter(
            *zip(*points),
            color=color,
            alpha=point_alpha,
            s=point_size,
            edgecolor="white",
            linewidth=0.35,
            zorder=4,
        )
if exceptional_points:
    axis.scatter(
        *zip(*exceptional_points),
        color=EXCEPTIONAL_COLOR,
        s=20,
        edgecolor="white",
        linewidth=0.40,
        zorder=5,
    )

orbit_count = sum(map(len, cubics.values()))
if d > 0:
    axis.set_title(
        rf"$d={d}:\quad (P_\lambda(m-d)-2m^3)/m^2$",
        pad=7,
        fontsize=10.5,
    )
axis.text(
    0.984,
    0.028,
    rf"{orbit_count} $S_4$-orbits; {len(cubics)} distinct cubics; "
    rf"{len(BH)} Bateman--Horn cubics",
    transform=axis.transAxes,
    horizontalalignment="right",
    color="#262626",
    fontsize=8.8,
)
axis.set(xlim=(n_min, n_max + 1), ylim=(0, 6.85))
axis.tick_params(length=3.5, pad=3)
axis.grid(color="#AEB4B9", alpha=0.22, linewidth=0.55)

figure.tight_layout(pad=0.45)
figure.savefig(FIGURE_PATH, dpi=450, facecolor="white", bbox_inches="tight")
plt.close(figure)

prime_count = sum(map(len, prime_points.values()))
print(f"d = {d}; m in [{n_min}, {n_max}]")
print(f"S_4-orbits in Lambda_d = {orbit_count}")
print(f"distinct cubics = {len(cubics)}")
print(f"Bateman-Horn cubics = {len(BH)}")
print(f"prime values plotted = {prime_count}")
print(f"exceptional large-weight pairs = {len(exceptional_points)}")
print("Done!")

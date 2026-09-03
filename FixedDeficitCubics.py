from collections import defaultdict
from sys import argv

from sage.all import (
    IntegerVectors,
    Permutations,
    QuadraticForm,
    ZZ,
    gcd,
    polygen,
)

n = polygen(ZZ, "n")

edges = ((1, 4), (2, 4), (3, 4), (1, 2), (1, 3), (2, 3))
edge_index = {edge: i for i, edge in enumerate(edges)}
edge_actions = []
# S_4 acts here through its permutations of the six tetrahedron edges.
for sigma in Permutations(4):
    action = [0] * 6
    for i, (u, v) in enumerate(edges):
        image = tuple(sorted((sigma(u), sigma(v))))
        action[edge_index[image]] = i
    edge_actions.append(tuple(action))


def cubic(lam):
    """Return the discriminant cubic P_lam for a tuple beginning with zero."""
    _, a, b, l4, l5, l6 = lam
    r, s, t = l6 - a - b, l5 - b, l4 - a
    wt = sum(lam)
    C1 = (
        r * s + r * t + s * t - r**2 - s**2 - t**2
        + 2 * b * t + 2 * a * s + 4 * a * b
    )
    C0 = -r * s * t - b * t**2 - a * s**2
    return 2 * n**3 + wt * n**2 + C1 * n + C0


WISDE_LAMBDAS = (
    (0, 0, 1, 2, 0, 1),
    (0, 0, 1, 1, 1, 2),
    (0, 1, 1, 0, 3, 0),
    (0, 0, 1, 2, 1, 2),
    (0, 0, 2, 3, 0, 1),
    (0, 1, 1, 0, 1, 3),
    (0, 1, 1, 0, 2, 2),
    (0, 1, 1, 0, 4, 0),
    (0, 1, 2, 0, 0, 3),
)
WISDE_CUBICS = (
    2 * n**3 + 4 * n**2 - 3 * n - 4,
    2 * n**3 + 5 * n**2 + n - 1,
    2 * n**3 + 5 * n**2 - 7 * n - 9,
    2 * n**3 + 6 * n**2 + n - 4,
    2 * n**3 + 6 * n**2 - 9 * n - 24,
    2 * n**3 + 6 * n**2 - n - 1,
    2 * n**3 + 6 * n**2 + n - 2,
    2 * n**3 + 6 * n**2 - 13 * n - 16,
    2 * n**3 + 6 * n**2 - 3 * n - 6,
)
assert tuple(map(cubic, WISDE_LAMBDAS)) == WISDE_CUBICS


def enumerate_cubics(d):
    """Return the distinct cubics from Lambda_d/S_4 and their representatives."""
    d = ZZ(d)
    assert d >= 0

    representatives = set()
    for wt in range(6 * d + 1, 6 * d + 7):
        for lam in IntegerVectors(wt, 6):
            if 0 not in lam:
                continue
            orbit = (tuple(lam[i] for i in action) for action in edge_actions)
            representatives.add(min(orbit))

    cubics = defaultdict(list)
    for lam in sorted(representatives, key=lambda x: (sum(x), x)):
        assert lam[0] == 0
        cubics[cubic(lam)].append(lam)
    return {
        P: tuple(representatives)
        for P, representatives in sorted(
            cubics.items(), key=lambda item: (item[0][2], item[0][1], item[0][0])
        )
    }


def fixed_divisor(P):
    """Return the fixed divisor of an integer polynomial."""
    return abs(gcd(P(i) for i in range(P.degree() + 1)))


def classify_cubics(cubics):
    """Split cubics by the two elementary Bateman--Horn obstructions."""
    fixed, reducible, viable = {}, {}, {}
    for P, representatives in cubics.items():
        if fixed_divisor(P) > 1:
            fixed[P] = representatives
        elif not P.is_irreducible():
            reducible[P] = representatives
        else:
            viable[P] = representatives
    return fixed, reducible, viable


def filter_BH(cubics):
    """Retain the irreducible cubics having no nontrivial fixed divisor."""
    return classify_cubics(cubics)[2]


def certifies_no_prime_values_from(P, start):
    """Certify the elementary obstruction to prime values for n >= start."""
    start = ZZ(start)
    shifted = P(n + start)
    if fixed_divisor(P) > 1:
        return all(c >= 0 for c in shifted) and P(start) > fixed_divisor(P)
    if P.is_irreducible():
        return False
    return all(
        factor(start) > 1 and all(c >= 0 for c in factor(n + start))
        for factor, _ in P.factor()
    )


def negative_interval(A, B, C):
    """Return the integer interval on which A*n^2+B*n+C is negative."""
    D = ZZ(B**2 - 4 * A * C)
    if D <= 0:
        return None
    root = D.isqrt()
    left = (-B - root) // (2 * A) - 2
    right = (-B + root) // (2 * A) + 2
    while left <= right and A * left**2 + B * left + C >= 0:
        left += 1
    while left <= right and A * right**2 + B * right + C >= 0:
        right -= 1
    return (left, right) if left <= right else None


def enumerate_large_weight(d, n_min=None, n_max=None, diagnostics=False):
    """Find prime forms in the interval whose lambda weight exceeds 6(d+1)."""
    d = ZZ(d)
    assert d >= 0
    e = d + 1
    n_min = ZZ(25 * e**2 if n_min is None else n_min)
    n_max = None if n_max is None else ZZ(n_max)

    diagonal_pairs = (
        (a0, b0) for a0 in range(3 * e // 2 + 1) for b0 in range(a0, 3 * e - a0 + 1)
    )
    radius = 51 * e - 1
    perturbations = set()
    raw_tuple_count = 0

    for a0, b0 in diagonal_pairs:
        for k1 in range(-radius, radius + 1):
            for k2 in range(-radius + abs(k1), radius - abs(k1) + 1):
                remaining = radius - abs(k1) - abs(k2)
                for k3 in range(-remaining, remaining + 1):
                    # The six rows of the change-of-chart table in Appendix 1.
                    charts = (
                        (a0, b0, -k1, -k2, -k3),
                        (b0 - k2, a0, k1 - k3, -k3, k2),
                        (a0 + b0 - k1, a0, -2 * a0 + k1, -k3, -k3 + k2),
                        (a0 + b0 - k1, b0, -2 * b0 + k1, -k2, k3 - k2),
                        (a0 + b0 + k1, a0, -2 * a0 - k1, -k3, -k3 - k2),
                        (b0, a0 + b0 + k1, -2 * b0 - k1, -k3 - k2, -k2),
                    )
                    raw_tuple_count += len(charts)
                    for a, b, r, s, t in charts:
                        if a > b:
                            a, b, s, t = b, a, t, s
                        lam = (0, a, b, a + t, b + s, a + b + r)
                        if min(lam) >= 0:
                            perturbations.add((a, b, r, s, t))

    sources = defaultdict(set)
    range_count = 0
    weak_candidate_count = 0
    candidate_count = 0
    for a, b, r, s, t in perturbations:
        lam = (0, a, b, a + t, b + s, a + b + r)
        wt = 3 * a + 3 * b + r + s + t
        if wt <= 6 * e:
            continue

        P = cubic(lam)
        C1, C0 = P[1], P[0]
        possible = negative_interval(wt - 6 * e, C1 - 6 * e**2, C0 - 2 * e**3)
        if possible is None:
            continue
        first, last = max(n_min, possible[0]), possible[1]
        if n_max is not None:
            last = min(last, n_max)
        if first <= last:
            range_count += 1

        for m in range(first, last + 1):
            p = ZZ(P(m))
            lower = 2 * (m + d) ** 3
            if not lower <= p < 2 * (m + e) ** 3:
                continue
            weak_candidate_count += 1
            if p == lower:
                assert not p.is_prime()
                continue
            candidate_count += 1
            if not p.is_prime():
                continue
            Q = QuadraticForm(ZZ, 3, [m, m - t, m - s, m + a, m - r, m + b])
            if not Q.is_positive_definite():
                continue
            short = Q.short_vector_list_up_to_length(m)
            if sum(map(len, short)) == 1:
                assert Q.det() // 2 == p
                sources[(p, ZZ(m))].add(lam)

    result = {
        pair: tuple(sorted(representatives))
        for pair, representatives in sorted(sources.items())
    }
    if not diagnostics:
        return result
    counts = {
        "raw tuples": raw_tuple_count,
        "possible perturbations": len(perturbations),
        "nonempty ranges": range_count,
        "weak-interval (Q, n) pairs": weak_candidate_count,
        "strict-interval (Q, n) pairs": candidate_count,
        "retained forms": sum(map(len, sources.values())),
        "distinct (p, n) pairs": len(result),
    }
    return result, counts


if __name__ == "__main__":
    d = ZZ(argv[1]) if len(argv) > 1 else ZZ(0)
    cubics = enumerate_cubics(d)
    fixed, reducible, BH = classify_cubics(cubics)

    if d == 0:
        assert (len(fixed), len(reducible), len(BH)) == (37, 23, 9)
        assert set(BH) == set(WISDE_CUBICS)
        assert all(
            certifies_no_prime_values_from(P, 27)
            for P in set(fixed) | set(reducible)
        )

    print("d =", d)
    print("S_4-orbits in Lambda_d =", sum(map(len, cubics.values())))
    print("distinct cubics =", len(cubics))
    print("cubics with nontrivial fixed divisor =", len(fixed))
    print("remaining reducible cubics =", len(reducible))
    print("Bateman-Horn cubics =", len(BH))
    for P, representatives in BH.items():
        print(P, representatives)

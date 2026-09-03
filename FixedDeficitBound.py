from collections import defaultdict
from sys import argv

from sage.all import QuadraticForm, ZZ

from FixedDeficitCubics import WISDE_CUBICS, enumerate_cubics, enumerate_large_weight


def prime_cubic_values(cubics, d, n):
    """Return the prime values from Lambda_d lying in the target interval."""
    lower = 2 * (n + d) ** 3
    upper = 2 * (n + d + 1) ** 3
    return {
        p
        for P in cubics
        if lower < (p := ZZ(P(n))) < upper and p.is_prime()
    }


def enumerate_reduced_forms(d, diagnostics=False):
    """Enumerate prime discriminants below the near-perfect-form threshold."""
    d = ZZ(d)
    assert d >= 0
    e = d + 1
    sources = defaultdict(set)
    candidate_count = 0

    for a in range(1, 25 * e**2):
        lower = 2 * (a + d) ** 3
        upper = 2 * (a + e) ** 3

        # For a reduced form, abc <= disc(Q)/2 < (a+e)^3.
        b = a
        while a * b**2 < (a + e) ** 3:
            # The equality-case conditions only choose a unique reduced
            # representative.  Omitting them can create duplicates, which
            # are harmless because we retain sets and verify the minimum.
            for r in range(-b, b + 1):
                for s in range(a + 1):
                    for t in range(a + 1):
                        if s + t - r > a + b:
                            continue

                        # disc(aX^2+bY^2+cZ^2+rYZ+sXZ+tXY)
                        # is affine in c.
                        slope = 4 * a * b - t**2
                        assert slope > 0
                        offset = r * s * t - a * r**2 - b * s**2
                        first = max(b, (lower - offset) // slope + 1)
                        last = (upper - 1 - offset) // slope

                        for c in range(first, last + 1):
                            p = ZZ(slope * c + offset)
                            assert lower < p < upper
                            candidate_count += 1
                            if not p.is_prime():
                                continue
                            Q = QuadraticForm(ZZ, 3, [a, t, s, b, r, c])
                            assert Q.is_positive_definite() and Q.det() // 2 == p
                            if sum(map(len, Q.short_vector_list_up_to_length(a))) == 1:
                                sources[(p, ZZ(a))].add((a, b, c, r, s, t))
            b += 1

    result = {
        pair: tuple(sorted(forms))
        for pair, forms in sorted(sources.items())
    }
    if not diagnostics:
        return result
    counts = {
        "prime-test candidates": candidate_count,
        "retained forms": sum(map(len, sources.values())),
        "distinct (p, n) pairs": len(result),
    }
    return result, counts


def compute_N_d(d, diagnostics=False):
    """Compute the least fixed-deficit cutoff N_d from the appendix."""
    d = ZZ(d)
    assert d >= 0
    e = d + 1
    cubics = enumerate_cubics(d)

    small_pairs, small_counts = enumerate_reduced_forms(d, diagnostics=True)
    small_by_n = defaultdict(set)
    for p, n in small_pairs:
        small_by_n[n].add(p)

    exceptional = {}
    for n in range(1, 25 * e**2):
        form_values = small_by_n[ZZ(n)]
        cubic_values = prime_cubic_values(cubics, d, ZZ(n))
        if form_values != cubic_values:
            exceptional[ZZ(n)] = {
                "forms only": tuple(sorted(form_values - cubic_values)),
                "cubics only": tuple(sorted(cubic_values - form_values)),
            }

    large_pairs, large_counts = enumerate_large_weight(d, diagnostics=True)
    for p, n in large_pairs:
        if p not in prime_cubic_values(cubics, d, n):
            data = exceptional.setdefault(
                n, {"forms only": (), "cubics only": ()}
            )
            data["forms only"] = tuple(sorted(set(data["forms only"]) | {p}))

    N = max(exceptional, default=ZZ(0)) + 1
    if not diagnostics:
        return N

    claims = {}
    if d == 0:
        uncovered = tuple(
            (p, n)
            for p, n in large_pairs
            if all(P(n) != p for P in WISDE_CUBICS)
        )
        assert len(large_pairs) == 42
        assert uncovered == ((ZZ(39313), ZZ(26)),)
        assert N == 27
        claims = {
            "large-weight (p, n) pairs": len(large_pairs),
            "not represented by P_1,...,P_9": uncovered,
        }

    return N, exceptional, {
        "small range": small_counts,
        "large range": large_counts,
        "manuscript claims": claims,
    }


def compute_M_D(D):
    """Compute the simultaneous cutoff max_{0 <= d <= D}(N_d+d)."""
    D = ZZ(D)
    assert D >= 0
    return max(compute_N_d(d) + d for d in range(D + 1))


if __name__ == "__main__":
    d = ZZ(argv[1]) if len(argv) > 1 else ZZ(0)
    N, exceptional, counts = compute_N_d(d, diagnostics=True)
    print("d =", d)
    print("counts =", counts)
    print("exceptional n =", exceptional)
    print("N_d =", N)

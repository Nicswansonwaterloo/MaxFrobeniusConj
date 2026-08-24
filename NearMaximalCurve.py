"""Compute delta(p) near its upper bound and construct a witnessing curve."""

from sys import argv

from sage.all import QuaternionAlgebra, QuadraticForm, ZZ, set_random_seed

from ConstructDeuringCurve import deuring_curve
from FixedDeficitCubics import enumerate_cubics


def form(n, lam):
    """Return n*Q_0+h_lam from a representative beginning with zero."""
    _, a, b, l4, l5, l6 = lam
    r, s, t = l6 - a - b, l5 - b, l4 - a
    return QuadraticForm(ZZ, 3, [n, n - t, n - s, n + a, n - r, n + b])


def clifford_order(Q):
    """Return the even Clifford order of an integral ternary form."""
    a, w, v, b, u, c = Q.coefficients()
    A, C, T = u**2 - 4*b*c, v**2 - 4*a*c, 2*c*w - u*v
    B = QuaternionAlgebra(A, A * (A*C - T**2), names=("I", "J", "K"))
    I, J0, _ = B.gens()
    # Undo the diagonalization of the two trace-zero Clifford generators.
    j_pure = (J0 + T*I) / A
    i, j = (u + I) / 2, (v + j_pure) / 2
    k = w - i*j/c
    O = B.quaternion_order([B.one(), i, j, k])
    assert O.is_maximal() and O.discriminant() == Q.det() // 2
    return O


def near_maximal_curve(p, D):
    p, D = ZZ(p), ZZ(D)
    assert p.is_prime() and D >= 0
    assert p >= 2 * (3000 * (D + 1)**2 + D)**3
    upper = (p // 2).nth_root(3, truncate_mode=True)[0]

    for d in range(D + 1):
        n = upper - d
        for P, representatives in enumerate_cubics(d).items():
            if P(n) != p:
                continue
            Q = form(n, representatives[0])
            assert Q.is_positive_definite() and Q.det() // 2 == p
            E, _ = deuring_curve(clifford_order(Q), p)
            return n, Q, E
    return None


if __name__ == "__main__":
    set_random_seed(67)
    p, D = ZZ(argv[1]), ZZ(argv[2])
    result = near_maximal_curve(p, D)
    if result is None:
        print(f"delta({p}) < floor((p/2)^(1/3)) - {D}")
    else:
        delta, Q, E = result
        print(f"delta({p}) = {delta}")
        print("Q =", Q)
        print("E =", E)

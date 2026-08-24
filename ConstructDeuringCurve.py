from contextlib import redirect_stdout
from io import StringIO
from time import perf_counter

try:
    from deuring_for_people.broker import starting_curve
    from deuring_for_people.correspondence import constructive_deuring
except ImportError:
    from .deuring_for_people.broker import starting_curve
    from .deuring_for_people.correspondence import constructive_deuring
from sage.all import (
    DiagonalQuadraticForm, GF, QQ, QuadraticForm, QuaternionAlgebra,
    TernaryQF, ZZ, diagonal_matrix, gcd, lcm, matrix, set_random_seed, vector,
)


BITS = 256


def parameters(bits):
    r"""Find the parameters of the family in Theorem~\ref{thm:every-delta}."""
    def least_n(predicate):
        """Return the least nonnegative n satisfying predicate(n)."""
        lo, hi = ZZ(0), ZZ(1)
        while not predicate(hi):
            lo, hi = hi, 2 * hi
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if predicate(mid):
                hi = mid
            else:
                lo = mid
        return hi

    lower = ZZ(1) << (bits - 1)
    upper = (ZZ(1) << bits) - 1
    discriminant = lambda n: 4 * n**2 + 4 * n - 1

    # These are the n for which some c in [n+1,2(n+1)] gives a p of size bits.
    n_min = least_n(lambda n: (2 * discriminant(n) - 1) * (n + 1) >= lower)
    n_max = least_n(lambda n: (discriminant(n) - 1) * (n + 1) > upper) - 1
    assert n_min <= n_max

    n = ZZ.random_element(n_min, n_max + 1)
    D = discriminant(n)
    c_min = max(n + 1, (lower + n + D) // D)
    c_max = min(2 * (n + 1), (upper + n + 1) // D)
    assert c_min <= c_max

    while True:
        c = ZZ.random_element(c_min, c_max + 1)
        p = D * c - (n + 1)
        if p.is_prime(proof=False):
            assert n + 1 <= c <= 2 * (n + 1)
            assert p.nbits() == bits
            return n, c, D, p


def maximal_order(n, c, D, p):
    r"""Construct the maximal order attached to Q in Appendix~\ref{app:param_ex}."""
    assert D == 4 * n**2 + 4 * n - 1
    assert p == D * c - (n + 1)

    Q = TernaryQF([n, n + 1, c, 0, 1, 1])
    assert Q.disc() == p
    assert Q.is_positive_definite()

    B = QuaternionAlgebra(-c * (n + 1), -p * (n + 1), names=("u", "v", "w"))
    u, v, _ = B.gens()
    one = B.one()
    i = u
    j = (one + (v - u) / (n + 1)) / 2
    k = one - i * j / c
    O = B.quaternion_order([one, i, j, k])

    assert i**2 == -c * (n + 1)
    assert j**2 == j - c * n
    assert k**2 == k - n * (n + 1)
    assert j * k == -n * i
    assert k * i == (n + 1) * (one - j)
    assert i * j == c * (one - k)
    assert k * j == -one + n * i + j + k
    assert i * k == i + (n + 1) * j
    assert j * i == i + c * k
    assert B.is_definite()
    assert B.discriminant() == O.discriminant() == p
    assert O.is_maximal()
    return O


def deuring_curve(O, p):
    """Use ``deuring_for_people`` to realize O as an elliptic-curve endomorphism ring."""
    E0, iota, O0 = starting_curve(GF(p**2, name="z"))
    B0 = O0.quaternion_algebra()
    assert B0.is_definite()
    assert B0.discriminant() == p
    assert O0.is_maximal()

    # Write O inside the quaternion algebra used by the Deuring implementation.
    B = O.quaternion_algebra()
    assert B.is_isomorphic(B0)
    A, C = B.invariants()
    A0, C0 = B0.invariants()
    u, v, w = B.gens()
    basis = (u, v, w)
    coefficients = (A, C, -A * C)
    first = DiagonalQuadraticForm(QQ, coefficients).solve(A0)
    x = sum((a * b for a, b in zip(first, basis)), B.zero())
    perpendicular = matrix(
        QQ, 1, 3, [a * b for a, b in zip(coefficients, first)]
    ).right_kernel_matrix()
    restricted = perpendicular * diagonal_matrix(QQ, coefficients) * perpendicular.transpose()
    second = perpendicular.transpose() * QuadraticForm(2 * restricted).solve(C0)
    y = sum((a * b for a, b in zip(second, basis)), B.zero())
    assert x**2 == A0 and y**2 == C0 and x * y == -y * x

    images = (B.one(), x, y, x * y)
    change_of_basis = matrix(QQ, [list(z) for z in images]).transpose()
    assert change_of_basis.is_invertible()
    into_B0 = lambda z: B0(change_of_basis.solve_right(vector(QQ, list(z))))
    O1 = B0.quaternion_order([into_B0(z) for z in O.basis()])
    assert O1.discriminant() == B0.discriminant() and O1.is_maximal()
    # O0*O1 is scaled to the primitive integral connecting ideal.
    I = O0 * O1
    denominator = lcm(a.denominator() for z in I.basis() for a in z)
    I = denominator * I
    coordinates = O0.unit_ideal().basis_matrix().solve_left(I.basis_matrix())
    I = (QQ.one() / gcd(ZZ(a) for a in coordinates.list())) * I
    assert I.is_integral()
    assert I.left_order() == O0
    assert I.right_order() == O1
    assert I.norm() in ZZ

    with redirect_stdout(StringIO()):
        E, _, context = constructive_deuring(I, E0, iota)
    assert E.base_field().cardinality() == p**2
    assert E.is_supersingular(proof=False)
    return E, context.J.right_order()


if __name__ == "__main__":
    set_random_seed(67)
    started = perf_counter()
    n, c, D, p = parameters(BITS)
    O = maximal_order(n, c, D, p)
    order_time = perf_counter() - started

    started = perf_counter()
    E, O_E = deuring_curve(O, p)
    deuring_time = perf_counter() - started

    a, b = O_E.quaternion_algebra().invariants()
    print("n =", n)
    print("D =", D)
    print("c =", c)
    print("p =", p)
    print(f"parameter and order time = {order_time:.3f} seconds")
    print(f"Deuring time = {deuring_time:.3f} seconds")
    print("a =", a)
    print("b =", b)
    print("j(E) =", E.j_invariant())
    print("E =", E)

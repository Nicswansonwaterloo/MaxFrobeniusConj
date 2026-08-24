"""Numerically evaluate the Bateman--Horn constant in Corollary 3.4."""

from sys import argv
from sage.all import GF, RR, ZZ, polygen, prime_range
from FixedDeficitCubics import enumerate_cubics, filter_BH

n = polygen(ZZ, "n")
polynomials = (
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
assert set(polynomials) == set(filter_BH(enumerate_cubics(0)))

bound = ZZ(argv[1]) if len(argv) > 1 else ZZ(10**6)
assert bound >= 2

constants = [RR(1)] * len(polynomials)
for ell in prime_range(bound + 1):
    F = GF(ell)
    for i, P in enumerate(polynomials):
        rho = len(P.change_ring(F).roots(multiplicities=False))
        constants[i] *= (1 - RR(rho) / ell) / (1 - RR.one() / ell)

scaled_sum = 2 ** (-RR.one() / 3) * sum(constants)
print(f"prime cutoff = {bound}")
for i, constant in enumerate(constants, 1):
    print(f"C(P_{i}) = {constant:.8f}")
print(f"2^(-1/3) sum C(P_i) = {scaled_sum:.8f}")

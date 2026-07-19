#!/usr/bin/env python3
"""Exact finite ledgers for R-640's auxiliary role-tag audit.

The graph-cluster factorization theorem is analytic.  This checker verifies
its finite product-law model and the algebraic stresses used in the report:

* independent role tags integrate fiberwise and a centered tag kills a
  nonzero pure-top base coefficient;
* iid site colours average over all role assignments, not one permutation;
* the three-translate GF(2) triangle has the stated local charge ledger;
* Laurent-polynomial translate boundaries obey Frobenius and can have a
  shape-dependent binomial multiple;
* independent soft parity constraints attenuate endpoint bias as rho**k;
* fixed bounded translation lists cannot align a superlacunary moving shape.
* a cancellable triangle does not create a moment on an iid Bernoulli base.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations, product
from math import factorial


def sign(bit: int) -> int:
    return 1 if bit == 0 else -1


def noisy_parity_law(rho: Fraction) -> dict[tuple[int, int, int], Fraction]:
    """Pairwise-independent signs with top moment rho."""
    law: dict[tuple[int, int, int], Fraction] = {}
    for x0, x1, noise in product((0, 1), repeat=3):
        p_noise = (1 + rho) / 2 if noise == 0 else (1 - rho) / 2
        x2 = x0 ^ x1 ^ noise
        law[(x0, x1, x2)] = law.get((x0, x1, x2), Fraction(0)) + p_noise / 4
    assert sum(law.values()) == 1
    return law


def check_product_cluster_factorization() -> None:
    """Exact finite version of lambda_ext=lambda_base tensor uniform^3."""
    base = noisy_parity_law(Fraction(1, 2))

    def f(role: int, x: int, y: int) -> int:
        # Deliberately nonsymmetric tagged readers.
        return (role + 1) * sign(x) + (2 - role) * sign(y) + x * y

    direct = Fraction(0)
    for xs, p_x in base.items():
        for ys in product((0, 1), repeat=3):
            value = 1
            for role in range(3):
                value *= f(role, xs[role], ys[role])
            direct += p_x * Fraction(value, 8)

    fiber = Fraction(0)
    for xs, p_x in base.items():
        value = Fraction(1)
        for role in range(3):
            value *= Fraction(f(role, xs[role], 0) + f(role, xs[role], 1), 2)
        fiber += p_x * value
    assert direct == fiber


def check_centered_tag_kills_top_moment() -> None:
    rho = Fraction(3, 5)
    base = noisy_parity_law(rho)
    base_top = sum(
        p * sign(xs[0]) * sign(xs[1]) * sign(xs[2]) for xs, p in base.items()
    )
    assert base_top == rho

    tagged = Fraction(0)
    for xs, p_x in base.items():
        for ys in product((0, 1), repeat=3):
            value = sign(xs[0]) * sign(xs[1]) * sign(xs[2]) * sign(ys[0])
            tagged += p_x * Fraction(value, 8)
    assert tagged == 0

    # A single global GF(2) phase would cancel two charges, while independent
    # site phases do not.  The report explains why the global phase is illegal.
    global_phase = sum(Fraction(sign(y) ** 2, 2) for y in (0, 1))
    iid_phase = sum(
        Fraction(sign(y0) * sign(y1), 4) for y0, y1 in product((0, 1), repeat=2)
    )
    assert global_phase == 1
    assert iid_phase == 0


def check_iid_role_selector_average(r: int = 4) -> None:
    assignments = list(product(range(r), repeat=r))
    permutation_assignments = set(permutations(range(r)))
    assert len(assignments) == r**r
    assert len(permutation_assignments) == factorial(r)
    assert sum(a in permutation_assignments for a in assignments) == factorial(r)
    assert assignments.count(tuple(range(r))) == 1


Vector = tuple[int, int]


def add(u: Vector, v: Vector) -> Vector:
    return (u[0] + v[0], u[1] + v[1])


def triangle_charge_boundary(charges: tuple[tuple[int, int, int], ...]) -> set[Vector]:
    shape: tuple[Vector, ...] = ((0, 0), (1, 0), (0, 1))
    anchors: tuple[Vector, ...] = shape
    parity: dict[Vector, int] = {}
    for copy_index, anchor in enumerate(anchors):
        for role, offset in enumerate(shape):
            site = add(anchor, offset)
            parity[site] = parity.get(site, 0) ^ charges[copy_index][role]
    return {site for site, value in parity.items() if value}


def check_triangle_charge_ledger() -> None:
    # Zero charge on each outer vertex, equal nonzero charges on each shared edge.
    cancellable = ((0, 1, 1), (1, 0, 1), (1, 1, 0))
    assert triangle_charge_boundary(cancellable) == set()

    # Uniform nonzero charge cancels internally and leaves the doubled triangle.
    uniform = ((1, 1, 1),) * 3
    assert triangle_charge_boundary(uniform) == {(0, 0), (2, 0), (0, 2)}


def check_bernoulli_base_triangle_moment() -> None:
    """The six-site triangle moment vanishes on independent centered signs."""
    expectation = Fraction(0)
    for bits in product((0, 1), repeat=6):
        # Site order: 0, a, b, 2a, a+b, 2b.  With one centered sign reader
        # per role, shared sites carry sign**2 and boundary sites carry sign.
        value = (
            sign(bits[0])
            * sign(bits[1]) ** 2
            * sign(bits[2]) ** 2
            * sign(bits[3])
            * sign(bits[4]) ** 2
            * sign(bits[5])
        )
        expectation += Fraction(value, 64)
    assert expectation == 0


def gf2_mul(p: int, q: int) -> int:
    out = 0
    while q:
        if q & 1:
            out ^= p
        p <<= 1
        q >>= 1
    return out


def gf2_divmod(dividend: int, divisor: int) -> tuple[int, int]:
    assert divisor > 0
    quotient = 0
    degree = divisor.bit_length() - 1
    while dividend and dividend.bit_length() - 1 >= degree:
        shift = dividend.bit_length() - 1 - degree
        quotient ^= 1 << shift
        dividend ^= divisor << shift
    return quotient, dividend


def gf2_mod(poly: int, modulus: int) -> int:
    return gf2_divmod(poly, modulus)[1]


def binomial_multiple_exponent(poly: int) -> int:
    """Find N>0 with poly dividing 1+x^N; poly must have constant term 1."""
    assert poly & 1
    remainder = 1
    degree = poly.bit_length() - 1
    for exponent in range(1, (1 << degree) + 1):
        remainder = gf2_mod(remainder << 1, poly)
        if remainder == 1:
            return exponent
    raise AssertionError("finite quotient-ring orbit did not return to one")


def support(poly: int) -> set[int]:
    return {i for i in range(poly.bit_length()) if (poly >> i) & 1}


def check_translate_polynomials() -> None:
    # (0, 2) is (1+x)^2 in characteristic two and explicitly checks the
    # repeated-root/Frobenius-multiplicity clause of Lemma 4.2.
    for exponents in ((0, 2), (0, 1, 3), (0, 2, 5), (0, 3, 8)):
        poly = sum(1 << exponent for exponent in exponents)
        square = gf2_mul(poly, poly)
        assert support(square) == {2 * exponent for exponent in exponents}

        n = binomial_multiple_exponent(poly)
        quotient, remainder = gf2_divmod((1 << n) | 1, poly)
        assert remainder == 0
        assert gf2_mul(poly, quotient) == (1 << n) | 1

    arithmetic_triangle = 0b111  # 1+x+x^2
    assert gf2_mul(arithmetic_triangle, 0b11) == 0b1001  # 1+x^3


def check_noisy_constraint_attenuation(rho: Fraction = Fraction(1, 2)) -> None:
    p_plus = (1 + rho) / 2
    p_minus = (1 - rho) / 2
    for count in range(1, 8):
        expectation = Fraction(0)
        for bits in product((0, 1), repeat=count):
            probability = Fraction(1)
            value = 1
            for bit in bits:
                probability *= p_plus if bit == 0 else p_minus
                value *= sign(bit)
            expectation += probability * value
        assert expectation == rho**count


def check_fixed_translations_do_not_align_roles() -> None:
    shape = (0, 100, 10_000, 1_000_000)
    translations = (-3, 0, 5)
    role_clouds = [{site + shift for shift in translations} for site in shape]
    for i in range(len(role_clouds)):
        for j in range(i):
            assert role_clouds[i].isdisjoint(role_clouds[j])


def main() -> None:
    check_product_cluster_factorization()
    check_centered_tag_kills_top_moment()
    check_iid_role_selector_average()
    check_triangle_charge_ledger()
    check_bernoulli_base_triangle_moment()
    check_translate_polynomials()
    check_noisy_constraint_attenuation()
    check_fixed_translations_do_not_align_roles()
    print("R-640 mixing role-tag and translate-complex ledgers: PASS")


if __name__ == "__main__":
    main()

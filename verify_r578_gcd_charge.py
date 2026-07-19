#!/usr/bin/env python3
"""Exact finite Laurent/gcd/root-charge ledgers for R-578."""

from fractions import Fraction
from itertools import combinations


def degree(p):
    return p.bit_length() - 1


def add(p, q):
    return p ^ q


def mul(p, q):
    out = 0
    while q:
        if q & 1:
            out ^= p
        q >>= 1
        p <<= 1
    return out


def divmod2(p, q):
    assert q
    quotient = 0
    while p and degree(p) >= degree(q):
        shift = degree(p) - degree(q)
        quotient ^= 1 << shift
        p ^= q << shift
    return quotient, p


def exact_div(p, q):
    quotient, remainder = divmod2(p, q)
    assert remainder == 0
    return quotient


def gcd2(p, q):
    while q:
        _, remainder = divmod2(p, q)
        p, q = q, remainder
    return p


def egcd2(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        quotient, remainder = divmod2(old_r, r)
        old_r, r = r, remainder
        old_s, s = s, add(old_s, mul(quotient, s))
        old_t, t = t, add(old_t, mul(quotient, t))
    return old_r, old_s, old_t


def derivative(p):
    out = 0
    exponent = 1
    p >>= 1
    while p:
        if (exponent & 1) and (p & 1):
            out ^= 1 << (exponent - 1)
        exponent += 1
        p >>= 1
    return out


def reduce_mod(p, modulus):
    return divmod2(p, modulus)[1]


def shift(p, n):
    assert n >= 0
    return p << n


def trinomial_dilate(length):
    return 1 ^ (1 << length) ^ (1 << (2 * length))


def least_binomial_period(g, search_limit):
    for n in range(1, search_limit + 1):
        if divmod2((1 << n) ^ 1, g)[1] == 0:
            return n
    raise AssertionError("period not found")


def occurrence_boundary(occurrences, rows):
    """Occurrences are typed translates (type, nonnegative base)."""
    boundary = 0
    for row_type, base in occurrences:
        boundary ^= rows[row_type] << base
    return boundary


def check_unit_gcd_uniform_double():
    # The R-567 finite unit identity:
    # (1+u^2)(1+u+u^2)+u(1+u^2+u^3)=1.
    p0 = 0b111
    p1 = 0b1101
    g, q0, q1 = egcd2(p0, p1)
    assert g == 1
    assert add(mul(q0, p0), mul(q1, p1)) == 1
    assert q0 == 0b101 and q1 == 0b10

    rows = (p0, p1)
    base = {(0, 0), (0, 2), (1, 1)}
    assert occurrence_boundary(base, rows) == 1
    for n in (10, 37, 113):
        doubled = base ^ {(row_type, site + n)
                          for row_type, site in base}
        assert len(doubled) == 2 * len(base)
        assert occurrence_boundary(doubled, rows) == (1 ^ (1 << n))

    kappas = (Fraction(1, 3), Fraction(2, 5))
    delta0 = kappas[0] ** 2 * kappas[1]
    delta = delta0 ** 2
    assert delta > 0 and delta == Fraction(4, 2025)


def check_f4_charges_and_invariant_subspaces():
    h = 0b111
    one = 1
    u = 0b10
    u2 = reduce_mod(mul(u, u), h)
    assert {one, u, u2} == {1, 2, 3}
    assert reduce_mod(mul(u2, u), h) == one

    # Negative translation: u^{-1}=u+1=u^2 in A_h.
    u_inverse = u2
    assert reduce_mod(mul(u, u_inverse), h) == one

    # Enumerate all F_2 subspaces of the two-dimensional quotient and retain
    # exactly those invariant under multiplication by u.
    elements = range(4)
    subspaces = []
    for mask in range(1 << 4):
        subset = {x for x in elements if mask & (1 << x)}
        if 0 not in subset:
            continue
        if all((x ^ y) in subset for x in subset for y in subset):
            subspaces.append(subset)
    invariant = [space for space in subspaces
                 if all(reduce_mod(mul(u, x), h) in space for x in space)]
    assert invariant == [{0}, {0, 1, 2, 3}]


def check_repeated_factor_periods():
    h = 0b111
    # g=h^e has root order 3 and required Frobenius multiplicity 2^ceil(log2 e).
    for exponent, expected_period in ((1, 3), (2, 6), (3, 12), (4, 12), (5, 24)):
        g = 1
        for _ in range(exponent):
            g = mul(g, h)
        assert least_binomial_period(g, expected_period) == expected_period


def check_stable_tail_chain():
    h = 0b111
    for m in range(1, 18):
        left = trinomial_dilate(3 * m + 1)
        right = trinomial_dilate(3 * (m + 1) + 1)
        assert gcd2(left, right) == h
        quotient = exact_div(left, h)
        assert quotient.bit_count() == 4 * m + 1
        assert left.bit_count() == 3
        assert min(3 * m + 1, (6 * m + 2) - (3 * m + 1)) == 3 * m + 1


def check_frobenius_chain():
    h = 0b111
    previous = None
    for n in range(0, 8):
        length = 1 << n
        p = trinomial_dilate(length)
        assert p.bit_count() == 3
        if previous is not None:
            assert divmod2(p, previous)[1] == 0
        assert least_binomial_period(p, 3 * length) == 3 * length
        assert mul(p, 1 ^ (1 << length)) == (1 ^ (1 << (3 * length)))
        # h(u^(2^n)) is h^(2^n): the only exponents are Frobenius dilates.
        assert degree(p) == 2 * length
        previous = p


def check_squarefree_nonfrobenius_chain():
    previous = None
    for n in range(0, 5):
        length = 5 ** n
        p = trinomial_dilate(length)
        assert p.bit_count() == 3
        assert gcd2(p, derivative(p)) == 1
        if previous is not None:
            assert divmod2(p, previous)[1] == 0
        assert least_binomial_period(p, 3 * length) == 3 * length
        assert mul(p, 1 ^ (1 << length)) == (1 ^ (1 << (3 * length)))
        previous = p


def check_tail_projection_compatibility():
    # For the first few Frobenius levels, reducing a later monomial charge
    # modulo an earlier gcd gives the earlier charge.
    moduli = [trinomial_dilate(1 << n) for n in range(5)]
    for earlier, later in combinations(range(len(moduli)), 2):
        assert divmod2(moduli[later], moduli[earlier])[1] == 0
        for exponent in range(25):
            charge_later = reduce_mod(1 << exponent, moduli[later])
            projected = reduce_mod(charge_later, moduli[earlier])
            charge_earlier = reduce_mod(1 << exponent, moduli[earlier])
            assert projected == charge_earlier


def main():
    check_unit_gcd_uniform_double()
    check_f4_charges_and_invariant_subspaces()
    check_repeated_factor_periods()
    check_stable_tail_chain()
    check_frobenius_chain()
    check_squarefree_nonfrobenius_chain()
    check_tail_projection_compatibility()
    print("R-578 gcd/charge/tail-chain ledgers: PASS")


if __name__ == "__main__":
    main()

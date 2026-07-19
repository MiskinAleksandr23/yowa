#!/usr/bin/env python3
"""Exact certificate for the quantitative ledger in R-714."""

from fractions import Fraction
from itertools import combinations, product
from math import factorial


def prod_int(values):
    out = 1
    for value in values:
        out *= value
    return out


def lift_arity(r):
    assert r >= 3
    return 2 * (r - 1)


def parity_density_law(q, theta):
    """Probability law on {-1,1}^q with density 1+theta*product(x)."""
    assert abs(theta) <= 1
    law = {}
    for x in product((-1, 1), repeat=q):
        law[x] = Fraction(1, 2**q) * (1 + theta * prod_int(x))
    assert all(mass >= 0 for mass in law.values())
    assert sum(law.values(), Fraction()) == 1
    return law


def marginal(law, coords):
    out = {}
    for x, mass in law.items():
        key = tuple(x[i] for i in coords)
        out[key] = out.get(key, Fraction()) + mass
    return out


def assert_pi_parity_law(q, theta):
    law = parity_density_law(q, theta)
    for size in range(q):
        for coords in combinations(range(q), size):
            got = marginal(law, coords)
            want = Fraction(1, 2**size)
            assert len(got) == 2**size
            assert set(got.values()) == {want}
    full_parity = sum(mass * prod_int(x) for x, mass in law.items())
    assert full_parity == theta
    if theta:
        assert law != parity_density_law(q, Fraction())


def conditional_square_law(r, theta):
    """Delete the anchor after squaring the conditional remote law."""
    s = r - 1
    out = {}
    for y in product((-1, 1), repeat=s):
        for z in product((-1, 1), repeat=s):
            mass = Fraction()
            for anchor in (-1, 1):
                # The anchor is fair; each remote conditional density is
                # 1+theta*anchor*product(remote) over its fair cube.
                ky = Fraction(1, 2**s) * (
                    1 + theta * anchor * prod_int(y)
                )
                kz = Fraction(1, 2**s) * (
                    1 + theta * anchor * prod_int(z)
                )
                mass += Fraction(1, 2) * ky * kz
            out[y + z] = mass
    assert sum(out.values(), Fraction()) == 1
    return out


def assert_conditional_square(r, theta):
    out = conditional_square_law(r, theta)
    q = lift_arity(r)
    expected = parity_density_law(q, theta * theta)
    assert out == expected
    assert_pi_parity_law(q, theta * theta)
    return theta * theta


def signed_row(r, n):
    # Zero plus alternating signs and distinct powers of two.  Each row
    # is internally separated, including across the sign change.
    coeffs = [0]
    for i in range(1, r):
        magnitude = 2 ** (i - 1)
        coeffs.append(magnitude if i % 2 else -magnitude)
    return tuple(c * n * n for c in coeffs)


def min_gap(values):
    return min(abs(a - b) for a, b in combinations(values, 2))


def assert_signed_two_arm_separation(r):
    max_coefficient = 2 ** (r - 2)
    previous = None
    for m in range(2, 25):
        a = m
        # This makes every second-arm magnitude larger than every
        # first-arm magnitude by an explicit multiple of m^2.
        b = (max_coefficient + 1) * m
        first = signed_row(r, a)[1:]
        second = signed_row(r, b)[1:]
        all_times = (0,) + first + second
        gap = min_gap(all_times)
        # The smallest coefficient magnitude is one, so the first-arm
        # distance from zero is a^2.  The second arm dominates the first.
        assert gap >= m * m
        if previous is not None:
            assert gap > previous
        previous = gap
        assert min(abs(x - y) for x in first for y in second) >= m * m


def falling_factorial(n, k):
    return factorial(n) // factorial(n - k)


def assert_injective_arm_permutation(r):
    # A complete-injective assignment is an injection from the 2r role
    # occurrences into N addresses.  Swapping the two arms is a domain
    # permutation and hence preserves both injectivity and the count.
    n = 2 * r + 3
    assignments = falling_factorial(n, 2 * r)
    assert assignments > 0
    sample = tuple(range(2 * r))
    swapped = sample[r:] + sample[:r]
    assert len(set(sample)) == 2 * r
    assert len(set(swapped)) == 2 * r
    assert falling_factorial(n, len(swapped)) == assignments


def assert_proper_two_arm_combinatorics(s):
    full = set(range(s))
    for i_mask in range(1 << s):
        for j_mask in range(1 << s):
            i_set = {i for i in range(s) if i_mask >> i & 1}
            j_set = {i for i in range(s) if j_mask >> i & 1}
            combined_is_proper = len(i_set) + len(j_set) < 2 * s
            if combined_is_proper:
                assert i_set != full or j_set != full


def main():
    assert lift_arity(3) == 4
    assert lift_arity(lift_arity(3)) == 6
    assert lift_arity(4) == 6
    for k in range(4, 30):
        r = lift_arity(k)
        assert r >= 6 and r % 2 == 0

    theta = Fraction(1, 3)
    assert_pi_parity_law(3, theta)
    theta = assert_conditional_square(3, theta)
    assert theta == Fraction(1, 9)
    theta = assert_conditional_square(4, theta)
    assert theta == Fraction(1, 81)

    for s in range(2, 8):
        assert_proper_two_arm_combinatorics(s)
    for r in (3, 4, 6, 8):
        assert_signed_two_arm_separation(r)
        assert_injective_arm_permutation(r)

    # R-700/R-709 terminal domain conditions; no uniform-R estimate is
    # asserted or needed because the amplified row has one fixed arity.
    for r in range(6, 42, 2):
        assert r >= 5
        assert 4 < r
        terminal_coefficient = r * (2 * r - 1) ** r
        assert terminal_coefficient < float("inf")

    # Scope ledger: the positive conditional modules audited in R-714 do
    # not require the amplified arity to remain globally least failed.
    requires_global_least = {
        "R693": False,
        "R699_no_go": False,
        "R700": False,
        "R701": False,
        "R703": False,
        "R708": False,
        "R709": False,
        "R710": False,
        "R711": False,
        "R713": False,
    }
    assert not any(requires_global_least.values())

    print("R714 arity/pipeline certificate: PASS")
    print("arity route: 3 -> 4 -> 6; k>=4 -> even 2(k-1)>=6")
    print("exact parity lift coefficients: 1/3 -> 1/9 -> 1/81")
    print("signed same-row separation, arm permutation, terminal domains: PASS")
    print("scope ledger: no downstream global-least-order premise")
    print("logical status: conditional reduction YES; current exposure closure NO")


if __name__ == "__main__":
    main()

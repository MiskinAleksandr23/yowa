#!/usr/bin/env python3
"""Exact finite checks for R-625.

The script uses Fractions only.  It verifies:

1. noisy r-parity has uniform product proper marginals, prescribed pure-top
   moment, and a full one-coordinate response factor;
2. the binary difference map sends a fair Bernoulli word to a fair Bernoulli
   word with exactly two lifts;
3. two lifts of the same difference word have a time-invariant fibre
   difference, the obstruction in the relative square.
"""

from fractions import Fraction
from itertools import product


def noisy_parity_law(r: int, p: Fraction):
    """Law of A[-1] = E * product(A[:-1]), with P(E=1)=p."""
    law = {}
    for base in product((-1, 1), repeat=r - 1):
        for noise, weight in ((1, p), (-1, 1 - p)):
            point = base + (noise * prod(base),)
            law[point] = law.get(point, Fraction(0)) + weight / (2 ** (r - 1))
    return law


def prod(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def marginal(law, roles):
    out = {}
    for point, weight in law.items():
        key = tuple(point[i] for i in roles)
        out[key] = out.get(key, Fraction(0)) + weight
    return out


def check_noisy_parity(r=5, p=Fraction(3, 4)):
    law = noisy_parity_law(r, p)
    assert sum(law.values()) == 1
    theta = 2 * p - 1

    # Every proper coordinate marginal is the fair product law.
    for mask in range(1 << r):
        roles = tuple(i for i in range(r) if mask & (1 << i))
        if len(roles) == r:
            continue
        got = marginal(law, roles)
        expected_weight = Fraction(1, 2 ** len(roles))
        assert len(got) == 2 ** len(roles)
        assert set(got.values()) == {expected_weight}

    top = sum(weight * prod(point) for point, weight in law.items())
    assert top == theta

    # E[A_i | A_hat_i] = theta * product(A_hat_i).  Since theta != 0,
    # the response recovers the sign A_i and generates its full algebra.
    for i in range(r):
        joint = {}
        for point, weight in law.items():
            others = tuple(point[j] for j in range(r) if j != i)
            denominator, numerator = joint.get(others, (Fraction(0), Fraction(0)))
            joint[others] = (denominator + weight, numerator + weight * point[i])
        for others, (denominator, numerator) in joint.items():
            conditional_mean = numerator / denominator
            assert conditional_mean == theta * prod(others)

    return theta


def xor_differences(word):
    return tuple(word[i + 1] ^ word[i] for i in range(len(word) - 1))


def check_compact_difference_extension(length=8):
    fibres = {}
    for word in product((0, 1), repeat=length + 1):
        z = xor_differences(word)
        fibres.setdefault(z, []).append(word)

    # Every difference word has exactly two equiprobable lifts; hence the
    # factor word is uniform Bernoulli.
    assert len(fibres) == 2 ** length
    assert {len(lifts) for lifts in fibres.values()} == {2}

    # In every relative-square fibre the two distinct lifts differ by the
    # same global bit at every time.
    for lifts in fibres.values():
        first, second = lifts
        differences = tuple(a ^ b for a, b in zip(first, second))
        assert differences == (1,) * (length + 1)
        for left in lifts:
            for right in lifts:
                d = tuple(a ^ b for a, b in zip(left, right))
                assert len(set(d)) == 1


def main():
    theta = check_noisy_parity()
    check_compact_difference_extension()
    print("R-625 exact checks passed")
    print(f"noisy parity top moment theta = {theta}")
    print("all proper parity marginals are product; all response factors are full")
    print("binary difference factor is Bernoulli with two lifts")
    print("relative-square fibre difference is invariant")


if __name__ == "__main__":
    main()

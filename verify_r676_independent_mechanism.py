#!/usr/bin/env python3
"""Exact finite audits for R-676's adjacent-cut flat bow-tie.

Checks:
* lossless fair-sign randomized rounding;
* every r=3,...,8 pure-top parity law and every interior bow-tie;
* arbitrary signed/unsorted literal time labels;
* a fixed-shape hard-parity diagram inside a literal Bernoulli shift;
* exact symmetric primitive-Markov moments and bow-tie identities.

This verifies formulas, not the Rokhlin implication.
"""

from fractions import Fraction
from itertools import combinations, product
from math import prod


def expectation(law, fn):
    return sum(p * fn(x) for x, p in law.items())


def parity_law(r: int, rho: Fraction):
    law = {
        x: (Fraction(1) + rho * prod(x)) / (2**r)
        for x in product((-1, 1), repeat=r)
    }
    assert sum(law.values()) == 1
    return law


def bowtie(x, k):
    """Static form of (A,B,C,D) at interior role k."""
    return (
        prod(x[: k + 1]),
        prod(x[:k]),
        prod(x[k:]),
        prod(x[k + 1 :]),
    )


def check_fair_sign_rounding():
    # If z is uniform on {1,...,den}, choosing +1 on the first
    # den*(1+f)/2 points gives conditional sign mean f.  Independent tracks
    # then multiply conditional means exactly.
    den = 12
    fs = (Fraction(-2, 3), Fraction(-1, 2), Fraction(1, 3), Fraction(5, 6))
    means = []
    signs = []
    for f in fs:
        cutoff = den * (1 + f) / 2
        assert cutoff.denominator == 1
        vals = tuple(1 if z <= cutoff else -1 for z in range(1, den + 1))
        signs.append(vals)
        means.append(Fraction(sum(vals), den))
        assert means[-1] == f
    joint = Fraction(0)
    for zs in product(range(den), repeat=len(fs)):
        joint += prod(signs[i][z] for i, z in enumerate(zs))
    joint /= den ** len(fs)
    assert joint == prod(fs)


def check_parity_bowties_all_r():
    for r in range(3, 9):
        rho = Fraction(2, 5)
        law = parity_law(r, rho)
        assert expectation(law, prod) == rho
        # Every proper Walsh coefficient is zero.
        for size in range(1, r):
            for ids in combinations(range(r), size):
                assert expectation(
                    law, lambda x, ids=ids: prod(x[i] for i in ids)
                ) == 0
        for k in range(1, r - 1):
            # Pointwise flat-square identities.
            for x in law:
                a, b, c, d = bowtie(x, k)
                assert a * b == c * d == x[k]
                assert a * d == b * c == prod(x)
                assert a * c == b * d == prod(x[:k] + x[k + 1 :])
            # Exact limiting Gram ledger (already exact in this law).
            pair = {}
            for i, j in combinations(range(4), 2):
                pair[i, j] = expectation(
                    law, lambda x, i=i, j=j, k=k: bowtie(x, k)[i] * bowtie(x, k)[j]
                )
            assert pair[0, 1] == pair[2, 3] == 0
            assert pair[0, 3] == pair[1, 2] == rho
            assert pair[0, 2] == pair[1, 3] == 0


def xor_support(*supports):
    out = set()
    for support in supports:
        out.symmetric_difference_update(support)
    return frozenset(out)


def check_literal_bernoulli_fixed_shape():
    # Deliberately signed and unsorted labels; chronological relabeling is
    # fixed once.  A Walsh reader is represented by its local-coordinate
    # support.  Translating the reader adds its scalar time to every support
    # coordinate.
    raw_times = (11, -9, 3, -2, 19)
    sigma = sorted(range(len(raw_times)), key=raw_times.__getitem__)
    times = tuple(raw_times[i] for i in sigma)
    r = len(times)
    local = [frozenset((0,)) for _ in range(r - 1)]
    local.append(frozenset(t - times[-1] for t in times[:-1]))
    placed = [frozenset(t + a for a in local[j]) for j, t in enumerate(times)]
    assert xor_support(*placed) == frozenset()  # full product is identically 1
    for size in range(1, r):
        for ids in combinations(range(r), size):
            assert xor_support(*(placed[i] for i in ids))  # proper mean is zero

    # Literal bow-tie support cancellation at every interior role.
    for k in range(1, r - 1):
        a = xor_support(*placed[: k + 1])
        b = xor_support(*placed[:k])
        c = xor_support(*placed[k:])
        d = xor_support(*placed[k + 1 :])
        assert xor_support(a, b) == xor_support(c, d) == placed[k]
        assert xor_support(a, d) == xor_support(b, c) == frozenset()
        without_k = xor_support(*(placed[j] for j in range(r) if j != k))
        assert xor_support(a, c) == xor_support(b, d) == without_k

    # Keep the same local readers but change to a larger shape: the tuned
    # cancellation is lost, illustrating finite-shape rather than persistent
    # provenance.
    later = tuple(101 * j * j for j in range(r))
    later_placed = [
        frozenset(t + a for a in local[j]) for j, t in enumerate(later)
    ]
    assert xor_support(*later_placed)


def markov_path_law(length, stay=Fraction(3, 4)):
    out = {}
    for x in product((-1, 1), repeat=length):
        p = Fraction(1, 2)
        for a, b in zip(x, x[1:]):
            p *= stay if a == b else 1 - stay
        out[x] = p
    assert sum(out.values()) == 1
    return out


def expected_markov_sign_moment(times, lam):
    if len(times) % 2:
        return Fraction(0)
    exponent = sum(times[j + 1] - times[j] for j in range(0, len(times), 2))
    return lam**exponent


def check_literal_markov():
    stay = Fraction(3, 4)
    lam = 2 * stay - 1
    for times in ((0, 2, 5), (0, 1, 4, 7), (0, 2, 6, 9), (0, 1, 3, 6, 8, 10)):
        law = markov_path_law(max(times) + 1, stay)
        moment = expectation(law, lambda x, times=times: prod(x[t] for t in times))
        assert moment == expected_markov_sign_moment(times, lam)
        r = len(times)
        for k in range(1, r - 1):
            for x in law:
                roles = tuple(x[t] for t in times)
                a, b, c, d = bowtie(roles, k)
                assert a * b == c * d == roles[k]
                assert a * d == b * c == prod(roles)
                assert a * c == b * d == prod(roles[:k] + roles[k + 1 :])


def main():
    check_fair_sign_rounding()
    check_parity_bowties_all_r()
    check_literal_bernoulli_fixed_shape()
    check_literal_markov()
    print(
        "R-676 checks passed: fair rounding, all-r flat parity, "
        "signed Bernoulli shape, primitive Markov"
    )


if __name__ == "__main__":
    main()

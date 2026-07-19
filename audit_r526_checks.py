#!/usr/bin/env python3
"""Independent finite checks used in the R-532 audit of R-526.

The computations are sanity checks only; the audit document supplies the
symbolic proofs.  Everything here is exact integer/rational arithmetic except
the explicitly labelled singular-value check of finite equality masks.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import factorial

import numpy as np


def falling(r, ell):
    return factorial(r) // factorial(r - ell)


def profiles(r):
    return [
        (4,) + (2,) * (r - 1),
        (3, 3) + (2,) * (r - 2),
        (r + 3,) + (1,) * (r - 1),
        (r + 2, 2) + (1,) * (r - 2),
        (r + 1, 3) + (1,) * (r - 2),
        (r + 1, 2, 2) + (1,) * (r - 3),
        (r, 4) + (1,) * (r - 2),
        (r, 3, 2) + (1,) * (r - 3),
        (r, 2, 2, 2) + (1,) * (r - 4),
        (r + 2, r),
        (r + 1, r + 1),
    ]


def profile_count(r, lam):
    n = 2 * r + 2
    ans = falling(r, len(lam))
    for multiplicity in Counter(lam).values():
        ans //= factorial(multiplicity)
    ans *= factorial(n)
    for part in lam:
        ans //= factorial(part)
    return ans


def integer_partitions(n, max_part=None):
    if n == 0:
        yield ()
        return
    if max_part is None or max_part > n:
        max_part = n
    for first in range(max_part, 0, -1):
        for tail in integer_partitions(n - first, first):
            yield (first,) + tail


def active_profiles_by_definition(r):
    n = 2 * r + 2
    out = set()
    for lam in integer_partitions(n):
        ell = len(lam)
        if ell == r:
            no_singleton = min(lam) >= 2
            heavy = max(lam) >= r
            if no_singleton or heavy:
                out.add(lam)
        elif 2 <= ell < r and min(lam) >= r:
            out.add(lam)
    return out


def check_profiles_and_counts():
    for r in range(7, 20):
        expected = {tuple(sorted(p, reverse=True)) for p in profiles(r)}
        actual = active_profiles_by_definition(r)
        assert actual == expected, (r, actual ^ expected)

    r = 7
    vals = [profile_count(r, p) for p in profiles(r)]
    assert vals[0] == 95_351_256_000
    assert vals[1] == 381_405_024_000
    assert sum(vals[2:9]) == 171_067_216_320
    assert sum(vals[9:]) == 750_750
    assert sum(vals) + r == 647_824_247_077
    assert sum(vals) + r < r ** (2 * r)

    # Every separately normalized summand decreases after r=7.
    for r in range(7, 100):
        for i in range(11):
            old = Fraction(profile_count(r, profiles(r)[i]), r ** (2 * r))
            new = Fraction(
                profile_count(r + 1, profiles(r + 1)[i]),
                (r + 1) ** (2 * (r + 1)),
            )
            assert new < old, (r, i, new / old)
        assert Fraction(r + 1, (r + 1) ** (2 * (r + 1))) < Fraction(
            r, r ** (2 * r)
        )


def parity_expectation(exponent_set, universe_size):
    """Moment under uniform signs conditioned on product of all signs = 1."""
    return 1 if len(exponent_set) in (0, universe_size) else 0


def check_k4_parity_gram():
    universe = tuple(range(8))
    four_sets = list(combinations(universe, 4))
    gram = np.zeros((len(four_sets), len(four_sets)))
    for i, f in enumerate(four_sets):
        sf = set(f)
        for j, g in enumerate(four_sets):
            gram[i, j] = parity_expectation(sf.symmetric_difference(g), 8)
    eig = np.linalg.eigvalsh(gram)
    assert np.allclose(eig, np.r_[np.zeros(35), np.full(35, 2.0)])
    assert abs(np.sqrt(eig[-1]) - np.sqrt(2.0)) < 1e-12


def set_partitions(items):
    if not items:
        yield ()
        return
    first, *rest = items
    for tail in set_partitions(rest):
        yield ((first,),) + tail
        for i in range(len(tail)):
            yield tail[:i] + (tuple(sorted(tail[i] + (first,))),) + tail[i + 1 :]


def canonical_partition(pi):
    return tuple(sorted((tuple(sorted(b)) for b in pi), key=lambda b: b[0]))


def crossing_count(pi, target):
    target = set(target)
    return sum(bool(target.intersection(b)) and bool(set(b) - target) for b in pi)


def equality_mask(alphabet, n, pi, target=(0, 1)):
    target = tuple(target)
    remote = tuple(i for i in range(n) if i not in target)
    rows = list(product(range(alphabet), repeat=len(target)))
    cols = list(product(range(alphabet), repeat=len(remote)))
    out = np.zeros((len(rows), len(cols)))
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            word = [None] * n
            for a, x in zip(target, row):
                word[a] = x
            for a, x in zip(remote, col):
                word[a] = x
            if all(len({word[a] for a in block}) == 1 for block in pi):
                out[i, j] = alphabet ** (-n / 2)
    return out


def check_equality_masks():
    # Bell(6)=203 masks; matrices are only 9 by 81 for alphabet 3.
    alphabet, n = 3, 6
    pis = {canonical_partition(pi) for pi in set_partitions(tuple(range(n)))}
    assert len(pis) == 203
    for pi in pis:
        matrix = equality_mask(alphabet, n, pi)
        observed = np.linalg.svd(matrix, compute_uv=False).sum()
        v = len(pi)
        c = crossing_count(pi, (0, 1))
        predicted = alphabet ** ((v + c - n) / 2)
        assert abs(observed - predicted) < 1e-10, (pi, observed, predicted)


if __name__ == "__main__":
    check_profiles_and_counts()
    check_k4_parity_gram()
    check_equality_masks()
    print("R-532 finite checks passed")

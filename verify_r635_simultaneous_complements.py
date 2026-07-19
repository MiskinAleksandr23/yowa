#!/usr/bin/env python3
"""Finite exact ledgers for R-635's simultaneous-complement audit.

The Gaussian density estimate in Theorem 2.1 is analytic.  This checker
uses exact rational enumeration for the genuinely finite claims:

* parity has perfect proper marginals and maximal deletion influence;
* majority of pair parities is locally independent and has the stated
  central-binomial deletion formula;
* the moving one-time-pad rechart is an invertible Haar-linear map;
* Bayes error and heat-bath mismatch obey e <= r <= 2e;
* a maximal coupling has disagreement equal to total variation.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb


def xor(bits: tuple[int, ...] | list[int]) -> int:
    out = 0
    for bit in bits:
        out ^= bit
    return out


def check_bad_parity(d: int = 7) -> None:
    rows = list(product((0, 1), repeat=d))
    for i in range(d):
        counts: dict[tuple[int, ...], list[int]] = {}
        changes = 0
        for row in rows:
            rest = row[:i] + row[i + 1 :]
            y = xor(row)
            counts.setdefault(rest, [0, 0])[y] += 1
            flipped = row[:i] + (1 - row[i],) + row[i + 1 :]
            changes += int(y != xor(flipped))
        assert all(v == [1, 1] for v in counts.values())
        # A fresh fair replacement differs from the old bit half the time.
        assert Fraction(changes, 2 * len(rows)) == Fraction(1, 2)


def pair_majority(row: tuple[int, ...]) -> int:
    assert len(row) % 2 == 0
    votes = [row[2 * j] ^ row[2 * j + 1] for j in range(len(row) // 2)]
    assert len(votes) % 2 == 1
    return int(sum(votes) > len(votes) // 2)


def check_pair_majority(m: int = 5) -> None:
    assert m % 2 == 1
    d = 2 * m
    rows = list(product((0, 1), repeat=d))
    tie = Fraction(comb(m - 1, (m - 1) // 2), 2 ** (m - 1))

    for i in range(d):
        # Exact independence of the output and each raw coordinate.
        joint = [[0, 0], [0, 0]]
        conditional_uncertain = 0
        flip_changes = 0
        seen_rest: dict[tuple[int, ...], set[int]] = {}
        for row in rows:
            y = pair_majority(row)
            joint[row[i]][y] += 1
            rest = row[:i] + row[i + 1 :]
            seen_rest.setdefault(rest, set()).add(y)
            flipped = row[:i] + (1 - row[i],) + row[i + 1 :]
            flip_changes += int(y != pair_majority(flipped))

        assert joint[0][0] == joint[0][1] == joint[1][0] == joint[1][1]
        conditional_uncertain = sum(len(vals) == 2 for vals in seen_rest.values())
        assert Fraction(conditional_uncertain, len(seen_rest)) == tie
        # Fresh replacement differs only if it changes the bit (prob. 1/2).
        assert Fraction(flip_changes, 2 * len(rows)) == tie / 2


def check_triangular_rechart(length: int = 8) -> None:
    images = set()
    for row in product((0, 1), repeat=length):
        xi = (row[0],) + tuple(row[0] ^ row[j] for j in range(1, length))
        recovered = (xi[0],) + tuple(xi[0] ^ xi[j] for j in range(1, length))
        assert recovered == row
        images.add(xi)
    assert len(images) == 2**length


def check_bayes_heatbath_grid(denominator: int = 16, alphabet: int = 4) -> None:
    # Enumerate rational simplex points recursively.
    def compositions(total: int, parts: int):
        if parts == 1:
            yield (total,)
            return
        for first in range(total + 1):
            for tail in compositions(total - first, parts - 1):
                yield (first,) + tail

    for nums in compositions(denominator, alphabet):
        probs = [Fraction(n, denominator) for n in nums]
        e = 1 - max(probs)
        r = 1 - sum(p * p for p in probs)
        assert e <= r <= 2 * e


def maximal_coupling(p: list[Fraction], q: list[Fraction]):
    """Return a coupling matrix with diagonal min mass and greedy residuals."""
    n = len(p)
    matrix = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    p_rem = p[:]
    q_rem = q[:]
    for i in range(n):
        mass = min(p_rem[i], q_rem[i])
        matrix[i][i] += mass
        p_rem[i] -= mass
        q_rem[i] -= mass

    i = j = 0
    while i < n and j < n:
        while i < n and p_rem[i] == 0:
            i += 1
        while j < n and q_rem[j] == 0:
            j += 1
        if i == n or j == n:
            break
        assert i != j  # positive residuals have opposite signs coordinatewise
        mass = min(p_rem[i], q_rem[j])
        matrix[i][j] += mass
        p_rem[i] -= mass
        q_rem[j] -= mass
    assert all(x == 0 for x in p_rem)
    assert all(x == 0 for x in q_rem)
    return matrix


def check_maximal_coupling() -> None:
    examples = [
        ([3, 4, 5], [2, 7, 3]),
        ([0, 1, 11], [5, 5, 2]),
        ([8, 2, 1, 9], [3, 7, 6, 4]),
    ]
    for p_raw, q_raw in examples:
        total = sum(p_raw)
        assert total == sum(q_raw)
        p = [Fraction(x, total) for x in p_raw]
        q = [Fraction(x, total) for x in q_raw]
        matrix = maximal_coupling(p, q)
        assert [sum(row) for row in matrix] == p
        assert [sum(matrix[i][j] for i in range(len(p))) for j in range(len(p))] == q
        disagreement = 1 - sum(matrix[i][i] for i in range(len(p)))
        tv = sum(abs(p[i] - q[i]) for i in range(len(p))) / 2
        assert disagreement == tv


def main() -> None:
    check_bad_parity()
    check_pair_majority()
    check_triangular_rechart()
    check_bayes_heatbath_grid()
    check_maximal_coupling()
    print("R-635 finite coding and deletion ledgers: PASS")


if __name__ == "__main__":
    main()


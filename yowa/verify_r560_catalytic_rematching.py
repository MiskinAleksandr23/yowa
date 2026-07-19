#!/usr/bin/env python3
"""Exact finite checks for the hard-XOR identities in R-560."""

from fractions import Fraction
from itertools import permutations, product
from math import isclose


def matchings(n: int, s: int):
    identity = tuple(range(n))
    for rest in product(tuple(permutations(range(n))), repeat=s - 1):
        yield (identity,) + rest


def edges(h):
    n = len(h[0])
    return [tuple(role[b] for role in h) for b in range(n)]


def check_incidence_average(n: int, s: int) -> None:
    hs = list(matchings(n, s))
    counts = {e: 0 for e in product(range(n), repeat=s)}
    for h in hs:
        for e in edges(h):
            counts[e] += 1
    expected = Fraction(1, n ** (s - 1))
    for count in counts.values():
        assert Fraction(count, len(hs)) == expected


def heldout_expectations(n: int, s: int, h, x):
    """Enumerate each constrained held-out sign layer exactly."""
    edge_list = edges(h)
    free_vertices = [(i, edge[i]) for edge in edge_list for i in range(s - 1)]
    total_b = Fraction(0)
    total_d = Fraction(0)
    samples = 0
    for free_signs in product((-1, 1), repeat=len(free_vertices)):
        z = [[None] * n for _ in range(s)]
        cursor = 0
        for b, edge in enumerate(edge_list):
            partial = 1
            for i in range(s - 1):
                value = free_signs[cursor]
                cursor += 1
                z[i][edge[i]] = value
                partial *= value
            z[s - 1][edge[s - 1]] = x[b] * partial
        coherent = sum(
            prod(z[i][edge[i]] for i in range(s)) for edge in edge_list
        )
        rematched = prod(sum(z[i]) for i in range(s))
        total_b += coherent
        total_d += rematched
        samples += 1
    return total_b / samples, total_d / samples


def prod(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_hard_xor() -> None:
    for n, s in ((2, 2), (2, 3), (3, 2), (3, 3)):
        check_incidence_average(n, s)
        for h in matchings(n, s):
            for x in product((-1, 1), repeat=n):
                coherent, rematched = heldout_expectations(n, s, h, x)
                assert coherent == sum(x)
                assert rematched == sum(x)
                # The raw sums coincide; normalizations in the report have
                # ratio N^((1-s)/2).
                beta = n ** ((1 - s) / 2)
                b_norm = float(coherent) / n**0.5
                d_norm = float(rematched) / n ** (s / 2)
                assert isclose(d_norm, beta * b_norm, abs_tol=1e-12)


if __name__ == "__main__":
    check_hard_xor()
    print("R-560 catalytic rematching checks: PASS")

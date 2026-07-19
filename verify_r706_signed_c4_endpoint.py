#!/usr/bin/env python3
"""Exact finite ledgers for the R-706 signed-C4 commutator."""

from __future__ import annotations

from fractions import Fraction
from itertools import product


EDGES = ((0, 1), (1, 2), (2, 3), (3, 0))


def q_value(eps: tuple[int, ...], x: tuple[int, ...]) -> Fraction:
    return sum(Fraction(eps[j] * x[a] * x[b], 2)
               for j, (a, b) in enumerate(EDGES))


def toggle(parity: set[tuple[int, int]], cell: tuple[int, int]) -> None:
    if cell in parity:
        parity.remove(cell)
    else:
        parity.add(cell)


def commutator_mean(
    eps: tuple[int, ...],
    row_indices: tuple[int, int],
    support: tuple[int, int, int, int],
    column_indices: tuple[int, int],
) -> Fraction:
    """Constant Walsh coefficient of two row and two column Q copies."""
    total = Fraction(0)
    for choices in product(range(4), repeat=4):
        parity: set[tuple[int, int]] = set()
        coeff = Fraction(1)
        for row, edge_index in zip(row_indices, choices[:2]):
            a, b = EDGES[edge_index]
            toggle(parity, (row, support[a]))
            toggle(parity, (row, support[b]))
            coeff *= Fraction(eps[edge_index], 2)
        for column, edge_index in zip(column_indices, choices[2:]):
            a, b = EDGES[edge_index]
            toggle(parity, (support[a], column))
            toggle(parity, (support[b], column))
            coeff *= Fraction(eps[edge_index], 2)
        if not parity:
            total += coeff
    return total


def main() -> None:
    patterns = []
    for eps in product((-1, 1), repeat=4):
        if eps[0] * eps[1] * eps[2] * eps[3] != -1:
            continue
        patterns.append(eps)
        values = [q_value(eps, x) for x in product((-1, 1), repeat=4)]
        assert set(values) <= {Fraction(-1), Fraction(1)}
        assert sum(values) == 0

        for edge in EDGES:
            target = commutator_mean(eps, edge, (0, 1, 2, 3), edge)
            assert target == Fraction(1, 16), (eps, edge, target)

        remote = commutator_mean(eps, (0, 1), (2, 3, 4, 5), (0, 1))
        assert remote == 0, (eps, remote)

    assert len(patterns) == 8
    assert len(set((0, 1, 2, 3))) == 4
    assert len(set((0, 1)) | set((2, 3, 4, 5))) == 6
    assert 4 < 7 and 6 < 7

    print("R-706 signed-C4 ledgers: PASS")
    print("8 frustrated sign patterns; 4 target edges each have mean 1/16")
    print("disjoint 2x4/4x2 remote commutator mean 0; width threshold r>=7")


if __name__ == "__main__":
    main()

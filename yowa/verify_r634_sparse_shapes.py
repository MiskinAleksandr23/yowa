#!/usr/bin/env python3
"""Finite audits for the combinatorial claims in R-634.

This is not evidence for the dynamical theorem.  It exhaustively checks, on
small instances, the overlap-graph greedy bound in Lemma 4.2 and checks the
Sidon difference assertion used in (10.4).
"""

from __future__ import annotations

from itertools import combinations


def difference_set(shape: frozenset[int]) -> frozenset[int]:
    return frozenset(a - b for a in shape for b in shape)


def supports_overlap(shape: frozenset[int], s: int, t: int) -> bool:
    return bool({h + s for h in shape} & {h + t for h in shape})


def greedy_disjoint(
    shape: frozenset[int], occurrences: frozenset[int]
) -> tuple[int, ...]:
    """Select a disjoint subfamily, deleting one closed neighborhood per step."""

    remaining = set(occurrences)
    selected: list[int] = []
    while remaining:
        t = min(remaining)
        selected.append(t)
        remaining = {
            u for u in remaining if not supports_overlap(shape, t, u)
        }
    return tuple(selected)


def audit_greedy_bound(max_coordinate: int = 6, window: int = 7) -> int:
    """Exhaust all small shapes and occurrence sets.

    The proved integer form is

        |selected| * |H-H| >= |occurrences|.
    """

    checks = 0
    coordinates = range(max_coordinate + 1)
    positions = tuple(range(window))
    for size in range(1, min(4, max_coordinate + 1) + 1):
        for raw_shape in combinations(coordinates, size):
            shape = frozenset(raw_shape)
            diff_size = len(difference_set(shape))
            for mask in range(1 << window):
                occurrences = frozenset(
                    positions[j] for j in range(window) if mask & (1 << j)
                )
                selected = greedy_disjoint(shape, occurrences)
                assert len(selected) * diff_size >= len(occurrences)
                for i, s in enumerate(selected):
                    for t in selected[i + 1 :]:
                        assert not supports_overlap(shape, s, t)
                checks += 1
    return checks


def superlacunary_shape(r: int, base: int) -> frozenset[int]:
    return frozenset([0] + [base**j for j in range(1, r)])


def audit_sidon_shapes(max_r: int = 8, max_base: int = 12) -> int:
    """Check that {0,L,...,L^(r-1)} has unique positive differences for L>=3."""

    checks = 0
    for r in range(2, max_r + 1):
        for base in range(3, max_base + 1):
            shape = superlacunary_shape(r, base)
            positive_differences = [
                a - b for a in shape for b in shape if a > b
            ]
            assert len(positive_differences) == len(set(positive_differences))

            # Equivalent translate-intersection formulation.
            for shift in difference_set(shape) - {0}:
                assert len(shape & {h + shift for h in shape}) <= 1
            checks += 1
    return checks


def main() -> None:
    greedy_checks = audit_greedy_bound()
    sidon_checks = audit_sidon_shapes()
    print(f"greedy overlap instances checked: {greedy_checks}")
    print(f"superlacunary Sidon shapes checked: {sidon_checks}")
    print("R-634 finite combinatorial audits passed")


if __name__ == "__main__":
    main()

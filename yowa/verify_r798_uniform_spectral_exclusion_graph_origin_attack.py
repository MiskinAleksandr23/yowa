#!/usr/bin/env python3
"""Exact finite checks for R-798.

The checker certifies the majority-window near-invariance formula, an exact
finite Fejer/Cesaro identity, the doubled full-top incidence ledger, and the
finite collision catalogue.  It does not certify uniform spectral exclusion
for literal graph rows, marked-scalar persistence, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r798_uniform_spectral_exclusion_graph_origin_attack.md"

PINNED = {
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "literal_graph_invariant_release_attack_r795.sha256":
        "2cf704bd9f493a640fe8ce8088b77887543a0b98eb4329448d3ffec369399aac",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "crossed_partition_gram_variance_attack_r799.sha256":
        "7f450c23a95a51938c94c350110341bb70e8dcba2645e0a0eef90246e2c73e23",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def majority(signs: tuple[int, ...]) -> int:
    total = sum(signs)
    assert total != 0
    return 1 if total > 0 else -1


def check_majority_near_invariance() -> None:
    # Exhaustive small-window check of the exact boundary-flip formula.
    for length in (1, 3, 5, 7, 9):
        disagreements = 0
        total = 0
        mean = 0
        for signs in product((-1, 1), repeat=length + 1):
            left = majority(signs[:-1])
            right = majority(signs[1:])
            disagreements += left != right
            mean += left
            total += 1
        probability = Fraction(disagreements, total)
        central = Fraction(comb(length - 1, (length - 1) // 2), 2 ** (length - 1))
        assert mean == 0
        assert probability == central / 2
        assert 4 * probability == 2 * central

    # The exact one-step squared norm decreases along odd lengths, while
    # every value remains positive (continuous near-invariant mass, not an
    # invariant vector).
    values = []
    for length in range(1, 1002, 2):
        value = Fraction(2 * comb(length - 1, (length - 1) // 2), 2 ** (length - 1))
        values.append(value)
    assert all(value > 0 for value in values)
    assert all(right < left for left, right in zip(values, values[1:]))
    assert values[-1] < Fraction(1, 12)

    # Squared telescoping bound for one fixed Cesaro scale.
    length = 10_001
    one_step_sq = Fraction(2 * comb(length - 1, (length - 1) // 2), 2 ** (length - 1))
    cesaro_length = 2
    distance_sq_bound = Fraction((cesaro_length + 1) ** 2, 4) * one_step_sq
    assert distance_sq_bound < Fraction(1, 16)


def check_exact_fejer_identity() -> None:
    size = 17
    vector = tuple(Fraction((7 * x + 3) % 13 - 6) for x in range(size))
    vector = tuple(value - sum(vector, Fraction(0)) / size for value in vector)

    def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
        return sum((a * b for a, b in zip(left, right)), Fraction(0)) / size

    def shift(amount: int) -> tuple[Fraction, ...]:
        return tuple(vector[(x + amount) % size] for x in range(size))

    for length in (1, 2, 5, 11):
        average = tuple(
            sum((shift(a)[x] for a in range(1, length + 1)), Fraction(0)) / length
            for x in range(size)
        )
        direct = inner(average, average)
        correlation_sum = sum(
            (inner(shift(a), shift(b)) for a in range(1, length + 1) for b in range(1, length + 1)),
            Fraction(0),
        ) / (length * length)
        assert direct == correlation_sum


def check_doubled_full_top_ledger() -> None:
    groups = tuple(range(4))
    roles = tuple(range(4))
    copies = (0, 1)
    occurrences = {(group, role, copy) for group in groups for role in roles for copy in copies}
    assert len(occurrences) == 8 * len(roles)

    # Pair the lag-zero and lag-k copies at each old vertex.  All four old
    # moving-half endpoint groups and every original role remain.
    grouped = {(group, role) for group, role, _copy in occurrences}
    assert len(grouped) == 4 * len(roles)
    assert {group for group, _role in grouped} == set(groups)
    assert {role for _group, role in grouped} == set(roles)
    assert all(sum(role == candidate for _group, role in grouped) == 4 for candidate in roles)


def check_finite_collision_catalogue() -> None:
    times = (3, 17, 44, 90, 151)
    exceptional = {right - left for left in times for right in times}
    assert len(exceptional) <= len(times) ** 2
    for lag in range(-200, 201):
        has_collision = any(left + lag == right for left in times for right in times)
        assert has_collision == (lag in exceptional)


def check_fixed_mark_stress() -> None:
    # A fixed independent centered mark has constant correlation delta with
    # delta*m + beta*H, while the H lane retains its near-invariant energy.
    delta = Fraction(2, 5)
    beta = Fraction(3, 7)
    length = 5
    inner_mark = Fraction(0)
    h_energy = Fraction(0)
    total = 0
    for mark, *window in product((-1, 1), repeat=length + 1):
        h_value = majority(tuple(window))
        y_value = delta * mark + beta * h_value
        inner_mark += mark * y_value
        h_energy += (beta * h_value) ** 2
        total += 1
    assert inner_mark / total == delta
    assert h_energy / total == beta**2


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "matrix spectral measure",
        "sigma_(mathbf j)({1})=0",
        "doubled physical row",
        "four-group moving-half row function",
        "before grouping it has eight endpoint groups",
        "majority windows are not literal fixed-complexity graph-row products",
        "g_graph-full-top-uniform-spectral-exclusion",
        "only a subgate",
        "crossed `4+4` partitions",
        "`36` versus `16`",
        "clean direct sufficient spectral statement",
        "initial row-tail cutoff `j_0`",
        "beyond both `j_0` and the graph-approximation threshold `n(m,epsilon)`",
        "uniform spectral exclusion alone therefore cannot force `e_d^inv=0` at one fixed depth",
        "r-799 supplies a different across-depth argument",
        "centered interchange plus licensed persistent continuation",
        "no universal multiple-mixing theorem",
        "no graph-origin counterexample is claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "actual theorem -> g_graph-full-top-uniform-spectral-exclusion; open",
        "uniform spectral exclusion alone forces `e_d^inv=0`",
        "majority windows are literal fixed-complexity graph-row products",
        "sixteen endpoint groups",
        "weakest graph-specific bounds for the centered half",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_majority_near_invariance()
    check_exact_fejer_identity()
    check_doubled_full_top_ledger()
    check_finite_collision_catalogue()
    check_fixed_mark_stress()
    check_report_scope()
    print("R798 uniform spectral-exclusion graph-origin checks: PASS")
    print("Scope: centered/interchange subgate only; R799 handles residual across depth")


if __name__ == "__main__":
    main()

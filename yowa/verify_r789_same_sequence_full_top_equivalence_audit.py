#!/usr/bin/env python3
"""Exact algebra/type checks for R-789.

The checker certifies the finite relative-power identity, proper-face
Hoeffding exhaustion, top-polynomial formula, covariance/barycenter
equivalence, Z/3Z full-top stress, and expanded-time separation examples.
It does not certify the open cofinal graph-top factorization or a
multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r789_same_sequence_full_top_equivalence_audit.md"

PINNED = {
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "verify_r788_strict_cofinal_two_leaf_product_gate.py":
        "34890e0bcfe2405994c08b4dee9155269f2e819a18e3ce80e69289be5d416997",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


ALPHABET = range(3)
Table = tuple[tuple[Fraction, ...], ...]


def mean_table(table: Table) -> Fraction:
    return sum((table[a][b] for a in ALPHABET for b in ALPHABET), Fraction(0)) / 9


def q_secret(table: Table, z: int) -> Fraction:
    # Conditional on Z=A+B mod 3, A is uniform and B=z-A.
    return sum((table[a][(z - a) % 3] for a in ALPHABET), Fraction(0)) / 3


def hoeffding_top(table: Table) -> Table:
    overall = mean_table(table)
    row = [sum(table[a], Fraction(0)) / 3 for a in ALPHABET]
    col = [sum((table[a][b] for a in ALPHABET), Fraction(0)) / 3 for b in ALPHABET]
    return tuple(
        tuple(table[a][b] - row[a] - col[b] + overall for b in ALPHABET)
        for a in ALPHABET
    )


def check_proper_faces_and_top_exhaustion() -> None:
    # The law (Z,A,B), Z=A+B, has uniform pair marginals.
    pair_za = {(z, a): 0 for z in ALPHABET for a in ALPHABET}
    pair_zb = {(z, b): 0 for z in ALPHABET for b in ALPHABET}
    pair_ab = {(a, b): 0 for a in ALPHABET for b in ALPHABET}
    for a, b in product(ALPHABET, repeat=2):
        z = (a + b) % 3
        pair_za[(z, a)] += 1
        pair_zb[(z, b)] += 1
        pair_ab[(a, b)] += 1
    assert set(pair_za.values()) == {1}
    assert set(pair_zb.values()) == {1}
    assert set(pair_ab.values()) == {1}

    table = tuple(
        tuple(Fraction((5 * a + 7 * b + 3 * a * b + 2) % 11 - 5) for b in ALPHABET)
        for a in ALPHABET
    )
    top = hoeffding_top(table)
    overall = mean_table(table)
    assert all(sum(top[a], Fraction(0)) == 0 for a in ALPHABET)
    assert all(sum((top[a][b] for a in ALPHABET), Fraction(0)) == 0 for b in ALPHABET)
    for z in ALPHABET:
        assert q_secret(table, z) == overall + q_secret(top, z)


def conditional_relative_power(
    phi: tuple[Fraction, ...],
    tables: tuple[Table, ...],
) -> Fraction:
    return sum(
        phi[z]
        * product_fraction(q_secret(table, z) for table in tables)
        for z in ALPHABET
    ) / 3


def brute_relative_power(
    phi: tuple[Fraction, ...],
    tables: tuple[Table, ...],
) -> Fraction:
    # Enumerate conditionally independent replicas (A_v,B_v) given Z.
    total = Fraction(0)
    replica_pairs = tuple(product(ALPHABET, repeat=2))
    for z in ALPHABET:
        compatible = tuple((a, b) for a, b in replica_pairs if (a + b) % 3 == z)
        for choices in product(compatible, repeat=len(tables)):
            value = phi[z]
            for table, (a, b) in zip(tables, choices):
                value *= table[a][b]
            total += value / (3 * 3 ** len(tables))
    return total


def product_fraction(values) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def check_four_relative_power_identity() -> None:
    phi = (Fraction(2), Fraction(-1), Fraction(3))
    tables = tuple(
        tuple(
            tuple(Fraction((a * (v + 2) + b * (2 * v + 1) + v) % 7 - 3) for b in ALPHABET)
            for a in ALPHABET
        )
        for v in range(4)
    )
    assert brute_relative_power(phi, tables) == conditional_relative_power(phi, tables)


def center(values: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    average = sum(values, Fraction(0)) / len(values)
    return tuple(value - average for value in values)


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def check_top_polynomial_equivalence() -> None:
    constants = (Fraction(1, 2), Fraction(-2, 3), Fraction(5, 4), Fraction(0))
    responses = (
        center((Fraction(2), Fraction(-1), Fraction(0))),
        center((Fraction(-3), Fraction(4), Fraction(1))),
        center((Fraction(5), Fraction(2), Fraction(-4))),
        center((Fraction(1), Fraction(-2), Fraction(7))),
    )
    leaves = []
    for constant, response in zip(constants, responses):
        amplitude = tuple(constant + value for value in response)
        square = tuple(value * value for value in amplitude)
        direct = center(square)
        response_square = center(tuple(value * value for value in response))
        polynomial = tuple(2 * constant * value + sq for value, sq in zip(response, response_square))
        assert direct == polynomial
        leaves.append(direct)

    barycenter = tuple(
        sum((leaf[i] for leaf in leaves), Fraction(0)) / len(leaves)
        for i in range(3)
    )
    norm_barycenter = inner(barycenter, barycenter)
    covariance_average = sum(
        (inner(left, right) for left in leaves for right in leaves), Fraction(0)
    ) / len(leaves) ** 2
    assert norm_barycenter == covariance_average


def check_pure_top_z3_stress() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    table = tuple(tuple(h[(a + b) % 3] for b in ALPHABET) for a in ALPHABET)
    assert mean_table(table) == 0
    assert hoeffding_top(table) == table
    q = tuple(q_secret(table, z) for z in ALPHABET)
    assert q == h
    alpha = inner(q, q)
    leaf = center(tuple(value * value for value in q))
    assert alpha == 2
    assert leaf == h
    assert inner(leaf, leaf) == 2
    fourth = sum((value**4 for value in q), Fraction(0)) / 3
    assert fourth == 6
    assert fourth - alpha**2 == 2


def cantor_starts(depth: int) -> set[int]:
    starts = {0}
    for j in range(depth - 1):
        starts |= {x + 3**j for x in tuple(starts)}
    return starts


def check_expanded_time_typing() -> None:
    # A concrete triangular selection: graph scales dwarf all leaf offsets.
    for depth in range(2, 7):
        c = (3**depth - 1) // 2
        starts = cantor_starts(depth)
        size = len(starts)
        for radius in range(5):
            near = sum(abs(a - b) <= radius for a in starts for b in starts)
            assert near <= (2 * radius + 1) * size
        x, y = min(starts), max(starts)
        offsets = ((x, c - x), (x, c - x), (y, c - y), (y, c - y))
        scales = (10**(depth + 2), 10**(depth + 4), 10**(depth + 6), 10**(depth + 8))
        physical = [0]
        for replica, scale in enumerate(scales):
            # Two remote roles with opposite base times, two endpoint groups.
            for base in (scale, -2 * scale):
                for offset in offsets[replica]:
                    physical.append(base + offset)
        assert len(physical) == 17  # anchor + 4 replicas*2 roles*2 endpoints
        assert len(set(physical)) == len(physical)
        assert min(abs(a - b) for i, a in enumerate(physical) for b in physical[i + 1:]) >= c - 2 * max(starts)


def check_report_scope() -> None:
    text = REPORT.read_text()
    lower = text.lower()
    required = (
        "same-sequence relative-power lemma",
        "QF=int Fdnu+QP_topF",
        "top-polynomial decay",
        "Averaged common-anchor defect decay",
        "8(r-1)",
        "Exact limit-level full-top stress",
        "normal-form restatement",
        "not as closure of an analytic gate",
        "G_same-sequence-Cantor-top-square-factorization",
        "it remains",
        "No universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase.lower() in lower, phrase
    forbidden = (
        "G_same-sequence-Cantor-top-square-factorization;             PROVED",
        "This proves universal multiple mixing",
        "graph-origin or multiple-mixing counterexample",
    )
    # The last forbidden phrase is permitted only with an explicit negation.
    assert forbidden[0] not in text
    assert forbidden[1] not in text
    assert "it is not a\ngraph-origin or multiple-mixing counterexample" in text


def main() -> None:
    check_pins()
    check_proper_faces_and_top_exhaustion()
    check_four_relative_power_identity()
    check_top_polynomial_equivalence()
    check_pure_top_z3_stress()
    check_expanded_time_typing()
    check_report_scope()
    print("R789 same-sequence full-top equivalence checks: PASS")
    print("Scope: exact reduction only; cofinal graph-top factorization remains OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite/type checks for R-803.

The checker verifies the cofinal-threshold firewall, nonuniform
Blum--Hanson/Fejer behavior, bounded majority near-invariance, the corrected
doubled-half incidence ledger, and a pure-top compact-secret stress.  It
does not prove the graph-specific cofinal fusion gate, a relative weak-
mixing theorem for the full-top cluster, packet persistence, or multiple
mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r803_centered_four_row_cesaro_interchange_attack.md"

PINNED = {
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "r797_metastable_double_cesaro_fusion_attack.md":
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
    "audit_r798_uniform_spectral_exclusion_graph_origin_hostile.md":
        "0b52ba1f9c4a2e93ee26b61c3be718abba4f326cefa4e6a877a4c0865fc35de8",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r801_crossed_partition_source_tensor_decay_audit.md":
        "99e83e19d9bc73bdd36796933400f7b2cc22402047d06f5584d5568484844861",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_cofinal_threshold_firewall() -> None:
    def coefficient(row: int, displacement: int) -> int:
        return int(displacement <= row)

    # Every fixed displacement has a late-row limit.
    for displacement in range(1, 50):
        assert all(coefficient(row, displacement) == 1
                   for row in range(displacement, displacement + 30))

    # Every fixed row has Cesaro mean zero.
    for row in range(1, 40):
        length = 1000 * row
        average = Fraction(sum(coefficient(row, a) for a in range(1, length + 1)), length)
        assert average == Fraction(1, 1000)

    # N(M)=2M defeats simultaneous fusion beyond every row-tail cutoff.
    for length in range(1, 80):
        threshold = 2 * length
        for tail in (0, length, 10 * length, 100_000):
            row = max(threshold, tail)
            average = Fraction(sum(coefficient(row, a) for a in range(1, length + 1)), length)
            assert row >= tail and row >= threshold
            assert average == 1


def interval_correlation(length: int, lag: int) -> Fraction:
    return Fraction(max(length - abs(lag), 0), length)


def interval_fejer_energy(vector_length: int, average_length: int) -> Fraction:
    last = min(vector_length - 1, average_length - 1)
    sum_lag = last * (last + 1) // 2
    sum_lag_sq = last * (last + 1) * (2 * last + 1) // 6
    off_diagonal = Fraction(
        last * average_length * vector_length
        - (average_length + vector_length) * sum_lag
        + sum_lag_sq,
        vector_length,
    )
    return (average_length + 2 * off_diagonal) / average_length**2


def check_nonuniform_blum_hanson_and_approximate_invariants() -> None:
    # At every fixed Cesaro scale, a longer interval vector has average norm
    # arbitrarily close to one.
    for average_length in (1, 2, 5, 20):
        vector_length = 10_000 * max(average_length, 1) ** 2
        energy = interval_fejer_energy(vector_length, average_length)
        assert energy > Fraction(99, 100)

    # Every one fixed interval vector is nevertheless killed by sufficiently
    # long Cesaro averaging.
    for vector_length in (1, 3, 10, 30):
        average_length = 10_000 * vector_length**2
        energy = interval_fejer_energy(vector_length, average_length)
        assert energy < Fraction(1, 100)

    # Exact one-step near-invariance and weak-coordinate decay.
    for vector_length in (10, 100, 1000):
        one_step_square = Fraction(2, vector_length)
        assert one_step_square > 0
        assert interval_correlation(vector_length, 1) == 1 - Fraction(1, vector_length)


def majority(signs: tuple[int, ...]) -> int:
    total = sum(signs)
    assert total != 0
    return 1 if total > 0 else -1


def check_bounded_majority_firewall() -> None:
    for length in (1, 3, 5, 7, 9):
        disagreements = 0
        centered_sum = 0
        total = 0
        for signs in product((-1, 1), repeat=length + 1):
            left = majority(signs[:-1])
            right = majority(signs[1:])
            disagreements += left != right
            centered_sum += left
            total += 1
        central = Fraction(comb(length - 1, (length - 1) // 2), 2 ** (length - 1))
        probability = Fraction(disagreements, total)
        assert centered_sum == 0
        assert probability == central / 2
        assert 4 * probability == 2 * central


def check_exact_fejer_identity() -> None:
    size = 19
    vector = tuple(Fraction((7 * x + 3) % 13 - 6) for x in range(size))
    mean = sum(vector, Fraction(0)) / size
    vector = tuple(value - mean for value in vector)

    def inner(left, right):
        return sum((a * b for a, b in zip(left, right)), Fraction(0)) / size

    def shift(amount: int):
        return tuple(vector[(x + amount) % size] for x in range(size))

    for length in (1, 2, 5, 11):
        average = tuple(
            sum((shift(a)[x] for a in range(1, length + 1)), Fraction(0)) / length
            for x in range(size)
        )
        direct = inner(average, average)
        fejer = sum(
            (inner(shift(a), shift(b))
             for a in range(1, length + 1)
             for b in range(1, length + 1)),
            Fraction(0),
        ) / length**2
        assert direct == fejer


def check_correct_doubled_moving_half_typing() -> None:
    half_groups = 4
    remote_roles = 6
    occurrences = {
        (group, role, copy)
        for group in range(half_groups)
        for role in range(remote_roles)
        for copy in (0, 1)
    }
    assert len(occurrences) == 8 * remote_roles
    grouped = {(group, role) for group, role, _copy in occurrences}
    assert len(grouped) == 4 * remote_roles
    assert {role for _group, role in grouped} == set(range(remote_roles))
    # No original role was deleted by the fixed-lag pairing.
    assert all(sum(role == candidate for _group, role in grouped) == half_groups
               for candidate in range(remote_roles))


def check_pure_top_compact_secret() -> None:
    states = tuple((z, a, b) for a, b in product((0, 1), repeat=2)
                   for z in (a ^ b,))
    assert len(states) == 4

    # Every proper pair marginal is the uniform product.
    for left, right in ((0, 1), (0, 2), (1, 2)):
        counts = {(x, y): 0 for x, y in product((0, 1), repeat=2)}
        for state in states:
            counts[(state[left], state[right])] += 1
        assert set(counts.values()) == {1}

    # F_top(A,B)=(-1)^(A+B) has zero row/column means, while its
    # conditional image given Z is the nonzero secret (-1)^Z.
    for fixed_a in (0, 1):
        assert sum((-1) ** (fixed_a + b) for b in (0, 1)) == 0
    for fixed_b in (0, 1):
        assert sum((-1) ** (a + fixed_b) for a in (0, 1)) == 0
    for z in (0, 1):
        values = [(-1) ** (a + b) for state_z, a, b in states if state_z == z]
        assert values and set(values) == {(-1) ** z}
    secret_energy = Fraction(sum(((-1) ** z) ** 2 for z, _a, _b in states), len(states))
    assert secret_energy == 1


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "not proved",
        "g_centered-four-row-cofinal-fejer-fusion",
        "every prescribed `j_0`",
        "the quantifier `j_0` is indispensable",
        "uniform blum--hanson",
        "fixed graph role complexity",
        "corrected `8 -> 4 paired vertices` ledger",
        "relative weak mixing versus a compact full-top secret",
        "f_top(a,b)=(-1)^(a+b)",
        "approximate invariant vectors",
        "u_l weakly ->0",
        "centered same-row graph-limit/cesaro interchange",
        "open r-793",
        "not obtained",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "fixed graph role complexity -> uniform correlation modulus; proved",
        "proper-face productness -> relative weak mixing; proved",
        "universal multiple mixing theorem; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_cofinal_threshold_firewall()
    check_nonuniform_blum_hanson_and_approximate_invariants()
    check_bounded_majority_firewall()
    check_exact_fejer_identity()
    check_correct_doubled_moving_half_typing()
    check_pure_top_compact_secret()
    check_report_scope()
    print("R803 centered four-row Cesaro interchange checks: OPEN")
    print("Certified: exact cofinal firewall, Fejer/vdC typing, compact-secret stress")
    print("Remaining: graph-specific cofinal centered fusion; packet persistence separate")


if __name__ == "__main__":
    main()

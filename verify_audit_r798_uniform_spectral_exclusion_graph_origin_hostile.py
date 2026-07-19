#!/usr/bin/env python3
"""Independent hostile re-audit checks for repaired R-798.

This checker verifies the spectral-atom identity in a finite model, the
majority and fixed-mark formulas, the repaired R-795 half/double endpoint
ledger, the repaired cofinal-tail quantifier and sufficient-only wording,
and the centered-versus-R-799 across-depth scope.
It does not prove graph-origin uniform spectral exclusion, the crossed
partition identity, R-794, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r798_uniform_spectral_exclusion_graph_origin_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r798_uniform_spectral_exclusion_graph_origin_attack.py"
PRIMARY_MANIFEST = ROOT / "uniform_spectral_exclusion_graph_origin_attack_r798.sha256"
AUDIT = ROOT / "audit_r798_uniform_spectral_exclusion_graph_origin_hostile.md"

PINNED = {
    PRIMARY.name:
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    PRIMARY_CHECKER.name:
        "ae96c3c741dfd44e28855d2b2b5a013316afdd935df5184c6d8da60e1b708d3c",
    PRIMARY_MANIFEST.name:
        "45011414e13b53f313c8358e7e707f62961bfaddf8f9ba0497c56492384b0fb1",
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "audit_r795_literal_graph_invariant_release_hostile.md":
        "1d7ca434d3b40a9d00753cc769698da08fdb16577f917197aeb4d919f0ce67d5",
    "r797_metastable_double_cesaro_fusion_attack.md":
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
    "audit_r797_metastable_double_cesaro_fusion_hostile.md":
        "f375f636627a25868f85b6f5aa43e7e87d5a6fa381258ff6a1f1c763b79ad35d",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha(ROOT / name) == expected, name


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    assert len(left) == len(right)
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def shift(vector: tuple[Fraction, ...], amount: int) -> tuple[Fraction, ...]:
    size = len(vector)
    return tuple(vector[(x + amount) % size] for x in range(size))


def check_matrix_atom_and_fejer_identity() -> None:
    # On one finite ergodic cycle the invariant projection is the constant
    # projection.  Centered entries therefore have zero atom Gram matrix.
    size = 11
    rows = []
    for multiplier, offset in ((3, 1), (5, 2), (7, 4)):
        raw = tuple(Fraction((multiplier * x + offset) % 9 - 4) for x in range(size))
        mean = sum(raw, Fraction(0)) / size
        centered = tuple(value - mean for value in raw)
        assert sum(centered, Fraction(0)) == 0
        rows.append(centered)

    invariant_projections = [tuple(sum(row, Fraction(0)) / size for _ in row) for row in rows]
    atom_matrix = tuple(
        tuple(inner(left, right) for right in invariant_projections)
        for left in invariant_projections
    )
    assert all(value == 0 for row in atom_matrix for value in row)

    # Direct finite Fejer identity for every matrix entry.
    for length in (1, 2, 5, 9):
        averages = []
        for row in rows:
            averages.append(tuple(
                sum((shift(row, a)[x] for a in range(1, length + 1)), Fraction(0)) / length
                for x in range(size)
            ))
        for ell, left in enumerate(rows):
            for m, right in enumerate(rows):
                direct = inner(averages[ell], averages[m])
                correlations = sum(
                    (inner(shift(left, a), shift(right, b))
                     for a in range(1, length + 1)
                     for b in range(1, length + 1)),
                    Fraction(0),
                ) / length**2
                assert direct == correlations


def majority(signs: tuple[int, ...]) -> int:
    total = sum(signs)
    assert total != 0
    return 1 if total > 0 else -1


def check_majority_probability_norm_and_continuity() -> None:
    for length in (1, 3, 5, 7, 9):
        disagreements = 0
        mean = 0
        total = 0
        for signs in product((-1, 1), repeat=length + 1):
            left = majority(signs[:-1])
            right = majority(signs[1:])
            disagreements += left != right
            mean += left
            total += 1
        probability = Fraction(disagreements, total)
        central = Fraction(comb(length - 1, (length - 1) // 2), 2 ** (length - 1))
        norm_square = 4 * probability
        assert mean == 0
        assert probability == central / 2
        assert norm_square == 2 * central

        # For displacement at least the window length, the centered windows
        # use disjoint Bernoulli coordinates and their correlation is zero.
        # Hence each finite-window spectral measure has a finite Fourier
        # density and in particular no invariant atom.
        independent_correlation = Fraction(sum(
            majority(left) * majority(right)
            for left in product((-1, 1), repeat=length)
            for right in product((-1, 1), repeat=length)
        ), 2 ** (2 * length))
        assert independent_correlation == 0

    # At each fixed Cesaro scale, the telescoping bound can be made small by
    # choosing the odd window after the scale.
    length = 100_001
    one_step_square = Fraction(
        2 * comb(length - 1, (length - 1) // 2),
        2 ** (length - 1),
    )
    for cesaro_length in (1, 2, 5):
        difference_square_bound = Fraction((cesaro_length + 1) ** 2, 4) * one_step_square
        assert difference_square_bound < Fraction(1, 20)


def check_fixed_mark_stress() -> None:
    delta = Fraction(2, 5)
    beta = Fraction(3, 7)
    length = 5
    mark_pairing = Fraction(0)
    cross_pairing = Fraction(0)
    moving_energy = Fraction(0)
    total = 0
    for mark, *window in product((-1, 1), repeat=length + 1):
        h = majority(tuple(window))
        y = delta * mark + beta * h
        mark_pairing += mark * y
        cross_pairing += mark * h
        moving_energy += (beta * h) ** 2
        total += 1
    assert cross_pairing / total == 0
    assert mark_pairing / total == delta
    assert moving_energy / total == beta**2


def check_correct_doubled_half_ledger() -> None:
    # R-794/R-795: A and A' each contain two graph replicas.  D or E, and
    # hence one K or H half, therefore has four endpoint groups.
    replicas_per_endpoint_variable = 2
    endpoint_variables = 2  # A and A'
    half_groups = replicas_per_endpoint_variable * endpoint_variables
    assert half_groups == 4

    remote_roles = 5
    half_occurrences = {(group, role) for group in range(half_groups)
                        for role in range(remote_roles)}
    doubled = {(group, role, copy) for group, role in half_occurrences
               for copy in (0, 1)}
    assert len(half_occurrences) == 4 * remote_roles
    assert len(doubled) == 8 * remote_roles

    # Pairing lagged colors retains four old group-role vertices and every
    # remote role; it does not turn the term into a proper role face.
    grouped = {(group, role) for group, role, _copy in doubled}
    assert len(grouped) == 4 * remote_roles
    assert {role for _group, role in grouped} == set(range(remote_roles))

    primary = PRIMARY.read_text()
    primary_lower = primary.lower()
    primary_checker = PRIMARY_CHECKER.read_text()
    assert "fixed centered four-group moving-half row function" in primary_lower
    assert "before grouping it has eight endpoint groups" in primary_lower
    assert "groups = tuple(range(4))" in primary_checker
    assert "sixteen endpoint groups" not in primary
    assert "groups = tuple(range(8))" not in primary_checker


def check_repaired_cofinal_tail_quantifier() -> None:
    # A noncofinal good-row predicate satisfies the old epsilon,L skeleton
    # but fails after one arbitrary row tail, confirming that J_0 is needed.
    def threshold(_length: int) -> int:
        return 1

    def good(length: int, row: int) -> bool:
        return length >= 1 and row == 2

    for lower_translation_scale in range(1, 30):
        length = lower_translation_scale
        row = 2
        assert length >= lower_translation_scale
        assert row >= threshold(length)
        assert good(length, row)

    tail_cutoff = 3
    for length in range(1, 30):
        assert not any(
            good(length, row)
            for row in range(max(tail_cutoff, threshold(length)), 100)
        )

    primary = " ".join(PRIMARY.read_text().lower().split())
    assert "initial row-tail cutoff `j_0`" in primary
    assert "beyond both `j_0` and the graph-approximation threshold `n(m,epsilon)`" in primary


def check_centered_scope_and_crossed_residual() -> None:
    h = (2, -1, -1)
    q2 = Fraction(sum(value**2 for value in h), len(h))
    q4 = Fraction(sum(value**4 for value in h), len(h))
    assert q2 == 2
    assert q4 == 6
    assert q4**2 == 36
    assert q2**4 == 16
    assert q4**2 - q2**4 == 20

    # A centered Cesaro contribution may be zero while the crossed constant
    # remains nonzero; Fejer control cannot see this constant.
    centered_average = 0
    residual = q4**2 - q2**4
    assert centered_average + residual == 20


def check_report_scope() -> None:
    primary = " ".join(PRIMARY.read_text().lower().split())
    audit = AUDIT.read_text()
    for phrase in (
        "matrix spectral measure",
        "sigma_(mathbf j)({1})=0",
        "majority windows are not literal fixed-complexity graph-row products",
        "only a subgate",
        "clean direct sufficient spectral statement",
        "initial row-tail cutoff `j_0`",
        "crossed `4+4` partitions",
        "r-799 supplies a different across-depth argument",
        "uniform spectral exclusion alone therefore cannot force `e_d^inv=0`",
        "no graph-origin counterexample is claimed",
    ):
        assert phrase in primary, phrase

    for phrase in (
        "PASS AFTER REPAIR",
        "exactly `4 -> 8 -> 4`",
        "one K or H half:                    4 groups",
        "new `J_0` quantifier closes the earlier cofinality defect",
        "G_graph-full-top-metastable-Fejer",
        "not a proved weakest premise",
        "36-16=20",
        "R-799 represents the\nresidual as a source-tensor variance",
        "No\nprimary file was modified by this re-audit",
    ):
        assert phrase in audit, phrase

    for phrase in (
        "sixteen endpoint groups",
        "weakest graph-specific bounds for the centered half",
    ):
        assert phrase not in primary, phrase


def main() -> None:
    check_pins_and_primary_manifest()
    check_matrix_atom_and_fejer_identity()
    check_majority_probability_norm_and_continuity()
    check_fixed_mark_stress()
    check_correct_doubled_half_ledger()
    check_repaired_cofinal_tail_quantifier()
    check_centered_scope_and_crossed_residual()
    check_report_scope()
    print("Hostile R798 uniform spectral-exclusion re-audit: PASS AFTER REPAIR")
    print("REPAIRED: 4->8->4 ledger, J_0 cofinality, sufficient wording, R799 scope")


if __name__ == "__main__":
    main()

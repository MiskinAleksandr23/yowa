#!/usr/bin/env python3
"""Independent exact checks for the corrected R-824 bundle.

The checker pins the frozen primary, exhibits a bounded pure-top finite
tensor for which finite graph substitution is not an isometry but becomes
asymptotically isometric, rechecks the trace/relative-square normalization,
and checks the limiting-only augmentation and abstract compression ledgers.

It does not prove saturation, legal response-minimal payload compression,
an attained decoder contradiction, multiple mixing, or a counterexample.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r824_marked_average_gamma_saturation_attack.md"
AUDIT_REPORT = ROOT / "audit_r824_marked_average_gamma_saturation_hostile.md"

PINNED = {
    "r824_marked_average_gamma_saturation_attack.md":
        "4ede947307a1ec5073ae8861740c0748c813bd28f6922bcd9f93e3310c4c870e",
    "verify_r824_marked_average_gamma_saturation_attack.py":
        "a6480628ea6fd1fe6d94cddc3a1a349491ae4a67e789abd113f5470e7b6eeb0f",
    "marked_average_gamma_saturation_r824.sha256":
        "d9350291db317e4e274cf0d0aa31a82f620d5b6c2a42702462c929dc34de9045",
    "r817_graph_origin_norm_attainment_attack.md":
        "fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d",
    "audit_r817_graph_origin_norm_attainment_hostile.md":
        "e4ab25e8a98ead0393edaacf9f7ccc867b8b58bd9e75787717826c6a1731db2d",
    "r791_carre_du_champ_multiplicative_domain_attack.md":
        "d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "r812_physical_replica_invariant_secret_unification_attack.md":
        "09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def symmetric_difference(left: frozenset[int], right: frozenset[int]):
    return left ^ right


def shift_support(support: frozenset[int], amount: int):
    return frozenset(index + amount for index in support)


def graph_pullback(tensor, row_index: int):
    # The two remote graph times are (j,2j).  A product Walsh character
    # (A,B) pulls back to the one-source character (A+j) xor (B+2j).
    result = defaultdict(F)
    for (left, right), coefficient in tensor.items():
        support = symmetric_difference(
            shift_support(left, row_index),
            shift_support(right, 2 * row_index),
        )
        result[support] += coefficient
    return {support: coefficient for support, coefficient in result.items()
            if coefficient}


def inner(left, right) -> F:
    return sum(coefficient * right.get(key, 0)
               for key, coefficient in left.items())


def norm_squared(vector) -> F:
    return inner(vector, vector)


def subtract(left, right):
    result = defaultdict(F)
    for key, value in left.items():
        result[key] += value
    for key, value in right.items():
        result[key] -= value
    return {key: value for key, value in result.items() if value}


def check_literal_pullback_nonisometry_and_limit() -> None:
    # h=r_0(y)r_0(z)-r_1(y)r_-1(z) is a bounded pure-top finite tensor.
    tensor = {
        (frozenset({0}), frozenset({0})): F(1),
        (frozenset({1}), frozenset({-1})): F(-1),
    }
    product_norm = sum(coefficient * coefficient
                       for coefficient in tensor.values())
    assert product_norm == 2

    first = graph_pullback(tensor, 1)
    assert first == {}
    assert norm_squared(first) == 0 != product_norm

    for row_index in range(2, 20):
        pulled = graph_pullback(tensor, row_index)
        assert norm_squared(pulled) == product_norm

    # Two sufficiently separated rows are orthogonal.  With product-cluster
    # top channel Q=0, half the squared difference is the full defect 2.
    left = graph_pullback(tensor, 20)
    right = graph_pullback(tensor, 70)
    assert inner(left, right) == 0
    assert norm_squared(subtract(left, right)) / 2 == product_norm

    # Repeating the identical row makes the difference kernel exactly zero,
    # independently of the failure of product-space isometry.
    assert norm_squared(subtract(left, left)) == 0


def conditional_mean(vector, labels):
    sums = defaultdict(F)
    counts = defaultdict(int)
    for value, label in zip(vector, labels):
        sums[label] += value
        counts[label] += 1
    return tuple(sums[label] / counts[label] for label in labels)


def mean_square(vector) -> F:
    return sum(value * value for value in vector) / len(vector)


def check_trace_relative_square_normalization() -> None:
    labels = (0, 0, 0, 1, 1, 1)
    leaves = (
        (F(3), F(-2), F(1), F(4), F(0), F(-1)),
        (F(1), F(5), F(-3), F(2), F(-2), F(0)),
    )
    weights = (F(2, 5), F(3, 5))

    trace_k = sum(weight * mean_square(leaf)
                  for weight, leaf in zip(weights, leaves))
    trace_qkq = sum(
        weight * mean_square(conditional_mean(leaf, labels))
        for weight, leaf in zip(weights, leaves)
    )
    defect = trace_k - trace_qkq
    assert defect > 0

    # Each anchor fiber has mass 1/2 and each ordered conditional pair has
    # mass 1/9, hence every within-fiber ordered pair has total mass 1/18.
    relative = F(0)
    for first in range(6):
        for second in range(6):
            if labels[first] != labels[second]:
                continue
            kernel = sum(
                weight * (leaf[first] - leaf[second]) ** 2 / 2
                for weight, leaf in zip(weights, leaves)
            )
            relative += kernel / 18
    assert relative == defect


def diagonal_channel(q, vector):
    return tuple(multiplier * value for multiplier, value in zip(q, vector))


def dot(left, right) -> F:
    return sum(a * b for a, b in zip(left, right))


def check_mark_only_controls_output_energy() -> None:
    q = (F(4, 5), F(1, 3), F(0))
    leaves = ((F(2), F(-1), F(4)), (F(-3), F(2), F(1)))
    weights = (F(1, 4), F(3, 4))
    mark = (F(2), F(-1), F(3))
    output_trace = sum(
        weight * dot(diagonal_channel(q, leaf),
                     diagonal_channel(q, leaf))
        for weight, leaf in zip(weights, leaves)
    )
    input_trace = sum(weight * dot(leaf, leaf)
                      for weight, leaf in zip(weights, leaves))
    marked = sum(
        weight * dot(mark, tuple(value * value
                                 for value in diagonal_channel(q, leaf)))
        for weight, leaf in zip(weights, leaves)
    )
    assert output_trace > 0
    assert marked != 0
    assert input_trace - output_trace > 0


def check_limiting_only_augmentation_and_compression() -> None:
    rho = F(2, 3)
    old = (F(5, 4), F(0))
    epsilon = F(3, 11)
    augmented = (old[0], epsilon)

    def q(vector):
        return (rho * vector[0], F(0))

    # The limiting response sees only Qh and is unchanged.
    assert q(old) == q(augmented)
    old_defect = dot(old, old) - dot(q(old), q(old))
    augmented_defect = dot(augmented, augmented) - dot(q(augmented), q(augmented))
    assert augmented_defect == old_defect + epsilon * epsilon

    # Raw input squares are changed; no finite-row equality is claimed.
    assert tuple(value * value for value in old) != tuple(
        value * value for value in augmented)

    # The abstract response-minimal projection drops the kernel coordinate,
    # preserves Q, and has least norm in this finite Hilbert shadow.  This
    # numerical fact provides no bounded finite-projective graph payload.
    projected = (augmented[0], F(0))
    assert q(projected) == q(augmented)
    assert dot(projected, projected) < dot(augmented, augmented)
    for kernel_shift in (F(-2), F(-1, 7), F(4, 3)):
        competitor = (augmented[0], kernel_shift)
        assert q(competitor) == q(augmented)
        assert dot(projected, projected) <= dot(competitor, competitor)

    # Minimality does not make a strict channel isometric.
    projected_defect = dot(projected, projected) - dot(q(projected), q(projected))
    assert projected_defect > 0


def check_scope_text() -> None:
    primary = PRIMARY_REPORT.read_text()
    audit = AUDIT_REPORT.read_text()
    primary_required = (
        "W_d=span{1,h_x,conjugate(h_x),h_x conjugate(h_y):x,y in X_d}",
        "It is not a globally",
        "it is not an",
        "lim_j G_(j,j;d)=Tr K_d",
        "The diagonal values need not equal `Tr K_d` at finite `j`",
        "Raw finite-row squares do change",
        "the **limiting** R-791 response",
        "the missing license is that these representatives",
        "response-minimal compression;                                  OPEN",
        "universal multiple mixing theorem;                              OPEN",
        "graph-origin counterexample;                                    NONE CLAIMED.",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "**PASS; PRIMARY UNCHANGED.**",
        "Exact non-isometry stress",
        "not an entropy-preserving firewall",
        "Response-minimal compression remains abstract",
        "The corrected primary is accepted without repair.",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_literal_pullback_nonisometry_and_limit()
    check_trace_relative_square_normalization()
    check_mark_only_controls_output_energy()
    check_limiting_only_augmentation_and_compression()
    check_scope_text()
    print("R-824 corrected-bundle hostile audit: PASS")


if __name__ == "__main__":
    main()


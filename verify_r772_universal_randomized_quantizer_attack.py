#!/usr/bin/env python3
"""Exact finite checks for R-772Q universal randomized quantization."""

from __future__ import annotations

import hashlib
import itertools
import subprocess
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r772_universal_randomized_quantizer_attack.md"

PINNED = {
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r768_synchronized_root_equivariant_frame_attack.md":
        "f169f8b0babc28365d104d4912bc0d0e4373d0c81546d969577040963d6c4f95",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename


def check_soft_partition_and_floor() -> None:
    # A finite exact section test for a local kernel plus uniform exploration.
    points = (Fraction(-1), Fraction(0), Fraction(1))
    centers = points
    local = {
        Fraction(-1): (Fraction(1), Fraction(0), Fraction(0)),
        Fraction(0): (Fraction(0), Fraction(1), Fraction(0)),
        Fraction(1): (Fraction(0), Fraction(0), Fraction(1)),
    }
    epsilon = Fraction(1, 20)
    m = len(centers)
    floor = epsilon / m
    law = (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10))

    kernel: dict[Fraction, tuple[Fraction, ...]] = {}
    for point in points:
        row = tuple((1 - epsilon) * value + floor
                    for value in local[point])
        assert sum(row, Fraction(0)) == 1
        assert min(row) == floor
        kernel[point] = row

    masses = tuple(
        sum(law[index] * kernel[point][gamma]
            for index, point in enumerate(points))
        for gamma in range(m)
    )
    assert sum(masses, Fraction(0)) == 1
    assert min(masses) >= floor

    # Decoder risk is exactly the interval-length average over the uniform tag.
    risk = sum(
        law[index] * kernel[point][gamma]
        * (point - centers[gamma]) ** 2
        for index, point in enumerate(points)
        for gamma in range(m)
    )
    diameter_squared = Fraction(4)
    assert risk <= epsilon * diameter_squared

    # In the normalized atom basis, S=diag(p_gamma) and P=I.
    test = (Fraction(2, 7), Fraction(-3, 5), Fraction(11, 13))
    p_energy = sum(value * value for value in test)
    s_energy = sum(mass * value * value
                   for mass, value in zip(masses, test))
    assert floor * p_energy <= s_energy <= p_energy


def randomized_response(alpha: Fraction) -> dict[tuple[int, int], Fraction]:
    """P(label | sign), with labels/signs represented by +/-1."""
    return {
        (label, sign): (1 + alpha * label * sign) / 2
        for label in (-1, 1)
        for sign in (-1, 1)
    }


def check_adapted_common_tag_stress() -> None:
    alpha = Fraction(3, 4)
    kernel = randomized_response(alpha)

    # One adapted sign/label pair.
    masses: dict[int, Fraction] = {}
    moments: dict[int, Fraction] = {}
    for label in (-1, 1):
        masses[label] = sum(
            Fraction(1, 2) * kernel[label, sign] for sign in (-1, 1)
        )
        moments[label] = sum(
            Fraction(1, 2) * sign * kernel[label, sign]
            for sign in (-1, 1)
        )
    assert masses == {-1: Fraction(1, 2), 1: Fraction(1, 2)}
    assert moments[-1] == -alpha / 2
    assert moments[1] == alpha / 2
    projection_energy = sum(
        moments[label] ** 2 / masses[label] for label in (-1, 1)
    )
    fixed_weight_energy = sum(moments[label] ** 2 for label in (-1, 1))
    assert projection_energy == alpha ** 2
    assert fixed_weight_energy == alpha ** 2 / 2

    # For j != k, Z_j is independent of (Z_k,A), even when the same A
    # samples all labels.  The cross moment with every L_k atom is zero.
    for label in (-1, 1):
        cross = sum(
            Fraction(1, 4) * sign_j * kernel[label, sign_k]
            for sign_j in (-1, 1)
            for sign_k in (-1, 1)
        )
        assert cross == 0


def check_fixed_feature_rank_bound() -> None:
    # Orthonormal packet; a rank-m common feature retains exactly m vectors
    # in the extremal coordinate example.
    for packet_size, rank in ((11, 3), (37, 5), (101, 7)):
        energies = tuple(Fraction(int(index < rank))
                         for index in range(packet_size))
        assert sum(energies, Fraction(0)) == rank
        threshold = Fraction(1, 2)
        good = sum(energy >= threshold for energy in energies)
        assert good <= rank / threshold
        assert Fraction(good, packet_size) <= Fraction(rank, packet_size)

    # A non-unit Bessel scaling C simply multiplies the trace budget.
    rank = 4
    gram_norm = Fraction(7, 3)
    energies = (gram_norm,) * rank + (Fraction(0),) * 13
    assert sum(energies, Fraction(0)) == rank * gram_norm


def check_independent_tag_cross_chart() -> None:
    alpha = Fraction(3, 4)
    # Conditional means E(L|Z)=alpha Z give the three exact couplings.
    for base_correlation, expected in (
        (Fraction(1), alpha ** 2),
        (Fraction(0), Fraction(0)),
        (Fraction(-1), -(alpha ** 2)),
    ):
        cross = alpha ** 2 * base_correlation
        assert cross == expected

    # With one common uniform threshold and opposite signs, the labels agree
    # outside the interval of length alpha and disagree inside it.
    common_uniform_opposite = 1 - 2 * alpha
    assert common_uniform_opposite == Fraction(-1, 2)


def check_randomized_majority_residual() -> None:
    # An exact iid sign anchor with a soft linear randomized label.
    n = 5
    slope = Fraction(1, 4 * n)
    labels = (-1, 1)
    words = tuple(itertools.product((-1, 1), repeat=n))
    probability = Fraction(1, 2 ** n)

    masses = {label: Fraction(0) for label in labels}
    moments = {
        (label, coordinate): Fraction(0)
        for label in labels for coordinate in range(n)
    }
    for word in words:
        total = sum(word)
        for label in labels:
            transition = Fraction(1, 2) + label * slope * total
            assert 0 <= transition <= 1
            masses[label] += probability * transition
            for coordinate, sign in enumerate(word):
                moments[label, coordinate] += probability * transition * sign

    assert all(masses[label] == Fraction(1, 2) for label in labels)
    assert all(moments[label, coordinate] == label * slope
               for label in labels for coordinate in range(n))

    projected_gram = tuple(tuple(
        sum(
            moments[label, left] * moments[label, right] / masses[label]
            for label in labels
        )
        for right in range(n)) for left in range(n))
    expected_entry = 4 * slope * slope
    assert all(entry == expected_entry
               for row in projected_gram for entry in row)

    projected_offword = sum(
        projected_gram[left][right]
        for left in range(n) for right in range(n) if left != right
    ) / n
    residual_offword = sum(
        -projected_gram[left][right]
        for left in range(n) for right in range(n) if left != right
    ) / n
    assert projected_offword == 4 * slope * slope * (n - 1)
    assert residual_offword == -projected_offword
    assert projected_offword + residual_offword == 0

    # Fixed numerical atom weights one retain half of this symmetric example.
    fixed_weight_offword = sum(
        sum(moments[label, left] * moments[label, right]
            for label in labels)
        for left in range(n) for right in range(n) if left != right
    ) / n
    assert fixed_weight_offword == projected_offword / 2


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "universal randomized quantization and the fixed-feature firewall",
        "Lemma 2.1 (universal boundary nullity)",
        "Proposition 3.1 (uniform stochastic R-749 frame)",
        "p_*P_L<=S_L<=P_L<=I",
        "Proposition 4.1 (fixed-feature fan bound)",
        "sum_(j<=M)||Pz_j||_2^2<=mC",
        "Exact common-tag Bernoulli stress",
        "Exact R-425/R-519 provenance audit",
        "within-label exact-anchor residual",
        "Cross charts and synchronized-root typing",
        "adapt L to Z_j",
        "freeze one L/P",
        "No multiple-mixing theorem is claimed",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker

    lowered = flat.lower()
    forbidden = (
        "g_root-fiber-release is proved",
        "g_pg-synchronized-root is proved",
        "randomized quantization proves multiple mixing",
        "bernoulli stress is a graph counterexample",
        "same stochastic rule implies the same projector",
    )
    for marker in forbidden:
        assert marker not in lowered, marker


def main() -> None:
    check_dependencies()
    check_soft_partition_and_floor()
    check_adapted_common_tag_stress()
    check_fixed_feature_rank_bound()
    check_independent_tag_cross_chart()
    check_randomized_majority_residual()
    check_scope_text()
    print("dependency hashes: PASS")
    print("soft partition / universal floor algebra: PASS")
    print("adapted common-tag response stress: PASS")
    print("fixed-feature rank firewall: PASS")
    print("independent/shared-tag cross charts: PASS")
    print("R425 whole-anchor residual cancellation: PASS")
    print("scope and no-theorem firewall: PASS")


if __name__ == "__main__":
    main()

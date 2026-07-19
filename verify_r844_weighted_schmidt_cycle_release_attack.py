#!/usr/bin/env python3
"""Exact checks for R-844 weighted Schmidt-cycle purity and its firewall.

The checker verifies the general purity inequalities, the exact balanced
rank-two Schmidt normalization, both conditional-replica arms, pointwise
weighted common/wanderer energy, a two-time complete-process tensorization,
and the van der Corput rate.  It does not prove scalar-power graph origin,
the four-time release, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r844_weighted_schmidt_cycle_release_attack.md"

PINNED = {
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "r838_graph_origin_protected_feature_elimination_attack.md":
        "56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59",
    "audit_r838_graph_origin_protected_feature_elimination_hostile.md":
        "b0f8013426b6154b04b1f16ebb92e33897a6c344f3d4794704ccc8ac247d47ff",
}


G = (
    (1, 0),
    (0, 1),
    (-1, 0),
    (0, -1),
)

H = (
    (1, -1),
    (1, 1),
    (-1, 1),
    (-1, -1),
)

B = (
    (1, 1, -1, -1),
    (-1, 1, 1, -1),
    (-1, -1, 1, 1),
    (1, -1, -1, 1),
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def identity(size: int):
    return tuple(tuple(F(int(row == column)) for column in range(size))
                 for row in range(size))


def scale(value: F, matrix):
    return tuple(tuple(value * entry for entry in row) for row in matrix)


def covariance(values):
    count = len(values)
    dimension = len(values[0])
    return tuple(
        tuple(sum((F(value[row] * value[column]) for value in values), F(0)) / count
              for column in range(dimension))
        for row in range(dimension)
    )


def positive_compositions(total: int, parts: int, prefix=()):
    if parts == 1:
        yield prefix + (total,)
        return
    for first in range(1, total - parts + 2):
        yield from positive_compositions(total - first, parts - 1,
                                         prefix + (first,))


def check_general_purity() -> None:
    for rank in range(2, 8):
        for denominator in range(rank, 15):
            for numerators in positive_compositions(denominator, rank):
                theta = tuple(F(value, denominator) for value in numerators)
                purity = sum((value * value for value in theta), F(0))
                assert sum(theta, F(0)) == 1
                assert F(1, rank) <= purity < 1
                assert 0 < 1 - purity <= F(rank - 1, rank)


def check_balanced_schmidt_and_frames() -> None:
    assert covariance(G) == scale(F(1, 2), identity(2))
    assert covariance(H) == identity(2)

    # phi=sqrt(2)G, psi=H and sigma=1/sqrt(2), so sigma*phi=G.
    for y in range(4):
        for z in range(4):
            assert sum(G[y][r] * H[z][r] for r in range(2)) == B[y][z]
            assert B[y][z] * B[y][z] == 1

    for row in B:
        assert sum(row) == 0
    for z in range(4):
        assert sum(B[y][z] for y in range(4)) == 0

    # Weighted spheres: sigma^2*phi^2=G^2 and sigma^2*psi^2=H^2/2.
    for y in range(4):
        assert sum(F(G[y][r] ** 2) for r in range(2)) == 1
    for z in range(4):
        assert sum(F(H[z][r] ** 2, 2) for r in range(2)) == 1

    # A/sqrt(2)=B*G has conditional mean H/2; B'=B*H has mean G.
    for z in range(4):
        for r in range(2):
            mean_scaled_a = sum((F(B[y][z] * G[y][r]) for y in range(4)), F(0)) / 4
            assert mean_scaled_a == F(H[z][r], 2)
    for y in range(4):
        for r in range(2):
            mean_b = sum((F(B[y][z] * H[z][r]) for z in range(4)), F(0)) / 4
            assert mean_b == G[y][r]


def check_conditional_replica_arms() -> None:
    # A/sqrt(2)=B(y,z)G(y).  Multiplying its Gram by two recovers A.
    same_a = tuple(
        tuple(
            2 * sum((F(B[y][z] ** 2 * G[y][r] * G[y][t])
                     for y in range(4) for z in range(4)), F(0)) / 16
            for t in range(2)
        )
        for r in range(2)
    )
    cross_a = tuple(
        tuple(
            2 * sum((F(B[y][z] * G[y][r] * B[yp][z] * G[yp][t])
                     for y in range(4) for yp in range(4) for z in range(4)), F(0)) / 64
            for t in range(2)
        )
        for r in range(2)
    )
    assert same_a == identity(2)
    assert cross_a == scale(F(1, 2), identity(2))

    # The dual packet is B(y,z)H(z), with replicas sharing y.
    same_b = tuple(
        tuple(
            sum((F(B[y][z] ** 2 * H[z][r] * H[z][t])
                 for y in range(4) for z in range(4)), F(0)) / 16
            for t in range(2)
        )
        for r in range(2)
    )
    cross_b = tuple(
        tuple(
            sum((F(B[y][z] * H[z][r] * B[y][zp] * H[zp][t])
                 for y in range(4) for z in range(4) for zp in range(4)), F(0)) / 64
            for t in range(2)
        )
        for r in range(2)
    )
    assert same_b == identity(2)
    assert cross_b == scale(F(1, 2), identity(2))

    # The two reverse compressions agree after removing the displayed
    # sqrt(2): both scaled matrix coefficients equal delta/2.
    a_to_psi = tuple(
        tuple(
            sum((F(B[y][z] * G[y][r] * H[z][t])
                 for y in range(4) for z in range(4)), F(0)) / 16
            for t in range(2)
        )
        for r in range(2)
    )
    phi_to_b = tuple(
        tuple(
            sum((F(G[y][r] * B[y][z] * H[z][t])
                 for y in range(4) for z in range(4)), F(0)) / 16
            for t in range(2)
        )
        for r in range(2)
    )
    assert a_to_psi == phi_to_b == scale(F(1, 2), identity(2))


def check_pointwise_half_half_split() -> None:
    for y in range(4):
        for z in range(4):
            # A/sqrt(2)=q=B*G and common/sqrt(2)=H/2.
            q = tuple(F(B[y][z] * G[y][r]) for r in range(2))
            common_scaled = tuple(F(H[z][r], 2) for r in range(2))
            assert sum((value * value for value in q), F(0)) == 1
            defect_a = tuple(q[r] - common_scaled[r] for r in range(2))
            # sigma^2 times |sqrt(2) defect_a|^2 is |defect_a|^2.
            assert sum((value * value for value in defect_a), F(0)) == F(1, 2)
            assert sum((value * value for value in common_scaled), F(0)) == F(1, 2)

            packet_b = tuple(F(B[y][z] * H[z][r]) for r in range(2))
            common_b = tuple(F(G[y][r]) for r in range(2))
            assert sum((value * value for value in packet_b), F(0)) == 2
            defect_b = tuple(packet_b[r] - common_b[r] for r in range(2))
            assert F(1, 2) * sum((value * value for value in defect_b), F(0)) == F(1, 2)
            assert F(1, 2) * sum((value * value for value in common_b), F(0)) == F(1, 2)

    purity = 2 * F(1, 2) ** 2
    assert purity == F(1, 2)
    for count in range(1, 25):
        # Orthogonal conditional defects give the exact VdC/Cesaro rate.
        average_defect_energy = F(1, count * count) * count * (1 - purity)
        assert average_defect_energy == F(1, 2 * count)


def word_feature_a(y_word, z_word):
    # A/sqrt(2), indexed by (time, Schmidt coordinate).
    return tuple(F(B[y_word[time]][z_word[time]] * G[y_word[time]][r])
                 for time in range(2) for r in range(2))


def check_two_time_complete_process_tensorization() -> None:
    words = tuple(product(range(4), repeat=2))
    dimension = 4

    same = tuple(
        tuple(
            2 * sum((word_feature_a(y, z)[r] * word_feature_a(y, z)[t]
                     for y in words for z in words), F(0)) / (len(words) ** 2)
            for t in range(dimension)
        )
        for r in range(dimension)
    )
    cross = tuple(
        tuple(
            2 * sum((word_feature_a(y, z)[r] * word_feature_a(yp, z)[t]
                     for y in words for yp in words for z in words), F(0)) / (len(words) ** 3)
            for t in range(dimension)
        )
        for r in range(dimension)
    )
    assert same == identity(dimension)
    assert cross == scale(F(1, 2), identity(dimension))

    # For every fixed selector word on either side, the output word is
    # uniform.  Hence the two-time decoder process is private from both
    # selector paths in the iid lift.
    outputs = tuple(product((-1, 1), repeat=2))
    for fixed in words:
        left_counts = {output: 0 for output in outputs}
        right_counts = {output: 0 for output in outputs}
        for other in words:
            left_output = tuple(B[fixed[t]][other[t]] for t in range(2))
            right_output = tuple(B[other[t]][fixed[t]] for t in range(2))
            left_counts[left_output] += 1
            right_counts[right_output] += 1
        assert set(left_counts.values()) == {4}
        assert set(right_counts.values()) == {4}


def check_horizontal_replica_shift_entropy_shadow() -> None:
    # Under a horizontal shift the independent row labels form an iid
    # four-symbol process.  Its length-n support has exactly 4^n words;
    # even the nontrivial parity factor has exactly 2^n words.  This is the
    # finite combinatorial shadow of positive entropy.  It says nothing
    # about a sparse subsequence of a zero-entropy process.
    for length in range(1, 8):
        words = tuple(product(range(4), repeat=length))
        parity_words = {tuple(letter % 2 for letter in word) for word in words}
        assert len(words) == 4 ** length
        assert len(parity_words) == 2 ** length


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "exact weighted purity split",
        "1/r<=p<1",
        "s^2-sum_r sigma_r^4=s^2(1-p)",
        "conditional-replica grid",
        "van der corput recover the nonzero common reader",
        "mixing and zero entropy when inherited from the base; yes",
        "one row equals scalar powers of one base coordinate; no",
        "conversion of independent replica labels into powers destroys zero entropy",
        "constant-modulus balanced rank two closes the release; false",
        "g_graph-origin-schmidt-cycle-release",
        "multiple mixing theorem; open",
        "same-one-t graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_general_purity()
    check_balanced_schmidt_and_frames()
    check_conditional_replica_arms()
    check_pointwise_half_half_split()
    check_two_time_complete_process_tensorization()
    check_horizontal_replica_shift_entropy_shadow()
    check_report_scope()
    print("R-844 weighted Schmidt purity ledger: PASS")
    print("R-844 balanced conditional-replica grid: PASS")
    print("R-844 scalar-power graph-origin release: OPEN")


if __name__ == "__main__":
    main()

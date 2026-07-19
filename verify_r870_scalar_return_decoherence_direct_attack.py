#!/usr/bin/env python3
"""Deterministic checks for R-870.

The checker verifies the strict equicorrelation Gram/Schur formulas, the
common-plus-wanderer and Cesaro ledgers, the uncentered Bernoulli failure,
the exact zero-entropy soft firewall at the Hilbert level, packet-overlap
geometry, superlacunary finite-relation avoidance, and a spectral
convolution shadow.

It does not prove the centered two-packet three-row Schur release,
scalar-return decoherence, threefold mixing, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r870_scalar_return_decoherence_direct_attack.md"

PINNED = {
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "infinite_rank_scalar_return_release_audited_r860.sha256":
        "784d2bf914befd856965fd87c81c439c10a37ff97a1e147d77324acfe2024b89",
    "translated_recurrence_release_audited_r851.sha256":
        "54bc4a22f82a663fb47a48e073c027318ed63d19659d243575bdc2cb3efa1ef3",
    "multirow_wanderer_return_audited_r855.sha256":
        "d1203511f740212dca27d8ca62c9c466593aaec553c9b99d5d029baafa2b132e",
}


Matrix = tuple[tuple[F, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def determinant(matrix: Matrix) -> F:
    work = [list(row) for row in matrix]
    answer = F(1)
    size = len(work)
    for column in range(size):
        pivot = next((row for row in range(column, size)
                      if work[row][column] != 0), None)
        if pivot is None:
            return F(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            answer = -answer
        pivot_value = work[column][column]
        answer *= pivot_value
        for entry in range(column, size):
            work[column][entry] /= pivot_value
        for row in range(column + 1, size):
            multiplier = work[row][column]
            for entry in range(column, size):
                work[row][entry] -= multiplier * work[column][entry]
    return answer


def equicorrelation(size: int, theta: F) -> Matrix:
    return tuple(
        tuple(F(1) if i == j else theta for j in range(size))
        for i in range(size)
    )


def check_psd_and_three_row_schur() -> None:
    for theta in (F(1, 7), F(9, 25), F(3, 4), F(99, 100)):
        for size in range(2, 9):
            gram = equicorrelation(size, theta)
            expected = ((1 - theta) ** (size - 1)
                        * (1 + (size - 1) * theta))
            assert determinant(gram) == expected
            assert expected > 0

        c_ik = theta
        c_ij = theta
        c_jk = theta
        g_j = F(1)
        schur_return = c_ik - c_ij * c_jk / g_j
        assert schur_return == theta * (1 - theta)
        assert schur_return > 0

        previous_capture = F(0)
        for row_count in range(1, 50):
            capture = (row_count * theta * theta
                       / (1 + (row_count - 1) * theta))
            residual = 1 - capture
            assert residual == ((1 - theta) * (1 + row_count * theta)
                                / (1 + (row_count - 1) * theta))
            assert previous_capture < capture < theta
            assert residual > 1 - theta
            previous_capture = capture


def enumerate_signs(count: int):
    weight = F(1, 2 ** count)
    for signs in product((-1, 1), repeat=count):
        yield signs, weight


def check_common_plus_wanderer_firewall() -> None:
    alpha = F(3, 5)
    beta = F(4, 5)
    theta = alpha * alpha
    packet_count = 7

    means = [F(0)] * packet_count
    gram = [[F(0)] * packet_count for _ in range(packet_count)]
    common_grams = [F(0)] * packet_count
    average_square = F(0)
    for signs, weight in enumerate_signs(packet_count + 1):
        common = signs[0]
        values = [alpha * common + beta * signs[index + 1]
                  for index in range(packet_count)]
        for i, value in enumerate(values):
            means[i] += weight * value
            common_grams[i] += weight * value * (alpha * common)
            for j, other in enumerate(values):
                gram[i][j] += weight * value * other
        average = sum(values, F(0)) / packet_count
        average_square += weight * average * average

    assert means == [F(0)] * packet_count
    for i in range(packet_count):
        assert gram[i][i] == 1
        assert common_grams[i] == theta
        for j in range(packet_count):
            if i != j:
                assert gram[i][j] == theta
    assert average_square == theta + (1 - theta) / packet_count

    # Removing the common coordinate leaves pairwise orthogonal wanderers.
    for i in range(packet_count):
        assert gram[i][i] - 2 * common_grams[i] + theta == 1 - theta
        for j in range(packet_count):
            if i != j:
                residual_gram = (gram[i][j] - common_grams[i]
                                 - common_grams[j] + theta)
                assert residual_gram == 0


def check_uncentered_gate_is_false() -> None:
    # phi=1+(3/4)r has norm 5/4.  Its normalized remote translates are
    # 4/5+(3/5)r_j, with strict common constant Gram 16/25.
    constant = F(4, 5)
    private = F(3, 5)
    theta = constant * constant
    packet_count = 6
    means = [F(0)] * packet_count
    gram = [[F(0)] * packet_count for _ in range(packet_count)]
    for signs, weight in enumerate_signs(packet_count):
        values = [constant + private * signs[index]
                  for index in range(packet_count)]
        for i, value in enumerate(values):
            means[i] += weight * value
            for j, other in enumerate(values):
                gram[i][j] += weight * value * other
    assert means == [constant] * packet_count
    for i in range(packet_count):
        assert gram[i][i] == 1
        for j in range(packet_count):
            if i != j:
                assert gram[i][j] == theta == F(16, 25)
    assert 0 < theta < 1


def intersection_size(left: tuple[int, int], right: tuple[int, int]) -> int:
    return len(set(left).intersection(right))


def check_packet_overlap_and_superlacunarity() -> None:
    gaps = (10, 1000, 1000000, 10**10)
    for i, left_gap in enumerate(gaps):
        left = (0, left_gap)
        for j, right_gap in enumerate(gaps):
            if i == j:
                continue
            # An intersection is possible only when one of the two right
            # endpoints is aligned with one of the two left endpoints.
            candidate_translations = {
                0,
                -right_gap,
                left_gap,
                left_gap - right_gap,
            }
            for translation in candidate_translations:
                right = (translation, translation + right_gap)
                assert intersection_size(left, right) < 2

    # No nontrivial relation with coefficients in [-3,3] occurs for this
    # deliberately superlacunary finite shadow.
    for coefficients in product(range(-3, 4), repeat=len(gaps)):
        if all(value == 0 for value in coefficients):
            continue
        assert sum((coefficient * gap
                    for coefficient, gap in zip(coefficients, gaps)), 0) != 0

    # Bounding only the newest coefficient is insufficient: an older
    # coefficient can be large.  This regression firewall motivates the
    # all-coefficient bound in the report.
    assert 100 * gaps[0] - gaps[1] == 0

    # Equal or opposite gaps are exactly the double-overlap cases.
    gap = 17
    left = (0, gap)
    assert intersection_size(left, (0, gap)) == 2
    assert intersection_size(left, (gap, 0)) == 2


def cyclic_convolution(left: tuple[F, ...], right: tuple[F, ...]) -> tuple[F, ...]:
    size = len(left)
    assert len(right) == size
    return tuple(
        sum((left[index] * right[(position - index) % size]
             for index in range(size)), F(0))
        for position in range(size)
    )


def check_spectral_convolution_shadow() -> None:
    size = 11
    haar = tuple(F(1, size) for _ in range(size))
    assert cyclic_convolution(haar, haar) == haar
    theta = F(9, 25)
    output = tuple(theta * mass for mass in haar)
    assert all(0 <= out <= source for out, source in zip(output, haar))
    assert sum(output, F(0)) == theta
    assert sum(haar, F(0)) == 1


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Fix bounded centered nonzero functions `phi,psi`",
        "The centeredness in (0.1) is essential",
        "G_centered-two-packet-three-row-Schur-release",
        "R_(i,j,k) ->theta-theta^2=theta(1-theta)>0",
        "`P_j` is an abstract Hilbert projection",
        "xi_j=eta+w_j",
        "Van der Corput/Cesaro averaging merely makes late block averages",
        "max_t |c_t|<=n",
        "Bounding only the newest coefficient is",
        "sigma_eta <=(sigma_phi * sigma_psi)",
        "This model omits the full literal graph-origin package (0.1)",
        "no associated cluster channel `K`",
        "Let `T` be an invertible mixing automorphism",
        "Fix nonzero",
        "phi,psi in L_infinity(mu) intersect L2_0(mu)",
        "not a graph counterexample and does not",
        "literal centered two-packet graph origin\n ->three-row Schur release (7.2);                             OPEN",
        "threefold mixing from current inputs;                         OPEN",
        "universal multiple mixing;                                   OPEN",
        "same-one-T counterexample;                                   NONE.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "three-row Schur release (7.2);                           PROVED",
        "G_graph-origin-scalar-return-decoherence;                  PROVED",
        "threefold mixing from current inputs;                       PROVED",
        "P_j is a physical conditional expectation",
        "zero entropy implies sparse packet decorrelation",
        "whose newest coefficient is bounded by its stage",
        "This model omits exactly (0.1)",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_psd_and_three_row_schur()
    check_common_plus_wanderer_firewall()
    check_uncentered_gate_is_false()
    check_packet_overlap_and_superlacunarity()
    check_spectral_convolution_shadow()
    check_scope()
    print("R-870 scalar-return decoherence direct-attack checks: PASS")


if __name__ == "__main__":
    main()

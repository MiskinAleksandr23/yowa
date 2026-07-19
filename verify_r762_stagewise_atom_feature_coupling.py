#!/usr/bin/env python3
"""Exact finite checks for the R-762 stagewise atom-feature audit.

The checker pins R-749/R-750/R-751/R-761, verifies the first left/right
cross-chart mismatch, enumerates the shared-anchor Bernoulli majority
cancellation, checks the independent-anchor weight defect, and exercises
the conditional stagewise separated-feature selection estimate.  It does
not prove G_stage-cross, G_legal-current, G_split, or a graph theorem.
"""

from __future__ import annotations

import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r762_stagewise_atom_feature_coupling.md"


Vector = tuple[Fraction, ...]
Matrix = tuple[tuple[Fraction, ...], ...]


def dot(left: Vector, right: Vector) -> Fraction:
    assert len(left) == len(right)
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(dot(row, vector) for row in matrix)


def quadratic(vector: Vector, matrix: Matrix) -> Fraction:
    return dot(vector, matvec(matrix, vector))


def check_dependencies() -> None:
    manifests = (
        "origin_secret_sharing_firewall_r749.sha256",
        "two_arm_flat_energy_retention_r750.sha256",
        "direct_endpoint_anchor_firewall_r751.sha256",
        "current_coordinate_hilbert_ramsey_r761.sha256",
    )
    for manifest in manifests:
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    checkers = (
        "verify_r749_origin_secret_sharing_firewall.py",
        "verify_r750_two_arm_flat_energy_retention.py",
        "verify_r751_physical_kernel_soft_no_go.py",
        "verify_r761_current_coordinate_hilbert_ramsey.py",
    )
    for checker in checkers:
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def check_binary_cross_chart() -> None:
    same_joint: Matrix = (
        (Fraction(1, 2), Fraction(0)),
        (Fraction(0), Fraction(1, 2)),
    )
    independent_joint: Matrix = (
        (Fraction(1, 4), Fraction(1, 4)),
        (Fraction(1, 4), Fraction(1, 4)),
    )
    opposite_joint: Matrix = (
        (Fraction(0), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(0)),
    )

    # Both couplings have the exact same fair left and right marginals.
    for joint in (same_joint, independent_joint, opposite_joint):
        row_marginals = tuple(sum(row, Fraction(0)) for row in joint)
        column_marginals = tuple(
            sum((joint[i][j] for i in range(2)), Fraction(0))
            for j in range(2)
        )
        assert row_marginals == (Fraction(1, 2), Fraction(1, 2))
        assert column_marginals == (Fraction(1, 2), Fraction(1, 2))

    # Normalized atom readers multiply joint masses by two.
    same_cross: Matrix = tuple(
        tuple(2 * entry for entry in row) for row in same_joint
    )
    independent_cross: Matrix = tuple(
        tuple(2 * entry for entry in row) for row in independent_joint
    )
    opposite_cross: Matrix = tuple(
        tuple(2 * entry for entry in row) for row in opposite_joint
    )
    assert same_cross == (
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(1)),
    )
    assert independent_cross == (
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(1, 2)),
    )
    assert opposite_cross == (
        (Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(0)),
    )

    centered = (Fraction(1), Fraction(-1))
    assert quadratic(centered, same_cross) == 2
    assert quadratic(centered, independent_cross) == 0
    assert quadratic(centered, opposite_cross) == -2

    # Both cross charts are contractions.  For the independent chart,
    # ||S(a,b)||^2=(a+b)^2/2 <= a^2+b^2 exactly.
    samples = tuple(
        (Fraction(a, 5), Fraction(b, 7))
        for a in range(-8, 9)
        for b in range(-8, 9)
    )
    for vector in samples:
        for cross in (same_cross, independent_cross, opposite_cross):
            assert dot(matvec(cross, vector), matvec(cross, vector)) <= dot(vector, vector)

    # Positive response on one direction does not require S close to I.
    response_directed: Matrix = (
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0)),
    )
    flat = (Fraction(1), Fraction(0))
    assert quadratic(flat, response_directed) == 1
    # Yet (S-I)e_2=-e_2 has unit norm.
    second = (Fraction(0), Fraction(1))
    identity: Matrix = same_cross
    defect = tuple(
        a - b
        for a, b in zip(matvec(response_directed, second), matvec(identity, second))
    )
    assert dot(defect, defect) == 1


def average(values: list[int | Fraction]) -> Fraction:
    return sum((Fraction(value) for value in values), Fraction(0)) / len(values)


def check_majority_shared_anchor_cancellation() -> None:
    for number_words in (3, 5, 7, 9):
        configurations = tuple(product((-1, 1), repeat=number_words))
        sums = tuple(sum(config) for config in configurations)
        assert all(total != 0 for total in sums)
        labels = tuple(1 if total > 0 else -1 for total in sums)

        expected_abs = average([abs(total) for total in sums])
        beta = expected_abs / number_words

        # Exchangeability gives E[X_w L]=beta for every word.
        for word in range(number_words):
            coefficient = average(
                [config[word] * label for config, label in zip(configurations, labels)]
            )
            assert coefficient == beta

            plus_values = [
                config[word]
                for config, label in zip(configurations, labels)
                if label == 1
            ]
            minus_values = [
                config[word]
                for config, label in zip(configurations, labels)
                if label == -1
            ]
            assert average(plus_values) == beta
            assert average(minus_values) == -beta

        # The bare word Gram is I.  The label projection has every entry
        # beta^2, so its positive off-word covariance is cancelled by the
        # orthogonal within-label residual.
        for left in range(number_words):
            for right in range(number_words):
                bare = average(
                    [config[left] * config[right] for config in configurations]
                )
                expected_bare = Fraction(int(left == right))
                assert bare == expected_bare

                grouped = beta * beta
                residual = bare - grouped
                if left != right:
                    assert grouped > 0
                    assert residual == -grouped
                    assert bare == grouped + residual == 0

        c_square = expected_abs * expected_abs / number_words
        assert c_square == number_words * beta * beta

        bare_flat_energy = average([Fraction(total * total, number_words) for total in sums])
        bare_diagonal = Fraction(1)
        bare_response = bare_flat_energy - bare_diagonal
        assert bare_flat_energy == 1
        assert bare_response == 0

        grouped_flat_energy = c_square
        grouped_diagonal = beta * beta
        grouped_response = grouped_flat_energy - grouped_diagonal
        assert grouped_response == c_square * Fraction(number_words - 1, number_words)
        assert grouped_response > 0

        residual_flat_energy = 1 - c_square
        residual_diagonal = 1 - beta * beta
        residual_response = residual_flat_energy - residual_diagonal
        assert residual_response == -grouped_response
        assert bare_response == grouped_response + residual_response


def check_independent_anchor_weight_defect() -> None:
    masses = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    assert sum(masses, Fraction(0)) == 1

    unweighted_same_label_mass = sum((mass * mass for mass in masses), Fraction(0))
    assert unweighted_same_label_mass < 1

    # The inverse-frequency density changes p_gamma^2 back to p_gamma.
    weighted_masses = tuple(mass * mass / mass for mass in masses)
    assert weighted_masses == masses
    assert sum(weighted_masses, Fraction(0)) == 1


def feature(values: tuple[int, ...]) -> Vector:
    return (
        Fraction(1),
        sum((Fraction(1, value + 1) for value in values), Fraction(0)),
    )


def check_stagewise_separated_feature_lemma() -> None:
    target: Vector = (Fraction(1), Fraction(0))

    for depth in range(1, 9):
        # The two arms use different late coordinates but live in one
        # stagewise feature space.  Each converges to the same nonzero target.
        left = tuple(10 ** (2 * level + 3) for level in range(depth))
        right = tuple(10 ** (2 * level + 4) for level in range(depth))
        left_feature = feature(left)
        right_feature = feature(right)

        # The recursive tail maps are V_j=(1,sum_{i<=j}1/(x_i+1)).
        # Allocate epsilon_d/d to each of their d norm increments.
        epsilon_d = Fraction(1, 100)
        left_increments = tuple(Fraction(1, value + 1) for value in left)
        right_increments = tuple(Fraction(1, value + 1) for value in right)
        for increment in (*left_increments, *right_increments):
            assert increment <= epsilon_d / depth
        assert sum(left_increments, Fraction(0)) <= epsilon_d
        assert sum(right_increments, Fraction(0)) <= epsilon_d

        left_error_square = dot(
            tuple(a - b for a, b in zip(left_feature, target)),
            tuple(a - b for a, b in zip(left_feature, target)),
        )
        right_error_square = dot(
            tuple(a - b for a, b in zip(right_feature, target)),
            tuple(a - b for a, b in zip(right_feature, target)),
        )
        assert left_error_square < Fraction(1, 100_000)
        assert right_error_square < Fraction(1, 10_000_000)

        response = dot(left_feature, right_feature)
        assert response >= dot(target, target) == 1

        # Proposition 5.1's explicit conclusion with R=2 and delta_d=0.
        lower_bound = Fraction(1) - 2 * 2 * epsilon_d
        assert response >= lower_bound > 0

        # Exact instance of the 2R epsilon perturbation estimate.
        left_norm = math.sqrt(float(dot(left_feature, left_feature)))
        right_norm = math.sqrt(float(dot(right_feature, right_feature)))
        target_norm = 1.0
        loss = abs(float(response - dot(target, target)))
        bound = (
            math.sqrt(float(left_error_square)) * right_norm
            + target_norm * math.sqrt(float(right_error_square))
        )
        assert loss <= bound + 1e-15
        assert left_norm < 2 and right_norm < 2

    # A p(n)=(0,n,2n) dominance schedule can be chosen simultaneously with
    # the late feature requirements: each new scale exceeds the entire old
    # signed-gap spread 4 sum(previous scales).
    scales = tuple(10 ** level for level in range(1, 10))
    old_sum = 0
    for scale in scales:
        assert scale > 4 * old_sum
        old_sum += scale


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "first failure is finite-dimensional and\nalgebraic",
        "S=C_L C_R^*",
        "not `<z_L,z_R>`",
        "silently replaces `S` by `I`",
        "S^ind=(1/2)[[1,1],[1,1]]",
        "common: <z,Sz>=1,   independent: <z,Sz>=0",
        "opposite: <z,Sz>=-1",
        "S^opp=[[0,1],[1,0]]",
        "within-label residual cancels the positive grouped off-word response",
        "actual one-`T` finite syntax",
        "not a counterexample to multiple mixing",
        "inverse-mass weight needed",
        "Continuity-set atom tests",
        "Finite polarization",
        "Block-rich legal rows",
        "stagewise separated current factorization",
        "recursive norm-tail maps",
        "after every already selected prefix",
        "`epsilon_d>0` be any prescribed sequence tending to zero",
        "c-2R epsilon_d-delta_d",
        "error budget `epsilon_d/d`",
        "Telescoping the `d` successive norm-tail increments",
        "The spaces `H_d` may vary with `d`",
        "strictly weaker than full `G_feat`",
        "G_stage-cross",
        "sidewise features\n -> common physical atom chart S=I;                         FALSE",
        "G_split OPEN",
        "no stress is claimed\nto be the actual R-425 adjacent swap",
        "No statement here proves or disproves multiple mixing",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "R-749 proves G_stage-cross",
        "finite atom count implies S=I",
        "finite polarization proves physical provenance",
        "the Bernoulli stress is a graph counterexample",
        "R-762 proves G_split",
        "R-762 proves the Rokhlin theorem",
        "compact invariant compiler proves Proposition 5.1",
        "cross charts satisfy (2.5)",
        "cross chart (2.5);           OPEN",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_dependencies()
    check_binary_cross_chart()
    check_majority_shared_anchor_cancellation()
    check_independent_anchor_weight_defect()
    check_stagewise_separated_feature_lemma()
    check_scope_text()
    print("R-762 stagewise atom-feature coupling checks: PASS")
    print("separate atom catalogues do not determine the cross chart: PASS")
    print("shared-anchor majority residual cancels grouped response: PASS")
    print("conditional stagewise separated factorization -> DER_row: PASS")
    print("verdict: G_stage-cross / G_legal-current OPEN; G_split separate")


if __name__ == "__main__":
    main()

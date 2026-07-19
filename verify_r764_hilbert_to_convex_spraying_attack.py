#!/usr/bin/env python3
"""Exact checks for the R-764 Hilbert-flat/convex normalization attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r764_hilbert_to_convex_spraying_attack.md"

PINNED = {
    "r755_marked_pair_entry_coherence.md":
        "7c5ed9709729c7fd91e088f4fc3de7ca3aebab6abf60711edebeb736accd1ef6",
    "r758_diagonal_spread.md":
        "49d890aa8395cab9ce210559df1d2ce36c9eb005081513cf8722591ed58980ab",
    "r762_stagewise_pair_entry_split_attack.md":
        "b7e7277177c40b052d8b0a4afb16f99b34ef7589e8b66f3814af87d965dd1f07",
    "r763_graph_release_spraying_attack.md":
        "1f49bd1dd3a2b5585690d81b0f916dfb742ea92e61ba966d75f1dee0d92f9aae",
    "r764_address_template_spraying_attack.md":
        "529369a0e9487147a02575c3d4ab6b704eabe483b1539488b8f2ca58727fd774",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    manifests = (
        "marked_pair_and_endpoint_fusion_r755.sha256",
        "diagonal_spread_r758.sha256",
        "stagewise_pair_entry_split_attack_r762.sha256",
        "graph_release_spraying_attack_r763.sha256",
        "address_template_spraying_attack_r764.sha256",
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
        "verify_r755_marked_pair_entry_coherence.py",
        "verify_r758_diagonal_spread.py",
        "verify_r762_stagewise_pair_entry_split_attack.py",
        "verify_r763_graph_release_spraying_attack.py",
        "verify_r764_address_template_spraying_attack.py",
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


def check_square_weight_loss() -> None:
    # Use M=q^2 so all flat coefficients are rational.  The fixed reader
    # sees every address vector with response 1/q.
    for q in range(2, 18):
        M = q * q
        flat_coefficient = Fraction(1, q)
        convex_coefficient = Fraction(1, M)
        reader_value = Fraction(1, q)

        flat_response = M * flat_coefficient * reader_value
        convex_response = M * convex_coefficient * reader_value
        assert flat_response == 1
        assert convex_response == Fraction(1, q)
        assert convex_response * convex_response == Fraction(1, M)

        # Coherent rank-one vectors h_e=h/q have the same scalar amplitude.
        flat_amplitude = M * flat_coefficient * Fraction(1, q)
        convex_amplitude = M * convex_coefficient * Fraction(1, q)
        assert flat_amplitude == 1
        assert convex_amplitude == Fraction(1, q)
        assert convex_amplitude**2 == flat_amplitude**2 / M

        # Renormalizing a diagonal trace from 1/sqrt(M) to 1/M loses 1/q.
        diagonal_values = tuple(Fraction(index + 1, M + 2) for index in range(M))
        physical_diagonal = flat_coefficient * sum(diagonal_values)
        convex_diagonal = convex_coefficient * sum(diagonal_values)
        assert convex_diagonal == physical_diagonal / q

        for t in (2, 3, 4):
            L = M**t
            sqrt_L = q**t
            assert Fraction(1, L) == Fraction(1, sqrt_L)**2
            assert Fraction(1, sqrt_L) == Fraction(1, q**t)


def check_equal_response_mass_lower_bound() -> None:
    for q in range(2, 25):
        M = q * q
        reader_value = Fraction(3, 5 * q)
        rho = Fraction(3, 5)

        test_weights = (
            tuple(Fraction(1, M) for _ in range(M)),
            tuple(Fraction(1, q) for _ in range(M)),
            tuple(Fraction(2 * index + 1, M * M) for index in range(M)),
        )
        for weights in test_weights:
            response = reader_value * sum(weights)
            assert response == rho * sum(weights) / q

        convex = test_weights[0]
        physical = test_weights[1]
        assert sum(convex) == 1
        assert reader_value * sum(convex) == rho / q
        assert sum(physical) == q
        assert reader_value * sum(physical) == rho

        # Coherent quadratic response is (total mass)^2/M.
        assert (sum(convex) ** 2) / M == Fraction(1, M)
        assert (sum(physical) ** 2) / M == 1


def mean(values: list[Fraction]) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def check_random_signs() -> None:
    for q in (2, 3):
        M = q * q
        reader_squares: list[Fraction] = []
        coherent_quadratics: list[Fraction] = []
        identity_energies: list[Fraction] = []

        for signs in product((-1, 1), repeat=M):
            sign_sum = sum(signs)
            # Both the equal fixed-reader response and the coherent rank-one
            # vector amplitude equal sum(signs)/M.
            response = Fraction(sign_sum, M)
            reader_squares.append(response * response)
            coherent_quadratics.append(response * response)

            # With an identity Gram, every signed unit flat has energy one.
            identity_energies.append(
                sum(Fraction(sign * sign, M) for sign in signs)
            )

        assert mean(reader_squares) == Fraction(1, M)
        assert mean(coherent_quadratics) == Fraction(1, M)
        assert all(value == 1 for value in identity_energies)

        all_plus_response = Fraction(M, M)
        assert all_plus_response == 1


def check_maurey_variance() -> None:
    # Exact enumeration for an identity-Gram family.  H has coordinate 1/q;
    # the unbiased sample has coordinate q*count/s.
    for q, sample_sizes in ((2, (1, 2, 3)), (3, (1, 2))):
        M = q * q
        for sample_size in sample_sizes:
            errors: list[Fraction] = []
            for sample in product(range(M), repeat=sample_size):
                counts = [sample.count(index) for index in range(M)]
                error = sum(
                    (
                        Fraction(q * count, sample_size)
                        - Fraction(1, q)
                    ) ** 2
                    for count in counts
                )
                errors.append(error)

                total_positive_mass = sum(
                    Fraction(q * count, sample_size) for count in counts
                )
                assert total_positive_mass == q

            assert mean(errors) == Fraction(M - 1, sample_size)

        # The expected convex empirical coordinate is 1/M=H_coordinate/q.
        assert Fraction(1, M) == Fraction(1, q) / q


def check_importance_sampling() -> None:
    M = 4
    q = 2
    norms = tuple(Fraction(value) for value in (1, 2, 3, 4))
    norm_sum = sum(norms)
    optimal = tuple(value / norm_sum for value in norms)
    uniform = tuple(Fraction(1, M) for _ in range(M))

    for probabilities in (optimal, uniform):
        expected_mass = sum(
            probability * Fraction(1, 1) / (q * probability)
            for probability in probabilities
        )
        assert expected_mass == q

        second_moment = Fraction(1, M) * sum(
            norm * norm / probability
            for norm, probability in zip(norms, probabilities)
        )
        if probabilities == optimal:
            assert second_moment == norm_sum * norm_sum / M
        else:
            assert second_moment >= norm_sum * norm_sum / M

    # Equal norm and equal reader leverage are exactly uniform.
    equal_scores = tuple(Fraction(1, M) for _ in range(M))
    assert equal_scores == uniform


def check_bh_mass_ledger() -> None:
    for q in range(2, 30):
        M = q * q
        physical = tuple(Fraction(1, q) for _ in range(M))
        convex = tuple(Fraction(1, M) for _ in range(M))

        physical_mass = sum(physical)
        convex_mass = sum(convex)
        physical_delta = max(physical)
        convex_delta = max(convex)

        assert physical_mass == q
        assert physical_delta == Fraction(1, q)
        assert physical_delta * physical_mass == 1
        assert sum(weight * weight for weight in physical) == 1

        assert convex_mass == 1
        assert convex_delta == Fraction(1, M)
        assert convex_delta * convex_mass == Fraction(1, M)
        assert sum(weight * weight for weight in convex) == Fraction(1, M)

        # Put shifts farther apart than K.  The near sum is then exactly the
        # diagonal square mass and satisfies the standard upper ledger.
        K = 3
        times = tuple(index * (K + 1) for index in range(M))
        for weights in (physical, convex):
            near = sum(
                left_weight * right_weight
                for left_time, left_weight in zip(times, weights)
                for right_time, right_weight in zip(times, weights)
                if abs(left_time - right_time) <= K
            )
            assert near == sum(weight * weight for weight in weights)
            assert near <= (2 * K + 1) * max(weights) * sum(weights)


def check_locked_source_ledger() -> None:
    a = Fraction(3, 10)
    c = Fraction(1, 2)
    for L in range(2, 80):
        M = L * (2 * L - 1)

        # Compare squares to keep the irrational physical sqrt(M) exact.
        physical_marked_square = a * a * L * L / M
        uniform_convex_marked = a * L / M
        assert uniform_convex_marked**2 == physical_marked_square / M

        active_diagonal_mix = a
        active_barycenter_marked = a / L
        active_barycenter_norm = c / L
        assert active_diagonal_mix == a
        assert active_barycenter_marked < active_diagonal_mix
        assert active_barycenter_norm > 0
        assert Fraction(1, L) <= Fraction(1, 2)

        # Orthogonal active source directions give kappa=1 exactly.
        split_denominator = L * c
        split_numerator = L * c
        assert split_numerator / split_denominator == 1


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "Hilbert-flat to convex spraying normalization attack",
        "sum_e p_e h_e=H_M/sqrt(M)",
        "linear loss M^(-1/2), quadratic loss M^(-1)",
        "Proposition 1.1 (exact square-weight loss)",
        "Proposition 2.1 (equal-response lower bound)",
        "(max_e w_e)(sum_e w_e)=1",
        "Random signs and Khintchine do not preserve the reader",
        "Maurey sampling preserves the vector only at mass `sqrt(M)`",
        "expected positive coefficient mass is independent of `p`",
        "Identity Gram: energy is not release",
        "Coherent rank one: diagonalization loses the response",
        "The fixed-mark locked-source stress",
        "E[m|b_L|^2]=a/L",
        "lambda_k=1",
        "kappa_j=1",
        "All normalization statements below are per completed table",
        "A separate finite WAP or Hilbert factorization may suffice on each fixed",
        "Growth of the address count alone is therefore not",
        "a no-go for the first swap",
        "G_Hilbert-to-convex-origin",
        "native column/intersection probability masses",
        "G_row-release",
        "No result here proves or disproves multiple mixing",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "cross-depth uniformity is required for the first swap",
        "the first swap is impossible",
        "growing shape count disproves wap",
        "random signs preserve every reader",
        "leverage proves g_row-release",
        "g_row-release is proved",
        "the r-762 stress is an actual graph hierarchy",
        "multiple mixing is false",
        "multiple mixing is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_dependencies()
    check_square_weight_loss()
    check_equal_response_mass_lower_bound()
    check_random_signs()
    check_maurey_variance()
    check_importance_sampling()
    check_bh_mass_ledger()
    check_locked_source_ledger()
    check_scope_text()
    print("R-764 Hilbert-to-convex spraying checks: PASS")
    print("sharp bounded-mass response loss M^(-1/2): PASS")
    print("random signs / Maurey / leverage normalization ledger: PASS")
    print("first-swap per-table WAP not attacked; origin release gate remains OPEN")


if __name__ == "__main__":
    main()

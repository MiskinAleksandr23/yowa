#!/usr/bin/env python3
"""Exact checks for the R-763 legal-band chronology attack.

The checker pins the exact R-425/R-438/R-478 sources and the frozen
R-730/R-749/R-753/R-760/R-762 dependencies.  It verifies the depth-two
arithmetic band, the triangular order-of-limits stress, the majority
collective residual scale, and the rank-one-versus-polynomial operator
mismatch.  It also checks the finite error ledger in the strengthened
simultaneous response-weighted hypothesis and the exact scope of the PSD
claim.  It proves neither G_band-swap, G_legal-current, nor G_split.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r763_legal_band_chronology_attack.md"


PINNED_SOURCES = {
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "transpose_symmetric_grid_moments_r438.md":
        "d7743ee40dc3e6ae7f942d76e1c50e5379a43d044d7bc5b1c4399a883c15cb5f",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
}


def check_dependencies() -> None:
    for filename, expected in PINNED_SOURCES.items():
        actual = hashlib.sha256((ROOT / filename).read_bytes()).hexdigest()
        assert actual == expected, filename

    manifests = (
        "one_t_interleaved_lower_frame_attack_r730.sha256",
        "origin_secret_sharing_firewall_r749.sha256",
        "final_provenance_split_frontier_r753.sha256",
        "actual_joint_tag_response_triangular_r760.sha256",
        "stagewise_atom_feature_coupling_r762.sha256",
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
        "verify_r730_one_t_interleaved_lower_frame_attack.py",
        "verify_r749_origin_secret_sharing_firewall.py",
        "verify_r753_der_effective_diagonal_split_gate.py",
        "verify_r760_actual_joint_tag_response_triangular.py",
        "verify_r762_stagewise_atom_feature_coupling.py",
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


def signed_gaps(digits: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted({right - left for left in digits for right in digits}))


def spread(digits: tuple[int, ...]) -> int:
    gaps = signed_gaps(digits)
    return gaps[-1] - gaps[0]


def amplified_digits(scale_left: int, scale_right: int, s: int) -> tuple[int, ...]:
    return tuple(i * scale_left for i in range(1, s + 1)) + tuple(
        i * scale_right for i in range(1, s + 1)
    )


def check_depth_two_legal_band() -> None:
    for r in (5, 6, 8):
        s = r - 1
        kappa = 2 * (s - 1)
        for a1 in (3, 11, 37):
            for b1 in (5, 17, 41):
                digits = amplified_digits(a1, b1, s)
                old_spread = spread(digits)

                # The right-arm subdigits b,2b,...,sb already force this
                # much spread, independently of every cross digit.
                assert old_spread >= kappa * b1

                for a2 in (7, 50, 400):
                    second_zero_to_adjacent_left_gap = a2
                    necessary_legal = second_zero_to_adjacent_left_gap > old_spread
                    if necessary_legal:
                        assert a2 > kappa * b1

        # For fixed a2 the necessary legal b1 band is finite and exact at
        # the coarse cap b1<a2/kappa.
        for a2 in range(1, 100):
            legal_candidates = tuple(b for b in range(1, 200) if kappa * b < a2)
            assert all(b < Fraction(a2, kappa) for b in legal_candidates)
            assert len(legal_candidates) <= (a2 - 1) // kappa


def triangular(kappa: int, a: int, b: int) -> int:
    return int(kappa * b >= a)


def check_triangular_order_and_band() -> None:
    for kappa in (1, 4, 6, 10):
        # Fixed a: the b-tail is identically one.
        for a in range(1, 80):
            threshold = (a + kappa - 1) // kappa
            assert all(triangular(kappa, a, b) == 1 for b in range(threshold, threshold + 30))

        # Fixed b: the a-tail is identically zero.
        for b in range(1, 80):
            threshold = kappa * b + 1
            assert all(triangular(kappa, a, b) == 0 for a in range(threshold, threshold + 30))

        # The entire strict R-730 necessary band has zero response.
        for a in range(1, 100):
            for b in range(1, 100):
                if kappa * b < a:
                    assert triangular(kappa, a, b) == 0

    # A scalar adjacent-swap telescope needs the total, not pointwise,
    # error budget.  This exact rational sample checks the conclusion.
    for depth in range(2, 12):
        number_swaps = depth * (depth - 1) // 2
        errors = tuple(Fraction(1, depth**4) for _ in range(number_swaps))
        grouped = Fraction(3, 4)
        physical_lower = grouped - sum(errors, Fraction(0))
        assert physical_lower >= grouped - Fraction(1, 2 * depth**2)
        assert physical_lower > 0


def check_simultaneous_response_weighted_telescope() -> None:
    """Check the finite same-point telescope and its full Q*epsilon loss."""
    for depth in range(2, 20):
        number_swaps = depth * (depth - 1) // 2
        epsilon = Fraction(1, depth * (2 * number_swaps + 1))
        grouped = Fraction(3, 4)
        errors = tuple(
            Fraction(1, depth**4) for _ in range(number_swaps)
        )

        iterated = [grouped]
        for error in errors:
            iterated.append(iterated[-1] - error)

        # One synthetic fully legal point: every restricted scalar at this
        # same point is epsilon-close to its corresponding iterated value.
        finite = [
            value + (epsilon / 2 if index % 2 == 0 else -epsilon / 2)
            for index, value in enumerate(iterated)
        ]
        assert all(
            abs(value - limit) < epsilon
            for value, limit in zip(finite, iterated)
        )

        for index, error in enumerate(errors):
            assert finite[index + 1] >= finite[index] - error - 2 * epsilon

        physical = finite[-1]
        telescoped_lower = (
            grouped
            - sum(errors, Fraction(0))
            - (2 * number_swaps + 1) * epsilon
        )
        assert physical >= telescoped_lower
        assert (2 * number_swaps + 1) * epsilon == Fraction(1, depth)
        assert telescoped_lower > 0


def check_psd_scope() -> None:
    """PSD holds on block names, not on the rectangular parameter array."""
    block_count = 4
    scale = Fraction(7, 11)
    block_gram = tuple(
        tuple(scale if left == right else Fraction(0)
              for right in range(block_count))
        for left in range(block_count)
    )
    for coefficients in product((-1, 0, 1), repeat=block_count):
        quadratic = sum(
            Fraction(coefficients[left] * coefficients[right])
            * block_gram[left][right]
            for left in range(block_count)
            for right in range(block_count)
        )
        assert quadratic >= 0

    # A jointly parameter-dependent choice of the two block names realizes
    # the triangular scalar, but is not a same-index Gram pullback.
    size = 8
    rectangular = tuple(
        tuple(triangular(1, a, b) for b in range(1, size + 1))
        for a in range(1, size + 1)
    )
    assert any(
        rectangular[a][b] != rectangular[b][a]
        for a in range(size)
        for b in range(size)
    )
    for a in range(1, size + 1):
        for b in range(1, size + 1):
            left_name = 0
            right_name = 0 if triangular(1, a, b) else 1
            assert block_gram[left_name][right_name] == (
                scale * triangular(1, a, b)
            )


def average(values: list[int | Fraction]) -> Fraction:
    return sum((Fraction(value) for value in values), Fraction(0)) / len(values)


def check_majority_collective_residual() -> None:
    for number_words in (3, 5, 7, 9, 11):
        configurations = tuple(product((-1, 1), repeat=number_words))
        sums = tuple(sum(config) for config in configurations)
        expected_abs = average([abs(total) for total in sums])
        beta = expected_abs / number_words

        # Every individual off-word marked/residual coefficient has scale
        # at most 1/N, but the normalized sum stays macroscopically positive.
        assert beta * beta <= Fraction(1, number_words)
        collective = (number_words - 1) * beta * beta
        assert collective > Fraction(1, 3)

        for left in range(number_words):
            coefficient = average(
                [
                    config[left] * (1 if total > 0 else -1)
                    for config, total in zip(configurations, sums)
                ]
            )
            assert coefficient == beta

        for left in range(number_words):
            for right in range(number_words):
                if left == right:
                    continue
                bare = average(
                    [config[left] * config[right] for config in configurations]
                )
                grouped = beta * beta
                residual = bare - grouped
                assert bare == 0
                assert residual == -grouped


def check_rank_one_and_polynomial_mismatch() -> None:
    for number_words in (3, 5, 7, 9):
        # Orthonormal word vectors and their unit flat give the all-1/N
        # rank-one matrix.
        rank_matrix = tuple(
            tuple(Fraction(1, number_words) for _ in range(number_words))
            for _ in range(number_words)
        )
        total_rank = sum(
            (entry for row in rank_matrix for entry in row), Fraction(0)
        ) / number_words
        diagonal_rank = sum(
            (rank_matrix[i][i] for i in range(number_words)), Fraction(0)
        ) / number_words
        assert total_rank == 1
        assert diagonal_rank == Fraction(1, number_words)
        assert total_rank - diagonal_rank == Fraction(number_words - 1, number_words)

        configurations = tuple(product((-1, 1), repeat=number_words))

        def v_square(config: tuple[int, ...]) -> Fraction:
            return Fraction(sum(config) ** 2, number_words)

        polynomial_matrix = []
        signed_surrogate_matrix = []
        for left in range(number_words):
            poly_row = []
            signed_row = []
            for right in range(number_words):
                poly_entry = average(
                    [
                        config[left] * config[right] * v_square(config)
                        for config in configurations
                    ]
                )
                poly_row.append(poly_entry)

                signed_entry = average(
                    [
                        config[left]
                        * config[right]
                        * (
                            (v_square(config) - 1) / 2
                            + Fraction(1, number_words)
                        )
                        for config in configurations
                    ]
                )
                signed_row.append(signed_entry)
            polynomial_matrix.append(tuple(poly_row))
            signed_surrogate_matrix.append(tuple(signed_row))

        polynomial = tuple(polynomial_matrix)
        signed_surrogate = tuple(signed_surrogate_matrix)
        for left in range(number_words):
            for right in range(number_words):
                expected_poly = Fraction(1) if left == right else Fraction(2, number_words)
                assert polynomial[left][right] == expected_poly
                assert signed_surrogate[left][right] == Fraction(1, number_words)

        total_poly = sum(
            (entry for row in polynomial for entry in row), Fraction(0)
        ) / number_words
        diagonal_poly = sum(
            (polynomial[i][i] for i in range(number_words)), Fraction(0)
        ) / number_words
        assert total_poly == Fraction(3 * number_words - 2, number_words)
        assert diagonal_poly == 1
        assert total_poly - diagonal_poly == Fraction(2 * (number_words - 1), number_words)
        assert polynomial != rank_matrix
        assert signed_surrogate == rank_matrix

        # The flat is centered, so its rank-one projection kills constants;
        # no unital Markov/conditional-expectation operator can do this.
        mean_flat = average([Fraction(sum(config), number_words) for config in configurations])
        assert mean_flat == 0


def check_constant_replica_support_fraction() -> None:
    for s in (2, 4, 7):
        for depth in range(1, 10):
            grouped_support = 2 * s**depth
            physical_support = (2 * s) ** depth
            assert Fraction(grouped_support, physical_support) == Fraction(1, 2 ** (depth - 1))


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "depth-two mismatch\nbetween a cofinal convergence tail and a bounded arithmetic legality band",
        "a_2>2(s-1)b_1",
        "tail versus legal-band mismatch",
        "T(a_2,C,epsilon)<a_2/[2(s-1)]",
        "G_band-swap",
        "legal-band adjacent-swap closure",
        "simultaneous response-weighted band realization",
        "For every lower-tail vector `H` and every\n`epsilon>0`",
        "one fully pointwise R-730-legal complete parameter\npoint",
        "max_(0<=k<=Q)|C_(d,k)(z)-L_(d,k)|<epsilon",
        "sum_(k<Q)eta_(d,k)=o(1)",
        "(2Q+1)epsilon_d",
        "Separate barely band-admissible\nlimits",
        "H_kappa(a,b)=1_(kappa b>=a)",
        "No positive-semidefinite claim is\nmade for the rectangular array",
        "positive semidefinite on the common\n**block-name** index set",
        "proves no PSD property for the rectangular\n`(a,b)`-array",
        "actual-syntax implication\nstress",
        "joint continuity catalogue restates the swap",
        "formal adjacent telescope does not start",
        "beta_N^2<=1/N",
        "->2/pi",
        "R-478 explicitly excludes",
        "Comparison with the Kalikow--Ryzhikov rank-one mechanism",
        "max_h alpha_(d,h)->0",
        "absent tower approximation plus diffuse-weight\nestimate",
        "P_v1=0",
        "A quadratic multiplier is a different operator",
        "T_poly=E[v^4]=3-2/N",
        "2s^d/(2s)^d=2^(1-d)",
        "R-438 symmetry has the wrong support",
        "G_split OPEN",
        "No result here proves or disproves mixing of all orders",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "R-425 proves G_band-swap",
        "R-730 proves G_legal-current",
        "joint continuity catalogue proves the swap",
        "pairwise mixing contradicts the majority residual",
        "P_v is a conditional expectation",
        "E[v_0^2v_1^2] realizes P_v",
        "R-438 proves the grouped marked swap",
        "R-763 proves G_split",
        "the triangular stress is an actual R-425 counterexample",
        "Positive semidefiniteness or boundedness of the scalar does not repair the order",
        "the rectangular H_kappa array is PSD",
        "separate band admissibility is enough",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_dependencies()
    check_depth_two_legal_band()
    check_triangular_order_and_band()
    check_simultaneous_response_weighted_telescope()
    check_psd_scope()
    check_majority_collective_residual()
    check_rank_one_and_polynomial_mismatch()
    check_constant_replica_support_fraction()
    check_scope_text()
    print("R-763 legal-band chronology checks: PASS")
    print("grouped cofinal tail need not meet the finite R-730 band: PASS")
    print("majority residual is individually small but collectively order one: PASS")
    print("rank-one compression != quadratic physical multiplier: PASS")
    print("verdict: G_band-swap / G_legal-current OPEN; G_split separate")


if __name__ == "__main__":
    main()

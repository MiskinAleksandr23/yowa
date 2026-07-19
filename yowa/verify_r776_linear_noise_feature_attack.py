#!/usr/bin/env python3
"""Exact finite checks for the R-776 linear noisy feature audit."""

from __future__ import annotations

from fractions import Fraction
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r776_linear_noise_feature_attack.md"

PINNED = {
    "r749_afs_hostile_memo.md":
        "abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8",
    "r750_cross_fer_shortcut_audit.md":
        "da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559",
    "r758_mark_extension.md":
        "294496f4185233e4479c99bb5f96982d6a2dc91d0e59ecb31f09e934143c2ecf",
    "r762_stagewise_atom_feature_coupling.md":
        "e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r772_universal_randomized_quantizer_attack.md":
        "25c2f445b7fdeb3cad9fa4e4923aa21c633a86e0395fb047e5d47544ce601c12",
    "r775_grouped_matching_defect_attack.md":
        "98ca4a365db8b11a4b07e11965e7303b0b3c54a2921b8d09956098cbe2d3a2e8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_external_noisy_projection() -> None:
    # sigma^2, tau^2 and epsilon are rational, so all response ledgers are
    # exact rational numbers.  This checks (2.2)--(2.6).
    for n in range(2, 40):
        for sigma2 in (Fraction(1), Fraction(3, 2), Fraction(5)):
            for tau2 in (Fraction(1, 3), Fraction(1), Fraction(7, 2)):
                for epsilon in (Fraction(1, 4), Fraction(2, 3), Fraction(3, 2)):
                    s2 = tau2 + epsilon * epsilon * sigma2
                    word_l = epsilon * sigma2  # numerator before sqrt(N)
                    entry_times_n = epsilon * epsilon * sigma2 * sigma2 / s2

                    # Each Gram entry is entry_times_n/N.
                    total = entry_times_n
                    diagonal = entry_times_n / n
                    deleted = entry_times_n * Fraction(n - 1, n)
                    assert total - diagonal == deleted
                    assert deleted > 0

                    # Projection of v has coefficient epsilon*sigma^2/s^2
                    # on L, so <v,Pv> is exactly the displayed total.
                    projection_coefficient = epsilon * sigma2 / s2
                    v_l_inner = epsilon * sigma2
                    assert projection_coefficient * v_l_inner == total

                    # The one-word coefficient squared divided by ||L||^2
                    # is entry_times_n/N.
                    assert word_l * word_l / s2 / n == entry_times_n / n


def check_four_point_positivity_failure() -> None:
    epsilon = Fraction(1, 2)
    states = tuple(product((-1, 1), repeat=2))  # (G,X)
    values = {(g, x): Fraction(g) + epsilon * x for g, x in states}
    mean_l = sum(values.values(), Fraction(0)) / 4
    second_l = sum((value * value for value in values.values()), Fraction(0)) / 4
    assert mean_l == 0
    assert second_l == Fraction(5, 4)

    # f is the indicator of the upper endpoint L=3/2.
    mean_f = Fraction(1, 4)
    f_l = Fraction(3, 2) / 4
    slope = f_l / second_l
    assert slope == Fraction(3, 10)
    regression = {
        state: mean_f + slope * value for state, value in values.items()
    }
    assert regression[(-1, -1)] == Fraction(-1, 5)
    assert min(regression.values()) < 0

    # The corresponding projection kernel 1+L(x)L(y)/E[L^2] is negative
    # between the two extreme points.
    kernel_extremes = 1 + Fraction(3, 2) * Fraction(-3, 2) / second_l
    assert kernel_extremes == Fraction(-4, 5)


def check_affine_markov_dilution() -> None:
    # Binary extremizer p_+=p_-=1/2 and b_+=-b_-=1/(2N).
    # It is nonnegative at every S in {-N,-N+2,...,N} and retains exactly
    # 1/N of the normalized flat energy.
    for n in range(1, 80):
        p = (Fraction(1, 2), Fraction(1, 2))
        b = (Fraction(1, 2 * n), Fraction(-1, 2 * n))
        assert sum(p, Fraction(0)) == 1
        assert sum(b, Fraction(0)) == 0
        for s in range(-n, n + 1, 2):
            probabilities = tuple(p_i + b_i * s for p_i, b_i in zip(p, b))
            assert sum(probabilities, Fraction(0)) == 1
            assert all(0 <= value <= 1 for value in probabilities)

        retained = n * sum(
            (b_i * b_i / p_i for p_i, b_i in zip(p, b)), Fraction(0)
        )
        assert retained == Fraction(1, n)
        for p_i, b_i in zip(p, b):
            assert abs(b_i) <= p_i / n

    # A nonuniform three-state channel satisfying the same extreme
    # constraints obeys the general upper bound strictly.
    for n in range(2, 80):
        p = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
        b = (Fraction(1, 4 * n), Fraction(-1, 6 * n), Fraction(-1, 12 * n))
        assert sum(p, Fraction(0)) == 1
        assert sum(b, Fraction(0)) == 0
        assert all(abs(b_i) <= p_i / n for p_i, b_i in zip(p, b))
        retained = n * sum(
            (b_i * b_i / p_i for p_i, b_i in zip(p, b)), Fraction(0)
        )
        assert retained <= Fraction(1, n)


def check_two_chart_formula_and_stress() -> None:
    for n in range(2, 50):
        sigma2 = Fraction(3, 2)
        tau2 = Fraction(5, 4)
        epsilon = Fraction(2, 3)
        s2 = tau2 + epsilon * epsilon * sigma2
        grouped = epsilon * epsilon * sigma2 * sigma2 / s2 * Fraction(n - 1, n)

        for kappa in (Fraction(1), Fraction(0), Fraction(-1), Fraction(2, 5)):
            cross_inner = kappa * s2
            cross = (
                epsilon * epsilon * sigma2 * sigma2 * cross_inner
                / (s2 * s2) * Fraction(n - 1, n)
            )
            assert cross == grouped * kappa

        same_tag_independent_flat = tau2 / s2
        same_tag_opposite_flat = (tau2 - epsilon * epsilon * sigma2) / s2
        assert -1 <= same_tag_independent_flat <= 1
        assert -1 <= same_tag_opposite_flat <= 1


def check_residual_cancellation() -> None:
    for n in range(2, 80):
        sigma2 = Fraction(7, 3)
        tau2 = Fraction(4, 5)
        epsilon = Fraction(3, 7)
        s2 = tau2 + epsilon * epsilon * sigma2
        phi_identity = sigma2 - sigma2
        phi_projection = (
            epsilon * epsilon * sigma2 * sigma2 / s2
            * Fraction(n - 1, n)
        )
        phi_residual = phi_identity - phi_projection
        assert phi_identity == 0
        assert phi_residual == -phi_projection


def check_literal_separated_block_stress() -> None:
    # At a fixed finite N, word blocks q_(n+s) and q_(m+s) are disjoint
    # whenever m-n is outside S-S.  This verifies a concrete choice.
    for n_words in range(2, 25):
        offsets = tuple(3 * j * j + 7 * j for j in range(n_words))
        differences = {a - b for a in offsets for b in offsets}
        gap = max(abs(value) for value in differences) + 1
        assert gap != 0
        assert gap not in differences
        left = set(offsets)
        right = {gap + value for value in offsets}
        assert left.isdisjoint(right)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "linear noisy features and the exact Markov/cross-chart trilemma",
        "Proposition 2.1 (fixed-rank noisy flat retention)",
        "Proposition 3.1 (four-point positivity failure)",
        "Proposition 4.1 (affine Markov dilution)",
        "Proposition 5.1 (linear AFS equals one cross scalar)",
        "Proposition 6.1 (universal exact-anchor cancellation)",
        "identical left and right one-arm laws",
        "repeated physical address",
        "G_linear-cross-origin",
        "No universal multiple-mixing theorem and no dynamical counterexample is claimed",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "linear noise closes AFS; PROVED",
        "P_lin is a Markov operator",
        "G_linear-cross-origin; PROVED",
        "universal multiple mixing; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_external_noisy_projection()
    check_four_point_positivity_failure()
    check_affine_markov_dilution()
    check_two_chart_formula_and_stress()
    check_residual_cancellation()
    check_literal_separated_block_stress()
    check_scope_text()
    print("R776 linear noisy feature checks: PASS")


if __name__ == "__main__":
    main()

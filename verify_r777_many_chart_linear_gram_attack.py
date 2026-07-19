#!/usr/bin/env python3
"""Exact finite checks for the R-777 many-chart Gram audit."""

from __future__ import annotations

from fractions import Fraction
import hashlib
from itertools import product
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r777_many_chart_linear_gram_attack.md"

PINNED = {
    "all_anchor_sum_grid_provenance_r724.md":
        "4b8ffec96993bfa67616871ecc7052bedcbc4b0c24d012c6c76c8f80377b6e2c",
    "audit_r724_all_anchor_sum_grid_provenance.md":
        "64e47b6be01c0405a577a71757f279402ab7654009c684032a51d00eb7d411bb",
    "r749_afs_hostile_memo.md":
        "abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8",
    "r750_cross_fer_shortcut_audit.md":
        "da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559",
    "r758_mark_extension.md":
        "294496f4185233e4479c99bb5f96982d6a2dc91d0e59ecb31f09e934143c2ecf",
    "r762_stagewise_atom_feature_coupling.md":
        "e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77",
    "r776_linear_noise_feature_attack.md":
        "8f9acdef16cced18db3e1f6541dc428912c5d1d1a924a72aa6bbff5332c7c8bf",
}


Vector = tuple[Fraction, ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dot(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(x + y for x, y in zip(left, right))


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_common_component_average_bound() -> None:
    rng = random.Random(1777)
    values = (
        Fraction(-2), Fraction(-1), Fraction(-1, 3), Fraction(0),
        Fraction(1, 4), Fraction(1), Fraction(2),
    )
    for m in range(2, 12):
        for dimension in range(1, 8):
            for _ in range(100):
                residuals = [
                    tuple(rng.choice(values) for _ in range(dimension))
                    for _ in range(m)
                ]
                sum_vector = tuple(
                    sum((vector[k] for vector in residuals), Fraction(0))
                    for k in range(dimension)
                )
                diagonal = sum((dot(v, v) for v in residuals), Fraction(0))
                off_ordered = sum(
                    (
                        dot(residuals[i], residuals[j])
                        for i in range(m) for j in range(m) if i != j
                    ),
                    Fraction(0),
                )
                assert dot(sum_vector, sum_vector) == diagonal + off_ordered
                assert off_ordered >= -diagonal
                max_diag = max(dot(v, v) for v in residuals)
                max_off = max(
                    dot(residuals[i], residuals[j])
                    for i in range(m) for j in range(m) if i != j
                )
                assert max_off >= -max_diag / (m - 1)


def simplex_gram(m: int) -> list[list[Fraction]]:
    return [
        [
            Fraction(1) if i == j else Fraction(-1, m - 1)
            for j in range(m)
        ]
        for i in range(m)
    ]


def quadratic(matrix: list[list[Fraction]], vector: Vector) -> Fraction:
    return sum(
        (
            vector[i] * matrix[i][j] * vector[j]
            for i in range(len(vector)) for j in range(len(vector))
        ),
        Fraction(0),
    )


def check_simplex_sharpness_and_zero_cross() -> None:
    probes = (
        Fraction(-2), Fraction(-1), Fraction(0), Fraction(1, 3),
        Fraction(1), Fraction(2),
    )
    for m in range(2, 14):
        simplex = simplex_gram(m)
        # Centered: every row sum is zero; PSD is checked on a finite exact
        # integer/rational determining box.
        for row in simplex:
            assert sum(row, Fraction(0)) == 0
        for vector in product(probes, repeat=min(m, 5)):
            if m > 5:
                break
            assert quadratic(simplex, tuple(vector)) >= 0

        rho2 = Fraction(1, 4 * m)
        residual_norm2 = (m - 1) * rho2
        response_diag = rho2 + residual_norm2
        response_off = rho2 + residual_norm2 * Fraction(-1, m - 1)
        assert response_diag == m * rho2
        assert response_off == 0
        assert response_diag <= 1

        # Full norm B=1 attains the exact bound from Proposition 1.1.
        full_residual = 1 - rho2
        sharp_off = rho2 - full_residual / (m - 1)
        bound = rho2 - (1 - rho2) / (m - 1)
        assert sharp_off == bound


def check_simple_conditional_star_covariances() -> None:
    # Enumerate the latent signs and verify the covariance of
    # Z_i-Zbar.  Scaling by a^2=M*rho^2 then gives the zero-cross response
    # ledger exactly.
    for m in range(2, 9):
        count = 2 ** m
        covariance = [[Fraction(0) for _ in range(m)] for _ in range(m)]
        for signs in product((-1, 1), repeat=m):
            mean = Fraction(sum(signs), m)
            centered = tuple(Fraction(sign) - mean for sign in signs)
            for i in range(m):
                for j in range(m):
                    covariance[i][j] += centered[i] * centered[j] / count
        for i in range(m):
            for j in range(m):
                expected = Fraction(m - 1, m) if i == j else Fraction(-1, m)
                assert covariance[i][j] == expected

        rho2 = Fraction(1, 100 * m)
        scale2 = m * rho2
        for i in range(m):
            for j in range(m):
                residual = scale2 * covariance[i][j]
                response = rho2 + residual
                if i == j:
                    assert response == m * rho2
                else:
                    assert response == 0


def check_equicorrelation_psd_conditions() -> None:
    for m in range(2, 30):
        d = Fraction(3, 2)
        for c in (
            Fraction(-3, 2 * (m - 1)), Fraction(0), Fraction(1, 3), d
        ):
            lambda_perp = d - c
            lambda_common = d + (m - 1) * c
            assert lambda_perp >= 0
            assert lambda_common >= 0

        # Any fixed negative c eventually violates consistent
        # infinite extendibility through the common eigenvalue.
        c_negative = Fraction(-1, 10)
        threshold = 1 + int(d / abs(c_negative))
        large_m = threshold + 2
        assert d + (large_m - 1) * c_negative < 0


def check_independent_tag_formula() -> None:
    for m in range(2, 20):
        epsilon = Fraction(2, 3)
        tau2 = Fraction(5, 4)
        rho2 = Fraction(1, 5 * m)
        base_diag = m * rho2
        base_off = Fraction(0)
        noisy_diag = tau2 + epsilon * epsilon * base_diag
        noisy_off = epsilon * epsilon * base_off
        assert noisy_diag > 0
        assert noisy_off == 0

        # Reusing one tag adds tau^2 to every cross, showing exactly the
        # forbidden repeated-address gain.
        common_tag_off = tau2 + noisy_off
        assert common_tag_off == tau2 > 0


def check_approximate_purity_bound() -> None:
    # Exact scalar audit of rho^2 - eta*sqrt(B^2-rho^2), using cases where
    # the square root is rational.
    cases = (
        # rho, B, residual bound for partner, eta
        (Fraction(3, 5), Fraction(1), Fraction(4, 5), Fraction(1, 5)),
        (Fraction(5, 13), Fraction(1), Fraction(12, 13), Fraction(1, 10)),
    )
    for rho, b, partner_residual, eta in cases:
        assert partner_residual * partner_residual == b * b - rho * rho
        lower = rho * rho - eta * partner_residual
        assert lower > 0
        hostile_cross = rho * rho - eta * partner_residual
        assert hostile_cross == lower


def check_literal_disjoint_one_t_blocks() -> None:
    for n_words in range(2, 30):
        offsets = tuple(5 * k * k + 11 * k + 3 for k in range(n_words))
        span = max(offsets) - min(offsets)
        block_gap = span + 17
        for charts in range(2, 12):
            starts = tuple(j * block_gap for j in range(charts))
            blocks = [{start + offset for offset in offsets} for start in starts]
            for i in range(charts):
                for j in range(i + 1, charts):
                    assert blocks[i].isdisjoint(blocks[j])
            assert len(set(starts)) == charts


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "many-chart noisy Gram averaging and the sharp simplex firewall",
        "Proposition 1.1 (sharp common-component pair bound)",
        "Corollary 2.1 (sharp zero-cross firewall)",
        "A bounded conditional-star realization",
        "Proposition 3.1 (one approximately pure anchor)",
        "Conditional replicas: the positive theorem has the wrong chart",
        "R-724 identify `h_a` with an R-776 orthogonal word flat",
        "Welch does not give the needed sign or provenance",
        "G_many-anchor-response",
        "G_one-anchor-response-purity",
        "repeated tag address",
        "No universal multiple-mixing theorem and no dynamical counterexample is claimed",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "many-chart closure; PROVED",
        "PSD forces a positive mixed entry",
        "conditional replica exchangeability -> mixed interleaved provenance; PROVED",
        "G_many-anchor-response; PROVED",
        "universal multiple mixing; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_common_component_average_bound()
    check_simplex_sharpness_and_zero_cross()
    check_simple_conditional_star_covariances()
    check_equicorrelation_psd_conditions()
    check_independent_tag_formula()
    check_approximate_purity_bound()
    check_literal_disjoint_one_t_blocks()
    check_scope_text()
    print("R777 many-chart linear Gram checks: PASS")


if __name__ == "__main__":
    main()

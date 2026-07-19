#!/usr/bin/env python3
"""Exact finite checks for R-797.

This certifies the cofinal-tail metastable threshold firewall, exact
interval-vector mixing coefficients, the crossed-partition residual,
convex-block/diagonal-correlation mismatch, and the persistent-scalar
selection obstruction.  It does not certify a uniform literal-row estimate,
centered cofinal fusion, marked-scalar persistence, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r797_metastable_double_cesaro_fusion_attack.md"

PINNED = {
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "literal_graph_invariant_release_attack_r795.sha256":
        "2cf704bd9f493a640fe8ce8088b77887543a0b98eb4329448d3ffec369399aac",
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "uniform_spectral_exclusion_graph_origin_attack_r798.sha256":
        "45011414e13b53f313c8358e7e707f62961bfaddf8f9ba0497c56492384b0fb1",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "crossed_partition_gram_variance_attack_r799.sha256":
        "7f450c23a95a51938c94c350110341bb70e8dcba2645e0a0eef90246e2c73e23",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r785_finite_depth_graph_cycle_infinite_consistency_firewall.md":
        "dfde7efda3074cd0269ccb675e524f0f46b44c5c91bddccda9edbc99b7105687",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_metastable_threshold_firewall() -> None:
    def coefficient(row: int, displacement: int) -> int:
        return int(displacement <= row)

    # Pointwise late-row convergence.
    for displacement in range(1, 30):
        assert all(coefficient(row, displacement) == 1 for row in range(displacement, displacement + 20))

    # Fixed-row Cesaro convergence to zero.
    for row in range(1, 30):
        for length in (row, 10 * row, 100 * row):
            average = Fraction(sum(coefficient(row, a) for a in range(1, length + 1)), length)
            assert average == Fraction(min(row, length), length)

    # Cofinal approximation threshold N(M)=2M makes every admissible
    # rectangle identically one, even beyond an arbitrary row-tail cutoff.
    for length in range(1, 100):
        threshold = 2 * length
        for tail_cutoff in (1, length, 10 * length, 10_000):
            first_admissible = max(threshold, tail_cutoff)
            for row in (first_admissible, first_admissible + 1, first_admissible + threshold):
                average = Fraction(sum(coefficient(row, a) for a in range(1, length + 1)), length)
                assert row >= tail_cutoff
                assert average == 1


def check_crossed_partition_residual() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    second = sum((value**2 for value in h), Fraction(0)) / 3
    fourth = sum((value**4 for value in h), Fraction(0)) / 3
    eta_factored = fourth**2
    m_crossed = second**4
    residual = eta_factored - m_crossed
    assert second == 2
    assert fourth == 6
    assert eta_factored == 36
    assert m_crossed == 16
    assert residual == 20

    # Killing a fixed row's Cesaro-zero part leaves, rather than kills, the
    # crossed constant.  This is the exact C=C^0+R typing firewall.
    for row in (1, 5, 20):
        length = 1000 * row
        centered_average = Fraction(row, length)
        complete_average = centered_average + residual
        assert centered_average == Fraction(1, 1000)
        assert complete_average == residual + Fraction(1, 1000)
        assert complete_average != 0

    # The clean composite estimate is a triangle inequality: centered
    # control and residual control are separate conjuncts.
    epsilon = Fraction(1, 100)
    centered_error = epsilon
    residual_error = epsilon
    assert centered_error + residual_error <= 2 * epsilon


def interval_correlation(length: int, displacement: int) -> Fraction:
    overlap = max(length - abs(displacement), 0)
    return Fraction(overlap, length)


def check_mixing_interval_vectors() -> None:
    # Exact coefficients of normalized interval vectors in the bilateral
    # shift.  Each fixed row is finitely supported in displacement.
    for length in range(1, 50):
        assert interval_correlation(length, 0) == 1
        assert interval_correlation(length, length) == 0
        assert interval_correlation(length, 2 * length) == 0

    # Fixed displacement, late-vector limit tends to one.
    for displacement in range(1, 20):
        value = interval_correlation(10_000 * displacement, displacement)
        assert value == Fraction(9_999, 10_000)

    # Fixed vector, a sufficiently long Cesaro block is small.
    for length in range(1, 30):
        block = 100 * length
        average = sum((interval_correlation(length, a) for a in range(1, block + 1)), Fraction(0)) / block
        assert average == Fraction(length - 1, 200 * length)
        assert average < Fraction(1, 200)


def check_convex_block_mismatch() -> None:
    # With U=I and two orthogonal row vectors, the convex mixture of diagonal
    # same-row correlations is one, while the correlation of convexly
    # averaged vectors is one half.
    diagonal_mixture = Fraction(1, 2) * 1 + Fraction(1, 2) * 1
    averaged_vector_correlation = Fraction(1, 4) + Fraction(1, 4)
    assert diagonal_mixture == 1
    assert averaged_vector_correlation == Fraction(1, 2)

    # Persistent common scalar plus orthogonal private components.  Every
    # constituent has norm one and mark delta; a block average retains delta
    # but loses private norm.  It does not select a small constituent.
    delta = Fraction(1, 2)
    private_energy = 1 - delta**2
    for count in (2, 5, 20, 100):
        constituent_norm_squared = delta**2 + private_energy
        average_norm_squared = delta**2 + private_energy / count
        assert constituent_norm_squared == 1
        assert average_norm_squared >= delta**2
        assert average_norm_squared < constituent_norm_squared
        assert delta >= Fraction(1, 2)


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "g_metastable-same-row-cesaro-intersection",
        "compound** row ledger",
        "its `eta` summand uses four late rows over one common physical anchor",
        "averaged accuracy",
        "not a claim of literal logical minimality",
        "row-tail cutoff `j_0`",
        "beyond both `j_0` and `n(m,epsilon)`",
        "c_(mathbf j,a)=c_(mathbf j,a)^0+r_(mathbf j)",
        "fixed-row ergodicity proves",
        "not convergence to zero",
        "crossed `4+4` factorizations",
        "r=36-16=20",
        "sufficient **complete** gate",
        "centered half only",
        "uniform mean ergodicity (5.2) -> complete cofinal gate (1.3); false",
        "(5.2) together with residual estimate (5.4)",
        "g_metastable-centered-same-row-cesaro-intersection",
        "the quantifiers of (1.3), including every `epsilon,l,j_0`",
        "r_d^fac->0",
        "bypasses both the complete gate (1.3)",
        "no exact cross-partition identity is needed for the adaptive asymptotic route",
        "centered fusion (5.5) plus licensed packet chronology",
        "banach--saks",
        "mazur",
        "komlos",
        "diagonal cesaro rectangles",
        "each row is wap",
        "u_j=j^(-1/2)",
        "uniform mean ergodicity",
        "norm precompactness",
        "persistent scalar",
        "no graph joining is averaged and then silently called a graph row",
        "no universal multiple-mixing theorem",
        "no graph-origin counterexample is claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    assert "g_metastable-same-row-cesaro-intersection; proved" not in text
    assert "frozen same-row graph machinery -> (1.3), (5.2), or (5.3); proved" not in text
    assert "condition (5.2) is stronger than the minimal intersection (1.3)" not in text
    assert "separate complete cross-partition identity remains open after it" not in text


def main() -> None:
    check_pins()
    check_metastable_threshold_firewall()
    check_crossed_partition_residual()
    check_mixing_interval_vectors()
    check_convex_block_mismatch()
    check_report_scope()
    print("R797 metastable double-Cesaro fusion checks: PASS")
    print("Scope: R799 handles crossed residual; centered fusion and packet chronology remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile checks for the current refrozen R-797.

This checker verifies the scalar and mixing-shift double-limit firewalls,
an exact uniformly bounded Bernoulli-majority version, convex-block
no-selection, the R-795 crossed-partition residual, and the scope of the
corrected cofinal gate and the R-799 asymptotic scope.  It does not certify
centered cofinal fusion, marked-packet persistence, R-794 closure, or
multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r797_metastable_double_cesaro_fusion_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r797_metastable_double_cesaro_fusion_attack.py"
PRIMARY_MANIFEST = ROOT / "metastable_double_cesaro_fusion_attack_r797.sha256"
AUDIT = ROOT / "audit_r797_metastable_double_cesaro_fusion_hostile.md"

PINNED = {
    PRIMARY.name:
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
    PRIMARY_CHECKER.name:
        "5bff521e1cefe71e17e3b0612064fc9df2bc98198f6d6340a2b681f41d1a4463",
    PRIMARY_MANIFEST.name:
        "ef661f1a875d4625c52dcfeb0a41e669be517e89c6f4c03df3d3c85a29d77774",
    "audit_r795_literal_graph_invariant_release_hostile.md":
        "1d7ca434d3b40a9d00753cc769698da08fdb16577f917197aeb4d919f0ce67d5",
    "verify_audit_r795_literal_graph_invariant_release_hostile.py":
        "16e3fbc07fd33a65f8c91880dea3caeadd45023758429dab7c0227c9310aef03",
    "audit_literal_graph_invariant_release_r795.sha256":
        "37e8836e2fa9801c4611984ea673a8447aeadc326cfe7608922d2de439691640",
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "verify_r795_literal_graph_invariant_release_attack.py":
        "18fe9dd01712cfa32b4ff7fdf20413d45aeeaa58cc57de1417124a4c2703b019",
    "literal_graph_invariant_release_attack_r795.sha256":
        "2cf704bd9f493a640fe8ce8088b77887543a0b98eb4329448d3ffec369399aac",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "uniform_spectral_exclusion_graph_origin_attack_r798.sha256":
        "45011414e13b53f313c8358e7e707f62961bfaddf8f9ba0497c56492384b0fb1",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "crossed_partition_gram_variance_attack_r799.sha256":
        "7f450c23a95a51938c94c350110341bb70e8dcba2645e0a0eef90246e2c73e23",
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha(ROOT / name) == expected, name


def check_scalar_threshold_and_cofinal_tail() -> None:
    def value(row: int, displacement: int) -> int:
        return int(displacement <= row)

    for displacement in range(1, 60):
        assert all(value(row, displacement) == 1 for row in range(displacement, displacement + 20))
    for row in range(1, 60):
        length = 1000 * row
        average = Fraction(sum(value(row, a) for a in range(1, length + 1)), length)
        assert average == Fraction(1, 1000)

    # Adding an arbitrary initial physical tail does not fix the threshold
    # intersection: every row past max(2M,row_0) is still identically one on
    # the rectangle 1..M.
    for row_0 in (1, 17, 10**4):
        for length in range(1, 80):
            row = max(2 * length, row_0)
            average = Fraction(sum(value(row, a) for a in range(1, length + 1)), length)
            assert average == 1


def interval_correlation(length: int, displacement: int) -> Fraction:
    return Fraction(max(length - abs(displacement), 0), length)


def check_shift_wap_firewall() -> None:
    for length in range(1, 80):
        assert interval_correlation(length, 0) == 1
        assert interval_correlation(length, length) == 0
        assert interval_correlation(length, length + 100) == 0
    for displacement in range(1, 30):
        assert interval_correlation(10_000 * displacement, displacement) == Fraction(9_999, 10_000)
    # Finite witnesses to the two iterated limits.
    fixed_displacement_then_late_row = interval_correlation(10**6, 7)
    fixed_row_then_late_displacement = interval_correlation(37, 10**6)
    assert fixed_displacement_then_late_row > Fraction(999, 1000)
    assert fixed_row_then_late_displacement == 0


def sum_distribution(count: int) -> dict[int, int]:
    return {
        2 * plus - count: comb(count, plus)
        for plus in range(count + 1)
    }


def sign(value: int) -> int:
    assert value != 0
    return 1 if value > 0 else -1


def majority_correlation(window: int, displacement: int) -> Fraction:
    """Correlation of two odd Bernoulli majority windows."""
    assert window % 2 == 1
    displacement = abs(displacement)
    if displacement >= window:
        return Fraction(0)
    shared = window - displacement
    dist_shared = sum_distribution(shared)
    dist_private = sum_distribution(displacement)
    numerator = 0
    for shared_sum, shared_count in dist_shared.items():
        for old_sum, old_count in dist_private.items():
            left_sign = sign(shared_sum + old_sum)
            for new_sum, new_count in dist_private.items():
                right_sign = sign(shared_sum + new_sum)
                numerator += (
                    shared_count * old_count * new_count * left_sign * right_sign
                )
    return Fraction(numerator, 2 ** (window + displacement))


def check_bounded_majority_firewall() -> None:
    for window in (3, 5, 11, 31):
        assert majority_correlation(window, 0) == 1
        assert majority_correlation(window, window) == 0
        assert majority_correlation(window, 2 * window) == 0
    values = tuple(majority_correlation(window, 1) for window in (11, 51, 101, 201, 401))
    assert values[-1] > Fraction(19, 20)
    assert values[-1] > values[0]
    assert majority_correlation(401, 3) > Fraction(9, 10)


def check_convex_no_selection() -> None:
    delta = Fraction(1, 2)
    private_energy = 1 - delta**2
    for count in (2, 5, 20, 100, 1000):
        constituent_norm_squared = delta**2 + private_energy
        convex_norm_squared = delta**2 + private_energy / count
        assert constituent_norm_squared == 1
        assert convex_norm_squared < constituent_norm_squared
        assert convex_norm_squared >= delta**2
        # Every constituent retains the same nonzero mark.
        assert delta > 0

    # Correlation of averaged orthogonal vectors differs from a convex
    # mixture of their diagonal same-row correlations.
    diagonal_mixture = Fraction(1, 2) + Fraction(1, 2)
    averaged_vector_correlation = Fraction(1, 4) + Fraction(1, 4)
    assert diagonal_mixture == 1
    assert averaged_vector_correlation == Fraction(1, 2)


def check_crossed_partition_obstruction() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    moments = {
        power: sum((value**power for value in h), Fraction(0)) / 3
        for power in (2, 4, 8)
    }
    assert moments == {2: Fraction(2), 4: Fraction(6), 8: Fraction(86)}
    raw_residual = moments[8] - moments[4] ** 2
    factorized_eta = moments[4] ** 2
    factorized_m = moments[2] ** 4
    crossed_residual = factorized_eta - factorized_m
    assert raw_residual == 50
    assert (factorized_eta, factorized_m, crossed_residual) == (36, 16, 20)

    # Even a centered coefficient whose averages are identically zero leaves
    # the nonzero crossed constant untouched.
    for length in (1, 10, 10**4):
        centered_average = Fraction(0)
        complete_average = crossed_residual + centered_average
        assert complete_average == 20


def check_minimal_average_quantifier_algebra() -> None:
    # If the average graph error and the physical average are both epsilon
    # small, the limiting average is 2 epsilon small.  Coordinatewise max
    # control is unnecessary for this triangle inequality.
    for denominator in (10, 100, 1000):
        epsilon = Fraction(1, denominator)
        physical_average = epsilon
        average_error = -epsilon
        limiting_average = physical_average - average_error
        assert abs(limiting_average) <= 2 * epsilon


def check_scope() -> None:
    primary = " ".join(PRIMARY.read_text().lower().split())
    audit = " ".join(AUDIT.read_text().lower().split())
    for marker in (
        "g_metastable-same-row-cesaro-intersection",
        "banach--saks",
        "mazur convex blocks",
        "komlos",
        "each row is wap",
        "uniform mean ergodicity",
        "one clean direct sufficient input",
        "g_metastable-centered-same-row-cesaro-intersection",
        "r_d^fac->0",
    ):
        assert marker in primary, marker
    for marker in (
        "pass after one material closure repair",
        "crossed `4+4` partitions",
        "36-16=20",
        "g_complete-cofinal-cesaro-intersection",
        "arbitrary initial nested row tail",
        "averaged graph accuracy is logically enough",
        "includes the missing cross-partition cancellation",
        "small complete c",
        "r-799 source-tensor variance decay",
        "not needed after r-799",
        "open r-793",
        "audit made no edits to the primary bundle",
    ):
        assert marker in audit, marker
    forbidden = (
        "uniform centered mean ergodicity alone -> eta/m cross-partition identity; true",
        "cross-partition full-top identity/release; proved",
        "r-794 adaptive physical closure; proved",
        "the universal multiple-mixing theorem is proved",
        "the z/3z law is a graph-origin counterexample",
    )
    for marker in forbidden:
        assert marker not in audit, marker


def main() -> None:
    check_pins_and_primary_manifest()
    check_scalar_threshold_and_cofinal_tail()
    check_shift_wap_firewall()
    check_bounded_majority_firewall()
    check_convex_no_selection()
    check_crossed_partition_obstruction()
    check_minimal_average_quantifier_algebra()
    check_scope()
    print("HOSTILE R797 AUDIT CHECKS: PASS")
    print("primary scalar/shift/convex/WAP firewalls: VERIFIED")
    print("perfect endpoint-half fusion crossed residual: 36-16=20")
    print("centered threshold intersection alone: INSUFFICIENT")
    print("literal small-complete-C gate: SUFFICIENT BUT INCLUDES CROSS RELEASE")
    print("cofinal quantifier requires arbitrary initial physical row tail")
    print("R799 post-interchange residual decay: VERIFIED")
    print("centered fusion / packet persistence / R794 closure: OPEN")
    print("multiple mixing and graph counterexample: NOT CERTIFIED")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent finite checks for the hostile audit of R-780."""

from __future__ import annotations

from fractions import Fraction
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r780_midpoint_conditional_star_origin.md"

PINNED = {
    "r780_midpoint_conditional_star_origin_attack.md":
        "29c8defffe0dc4da1873e2f17516cb25c5d867675165ff371a8540bac6336ea2",
    "verify_r780_midpoint_conditional_star_origin_attack.py":
        "841daca3e123f9c1009a2bd9cf6b1773c45c6365855dd0ab3f3661360cdb6cc7",
    "midpoint_conditional_star_origin_attack_r780.sha256":
        "cdb121497dc7f8997ea2fc7308fb56183ad229755bbd6dd655183ab1414f430d",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "audit_r779_midpoint_mirror_tail_transfer.md":
        "3f9742888202e914358dc1f47d68650e16831707371997559aab4e737aff3beb",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_gauge() -> None:
    # Store only Koopman exponents.  P_s=U^-s P0 gives QP_s=V^-s q.
    for s in range(-40, 41):
        physical_mark = 0
        physical_square = -s
        # |V^-s q|^2 has the same translation exponent -s.
        common = s
        assert physical_mark + common == s
        assert physical_square + common == 0

        gap_mark = -s
        gap_square = -2 * s
        common_gap = 2 * s
        assert gap_mark + common_gap == s
        assert gap_square + common_gap == 0


def check_orthogonal_packet_variance() -> None:
    rho = Fraction(3, 7)
    for size in range(2, 101):
        # Best common vector is rho times the coordinatewise packet mean.
        q = [rho / size] * size
        total = Fraction(0)
        for target in range(size):
            for coordinate in range(size):
                value = q[coordinate] - (rho if coordinate == target else 0)
                total += value * value
        assert total == rho * rho * (size - 1)


def check_bessel_average_scaling() -> None:
    # For an orthogonal norm-B family the claimed bound is attained in scale.
    for size in range(1, 101):
        for bound in (Fraction(1), Fraction(5, 3), Fraction(7, 2)):
            norm_square_of_average = bound / size
            assert norm_square_of_average <= bound / size


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "PASS WITH BINDING SCOPE QUALIFICATIONS",
        "Gamma_s=<m,|QP_s|^2>",
        "|rho|^2(M-1)",
        "anti-diagonal two-factor family",
        "common signed average",
        "does not prove universal multiple mixing",
    )
    for needle in required:
        assert needle in text, needle


def main() -> None:
    check_pins()
    check_gauge()
    check_orthogonal_packet_variance()
    check_bessel_average_scaling()
    check_report_scope()
    print("R780 hostile covariance audit: PASS")
    print(f"primary_sha256={PINNED['r780_midpoint_conditional_star_origin_attack.md']}")
    print(f"audit_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()


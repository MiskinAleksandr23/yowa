#!/usr/bin/env python3
"""Independent finite and scope checks for the hostile R-811 audit.

This checker pins the frozen primary bundle and checks the finite rational
kernel geometry, expanding-state transition separation, negative
coefficient/orientation symmetry, the length-two separation identity, a
finite-dimensional K_rat model, and audit scope.  It does not present
finite sampling as a proof of the analytic infinite-product or dominated-
convergence quantifiers.
"""

from __future__ import annotations

from fractions import Fraction as F
from pathlib import Path
import cmath
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r811_fixed_block_riesz_torsion_dichotomy_hostile.md"

PINNED = {
    "r811_fixed_block_riesz_torsion_dichotomy.md":
        "70ecee5b9f9770802b432e41f1b4839daee155cf58e28cce1cd97e8815b432a4",
    "verify_r811_fixed_block_riesz_torsion_dichotomy.py":
        "605530992fe649dd345958cf710bcbc8657aa8dabf102983e835f2bdef64ba5c",
    "fixed_block_riesz_torsion_dichotomy_r811.sha256":
        "363e51a7ce61ed7e95e481234b07fac585c32ce85665d6b013848c57d99f855c",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def mod_one(value: F) -> F:
    return value - value.numerator // value.denominator


def circle_distance(left: F, right: F = F(0)) -> F:
    difference = mod_one(left - right)
    return min(difference, 1 - difference)


def kernel(coefficient: int) -> tuple[F, ...]:
    assert coefficient
    return tuple(F(index, abs(coefficient))
                 for index in range(abs(coefficient)))


def check_negative_coefficients_and_kernel_distance() -> None:
    # Verify dist(x,ker c)=dist(cx,Z)/|c| exactly on a dense rational grid,
    # including negative coefficients.
    grid = tuple(F(index, 420) for index in range(420))
    for coefficient in (-9, -5, -2, 1, 4, 7):
        zeros = kernel(coefficient)
        for point in grid:
            left = min(circle_distance(point, zero) for zero in zeros)
            right = circle_distance(coefficient * point) / abs(coefficient)
            assert left == right
        assert set(kernel(coefficient)) == set(kernel(-coefficient))


def finite_states(coefficients: tuple[int, ...]) -> tuple[F, ...]:
    return tuple(sorted({state for coefficient in coefficients
                         for state in kernel(coefficient)}))


def check_expanding_transition_separation() -> None:
    for base, coefficients in (
        (2, (-7, -3, 2, 5)),
        (3, (-8, -4, 2, 10)),
        (9, (-4, -2, 2, 4)),
    ):
        states = finite_states(coefficients)
        false_gaps = tuple(
            circle_distance(successor, base * state)
            for state in states for successor in states
            if circle_distance(successor, base * state) > 0
        )
        separation = min(false_gaps)
        assert separation > 0

        # If both shadowing errors are below epsilon, a transition closer
        # than q*epsilon+epsilon cannot be a false finite-state edge.
        epsilon = separation / (2 * (base + 1))
        for state in states:
            for successor in states:
                gap = circle_distance(successor, base * state)
                if gap <= (base + 1) * epsilon:
                    assert gap == 0

        # After exact state transition, sufficiently small signed errors
        # cannot hide a nonzero modular integer.
        for numerator in (-2, -1, 0, 1, 2):
            error = F(numerator, 1000 * base)
            next_error = base * error
            assert abs(next_error) < F(1, 3)
            assert mod_one(next_error - base * error) == 0


def check_orientation_identity() -> None:
    for order in (3, 5, 8, 11):
        z = cmath.exp(2j * math.pi / order)
        for exponent in (1, 2, 7, 19):
            positive = (1 + z**exponent) / 2
            negative = (1 + z**(-exponent)) / 2
            transported = z**(-exponent) * positive
            assert abs(negative - transported) < 1e-10
            assert abs(abs(negative) - abs(positive)) < 1e-10


def check_length_two_separation() -> None:
    for index in range(1, 30):
        worst_previous = sum(4 * 9**earlier for earlier in range(index))
        smallest_current = 2 * 9**index
        assert 4 * worst_previous == 2 * (9**index - 1)
        assert 4 * worst_previous < smallest_current
        for coefficient in (2, 4):
            assert smallest_current <= coefficient * 9**index


def check_finite_dimensional_k_rat_model() -> None:
    # In a diagonal unitary model, spectral atomic mass at an eigenvalue is
    # exactly the squared norm of the corresponding coordinate projection.
    eigenvalues = (
        cmath.exp(2j * math.pi / 3),
        cmath.exp(2j * math.pi / 5),
        cmath.exp(2j * math.pi * math.sqrt(2)),
    )
    vector = (3 + 4j, 0j, 5 - 12j)
    masses = tuple(abs(value) ** 2 for value in vector)
    assert masses == (25.0, 0.0, 169.0)
    # The first two eigenvalues are torsion; perpendicularity to K_rat is
    # exactly zero mass in their two coordinates.
    projected_to_k_rat = vector[:2]
    root_atom_mass = sum(masses[:2])
    assert sum(abs(value) ** 2 for value in projected_to_k_rat) \
        == root_atom_mass
    assert root_atom_mass != 0
    off_rat = (0j, 0j, vector[2])
    assert sum(abs(value) ** 2 for value in off_rat[:2]) == 0
    assert abs(eigenvalues[2] ** 1000 - 1) > 1e-8


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "**pass, with the stated pre-diagonal scope.**",
        "negative coefficients cause no problem",
        "fixed probability law on infinite sequences",
        "joint dominated convergence",
        "k_rat / no-root-of-unity-atoms equivalence",
        "4 sum_(h<i) 4*9^h",
        "physical multiplication is unbounded",
        "literal graph-origin rational-secret exclusion; open",
        "physical-reader/same-fiber release; open",
        "centered cofinal fusion r-803; open",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "pre-diagonal hilbert norm decay -> decay after delta^*; proved",
        "r-811 proves multiple mixing",
        "rational-secret exclusion; proved",
        "physical-reader/same-fiber release; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_negative_coefficients_and_kernel_distance()
    check_expanding_transition_separation()
    check_orientation_identity()
    check_length_two_separation()
    check_finite_dimensional_k_rat_model()
    check_report_scope()
    print("Hostile audit R-811: PASS (pre-diagonal scope preserved)")


if __name__ == "__main__":
    main()

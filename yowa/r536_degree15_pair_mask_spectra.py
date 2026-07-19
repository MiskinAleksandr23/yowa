#!/usr/bin/env python3
"""Exact certificates for the R-536 degree-15 pair-target masks at r=6.

This reuses the integer multinomial Gram engine from R-525.  No floating
point number is used in a certificate.  The two non-scalar S_6 isotypic
actions have degrees two and three.  We exhibit one disjoint integer
sign-change interval for every nonzero root of their exact characteristic
polynomials; because the actions are restrictions of a positive Gram
operator, these intervals exhaust their spectra.  Rational square-root
brackets then certify the displayed nine-place nuclear-norm intervals.

Floating point is used only to locate initial integer brackets and to choose
candidate decimal endpoints; every candidate is subsequently checked by
integer/rational arithmetic.
"""

from fractions import Fraction
from math import ceil, floor, isqrt, sqrt
import argparse

import numpy as np

from r525_pair_mask_spectra import exact_isotypic_data, gram_matrix


R = 6
DEGREE = 15
NORMALIZATION_SQUARED = R**DEGREE
SQRT_DENOMINATOR = 10**6
DECIMAL_DENOMINATOR = 10**9


CASES = (
    ("C:same-5", (5, 2, 2, 2, 2, 2), (0, 1)),
    ("C:same-2", (5, 2, 2, 2, 2, 2), (5, 6)),
    ("C:5+2", (5, 2, 2, 2, 2, 2), (0, 5)),
    ("C:distinct-2", (5, 2, 2, 2, 2, 2), (5, 7)),
    ("D:same-4", (4, 3, 2, 2, 2, 2), (0, 1)),
    ("D:same-3", (4, 3, 2, 2, 2, 2), (4, 5)),
    ("D:same-2", (4, 3, 2, 2, 2, 2), (7, 8)),
    ("D:4+3", (4, 3, 2, 2, 2, 2), (0, 4)),
    ("D:4+2", (4, 3, 2, 2, 2, 2), (0, 7)),
    ("D:3+2", (4, 3, 2, 2, 2, 2), (4, 7)),
    ("D:distinct-2", (4, 3, 2, 2, 2, 2), (7, 9)),
    ("E:same-3", (3, 3, 3, 2, 2, 2), (0, 1)),
    ("E:same-2", (3, 3, 3, 2, 2, 2), (9, 10)),
    ("E:distinct-3", (3, 3, 3, 2, 2, 2), (0, 3)),
    ("E:3+2", (3, 3, 3, 2, 2, 2), (0, 9)),
    ("E:distinct-2", (3, 3, 3, 2, 2, 2), (9, 11)),
)

SMALL_PROFILES = {
    (5, 2, 2, 2, 2, 2),
    (4, 3, 2, 2, 2, 2),
    (3, 3, 3, 2, 2, 2),
}


def small_successor(counts):
    profile = tuple(sorted((count for count in counts if count), reverse=True))
    return profile in SMALL_PROFILES


def determinant_3(matrix):
    a, b, c = (int(value) for value in matrix[0])
    d, e, f = (int(value) for value in matrix[1])
    g, h, i = (int(value) for value in matrix[2])
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def characteristic_polynomial(matrix):
    """Return monic coefficients in descending order, exactly."""
    if matrix.shape == (2, 2):
        a, b = (int(value) for value in matrix[0])
        c, d = (int(value) for value in matrix[1])
        return [1, -(a + d), a * d - b * c]
    assert matrix.shape == (3, 3)
    a = [[int(value) for value in row] for row in matrix]
    e1 = a[0][0] + a[1][1] + a[2][2]
    e2 = (
        a[0][0] * a[1][1]
        - a[0][1] * a[1][0]
        + a[0][0] * a[2][2]
        - a[0][2] * a[2][0]
        + a[1][1] * a[2][2]
        - a[1][2] * a[2][1]
    )
    e3 = determinant_3(matrix)
    return [1, -e1, e2, -e3]


def polynomial_value(coefficients, argument):
    answer = Fraction(0)
    for coefficient in coefficients:
        answer = answer * argument + coefficient
    return answer


def nonzero_polynomial(coefficients):
    """Factor x^m and return (remaining polynomial, m)."""
    coefficients = list(coefficients)
    zero_multiplicity = 0
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
        zero_multiplicity += 1
    return coefficients, zero_multiplicity


def certified_root_intervals(coefficients):
    """Give disjoint exact integer sign-change brackets for all roots.

    The input here is known a priori to be the characteristic polynomial of
    a positive self-adjoint restriction, expressed in a nonorthonormal
    basis.  Hence all its roots are real and nonnegative.
    """
    reduced, zero_multiplicity = nonzero_polynomial(coefficients)
    degree = len(reduced) - 1
    if degree == 0:
        return [(Fraction(0), Fraction(0), zero_multiplicity)] if zero_multiplicity else []

    approximate = sorted(float(root.real) for root in np.roots(reduced))
    assert len(approximate) == degree
    brackets = []
    for root in approximate:
        assert root > 0
        radius = 2
        while True:
            left = max(0, floor(root) - radius)
            right = ceil(root) + radius
            left_value = polynomial_value(reduced, Fraction(left))
            right_value = polynomial_value(reduced, Fraction(right))
            if left_value == 0:
                bracket = (Fraction(left), Fraction(left), 1)
                break
            if right_value == 0:
                bracket = (Fraction(right), Fraction(right), 1)
                break
            if left_value * right_value < 0:
                bracket = (Fraction(left), Fraction(right), 1)
                break
            radius *= 2
            assert radius < 10**7
        brackets.append(bracket)

    brackets.sort()
    assert len(brackets) == degree
    assert all(brackets[index][1] < brackets[index + 1][0] for index in range(degree - 1))
    if zero_multiplicity:
        brackets.insert(0, (Fraction(0), Fraction(0), zero_multiplicity))
    return brackets


def rational_sqrt_bracket(number, denominator=SQRT_DENOMINATOR):
    assert number >= 0
    scaled_numerator = number.numerator * denominator * denominator
    scaled_denominator = number.denominator
    lower_numerator = isqrt(scaled_numerator // scaled_denominator)
    while (lower_numerator + 1) ** 2 * scaled_denominator <= scaled_numerator:
        lower_numerator += 1
    while lower_numerator**2 * scaled_denominator > scaled_numerator:
        lower_numerator -= 1
    if lower_numerator**2 * scaled_denominator == scaled_numerator:
        upper_numerator = lower_numerator
    else:
        upper_numerator = lower_numerator + 1
    lower = Fraction(lower_numerator, denominator)
    upper = Fraction(upper_numerator, denominator)
    assert lower * lower <= number <= upper * upper
    return lower, upper


def trace_sqrt_bracket(trivial_action, standard_action, lambda_42, lambda_411):
    lower = Fraction(0)
    upper = Fraction(0)
    spectral_data = []
    for name, action, irrep_dimension in (
        ("trivial", trivial_action, 1),
        ("standard", standard_action, 5),
    ):
        polynomial = characteristic_polynomial(action)
        intervals = certified_root_intervals(polynomial)
        spectral_data.append((name, polynomial, intervals))
        for eigen_lower, eigen_upper, multiplicity in intervals:
            sqrt_lower, _ = rational_sqrt_bracket(eigen_lower)
            _, sqrt_upper = rational_sqrt_bracket(eigen_upper)
            lower += irrep_dimension * multiplicity * sqrt_lower
            upper += irrep_dimension * multiplicity * sqrt_upper
    for scalar, multiplicity in ((lambda_42, 9), (lambda_411, 10)):
        sqrt_lower, sqrt_upper = rational_sqrt_bracket(Fraction(scalar))
        lower += multiplicity * sqrt_lower
        upper += multiplicity * sqrt_upper
    return lower, upper, spectral_data


def normalized_decimal_bracket(trace_lower, trace_upper):
    """Certify p/1e9 < ||M||_1 < q/1e9 using only integers."""
    numerical_lower = float(trace_lower) / sqrt(NORMALIZATION_SQUARED)
    numerical_upper = float(trace_upper) / sqrt(NORMALIZATION_SQUARED)
    lower_numerator = floor(numerical_lower * DECIMAL_DENOMINATOR)
    upper_numerator = ceil(numerical_upper * DECIMAL_DENOMINATOR)

    def lower_is_valid(numerator):
        candidate = Fraction(numerator, DECIMAL_DENOMINATOR)
        return candidate * candidate * NORMALIZATION_SQUARED <= trace_lower * trace_lower

    def upper_is_valid(numerator):
        candidate = Fraction(numerator, DECIMAL_DENOMINATOR)
        return trace_upper * trace_upper <= candidate * candidate * NORMALIZATION_SQUARED

    while not lower_is_valid(lower_numerator):
        lower_numerator -= 1
    while lower_is_valid(lower_numerator + 1):
        lower_numerator += 1
    while not upper_is_valid(upper_numerator):
        upper_numerator += 1
    while upper_numerator > 0 and upper_is_valid(upper_numerator - 1):
        upper_numerator -= 1
    return (
        Fraction(lower_numerator, DECIMAL_DENOMINATOR),
        Fraction(upper_numerator, DECIMAL_DENOMINATOR),
    )


def fraction_text(number):
    return f"{number.numerator}/{number.denominator}"


def run_language(language):
    predicate = None if language == "active" else small_successor
    print("LANGUAGE", language)
    for name, profile, targets in CASES:
        if predicate is None:
            gram, orbit_entries = gram_matrix(profile, targets)
        else:
            gram, orbit_entries = gram_matrix(profile, targets, predicate)
        (
            trivial_action,
            standard_action,
            trivial_trace,
            standard_trace,
            lambda_42,
            lambda_411,
        ) = exact_isotypic_data(gram)
        trace_lower, trace_upper, spectral_data = trace_sqrt_bracket(
            trivial_action, standard_action, lambda_42, lambda_411
        )
        norm_lower, norm_upper = normalized_decimal_bracket(trace_lower, trace_upper)
        support = int(np.trace(gram))
        hs_squared = Fraction(support, NORMALIZATION_SQUARED)
        if trace_upper * trace_upper < NORMALIZATION_SQUARED:
            status = "SUBCRITICAL"
        elif trace_lower * trace_lower > NORMALIZATION_SQUARED:
            status = "SUPERCRITICAL"
        else:
            raise AssertionError("rational bracket did not decide the unit threshold")

        print(name)
        print("  profile/targets:", profile, targets)
        print("  support:", support)
        print("  S2^2:", fraction_text(hs_squared))
        print("  trivial action:", trivial_action.tolist())
        print("  standard action:", standard_action.tolist())
        print(
            "  traces/scalars:",
            trivial_trace,
            standard_trace,
            lambda_42,
            lambda_411,
        )
        for sector, polynomial, intervals in spectral_data:
            print("  charpoly", sector + ":", polynomial)
            print(
                "  root brackets", sector + ":",
                [(fraction_text(left), fraction_text(right), mult) for left, right, mult in intervals],
            )
        print("  Trsqrt(H) bracket:", fraction_text(trace_lower), fraction_text(trace_upper))
        print(
            "  normalized S1 bracket:",
            fraction_text(norm_lower),
            fraction_text(norm_upper),
            status,
        )
        print("  orbit entries:", sorted(orbit_entries.items()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--language",
        choices=("active", "small", "both"),
        default="both",
        help="successor language to certify (default: both)",
    )
    arguments = parser.parse_args()
    languages = ("active", "small") if arguments.language == "both" else (arguments.language,)
    for language in languages:
        run_language(language)


if __name__ == "__main__":
    main()

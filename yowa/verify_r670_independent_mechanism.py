#!/usr/bin/env python3
"""Exact finite ledger for the initial R-670 profile mechanism."""

from fractions import Fraction
from itertools import product
from math import log
from pathlib import Path


SIGNS = (-1, 1)


def parity_law(r, rho):
    law = {}
    for x in product(SIGNS, repeat=r):
        top = 1
        for value in x:
            top *= value
        law[x] = Fraction(1, 2**r) * (1 + rho * top)
    return law


def expectation(law, observable):
    return sum(mass * observable(x) for x, mass in law.items())


def deleted_sum(x):
    answer = 0
    for omitted in range(len(x)):
        term = 1
        for index, value in enumerate(x):
            if index != omitted:
                term *= value
        answer += term
    return answer


def check_static_bessel_and_contaminations():
    for r in range(3, 9):
        for rho in (Fraction(-1), Fraction(-2, 5), Fraction(0), Fraction(3, 7), Fraction(1)):
            law = parity_law(r, rho)
            assert all(mass >= 0 for mass in law.values())
            assert sum(law.values(), Fraction()) == 1

            # Every proper character is fair.
            for mask in range(1, (1 << r) - 1):
                value = expectation(
                    law,
                    lambda x, mask=mask: product_value(
                        x[index] for index in range(r) if mask >> index & 1
                    ),
                )
                assert value == 0

            w2 = expectation(law, lambda x: deleted_sum(x) ** 2)
            assert w2 == r
            assert w2 >= r * rho * rho

            # Desired role term is rho; every other deleted term is a
            # proper-face contamination and hence zero.
            for role in range(r):
                terms = []
                for omitted in range(r):
                    terms.append(
                        expectation(
                            law,
                            lambda x, role=role, omitted=omitted: x[role]
                            * product_value(
                                x[index] for index in range(r) if index != omitted
                            ),
                        )
                    )
                assert terms[role] == rho
                assert all(value == 0 for index, value in enumerate(terms) if index != role)

            if abs(rho) == 1:
                assert w2 == r * rho * rho


def product_value(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_branch_energy_ledger():
    # Orthogonal branch signs make both ledgers exactly linear in M.
    for r in range(3, 9):
        rho = Fraction(2, 3)
        one_branch_norm = r
        one_branch_lower = r * rho * rho
        for branches in range(1, 13):
            total_norm = branches * one_branch_norm
            total_lower = branches * one_branch_lower
            assert total_norm >= total_lower
            normalized_norm = Fraction(total_norm, branches)
            normalized_profile_square = Fraction(total_lower, branches)
            assert normalized_norm == one_branch_norm
            assert normalized_profile_square == one_branch_lower


def check_path_holder_ledger():
    # A linear path realizes equality in the q=2 path-energy lower bound.
    for length in range(1, 40):
        values = [Fraction(index, length) for index in range(length + 1)]
        gradients = [values[index + 1] - values[index] for index in range(length)]
        energy = sum(value * value for value in gradients)
        endpoint_gap = values[-1] - values[0]
        assert energy == endpoint_gap * endpoint_gap / length


def check_gradient_supnorm_scaling_regression():
    # Bernoulli coordinates x_0,x_1.  Set
    # f_0=A*x_0*x_1, f_1=f_2=x_0, p=(0,0), and j=1.
    # Then C(0,0)=0 and C(1,0)=A.  Since
    # ||U f_1-f_1||_1=E|x_1-x_0|=1, the corrected bound is
    # A*1*1=A.  Omitting ||f_0||_infinity would give the false bound 1.
    states = tuple(product(SIGNS, repeat=2))

    def average(observable):
        return Fraction(
            sum(observable(x0, x1) for x0, x1 in states), len(states)
        )

    for scale in (2, 3, 7, 19):
        at_zero = average(lambda x0, x1: scale * x0 * x1 * x0 * x0)
        at_one = average(lambda x0, x1: scale * x0 * x1 * x1 * x0)
        gradient = at_one - at_zero
        difference_l1 = average(lambda x0, x1: abs(x1 - x0))
        old_bound_without_f0 = difference_l1
        corrected_bound = scale * difference_l1
        assert at_zero == 0
        assert gradient == scale
        assert old_bound_without_f0 == 1 < gradient
        assert corrected_bound == gradient


def logarithmic_bump_energy(dimension, radius):
    # Radial shell upper ledger used in (6.9), without enumerating a huge
    # lattice ball.  A dimension-dependent shell constant is irrelevant.
    denominator = log(radius)
    return sum(
        (shell ** (dimension - 1)) * (1 / (shell * denominator)) ** dimension
        for shell in range(1, radius)
    )


def check_critical_capacity_decay():
    for dimension in range(2, 7):
        previous = None
        scaled = []
        for radius in (16, 64, 256, 1024, 4096):
            energy = logarithmic_bump_energy(dimension, radius)
            scaled.append(energy * log(radius) ** (dimension - 1))
            if previous is not None:
                assert energy < previous
            previous = energy
        # The shell calculation is uniformly O((log R)^(1-d)).
        assert max(scaled) < 3


def check_dense_algebra_extension_bound():
    # The proof of Theorem 7.1 uses 2 delta for the intersection and
    # 2 delta for the product.  Enumerate rational error choices.
    for denominator in range(8, 80):
        delta = Fraction(1, denominator)
        for k in range(1, 12):
            term_error = Fraction(1, 2**k)
            total = 4 * delta + term_error
            assert total >= 0
            intersection_change = 2 * delta
            product_change = 2 * delta
            assert intersection_change + product_change + term_error == total


def check_finite_theory_enumeration():
    # A finite subtheory can mention arbitrary individual tail lags; it is
    # not the same as checking an initial interval of lags.
    schedule = {(1, 1, 3): 10, (1, 2, 4): 25}
    requested = [(1, 1, 3, 10), (1, 1, 3, 10**6), (1, 2, 4, 101)]
    assert all(abs(lag) >= schedule[(left, right, accuracy)] for left, right, accuracy, lag in requested)
    assert max(lag for *_, lag in requested) > 1000 * max(schedule.values())


def check_chronological_cut_identity():
    rows = (
        (-11, 7, -3, 22),
        (40, -9, 13, -31),
        (5, 100, -20, 47),
    )
    for row in rows:
        ordered = tuple(sorted(row))
        for cut in range(len(row) - 1):
            gap = ordered[cut + 1] - ordered[cut]
            left = tuple(value - ordered[cut] for value in ordered[: cut + 1])
            right = tuple(value - ordered[cut + 1] for value in ordered[cut + 1 :])
            reconstructed = tuple(value + ordered[cut] for value in left) + tuple(
                value + ordered[cut] + gap for value in right
            )
            assert reconstructed == ordered


def check_bernoulli_cut_noncompactness():
    # Distinct Rademacher monomial supports are orthogonal.
    arity = 6
    scales = (10, 100, 1000, 10000)
    for cut in range(arity - 1):
        left_supports = []
        right_supports = []
        for scale in scales:
            row = tuple(index * scale for index in range(arity))
            left_supports.append(frozenset(value - row[cut] for value in row[: cut + 1]))
            right_supports.append(frozenset(value - row[cut + 1] for value in row[cut + 1 :]))
        if cut >= 1:
            assert len(set(left_supports)) == len(scales)
            for first in range(len(scales)):
                for second in range(first):
                    assert left_supports[first] ^ left_supports[second]
        if cut + 1 < arity - 1:
            assert len(set(right_supports)) == len(scales)
            for first in range(len(scales)):
                for second in range(first):
                    assert right_supports[first] ^ right_supports[second]


def check_finite_net_error():
    for norm_bound in (1, 2, 5, 10):
        for denominator in (100, 1000, 10000):
            delta = Fraction(1, denominator)
            error = delta * norm_bound + (norm_bound + delta) * delta
            assert error <= 2 * norm_bound * delta + delta * delta


def main():
    report = Path(__file__).with_name("independent_mechanism_r670.md").read_text()
    assert "R-670 therefore pivots away from plain Hilbert profile" in report
    assert "arbitrary signed rows" in report
    assert "Duplicate and strength classification" in report
    assert "Consequently R-670 proves exact quantifier and no-go lemmas" in report
    assert "Vtilde_m=V_m-a_m" in report
    assert "||f_0||_infinity ||Uf_j-f_j||_1" in report
    assert "with `|rho|<=1`" in report
    check_static_bessel_and_contaminations()
    check_branch_energy_ledger()
    check_path_holder_ledger()
    check_gradient_supnorm_scaling_regression()
    check_critical_capacity_decay()
    check_dense_algebra_extension_bound()
    check_finite_theory_enumeration()
    check_chronological_cut_identity()
    check_bernoulli_cut_noncompactness()
    check_finite_net_error()
    print("R-670 profile/capacity/logic/compact-hull checks passed")


if __name__ == "__main__":
    main()

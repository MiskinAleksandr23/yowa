#!/usr/bin/env python3
"""Minimal exact checks for the early R677 Hellinger operation."""

from fractions import Fraction
from itertools import product
from math import sqrt


def pure_top_law(r, c):
    out = {}
    for y in product((-1, 1), repeat=r):
        parity = 1
        for z in y:
            parity *= z
        out[y] = Fraction(1, 2**r) * (1 + c * parity)
    return out


def check_proper_marginals_and_top():
    for r in range(3, 8):
        for c in (Fraction(-3, 4), Fraction(0), Fraction(2, 5), Fraction(1)):
            law = pure_top_law(r, c)
            assert sum(law.values()) == 1
            for omitted in range(r):
                marginal = {}
                for y, p in law.items():
                    key = y[:omitted] + y[omitted + 1:]
                    marginal[key] = marginal.get(key, 0) + p
                assert set(marginal.values()) == {Fraction(1, 2 ** (r - 1))}
            top = sum(p * __import__("math").prod(y) for y, p in law.items())
            assert top == c


def check_likelihood_martingale_and_jump():
    for r in range(3, 8):
        for c in (Fraction(-4, 5), Fraction(-1, 3), Fraction(0), Fraction(3, 5)):
            # Conditional expectations of L over every strict coordinate
            # prefix are one because the unrevealed parity averages to zero.
            for k in range(r):
                prefix_values = {}
                for pref in product((-1, 1), repeat=k):
                    total = Fraction(0)
                    for tail in product((-1, 1), repeat=r - k):
                        y = pref + tail
                        parity = __import__("math").prod(y)
                        total += Fraction(1, 2 ** (r - k)) * (1 + c * parity)
                    prefix_values[pref] = total
                assert set(prefix_values.values()) == {Fraction(1)}

            numeric = sum(
                (sqrt(float(1 + c * parity)) - 1.0) ** 2 / 2
                for parity in (-1, 1)
            )
            formula = 2 - sqrt(float(1 + c)) - sqrt(float(1 - c))
            assert abs(numeric - formula) < 1e-12


def check_literal_noisy_parity_stress():
    for rho in (Fraction(-2, 3), Fraction(0), Fraction(1, 4), Fraction(1)):
        law = {}
        # A,B fair and C independent with E C=rho; outputs are A,B,ABC.
        for a, b, c in product((-1, 1), repeat=3):
            p = Fraction(1, 4) * (1 + rho * c) / 2
            y = (a, b, a * b * c)
            law[y] = law.get(y, 0) + p
        assert law == pure_top_law(3, rho)


def jump(c):
    return 2 - sqrt(1 + c) - sqrt(1 - c)


def affinity(c):
    return (sqrt(1 + c) + sqrt(1 - c)) / 2


def check_false_square_jump_budget_and_true_affinity_budget():
    for c in (-0.8, -0.25, 0.2, 0.7):
        assert jump(c) > 0
        a = affinity(c)
        for n in (1, 2, 5, 20):
            # Explicitly enumerate the independent likelihood tree rather
            # than substituting the closed formula being tested.
            square_jump_sum = 0.0
            for k in range(1, n + 1):
                kth_jump = 0.0
                for eps in product((-1, 1), repeat=k):
                    old = 1.0
                    for e in eps[:-1]:
                        old *= 1 + c * e
                    new = old * (1 + c * eps[-1])
                    kth_jump += (sqrt(new) - sqrt(old)) ** 2 / (2**k)
                assert abs(kth_jump - jump(c)) < 1e-9
                square_jump_sum += kth_jump
            assert abs(square_jump_sum - n * jump(c)) < 1e-8

            # The actual telescoping quantity is affinity loss.
            drops = sum(a ** (k - 1) - a ** k for k in range(1, n + 1))
            assert abs(drops - (1 - a ** n)) < 1e-12
            assert drops <= 1 + 1e-12
        n_bad = int(1 / jump(c)) + 1
        assert n_bad * jump(c) > 1  # explicit violation of the false budget


if __name__ == "__main__":
    check_proper_marginals_and_top()
    check_likelihood_martingale_and_jump()
    check_literal_noisy_parity_stress()
    check_false_square_jump_budget_and_true_affinity_budget()
    print("R677 Hellinger no-go checks: PASS")

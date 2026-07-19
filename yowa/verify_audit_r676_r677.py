#!/usr/bin/env python3
"""Independent finite audit for frozen R676 and R677.

This supplements, rather than replaces, their primary checkers.  In
particular it explicitly builds the likelihood martingales that the R677
checker currently checks only through their closed formulas.
"""

from fractions import Fraction
from itertools import product
from math import prod, sqrt


def bowtie(x, k):
    return (
        prod(x[: k + 1]),
        prod(x[:k]),
        prod(x[k:]),
        prod(x[k + 1 :]),
    )


def check_r676_cut_fusion_signs():
    for r in range(3, 10):
        for x in product((-1, 1), repeat=r):
            for k in range(1, r - 1):
                a, b, c, d = bowtie(x, k)
                assert a * b == c * d == x[k]
                assert a * d == b * c == prod(x)
                without_k = prod(x[:k] + x[k + 1 :])
                assert a * c == b * d == without_k
                assert a * a == b * b == c * c == d * d == 1


def prefix_likelihoods(n, c):
    """L_k(prefix)=E[prod_i(1+c eps_i)|prefix] for iid fair eps."""
    levels = [{(): Fraction(1)}]
    for k in range(1, n + 1):
        level = {}
        for eps in product((-1, 1), repeat=k):
            value = Fraction(1)
            for e in eps:
                value *= 1 + c * e
            level[eps] = value
        levels.append(level)
    return levels


def expected_level(level):
    return sum(level.values(), Fraction(0)) / len(level)


def expected_sqrt_level(level):
    return sum(sqrt(float(v)) for v in level.values()) / len(level)


def check_r677_independent_increment_martingale():
    for c in (Fraction(-1), Fraction(-3, 5), Fraction(1, 4), Fraction(1)):
        for n in range(1, 8):
            levels = prefix_likelihoods(n, c)
            for k, level in enumerate(levels):
                assert expected_level(level) == 1
                if k:
                    previous = levels[k - 1]
                    for pref, old in previous.items():
                        child_mean = (level[pref + (-1,)] + level[pref + (1,)]) / 2
                        assert child_mean == old

            j = 2 - sqrt(float(1 + c)) - sqrt(float(1 - c))
            square_sum = 0.0
            for k in range(1, n + 1):
                old, new = levels[k - 1], levels[k]
                jump = 0.0
                for pref, old_value in old.items():
                    for e in (-1, 1):
                        new_value = new[pref + (e,)]
                        jump += (
                            sqrt(float(new_value)) - sqrt(float(old_value))
                        ) ** 2 / (2 ** k)
                assert abs(jump - j) < 1e-12
                square_sum += jump
            assert abs(square_sum - n * j) < 1e-12

            affinities = [expected_sqrt_level(level) for level in levels]
            assert all(
                affinities[k] <= affinities[k - 1] + 1e-12
                for k in range(1, n + 1)
            )
            drop_sum = sum(
                affinities[k - 1] - affinities[k] for k in range(1, n + 1)
            )
            assert abs(drop_sum - (1 - affinities[-1])) < 1e-12
            assert -1e-12 <= drop_sum <= 1 + 1e-12


def conditional_levels_from_terminal(weights):
    """Conditional likelihood averages on a fair binary tree."""
    n = len(next(iter(weights)))
    levels = []
    for k in range(n + 1):
        level = {}
        for pref in product((-1, 1), repeat=k):
            vals = [v for leaf, v in weights.items() if leaf[:k] == pref]
            level[pref] = sum(vals, Fraction(0)) / len(vals)
        levels.append(level)
    return levels


def check_r677_general_affinity_drop_with_zeros():
    terminal_tables = []
    # Mean-one terminal likelihoods, deliberately including whole zero
    # subtrees.  The last table is strictly positive and non-product.
    terminal_tables.append({
        leaf: (Fraction(4) if leaf[:2] == (1, 1) else Fraction(0))
        for leaf in product((-1, 1), repeat=4)
    })
    terminal_tables.append({
        leaf: (Fraction(2) if leaf[0] == 1 else Fraction(0))
        for leaf in product((-1, 1), repeat=3)
    })
    raw = {
        leaf: Fraction(1 + (7 * i) % 13, 7)
        for i, leaf in enumerate(product((-1, 1), repeat=4))
    }
    mean_raw = sum(raw.values(), Fraction(0)) / len(raw)
    terminal_tables.append({leaf: value / mean_raw for leaf, value in raw.items()})

    for terminal in terminal_tables:
        levels = conditional_levels_from_terminal(terminal)
        assert levels[0][()] == 1
        affinities = [expected_sqrt_level(level) for level in levels]
        drops_by_formula = []
        for k in range(1, len(levels)):
            old, new = levels[k - 1], levels[k]
            rhs = 0.0
            for pref, old_value in old.items():
                if old_value == 0:
                    # Nonnegative martingale absorption at zero.
                    assert new[pref + (-1,)] == new[pref + (1,)] == 0
                    continue
                mean_root_ratio = sum(
                    sqrt(float(new[pref + (e,)] / old_value)) for e in (-1, 1)
                ) / 2
                rhs += (
                    sqrt(float(old_value)) * (1 - mean_root_ratio)
                    / len(old)
                )
            lhs = affinities[k - 1] - affinities[k]
            assert abs(lhs - rhs) < 1e-12
            assert lhs >= -1e-12
            drops_by_formula.append(rhs)
        assert abs(sum(drops_by_formula) - (1 - affinities[-1])) < 1e-12


def check_r677_literal_layered_bernoulli_row():
    # One site of a stationary Bernoulli alphabet has independent layers
    # A,B fair and C biased.  Appropriate fixed coordinate offsets at any
    # chosen signed row realize (A,B,ABC).
    for rho in (Fraction(-1), Fraction(-2, 5), Fraction(0), Fraction(3, 4), Fraction(1)):
        law = {}
        for a, b, c in product((-1, 1), repeat=3):
            p = Fraction(1, 4) * (1 + rho * c) / 2
            y = (a, b, a * b * c)
            law[y] = law.get(y, Fraction(0)) + p
        assert sum(law.values()) == 1
        for i in range(3):
            assert sum(p * y[i] for y, p in law.items()) == 0
        for i in range(3):
            for j in range(i + 1, 3):
                assert sum(p * y[i] * y[j] for y, p in law.items()) == 0
        assert sum(p * prod(y) for y, p in law.items()) == rho


if __name__ == "__main__":
    check_r676_cut_fusion_signs()
    check_r677_independent_increment_martingale()
    check_r677_general_affinity_drop_with_zeros()
    check_r677_literal_layered_bernoulli_row()
    print("independent R676/R677 audit checks: PASS")

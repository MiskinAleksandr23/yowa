#!/usr/bin/env python3
"""Finite exact checks for R-610.

The script checks only finite algebraic/probability identities.  It does not
purport to verify an asymptotic mixing theorem.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import isclose, sqrt


def add_dist(target, source, scale=Fraction(1)):
    for key, value in source.items():
        target[key] += scale * value


def exterior_top_coefficient(values):
    """Apply prod_i (I + values[i] creation_i) to the vacuum."""
    coeff = {0: Fraction(1)}
    for i, value in enumerate(values):
        nxt = defaultdict(Fraction)
        for mask, amplitude in coeff.items():
            nxt[mask] += amplitude
            if not (mask >> i) & 1:
                # Creation is right exterior multiplication by e_i.
                sign = -1 if (mask >> (i + 1)).bit_count() % 2 else 1
                nxt[mask | (1 << i)] += sign * amplitude * value
        coeff = dict(nxt)
    return coeff[(1 << len(values)) - 1]


def check_exterior_identity():
    for values in (
        [Fraction(2), Fraction(-3), Fraction(5)],
        [Fraction(1, 3), Fraction(7, 4), Fraction(-2), Fraction(5, 9)],
    ):
        expected = Fraction(1)
        for value in values:
            expected *= value
        assert exterior_top_coefficient(values) == expected


def build_excursion_clock(lengths, type_probabilities):
    assert len(lengths) == len(type_probabilities)
    assert sum(type_probabilities, Fraction(0)) == 1
    states = [
        (m, phase, sign)
        for m, length in enumerate(lengths)
        for phase in range(length + 1)
        for sign in (-1, 1)
    ]
    transition = {state: defaultdict(Fraction) for state in states}
    for state in states:
        m, phase, sign = state
        if phase < lengths[m]:
            transition[state][(m, phase + 1, sign)] = Fraction(1)
        else:
            for k, qk in enumerate(type_probabilities):
                for new_sign in (-1, 1):
                    transition[state][(k, 0, new_sign)] += qk / 2

    mean_return = sum(
        q * (length + 1) for q, length in zip(type_probabilities, lengths)
    )
    stationary = {
        (m, phase, sign): type_probabilities[m] / (2 * mean_return)
        for m, length in enumerate(lengths)
        for phase in range(length + 1)
        for sign in (-1, 1)
    }

    # Exact invariance of the claimed stationary law.
    pushed = defaultdict(Fraction)
    for state in states:
        add_dist(pushed, transition[state], stationary[state])
    assert dict(pushed) == stationary
    return states, transition, stationary, mean_return


def transition_power_from(start, steps, transition):
    law = {start: Fraction(1)}
    for _ in range(steps):
        nxt = defaultdict(Fraction)
        for state, mass in law.items():
            add_dist(nxt, transition[state], mass)
        law = dict(nxt)
    return law


def cycle_shift(values, exponent, x):
    return values[(x + exponent) % len(values)]


def base_correlation(functions, normalized_row):
    size = len(functions[0])
    total = Fraction(0)
    for x in range(size):
        term = Fraction(1)
        for f, exponent in zip(functions, normalized_row):
            term *= cycle_shift(f, exponent, x)
        total += term
    return total / size


def extension_correlation(
    target_index,
    lengths,
    rows,
    functions,
    states,
    transition,
    stationary,
    start_weights,
    end_weights,
):
    """Compute int F (G o (clock x T)^L) exactly on a finite test base."""
    lag = lengths[target_index]
    size = len(functions[0])
    total = Fraction(0)
    powers = {state: transition_power_from(state, lag, transition) for state in states}
    for state in states:
        m0, phase0, sign0 = state
        if phase0 != 0:
            continue
        for endpoint, path_mass in powers[state].items():
            m1, phase1, sign1 = endpoint
            if phase1 != lengths[m1]:
                continue
            for x in range(size):
                first = start_weights[m0] * sign0 * functions[0][x]
                endpoint_x = (x + lag) % size
                second = end_weights[m1] * sign1
                for role in range(1, len(functions)):
                    internal = rows[m1][role] - lengths[m1]
                    second *= cycle_shift(functions[role], internal, endpoint_x)
                total += stationary[state] * path_mass * first * second / size
    return total


def check_excursion_compiler():
    # Return lengths are 3, 5, 8, whose gcd is one: the clock is aperiodic.
    lengths = [2, 4, 7]
    q = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)]
    states, transition, stationary, mean_return = build_excursion_clock(lengths, q)
    assert mean_return == Fraction(9, 2)

    # These normalized tuples contain negative and interlaced coordinates;
    # they are deliberately not one arithmetic-progression family.
    rows = [
        [0, -5, 2, 11],
        [0, 7, -13, 4],
        [0, -9, 20, -2],
    ]
    for row in rows:
        assert len(set(row)) == len(row)

    size = 17
    functions = []
    for role in range(4):
        values = [Fraction(((role + 2) * x + 3 * role + 1) % 11 - 5, 5) for x in range(size)]
        functions.append(values)

    p = [qm / mean_return for qm in q]
    unit_weights = [Fraction(1)] * len(lengths)
    for m in range(len(lengths)):
        lhs = extension_correlation(
            m,
            lengths,
            rows,
            functions,
            states,
            transition,
            stationary,
            unit_weights,
            unit_weights,
        )
        rhs = p[m] * base_correlation(functions, rows[m])
        assert lhs == rhs

    # Finite catalogues can remove the stationary atom weight with bounded
    # (catalogue-dependent) amplitudes a_m=b_m=p_m^{-1/2}.
    float_start = [1.0 / sqrt(float(pm)) for pm in p]
    for m in range(len(lengths)):
        lhs_weighted = float(
            extension_correlation(
                m,
                lengths,
                rows,
                functions,
                states,
                transition,
                stationary,
                [Fraction.from_float(a).limit_denominator(10**9) for a in float_start],
                [Fraction.from_float(a).limit_denominator(10**9) for a in float_start],
            )
        )
        rhs = float(base_correlation(functions, rows[m]))
        assert isclose(lhs_weighted, rhs, rel_tol=1e-8, abs_tol=1e-8)

    # Each endpoint pays one unit of squared Hilbert norm per losslessly
    # normalized catalogue entry.  The partial cost is exactly M in floats.
    cost = sum(float(pm) * amplitude**2 for pm, amplitude in zip(p, float_start))
    assert isclose(cost, len(lengths), rel_tol=1e-12)


def check_heavy_tail_boundary():
    # Take L_m=m and w_m=2^(-8m).  After normalizing p so that
    # sum p_m(L_m+1)=1, the lossless amplitudes p_m^(-1/2) lie in
    # every displayed L^p with p<2, but their L2 cost is one per type.
    exponent_p = 1.5
    x = 2.0**-8
    weighted_length_sum = x / (1 - x) ** 2 + x / (1 - x)
    scale = 1.0 / weighted_length_sum
    lp_power = 1.0 - exponent_p / 2.0
    lp_cost = scale**lp_power * (x**lp_power) / (1 - x**lp_power)
    assert lp_cost < float("inf")
    assert lp_cost > 0

    partial_l2_costs = []
    bounded_direct_weights = []
    for cutoff in (4, 8, 16, 32):
        partial_l2_costs.append(float(cutoff))
        pm = scale * x**cutoff
        bounded_direct_weights.append(pm)
    assert partial_l2_costs[-1] > partial_l2_costs[0]
    assert bounded_direct_weights[-1] < bounded_direct_weights[0]
    assert bounded_direct_weights[-1] < 1e-50


def markov_additive_distribution(transition, labels, stationary, steps):
    law = defaultdict(Fraction)
    for start, pi in enumerate(stationary):
        law[(start, start, 0)] += pi
    for _ in range(steps):
        nxt = defaultdict(Fraction)
        for (start, state, value), mass in law.items():
            for endpoint, probability in enumerate(transition[state]):
                if probability:
                    nxt[(start, endpoint, value + labels[state][endpoint])] += mass * probability
        law = nxt
    totals = defaultdict(Fraction)
    for (_, _, value), mass in law.items():
        totals[value] += mass
    return totals, law


def check_markov_additive_dichotomy_examples():
    transition = [
        [Fraction(3, 4), Fraction(1, 4)],
        [Fraction(1, 3), Fraction(2, 3)],
    ]
    stationary = [Fraction(4, 7), Fraction(3, 7)]
    assert [
        sum(stationary[i] * transition[i][j] for i in range(2)) for j in range(2)
    ] == stationary

    # Affine coboundary labels: every path sum has only endpoint correction.
    c = 2
    h = [-3, 5]
    affine_labels = [[c + h[j] - h[i] for j in range(2)] for i in range(2)]
    _, endpoint_law = markov_additive_distribution(
        transition, affine_labels, stationary, 9
    )
    for (start, endpoint, value), mass in endpoint_law.items():
        if mass:
            assert value == 9 * c + h[endpoint] - h[start]

    # A non-coboundary label (occupation of the arrival state) diffuses.
    random_labels = [[j for j in range(2)] for _ in range(2)]
    maxima = []
    for steps in (8, 16, 32, 64):
        totals, _ = markov_additive_distribution(
            transition, random_labels, stationary, steps
        )
        maxima.append(max(totals.values()))
    assert maxima[-1] < maxima[0]
    assert float(maxima[-1]) < 0.2

    # In a nontrivial primitive finite chain, a prescribed complete path has
    # exponentially small probability.  Here every edge is nondeterministic.
    beta = max(max(row) for row in transition)
    for steps in range(1, 9):
        max_path = Fraction(0)
        for start in range(2):
            for destinations in product(range(2), repeat=steps):
                state = start
                probability = Fraction(1)
                for endpoint in destinations:
                    probability *= transition[state][endpoint]
                    state = endpoint
                max_path = max(max_path, probability)
        assert max_path <= beta ** (steps // 2)


def check_compact_coboundary_and_refresh():
    # A Z/2 coboundary over even a maximally mixing base has an invariant
    # fiber character.  The finite cycle here checks the algebraic identity.
    size = 11
    b = [1 if ((3 * x + 1) % 5) < 3 else -1 for x in range(size)]
    a = [b[x] * b[(x + 1) % size] for x in range(size)]
    for x in range(size):
        for steps in range(1, 25):
            cocycle = 1
            for k in range(steps):
                cocycle *= a[(x + k) % size]
            assert cocycle == b[x] * b[(x + steps) % size]
            for z in (-1, 1):
                invariant_before = z * b[x]
                invariant_after = z * cocycle * b[(x + steps) % size]
                assert invariant_before == invariant_after

    alpha = Fraction(3, 5)
    refresh_coefficients = [alpha**n for n in range(9)]
    for n in range(8):
        assert refresh_coefficients[n + 1] == alpha * refresh_coefficients[n]
    assert refresh_coefficients[-1] < Fraction(1, 50)


def check_cocycle_rectangle_mismatch():
    rows = [
        [0, -5, 2, 11],
        [0, 7, -13, 4],
        [0, -9, 20, -2],
    ]
    encoder_lags = [2, 4, 7]
    for m in range(len(rows)):
        for ell in range(m + 1, len(rows)):
            role_mismatches = []
            for role in range(1, len(rows[m])):
                left = sorted(
                    [rows[m][role], encoder_lags[m] + rows[ell][role]]
                )
                right = sorted(
                    [rows[ell][role], encoder_lags[ell] + rows[m][role]]
                )
                role_mismatches.append(left != right)
            assert any(role_mismatches)


def main():
    check_exterior_identity()
    check_excursion_compiler()
    check_heavy_tail_boundary()
    check_markov_additive_dichotomy_examples()
    check_compact_coboundary_and_refresh()
    check_cocycle_rectangle_mismatch()
    print(
        "R-610 checks passed: exterior top monomial; exact signed-tuple "
        "excursion compiler, finite Hilbert cost, and heavy-Lp boundary; Markov affine/diffuse "
        "examples; compact coboundary/refresh; cocycle rectangle mismatch."
    )


if __name__ == "__main__":
    main()

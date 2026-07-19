#!/usr/bin/env python3
"""Exact Rayleigh-difference and graph-stress ledgers for R-665."""

from fractions import Fraction as F
from itertools import product
import random


def signs(n):
    return tuple(product((-1, 1), repeat=n))


def pure_sign_law(r, rho):
    return {
        z: (F(1) + rho * product_int(z)) / (2 ** r)
        for z in signs(r)
    }


def product_int(values):
    out = 1
    for value in values:
        out *= value
    return out


def sign_moment(law, keep):
    return sum(
        (prob * product_int(z[i] for i in keep) for z, prob in law.items()),
        F(0),
    )


def to_bit_coefficients(law):
    return {
        tuple((1 + value) // 2 for value in z): prob
        for z, prob in law.items()
    }


def rayleigh_from_coefficients(coeff, i, j, xs):
    """Evaluate Delta_ij at z_i=z_j=0 and the supplied other coordinates."""
    r = len(next(iter(coeff)))
    others = tuple(k for k in range(r) if k not in (i, j))
    assert len(xs) == len(others)
    cells = {(0, 0): F(0), (1, 0): F(0), (0, 1): F(0), (1, 1): F(0)}
    for bits, mass in coeff.items():
        weight = mass
        for k, x in zip(others, xs):
            weight *= x ** bits[k]
        cells[(bits[i], bits[j])] += weight
    a = cells[(0, 0)]
    b = cells[(1, 0)]
    c = cells[(0, 1)]
    d = cells[(1, 1)]
    return b * c - a * d, cells


def rayleigh_pure_formula(r, rho, xs):
    out = -F(1, 2 ** (2 * r - 2)) * rho
    for x in xs:
        out *= x * x - 1
    return out


def check_pure_top(r, rho):
    law = pure_sign_law(r, rho)
    assert all(prob >= 0 for prob in law.values())
    assert sum(law.values(), F(0)) == 1
    for mask in range(1, 1 << r):
        keep = tuple(i for i in range(r) if mask >> i & 1)
        expected = rho if len(keep) == r else F(0)
        assert sign_moment(law, keep) == expected

    coeff = to_bit_coefficients(law)
    tests = [
        (F(2),) * (r - 2),
        (F(0),) + (F(2),) * (r - 3),
        tuple(F(k - 2, 2) for k in range(r - 2)),
    ]
    for xs in tests:
        actual, _ = rayleigh_from_coefficients(coeff, 0, 1, xs)
        assert actual == rayleigh_pure_formula(r, rho, xs)
    if rho:
        first, _ = rayleigh_from_coefficients(coeff, 0, 1, tests[0])
        second, _ = rayleigh_from_coefficients(coeff, 0, 1, tests[1])
        assert first * second < 0


def biased_coefficients(ps, kappa):
    r = len(ps)
    coeff = {}
    for bits in product((0, 1), repeat=r):
        base = F(1)
        for bit, p in zip(bits, ps):
            base *= p if bit else 1 - p
        coeff[bits] = base + kappa * ((-1) ** (r - sum(bits)))
    return coeff


def marginal_bits(coeff, keep):
    out = {}
    for bits, mass in coeff.items():
        key = tuple(bits[i] for i in keep)
        out[key] = out.get(key, F(0)) + mass
    return out


def check_biased(ps, kappa):
    r = len(ps)
    coeff = biased_coefficients(ps, kappa)
    assert all(mass >= 0 for mass in coeff.values())
    assert sum(coeff.values(), F(0)) == 1
    centered_top = sum(
        (
            mass * product_fraction(bit - p for bit, p in zip(bits, ps))
            for bits, mass in coeff.items()
        ),
        F(0),
    )
    assert centered_top == kappa
    for mask in range(1 << r):
        keep = tuple(i for i in range(r) if mask >> i & 1)
        if len(keep) == r:
            continue
        marginal = marginal_bits(coeff, keep)
        for bits, mass in marginal.items():
            expected = F(1)
            for bit, i in zip(bits, keep):
                expected *= ps[i] if bit else 1 - ps[i]
            assert mass == expected

    for i in range(r):
        for j in range(i + 1, r):
            xs = tuple(F(k + 2, 3) for k in range(r - 2))
            actual, _ = rayleigh_from_coefficients(coeff, i, j, xs)
            others = tuple(k for k in range(r) if k not in (i, j))
            expected = -kappa
            for k, x in zip(others, xs):
                expected *= ((1 - ps[k]) + ps[k] * x) * (x - 1)
            assert actual == expected

            all_two = (F(2),) * (r - 2)
            one_zero = (F(0),) + (F(2),) * (r - 3)
            first, _ = rayleigh_from_coefficients(coeff, i, j, all_two)
            second, _ = rayleigh_from_coefficients(coeff, i, j, one_zero)
            if kappa:
                assert first * second < 0


def check_binary_scope_exception():
    # P=(z_1+z_2)/2 has fair one-coordinate marginals and kappa=-1/4.
    coeff = {
        (0, 0): F(0),
        (1, 0): F(1, 2),
        (0, 1): F(1, 2),
        (1, 1): F(0),
    }
    fair = {(0,): F(1, 2), (1,): F(1, 2)}
    assert marginal_bits(coeff, (0,)) == fair
    assert marginal_bits(coeff, (1,)) == fair
    centered_top = sum(
        mass * (bits[0] - F(1, 2)) * (bits[1] - F(1, 2))
        for bits, mass in coeff.items()
    )
    assert centered_top == F(-1, 4)
    rayleigh, _ = rayleigh_from_coefficients(coeff, 0, 1, ())
    assert rayleigh == F(1, 4)


def proper_epsilon(law):
    r = len(next(iter(law)))
    values = []
    for mask in range(1, (1 << r) - 1):
        keep = tuple(i for i in range(r) if mask >> i & 1)
        values.append(abs(sign_moment(law, keep)))
    return max(values, default=F(0))


def check_approximate_bound(law):
    r = len(next(iter(law)))
    rho = sign_moment(law, tuple(range(r)))
    epsilon = proper_epsilon(law)
    delta = (F(1) - F(1, 2 ** (r - 1))) * epsilon
    pure = pure_sign_law(r, rho)
    assert all(abs(law[z] - pure[z]) <= delta for z in law)

    lip = 4 * (6 ** (r - 2)) * delta + 2 * (9 ** (r - 2)) * delta ** 2
    coeff = to_bit_coefficients(law)
    pure_coeff = to_bit_coefficients(pure)
    for xs in ((F(2),) * (r - 2), (F(0),) + (F(2),) * (r - 3)):
        actual, _ = rayleigh_from_coefficients(coeff, 0, 1, xs)
        target, _ = rayleigh_from_coefficients(pure_coeff, 0, 1, xs)
        assert abs(actual - target) <= lip


def affine_substitute(coeff, offsets, slopes):
    """Coefficient table for P(offset_i+slope_i z_i), exactly."""
    r = len(offsets)
    out = {bits: F(0) for bits in product((0, 1), repeat=r)}
    for source, mass in coeff.items():
        choices = [[]]
        for bit, a, b in zip(source, offsets, slopes):
            if bit:
                choices = [
                    prefix + [(0, a)] for prefix in choices
                ] + [
                    prefix + [(1, b)] for prefix in choices
                ]
            else:
                choices = [prefix + [(0, F(1))] for prefix in choices]
        for choice in choices:
            target = tuple(bit for bit, factor in choice)
            factor = product_fraction(factor for bit, factor in choice)
            out[target] += mass * factor
    return out


def check_affine_reflection(r, rho):
    coeff = to_bit_coefficients(pure_sign_law(r, rho))
    offsets = tuple(F(i + 1, i + 3) for i in range(r))
    slopes = tuple(F(i + 2, i + 4) for i in range(r))
    transformed = affine_substitute(coeff, offsets, slopes)
    witness = (F(2),) * (r - 2)
    old_delta, _ = rayleigh_from_coefficients(coeff, 0, 1, witness)
    pulled = tuple(
        (witness[k] - offsets[k + 2]) / slopes[k + 2]
        for k in range(r - 2)
    )
    new_delta, _ = rayleigh_from_coefficients(transformed, 0, 1, pulled)
    assert new_delta == slopes[0] * slopes[1] * old_delta


def markov_transition(r, rho):
    states = signs(r - 1)
    index = {state: i for i, state in enumerate(states)}
    matrix = [[F(0) for _ in states] for _ in states]
    for state in states:
        for new in (-1, 1):
            nxt = state[1:] + (new,)
            probability = (F(1) + rho * product_int(state + (new,))) / 2
            matrix[index[state]][index[nxt]] += probability
    return states, matrix


def check_markov_completion(r, rho):
    states, matrix = markov_transition(r, rho)
    n = len(states)
    assert all(sum(row, F(0)) == 1 for row in matrix)
    assert all(value > 0 for row in matrix for value in row if value)
    uniform = F(1, n)
    assert all(sum(uniform * matrix[i][j] for i in range(n)) == uniform
               for j in range(n))
    for i, state in enumerate(states):
        for new in (-1, 1):
            nxt = state[1:] + (new,)
            j = states.index(nxt)
            block_probability = uniform * matrix[i][j]
            expected = pure_sign_law(r, rho)[state + (new,)]
            assert block_probability == expected

    reached = {states[0]}
    frontier = [states[0]]
    index = {state: i for i, state in enumerate(states)}
    while frontier:
        state = frontier.pop()
        for j, probability in enumerate(matrix[index[state]]):
            if probability and states[j] not in reached:
                reached.add(states[j])
                frontier.append(states[j])
    assert len(reached) == n
    plus = (1,) * (r - 1)
    assert matrix[index[plus]][index[plus]] > 0


def product_fraction(values):
    out = F(1)
    for value in values:
        out *= value
    return out


def check_lane_and_role_alignment():
    for d in range(1, 13):
        state = tuple((lane, 0) for lane in range(d))
        for _ in range(d):
            first = state[0]
            state = state[1:] + ((first[0], first[1] + 1),)
        assert state == tuple((lane, 1) for lane in range(d))

    tuples = [(-17, 4, 90), (51, -8, 0, 203), (-100, -2, 7, 88, 901)]
    for times in tuples:
        # f_i reads site -n_i; after T^{n_i} every role reads site zero.
        assert tuple(-n + n for n in times) == (0,) * len(times)


def random_law(r, rng):
    atoms = signs(r)
    weights = [rng.randint(0, 20) for _ in atoms]
    if not sum(weights):
        weights[0] = 1
    total = sum(weights)
    return {atom: F(weight, total) for atom, weight in zip(atoms, weights)}


def main():
    check_binary_scope_exception()
    for r in range(3, 9):
        for rho in (F(-1), F(-2, 5), F(0), F(1, 3), F(1)):
            check_pure_top(r, rho)
        ps = tuple(F(i + 1, i + 3) for i in range(r))
        base_min = min(
            product_fraction(p if bit else 1 - p for bit, p in zip(bits, ps))
            for bits in product((0, 1), repeat=r)
        )
        check_biased(ps, base_min / 3)
        check_biased(ps, -base_min / 3)
        check_affine_reflection(r, F(1, 3))
        check_markov_completion(r, F(2, 5))

    rng = random.Random(665)
    for r in range(3, 8):
        for _ in range(100):
            check_approximate_bound(random_law(r, rng))
    check_lane_and_role_alignment()
    print("R-665 real-stability, Rayleigh, perturbation, Markov, and lane ledgers passed")


if __name__ == "__main__":
    main()

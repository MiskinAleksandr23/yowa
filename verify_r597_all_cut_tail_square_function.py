#!/usr/bin/env python3
"""Finite exact/numerical ledgers for R-597.

The checker verifies:

* pure-top noisy-parity proper marginals;
* every adjacent-cut conditional predictor and the diagonal cross Gram;
* the one-final-jump deletion martingale;
* zero Doob differences when every tail level is the full algebra;
* the unit-norm full-algebra Hankel reuse ledger; and
* the primitive finite-register recurrence and its noisy-parity shape law.

Only finite probability tables are checked.  No finite table is presented as
an escaping bad row of one fixed mixing transformation.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations, product
from math import isclose


TOL = 2.0e-11


def sign_states(n: int):
    return list(product((-1, 1), repeat=n))


def prod_sign(values):
    out = 1
    for value in values:
        out *= value
    return out


def parity_law(r: int, rho: float):
    law = {}
    for z in sign_states(r):
        law[z] = (1.0 + rho * prod_sign(z)) / (2**r)
    assert isclose(sum(law.values()), 1.0, abs_tol=TOL)
    assert min(law.values()) >= -TOL
    return law


def expectation(law, fn):
    return sum(prob * fn(state) for state, prob in law.items())


def conditional_values(law, target, indices):
    numerator = defaultdict(float)
    denominator = defaultdict(float)
    for state, prob in law.items():
        if prob == 0.0:
            continue
        key = tuple(state[i] for i in indices)
        denominator[key] += prob
        numerator[key] += prob * target(state)
    return {key: numerator[key] / denominator[key] for key in denominator}


def lifted_conditional(law, target, indices):
    table = conditional_values(law, target, indices)
    return {
        state: table.get(tuple(state[i] for i in indices), 0.0) for state in law
    }


def l2_norm_sq(law, values):
    return sum(law[state] * values[state] ** 2 for state in law)


def check_proper_marginals(law, r: int):
    for size in range(r):
        for indices in combinations(range(r), size):
            marginal = defaultdict(float)
            for state, prob in law.items():
                marginal[tuple(state[i] for i in indices)] += prob
            expected = 2.0 ** (-size)
            assert len(marginal) == 2**size
            assert all(isclose(p, expected, abs_tol=TOL) for p in marginal.values())


def check_parity_all_cuts():
    for r in range(3, 8):
        for rho in (-1.0, -0.375, 0.0, 0.625, 1.0):
            law = parity_law(r, rho)
            check_proper_marginals(law, r)

            prefixes = []
            suffixes = []
            for a in range(r - 1):
                prefix = lambda z, a=a: prod_sign(z[: a + 1])
                suffix = lambda z, a=a: prod_sign(z[a + 1 :])
                prefixes.append(prefix)
                suffixes.append(suffix)

                assert isclose(expectation(law, prefix), 0.0, abs_tol=TOL)
                assert isclose(expectation(law, suffix), 0.0, abs_tol=TOL)
                assert isclose(
                    expectation(law, lambda z, p=prefix, s=suffix: p(z) * s(z)),
                    rho,
                    abs_tol=TOL,
                )

                future_indices = tuple(range(a + 1, r))
                past_indices = tuple(range(a + 1))
                future_prediction = conditional_values(law, prefix, future_indices)
                past_prediction = conditional_values(law, suffix, past_indices)
                for key, value in future_prediction.items():
                    assert isclose(value, rho * prod_sign(key), abs_tol=TOL)
                for key, value in past_prediction.items():
                    assert isclose(value, rho * prod_sign(key), abs_tol=TOL)

            # R-593 balanced cross Gram: C = rho I.
            for a, prefix in enumerate(prefixes):
                for b, suffix in enumerate(suffixes):
                    value = expectation(
                        law, lambda z, p=prefix, s=suffix: p(z) * s(z)
                    )
                    target = rho if a == b else 0.0
                    assert isclose(value, target, abs_tol=TOL)

            # One fixed target, sequentially revealing all remote roles:
            # every Doob difference vanishes except the last.
            target = lambda z: z[0]
            martingales = [{state: 0.0 for state in law}]
            for count in range(1, r):
                indices = tuple(range(1, count + 1))
                martingales.append(lifted_conditional(law, target, indices))
            energies = []
            for current, previous in zip(martingales[1:], martingales[:-1]):
                diff = {state: current[state] - previous[state] for state in law}
                energies.append(l2_norm_sq(law, diff))
            assert all(isclose(e, 0.0, abs_tol=TOL) for e in energies[:-1])
            assert isclose(energies[-1], rho * rho, abs_tol=TOL)

            # If every tail algebra is the full algebra, every projection is
            # the identity and every common-filtration Doob difference is 0.
            h = {
                state: state[0] + 0.25 * state[-1] + 0.125 * prod_sign(state)
                for state in law
            }
            full_projection = lifted_conditional(
                law, lambda z: h[z], tuple(range(r))
            )
            assert all(
                law[z] == 0.0 or isclose(full_projection[z], h[z], abs_tol=TOL)
                for z in law
            )
            levels = [full_projection.copy() for _ in range(r - 1)]
            for left, right in zip(levels, levels[1:]):
                diff = {state: right[state] - left[state] for state in law}
                assert isclose(l2_norm_sq(law, diff), 0.0, abs_tol=TOL)

    print("pure-top all-cut tables: PASS (r=3..7)")


def matrix_multiply(a, b):
    n = len(a)
    out = [[0.0 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if a[i][k] == 0.0:
                continue
            aik = a[i][k]
            for j in range(n):
                if b[k][j] != 0.0:
                    out[i][j] += aik * b[k][j]
    return out


def primitive_recurrence_law(shape, rho):
    """Return transition matrix and one translated shape law.

    The recurrence uses all shape sites other than the final site as inputs.
    """

    assert shape[0] == 0
    diameter = shape[-1]
    assert len(set(shape)) == len(shape)
    registers = sign_states(diameter)
    index = {state: i for i, state in enumerate(registers)}
    transition = [[0.0 for _ in registers] for _ in registers]
    line_law = defaultdict(float)

    for state in registers:
        input_product = prod_sign(state[s] for s in shape[:-1])
        for appended in (-1, 1):
            epsilon = appended * input_product
            prob = (1.0 + rho * epsilon) / 2.0
            target = state[1:] + (appended,)
            transition[index[state]][index[target]] += prob
            line = tuple(state[s] for s in shape[:-1]) + (appended,)
            line_law[line] += prob / len(registers)

    return registers, transition, dict(line_law)


def check_primitive_recurrence():
    shape = (0, 2, 4, 5)
    rho = 0.37
    registers, transition, line_law = primitive_recurrence_law(shape, rho)
    n = len(registers)

    assert all(isclose(sum(row), 1.0, abs_tol=TOL) for row in transition)
    # Uniform stationary register law: every column sum is one.
    for j in range(n):
        assert isclose(sum(transition[i][j] for i in range(n)), 1.0, abs_tol=TOL)

    # D steps can prescribe every appended D-word, so P^D is strictly positive.
    power = [[float(i == j) for j in range(n)] for i in range(n)]
    for _ in range(shape[-1]):
        power = matrix_multiply(power, transition)
    assert min(min(row) for row in power) > 0.0

    expected = parity_law(len(shape), rho)
    assert set(line_law) == set(expected)
    for state in expected:
        assert isclose(line_law[state], expected[state], abs_tol=TOL)
    check_proper_marginals(line_law, len(shape))

    print("primitive recurrence and translated line law: PASS")


def check_full_algebra_hankel_reuse():
    # Finite-cycle analogue of P=F=the full algebra: conditional projection
    # is the identity and H_d is the shift permutation.
    length = 11
    raw = [((3 * j * j + 2 * j + 1) % 17) - 8 for j in range(length)]
    mean = sum(raw) / length
    h = [value - mean for value in raw]
    norm_sq = sum(value * value for value in h) / length
    cuts = 6
    total = 0.0
    for d in range(1, cuts + 1):
        shifted = [h[(j + d) % length] for j in range(length)]
        shifted_norm_sq = sum(value * value for value in shifted) / length
        assert isclose(shifted_norm_sq, norm_sq, abs_tol=TOL)
        total += shifted_norm_sq
    assert isclose(total, cuts * norm_sq, abs_tol=TOL)
    print("collapsed-tail Hankel norm reuse: PASS")


def main():
    check_parity_all_cuts()
    check_primitive_recurrence()
    check_full_algebra_hankel_reuse()
    print("R-597 finite conditional-expectation checker: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic finite checks for R-624.

The script verifies:

1. the pure-top sign law has product proper marginals;
2. every conditional cut has the same CMI, equal to the total deficit;
3. revealing roles to one target has one final information jump;
4. the noisy long-recurrence register has uniform stationary law, is
   primitive, and realizes the prescribed pure-top shape law.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations, product
from math import log


TOL = 2.0e-11


def entropy(law):
    return -sum(p * log(p) for p in law.values() if p > 0.0)


def marginal(law, indices):
    indices = tuple(indices)
    out = defaultdict(float)
    for word, probability in law.items():
        out[tuple(word[i] for i in indices)] += probability
    return dict(out)


def cmi(law, a, b, c):
    ac = tuple(a) + tuple(c)
    bc = tuple(b) + tuple(c)
    abc = tuple(a) + tuple(b) + tuple(c)
    return (
        entropy(marginal(law, ac))
        + entropy(marginal(law, bc))
        - entropy(marginal(law, c))
        - entropy(marginal(law, abc))
    )


def pure_top_law(r, theta):
    return {
        word: (1.0 + theta * product_sign(word)) / (2**r)
        for word in product((-1, 1), repeat=r)
    }


def product_sign(word):
    answer = 1
    for value in word:
        answer *= value
    return answer


def nonempty_subsets(items):
    items = tuple(items)
    for size in range(1, len(items) + 1):
        yield from combinations(items, size)


def check_pure_top():
    for r in range(3, 7):
        for theta in (-0.625, 0.0, 0.375, 1.0):
            law = pure_top_law(r, theta)
            assert abs(sum(law.values()) - 1.0) < TOL

            roles = tuple(range(r))
            for subset in nonempty_subsets(roles):
                if len(subset) == r:
                    continue
                got = marginal(law, subset)
                expected = 1.0 / (2 ** len(subset))
                assert max(abs(p - expected) for p in got.values()) < TOL

            deficit = r * log(2.0) - entropy(law)
            for mask_a in range(1, 1 << r):
                a = tuple(i for i in roles if mask_a & (1 << i))
                remaining = tuple(i for i in roles if not mask_a & (1 << i))
                if not remaining:
                    continue
                for mask_b in range(1, 1 << len(remaining)):
                    b = tuple(
                        remaining[j]
                        for j in range(len(remaining))
                        if mask_b & (1 << j)
                    )
                    c = tuple(i for i in remaining if i not in b)
                    got = cmi(law, a, b, c)
                    assert abs(got - deficit) < TOL

            previous = 0.0
            for k in range(1, r):
                revealed = tuple(range(1, k + 1))
                information = (
                    entropy(marginal(law, (0,)))
                    + entropy(marginal(law, revealed))
                    - entropy(marginal(law, (0,) + revealed))
                )
                increment = information - previous
                if k < r - 1:
                    assert abs(increment) < TOL
                else:
                    assert abs(increment - deficit) < TOL
                previous = information


def recurrence_transition(shape, theta):
    diameter = shape[-1]
    states = tuple(product((-1, 1), repeat=diameter))
    index = {state: i for i, state in enumerate(states)}
    p_plus = (1.0 + theta) / 2.0
    matrix = [[0.0 for _ in states] for _ in states]

    for state in states:
        base_product = product_sign(tuple(state[s] for s in shape[:-1]))
        for epsilon, probability in ((1, p_plus), (-1, 1.0 - p_plus)):
            appended = epsilon * base_product
            target = state[1:] + (appended,)
            matrix[index[state]][index[target]] += probability
    return states, index, matrix


def matrix_multiply(a, b):
    n = len(a)
    out = [[0.0 for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if a[i][k] == 0.0:
                continue
            for j in range(n):
                out[i][j] += a[i][k] * b[k][j]
    return out


def matrix_power(matrix, exponent):
    n = len(matrix)
    result = [[float(i == j) for j in range(n)] for i in range(n)]
    base = matrix
    while exponent:
        if exponent & 1:
            result = matrix_multiply(result, base)
        base = matrix_multiply(base, base)
        exponent //= 2
    return result


def check_recurrence():
    shape = (0, 2, 5)
    theta = 0.4
    states, index, matrix = recurrence_transition(shape, theta)
    nstates = len(states)

    for row in matrix:
        assert abs(sum(row) - 1.0) < TOL
    for column in range(nstates):
        assert abs(sum(matrix[row][column] for row in range(nstates)) - 1.0) < TOL

    powered = matrix_power(matrix, shape[-1])
    assert min(min(row) for row in powered) > 0.0

    line_law = defaultdict(float)
    uniform = 1.0 / nstates
    for state in states:
        source = index[state]
        for target, probability in enumerate(matrix[source]):
            if probability == 0.0:
                continue
            appended = states[target][-1]
            word = tuple(state[s] for s in shape[:-1]) + (appended,)
            line_law[word] += uniform * probability

    expected = pure_top_law(len(shape), theta)
    assert set(line_law) == set(expected)
    assert max(abs(line_law[w] - expected[w]) for w in expected) < TOL


def main():
    check_pure_top()
    check_recurrence()
    print("R-624 deterministic checks passed")


if __name__ == "__main__":
    main()

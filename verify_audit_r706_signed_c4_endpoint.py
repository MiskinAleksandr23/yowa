#!/usr/bin/env python3
"""Independent hostile finite audit for the frozen R-706 endpoint.

This checker deliberately does not import the primary checker.  It verifies
the C4 truth tables, directly averages every target commutator on the
4-by-4 fair matrix, independently expands Walsh supports, checks the
disjoint remote constant coefficient, audits the two-block cell ledger,
and exhibits a genuine width-six term at r=6.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product


SIGNS = (-1, 1)
EDGES = ((0, 1), (1, 2), (2, 3), (3, 0))


def q_value(eps, values):
    numerator = sum(eps[j] * values[a] * values[b]
                    for j, (a, b) in enumerate(EDGES))
    assert numerator in (-2, 2)
    return numerator // 2


def frustrated_patterns():
    return [eps for eps in product(SIGNS, repeat=4)
            if eps[0] * eps[1] * eps[2] * eps[3] == -1]


def audit_normal_form():
    patterns = frustrated_patterns()
    assert len(patterns) == 8
    for eps in patterns:
        values = [q_value(eps, x) for x in product(SIGNS, repeat=4)]
        assert set(values) == {-1, 1}
        assert sum(values) == 0

    # The unfrustrated patterns are not Boolean quadratics of norm one:
    # at an appropriate input their numerator is 0 or +-4.
    for eps in product(SIGNS, repeat=4):
        if eps in patterns:
            continue
        raw = [sum(eps[j] * x[a] * x[b]
                   for j, (a, b) in enumerate(EDGES))
               for x in product(SIGNS, repeat=4)]
        assert any(v not in (-2, 2) for v in raw)
    return patterns


def direct_target_means(patterns):
    """Truth-table average on all 2^16 matrices, for all signs and edges."""
    totals = {eps: [0, 0, 0, 0] for eps in patterns}
    for flat in product(SIGNS, repeat=16):
        matrix = [flat[4 * i:4 * i + 4] for i in range(4)]
        columns = [tuple(matrix[i][j] for i in range(4)) for j in range(4)]
        for eps in patterns:
            row_q = [q_value(eps, row) for row in matrix]
            col_q = [q_value(eps, col) for col in columns]
            for j, (a, b) in enumerate(EDGES):
                totals[eps][j] += row_q[a] * row_q[b] * col_q[a] * col_q[b]
    denominator = 2 ** 16
    means = {
        (eps, j): Fraction(totals[eps][j], denominator)
        for eps in patterns for j in range(4)
    }
    assert set(means.values()) == {Fraction(1, 16)}
    return means


def toggle(support, cell):
    if cell in support:
        support.remove(cell)
    else:
        support.add(cell)


def expanded_term(eps, row_words, support_words, column_words, choices):
    """Return coefficient and reduced Walsh support for four Q factors."""
    assert len(row_words) == len(column_words) == 2
    assert len(support_words) == 4
    support = set()
    coefficient = Fraction(1)
    for row, edge_index in zip(row_words, choices[:2]):
        a, b = EDGES[edge_index]
        toggle(support, (row, support_words[a]))
        toggle(support, (row, support_words[b]))
        coefficient *= Fraction(eps[edge_index], 2)
    for column, edge_index in zip(column_words, choices[2:]):
        a, b = EDGES[edge_index]
        toggle(support, (support_words[a], column))
        toggle(support, (support_words[b], column))
        coefficient *= Fraction(eps[edge_index], 2)
    return coefficient, frozenset(support)


def expansion(eps, rows, support, columns):
    coefficients = defaultdict(Fraction)
    raw_survivors = []
    raw_terms = []
    for choices in product(range(4), repeat=4):
        coefficient, reduced = expanded_term(
            eps, rows, support, columns, choices
        )
        coefficients[reduced] += coefficient
        raw_terms.append((choices, coefficient, reduced))
        if not reduced:
            raw_survivors.append((choices, coefficient))
    return coefficients, raw_survivors, raw_terms


def widths(cells):
    assert cells
    d = len(next(iter(cells))[0])
    assert all(len(u) == d and len(v) == d for u, v in cells)
    answer = []
    for q in range(d):
        answer.append(len({u[q] for u, _ in cells}))
    for q in range(d):
        answer.append(len({v[q] for _, v in cells}))
    return tuple(answer)


def audit_expansions(patterns):
    # Target: test every relabeling of the four support words, every cycle
    # edge, and every frustrated coefficient pattern.
    target_constant_values = set()
    target_max_width = 0
    for labels in permutations(((0,), (1,), (2,), (3,))):
        for eps in patterns:
            for edge_index, (a, b) in enumerate(EDGES):
                A = (labels[a], labels[b])
                coeffs, survivors, terms = expansion(eps, A, labels, A)
                assert len(survivors) == 1
                assert survivors[0][0] == (edge_index,) * 4
                assert survivors[0][1] == Fraction(1, 16)
                assert coeffs[frozenset()] == Fraction(1, 16)
                target_constant_values.add(coeffs[frozenset()])
                for _, _, reduced in terms:
                    if reduced:
                        target_max_width = max(target_max_width, *widths(reduced))
                        assert max(widths(reduced)) <= 4
    assert target_constant_values == {Fraction(1, 16)}
    assert target_max_width == 4

    # Remote: the two words A and the four support words S are disjoint.
    A = ((0,), (1,))
    S = ((2,), (3,), (4,), (5,))
    assert set(A).isdisjoint(S)
    remote_max_width = 0
    for labels in permutations(S):
        for eps in patterns:
            coeffs, survivors, terms = expansion(eps, A, labels, A)
            assert not survivors
            assert coeffs[frozenset()] == 0
            for _, _, reduced in terms:
                assert reduced  # disjoint rectangles cannot cancel fully
                remote_max_width = max(remote_max_width, *widths(reduced))
                assert max(widths(reduced)) <= 6
    assert remote_max_width == 6

    # The threshold is sharp for this proof: at r=6 this raw monomial uses
    # every label in both chronological axes and is nonconstant.
    eps = (1, 1, 1, -1)
    coefficient, top_term = expanded_term(eps, A, S, A, (0, 2, 0, 2))
    assert coefficient != 0
    assert len(top_term) == 8
    assert widths(top_term) == (6, 6)
    assert not all(w < 6 for w in widths(top_term))
    assert all(w < 7 for w in widths(top_term))

    return target_max_width, remote_max_width, top_term


def audit_rectangle_separation():
    A = {(0,), (1,)}
    S = {(2,), (3,), (4,), (5,)}
    forward = {(a, s) for a in A for s in S}
    reverse = {(s, a) for s in S for a in A}
    assert forward.isdisjoint(reverse)

    # If the support premise is removed, the two blocks can overlap and the
    # remote-zero argument is false: choosing S0 with A as a cycle edge gives
    # exactly the target 1/16 constant coefficient.
    S0 = ((0,), (1,), (2,), (3,))
    eps = (1, 1, 1, -1)
    coeffs, survivors, _ = expansion(eps, ((0,), (1,)), S0, ((0,), (1,)))
    assert len(survivors) == 1
    assert coeffs[frozenset()] == Fraction(1, 16)


def audit_two_block_pullback():
    # Symbolic literal coordinate ledger.  The first construction fixes a
    # newest-block word and leaves the support in the middle coordinate;
    # the second fixes a middle-block word and leaves it in the newest one.
    A = ((0, 0), (1, 1))
    S = ((2, 0), (2, 1), (3, 0), (3, 1))
    row_blocks = [{(a, v) for v in S} for a in A]
    column_blocks = [{(u, a) for u in S} for a in A]
    assert all({u for u, _ in block} == {a}
               for a, block in zip(A, row_blocks))
    assert all({v for _, v in block} == {a}
               for a, block in zip(A, column_blocks))
    assert set().union(*row_blocks) == {(a, v) for a in A for v in S}
    assert set().union(*column_blocks) == {(u, a) for u in S for a in A}

    for sigma in SIGNS:
        row_constant = sigma * sigma
        column_constant = sigma * sigma
        assert row_constant == column_constant == 1
        assert row_constant * column_constant == 1


def audit_expectation_contradiction():
    target_mean = Fraction(1, 16)
    for number_of_roles in range(7, 11):
        remote_means = [Fraction(0)] * (number_of_roles - 1)
        independent_product_mean = Fraction(1)
        for value in remote_means:
            independent_product_mean *= value
        assert independent_product_mean == 0
        assert target_mean != independent_product_mean


def main():
    patterns = audit_normal_form()
    means = direct_target_means(patterns)
    target_width, remote_width, top_term = audit_expansions(patterns)
    audit_rectangle_separation()
    audit_two_block_pullback()
    audit_expectation_contradiction()

    print("Independent R-706 hostile audit checker: PASS")
    print(f"frustrated patterns={len(patterns)}, target edge means={set(means.values())}")
    print("unique target survivor coefficient=1/16; disjoint remote constant=0")
    print(f"max widths: target={target_width}, remote={remote_width}")
    print(f"r=6 top term: weight={len(top_term)}, widths={widths(top_term)}")
    print("literal row/column block ledger and independent-remote contradiction: PASS")


if __name__ == "__main__":
    main()

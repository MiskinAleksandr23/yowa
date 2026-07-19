#!/usr/bin/env python3
"""Exact finite checks for R-565 simultaneous all-cut Fredholm corners."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product


def sign_product(values):
    out = 1
    for value in values:
        out *= value
    return out


def pure_top_rows(num_roles, rho):
    """The law 2^-r(1+rho product_i x_i)."""
    for row in product((-1, 1), repeat=num_roles):
        probability = Fraction(1, 2**num_roles) * (1 + rho * sign_product(row))
        yield row, probability


def expectation(num_roles, rho, function):
    return sum(probability * function(row) for row, probability in pure_top_rows(num_roles, rho))


def zero_matrix(n, m=None):
    if m is None:
        m = n
    return [[Fraction(0) for _ in range(m)] for _ in range(n)]


def identity_matrix(n):
    out = zero_matrix(n)
    for i in range(n):
        out[i][i] = 1
    return out


def matrix_add(a, b, scale_b=1):
    return [[x + scale_b * y for x, y in zip(row_a, row_b)] for row_a, row_b in zip(a, b)]


def matrix_mul(a, b):
    rows, inner, cols = len(a), len(b), len(b[0])
    assert len(a[0]) == inner
    return [[sum(a[i][k] * b[k][j] for k in range(inner)) for j in range(cols)] for i in range(rows)]


def transpose(a):
    return [list(column) for column in zip(*a)]


def kronecker(a, b):
    return [
        [a[i][j] * b[k][ell] for j in range(len(a[0])) for ell in range(len(b[0]))]
        for i in range(len(a))
        for k in range(len(b))
    ]


def matrix_rank(a):
    a = [[Fraction(x) for x in row] for row in a]
    rows, cols = len(a), len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next((i for i in range(rank, rows) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][col]
        a[rank] = [x / value for x in a[rank]]
        for i in range(rows):
            if i != rank and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def determinant(a):
    a = [[Fraction(x) for x in row] for row in a]
    n = len(a)
    det = Fraction(1)
    for col in range(n):
        pivot = next((i for i in range(col, n) if a[i][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det *= -1
        value = a[col][col]
        det *= value
        a[col] = [x / value for x in a[col]]
        for i in range(col + 1, n):
            if a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[col])]
    return det


def anchor_edge_matrix(num_cuts, anchor):
    out = zero_matrix(num_cuts)
    out[anchor - 1][anchor] = 1
    out[anchor][anchor - 1] = 1
    return out


def all_cut_xor_checks():
    """Verify the exact I/E_a formulas and every proper marginal."""
    num_roles = 5
    anchor = 2
    num_cuts = num_roles - 1
    rho = Fraction(1, 3)
    edge = anchor_edge_matrix(num_cuts, anchor)
    ident = identity_matrix(num_cuts)

    # Every proper marginal is exactly uniform.
    for size in range(num_roles):
        for subset in combinations(range(num_roles), size):
            masses = {}
            for row, probability in pure_top_rows(num_roles, rho):
                key = tuple(row[i] for i in subset)
                masses[key] = masses.get(key, Fraction(0)) + probability
            assert set(masses.values()) == {Fraction(1, 2**size)}

    def left(row, cut):
        return sign_product(row[: cut + 1])

    def right(row, cut):
        return sign_product(row[cut + 1 :])

    for multiplier_name in ("one", "anchor"):
        multiplier = (lambda row: 1) if multiplier_name == "one" else (lambda row: row[anchor])
        same_left = zero_matrix(num_cuts)
        same_right = zero_matrix(num_cuts)
        cross = zero_matrix(num_cuts)
        for c in range(num_cuts):
            for e in range(num_cuts):
                same_left[c][e] = expectation(
                    num_roles, rho, lambda row, c=c, e=e: left(row, c) * multiplier(row) * left(row, e)
                )
                same_right[c][e] = expectation(
                    num_roles, rho, lambda row, c=c, e=e: right(row, c) * multiplier(row) * right(row, e)
                )
                cross[c][e] = expectation(
                    num_roles, rho, lambda row, c=c, e=e: right(row, e) * multiplier(row) * left(row, c)
                )

        if multiplier_name == "one":
            assert same_left == ident
            assert same_right == ident
            assert cross == [[rho * x for x in row] for row in ident]
        else:
            assert same_left == edge
            assert same_right == edge
            assert cross == [[rho * x for x in row] for row in edge]

    assert determinant([[rho if i == j else 0 for j in range(num_cuts)] for i in range(num_cuts)]) == rho**num_cuts
    local_edge = [[rho * edge[i][j] for j in (anchor - 1, anchor)] for i in (anchor - 1, anchor)]
    assert determinant(local_edge) == -(rho**2)


def toggle_matrix(num_bits, bit):
    size = 1 << num_bits
    out = zero_matrix(size)
    for mask in range(size):
        out[mask ^ (1 << bit)][mask] = 1
    return out


def compress(matrix, states):
    return [[matrix[i][j] for j in states] for i in states]


def full_cube_and_path_checks():
    """Full toggles commute; their proper-prefix compressions do not."""
    num_bits = 4
    toggles = [toggle_matrix(num_bits, bit) for bit in range(num_bits)]
    ident = identity_matrix(1 << num_bits)
    for toggle in toggles:
        assert matrix_mul(toggle, toggle) == ident
    for i in range(num_bits):
        for j in range(num_bits):
            assert matrix_mul(toggles[i], toggles[j]) == matrix_mul(toggles[j], toggles[i])
            square = matrix_mul(matrix_mul(matrix_mul(toggles[i], toggles[j]), toggles[i]), toggles[j])
            assert square == ident

    # Nonempty proper prefix states: {0}, {0,1}, {0,1,2}.
    path_states = [(1 << k) - 1 for k in range(1, num_bits)]
    edge_2 = compress(toggles[1], path_states)
    edge_3 = compress(toggles[2], path_states)
    commutator = matrix_add(matrix_mul(edge_2, edge_3), matrix_mul(edge_3, edge_2), scale_b=-1)
    assert matrix_rank(commutator) == 2
    assert commutator[0][2] == 1
    assert commutator[2][0] == -1
    commutator_gram = matrix_mul(transpose(commutator), commutator)
    assert [commutator_gram[i][i] for i in range(3)] == [1, 0, 1]

    # Tensoring this finite commutator with I_N gives rank 2N, so no compact limit.
    for n in range(1, 8):
        amplified = kronecker(commutator, identity_matrix(n))
        assert matrix_rank(amplified) == 2 * n

    # Graded trace of rho I on the full cube vanishes exactly.
    rho = Fraction(2, 5)
    supertrace = sum(((-1) ** mask.bit_count()) * rho for mask in range(1 << num_bits))
    assert supertrace == 0
    assert sum(1 for mask in range(1 << num_bits) if mask.bit_count() % 2 == 0) == 2 ** (num_bits - 1)


def full_cube_xor_cross_check():
    """The anchored full-coalition cross corner is exactly rho I."""
    num_roles = 5
    anchor = 2
    moving = [i for i in range(num_roles) if i != anchor]
    rho = Fraction(1, 4)
    size = 1 << len(moving)
    cross = zero_matrix(size)

    for a_mask in range(size):
        for b_mask in range(size):
            def integrand(row, a_mask=a_mask, b_mask=b_mask):
                left = sign_product(row[moving[j]] for j in range(len(moving)) if (a_mask >> j) & 1)
                right = sign_product(row[moving[j]] for j in range(len(moving)) if not ((b_mask >> j) & 1))
                return left * row[anchor] * right

            cross[a_mask][b_mask] = expectation(num_roles, rho, integrand)

    expected = [[rho if i == j else 0 for j in range(size)] for i in range(size)]
    assert cross == expected


def exterior_power_failure_checks():
    """wedge^2(I+rank-one)-I has growing rank."""
    alpha = Fraction(3, 2)
    for dimension in range(3, 12):
        eigenvalues = [alpha] + [Fraction(1)] * (dimension - 1)
        wedge_difference = []
        for i, j in combinations(range(dimension), 2):
            wedge_difference.append(eigenvalues[i] * eigenvalues[j] - 1)
        nonzero = [value for value in wedge_difference if value]
        assert len(nonzero) == dimension - 1
        assert set(nonzero) == {alpha - 1}


def moving_versus_fixed_bridge_checks():
    """Bernoulli Walsh supports distinguish controlled from fixed bridges."""
    fixed_supports = [set(), {0}, {-2, 3}, {1, 4, 7}]
    fixed_shifts = (-3, -1, 0, 2, 5)

    for stage in range(5, 12):
        base = 10 * stage + 3
        times = [base ** (j + 1) for j in range(4)]
        source = set(times[:3])
        target = set(times[:4])

        # The moving next-coordinate multiplier is the exact bridge.
        assert target ^ source ^ {times[3]} == set()

        for fixed in fixed_supports:
            for shift in fixed_shifts:
                shifted_source = {t + shift for t in source}
                assert target ^ shifted_source ^ fixed != set()


def main():
    all_cut_xor_checks()
    full_cube_and_path_checks()
    full_cube_xor_cross_check()
    exterior_power_failure_checks()
    moving_versus_fixed_bridge_checks()
    print("R-565 simultaneous all-cut Fredholm checks: PASS")


if __name__ == "__main__":
    main()

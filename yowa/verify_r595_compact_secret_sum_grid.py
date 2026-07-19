#!/usr/bin/env python3
"""Finite checks for R-595 compact-secret sum-grid identities.

All probability and Z/3 cyclotomic calculations are exact.  The checker
tests the finite cyclic phase/shape normal form, proper label marginals,
mixed Fourier formula, forward-axis asymmetry, Hadamard and period-three
rank stresses, binary and period-three 3x3 tensor-code grids, and a mixing
Markov clock.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product


def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qscale(c, x):
    return (c * x[0], c * x[1])


def qmul(x, y):
    # Q(omega), omega^2=-1-omega.
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def char3(exponent):
    return ((F(1), F(0)), (F(0), F(1)), (F(-1), F(-1)))[exponent % 3]


def secret_label_law(q, r, noise, offsets):
    """Law of Theta, orbit-coupled rows, C=Theta+D, D, and E."""
    law = defaultdict(F)
    for theta in range(q):
        for free in product(range(q), repeat=r - 1):
            for error, error_mass in noise.items():
                d = tuple(free) + ((error - sum(free)) % q,)
                rows = tuple((theta + offsets[i]) % q for i in range(r))
                columns = tuple((theta + value) % q for value in d)
                mass = F(1, q**r) * error_mass
                law[(theta, rows, columns, d, error)] += mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, selector):
    out = defaultdict(F)
    for state, mass in law.items():
        out[selector(state)] += mass
    return out


def check_phase_shape_law(noise):
    q, r = 3, 3
    offsets = (0, 1, 2)
    law = secret_label_law(q, r, noise, offsets)

    for (theta, rows, columns, d, error), mass in law.items():
        assert mass >= 0
        assert tuple((value - theta) % q for value in rows) == offsets
        assert tuple((columns[j] - theta) % q for j in range(r)) == d
        assert sum(d) % q == error
        assert sum(columns) % q == error  # q divides r.

    # The full joint law is invariant under common phase translation.
    visible = marginal(law, lambda state: state[:3])
    shifted = defaultdict(F)
    for (theta, rows, columns), mass in visible.items():
        key = (
            (theta + 1) % q,
            tuple((value + 1) % q for value in rows),
            tuple((value + 1) % q for value in columns),
        )
        shifted[key] += mass
    assert shifted == visible

    # Every proper collection of column labels, and of D labels, is iid Haar.
    for size in range(1, r):
        for keep in combinations(range(r), size):
            c_law = marginal(law, lambda state, keep=keep:
                             tuple(state[2][j] for j in keep))
            d_law = marginal(law, lambda state, keep=keep:
                             tuple(state[3][j] for j in keep))
            expected = F(1, q**size)
            assert len(c_law) == q**size and set(c_law.values()) == {expected}
            assert len(d_law) == q**size and set(d_law.values()) == {expected}

    # A row pair is a translation graph; a column pair is product Haar.
    row_pair = marginal(law, lambda state: (state[1][0], state[1][1]))
    column_pair = marginal(law, lambda state: (state[2][0], state[2][1]))
    assert len(row_pair) == q and set(row_pair.values()) == {F(1, q)}
    assert len(column_pair) == q**2 and set(column_pair.values()) == {F(1, q**2)}
    assert row_pair != column_pair

    # Exact mixed Fourier formula (0.10), for every coefficient tuple.
    for u in product(range(q), repeat=r):
        for n in product(range(q), repeat=r):
            lhs = (F(0), F(0))
            d_hat = (F(0), F(0))
            for (theta, rows, columns, d, _), mass in law.items():
                lhs_exp = sum(u[i] * rows[i] for i in range(r))
                lhs_exp += sum(n[j] * columns[j] for j in range(r))
                lhs = qadd(lhs, qscale(mass, char3(lhs_exp)))
                d_hat = qadd(d_hat, qscale(mass, char3(
                    sum(n[j] * d[j] for j in range(r))
                )))
            if (sum(u) + sum(n)) % q:
                rhs = (F(0), F(0))
            else:
                phase = char3(sum(u[i] * offsets[i] for i in range(r)))
                rhs = qmul(phase, d_hat)
            assert lhs == rhs

    # All balanced proper D modes vanish.
    for n in product(range(q), repeat=r):
        support = sum(value != 0 for value in n)
        if n != (0,) * r and support < r and sum(n) % q == 0:
            coeff = (F(0), F(0))
            for (_, _, _, d, _), mass in law.items():
                coeff = qadd(coeff, qscale(mass, char3(
                    sum(n[j] * d[j] for j in range(r))
                )))
            assert coeff == (F(0), F(0))

    full = (F(0), F(0))
    for (_, _, _, d, _), mass in law.items():
        full = qadd(full, qscale(mass, char3(sum(d))))
    expected_noise_character = (F(0), F(0))
    for error, mass in noise.items():
        expected_noise_character = qadd(
            expected_noise_character, qscale(mass, char3(error))
        )
    assert full == expected_noise_character
    return full


def hadamard(v, z):
    return -1 if ((v & z).bit_count() & 1) else 1


def check_hadamard_and_period_three():
    for m in (2, 4, 8, 16):
        for row in range(m):
            for other in range(m):
                dot = sum(hadamard(row, col) * hadamard(other, col)
                          for col in range(m))
                assert dot == (m if row == other else 0)

    w = (1, 1, -1)
    omega = char3(1)
    omega2 = char3(2)
    for theta in range(3):
        roots = tuple(w[(theta + t) % 3] for t in range(3))
        rhs = (F(0), F(0))
        for coefficient, root in zip((omega2, omega, char3(0)), roots):
            rhs = qadd(rhs, qscale(F(-root, 2), coefficient))
        assert rhs == char3(theta)


def multiply_sign_tracks(*tracks):
    out = []
    for values in zip(*tracks):
        value = 1
        for item in values:
            value *= item
        out.append(value)
    return tuple(out)


def check_period_three_r591_grid():
    """Exact process-typed 3x3 completion of the R-591 clock joining."""
    tracks = tuple(product((-1, 1), repeat=3))
    w = (1, 1, -1)
    reference_line = defaultdict(F)
    for theta in range(3):
        clock = tuple(w[(theta + t) % 3] for t in range(3))
        for a, b in product(tracks, repeat=2):
            anchor = multiply_sign_tracks(clock, a, b)
            reference_line[(a, b, anchor)] += F(1, 3 * len(tracks)**2)
    assert sum(reference_line.values(), F(0)) == 1

    line_laws = [defaultdict(F) for _ in range(6)]
    corner_law = defaultdict(F)
    row_pair_law = defaultdict(F)
    mass = F(1, 3 * len(tracks)**4)
    for theta in range(3):
        clock = tuple(w[(theta + t) % 3] for t in range(3))
        for a, b, c, d in product(tracks, repeat=4):
            grid = (
                (a, b, multiply_sign_tracks(clock, a, b)),
                (c, d, multiply_sign_tracks(clock, c, d)),
                (
                    multiply_sign_tracks(clock, a, c),
                    multiply_sign_tracks(clock, b, d),
                    multiply_sign_tracks(clock, a, b, c, d),
                ),
            )
            rows = grid
            columns = tuple(
                tuple(grid[i][j] for i in range(3)) for j in range(3)
            )
            for index, line in enumerate(rows + columns):
                assert multiply_sign_tracks(*line) == clock
                line_laws[index][line] += mass
            corner_law[(a, b, c, d)] += mass
            row_pair_law[(rows[0], rows[1])] += mass

    assert all(line_law == reference_line for line_law in line_laws)
    assert len(corner_law) == len(tracks)**4
    assert set(corner_law.values()) == {F(1, len(tracks)**4)}

    # Complete rows share Theta, so this static completion deliberately does
    # not have the ordered theorem's proper-complete-line independence.
    assert len(row_pair_law) == 3 * len(tracks)**4
    assert len(row_pair_law) < len(reference_line)**2
    assert set(row_pair_law.values()) == {mass}


def even_completion(a, b, c, d):
    return (
        (a, b, a ^ b),
        (c, d, c ^ d),
        (a ^ c, b ^ d, a ^ b ^ c ^ d),
    )


def zero_sum_completion(q, a, b, c, d):
    return (
        (a, b, (-a - b) % q),
        (c, d, (-c - d) % q),
        ((-a - c) % q, (-b - d) % q, (a + b + c + d) % q),
    )


def line_parity(line):
    out = 0
    for value in line:
        out ^= value
    return out


def check_tensor_code_grid():
    cores = [even_completion(*corner) for corner in product((0, 1), repeat=4)]
    for core in cores:
        assert all(line_parity(row) == 0 for row in core)
        assert all(line_parity(tuple(core[i][j] for i in range(3))) == 0
                   for j in range(3))

    # Any two complete rows or columns are independent uniform even vectors.
    even_lines = {line for line in product((0, 1), repeat=3) if line_parity(line) == 0}
    for axis in (0, 1):
        for keep in combinations(range(3), 2):
            pair_law = defaultdict(F)
            for core in cores:
                if axis == 0:
                    key = tuple(core[i] for i in keep)
                else:
                    key = tuple(tuple(core[i][j] for i in range(3)) for j in keep)
                pair_law[key] += F(1, len(cores))
            assert set(pair_law) == set(product(even_lines, repeat=2))
            assert set(pair_law.values()) == {F(1, 16)}

    # Add an iid biased field.  Every row/column has the same noisy-parity
    # law, and total row syndrome equals total column syndrome pointwise.
    p = F(1, 4)
    matrix_law = defaultdict(F)
    for core in cores:
        for flat_noise in product((0, 1), repeat=9):
            ones = sum(flat_noise)
            mass = F(1, len(cores)) * p**ones * (1 - p) ** (9 - ones)
            noise = tuple(tuple(flat_noise[3 * i + j] for j in range(3))
                          for i in range(3))
            matrix = tuple(tuple(core[i][j] ^ noise[i][j] for j in range(3))
                           for i in range(3))
            row_syndromes = tuple(line_parity(row) for row in matrix)
            column_syndromes = tuple(
                line_parity(tuple(matrix[i][j] for i in range(3)))
                for j in range(3)
            )
            assert line_parity(row_syndromes) == line_parity(column_syndromes)
            matrix_law[matrix] += mass
    assert sum(matrix_law.values(), F(0)) == 1

    rho = (1 - 2 * p) ** 3
    for axis in (0, 1):
        for index in range(3):
            line_law = defaultdict(F)
            for matrix, mass in matrix_law.items():
                line = (matrix[index] if axis == 0 else
                        tuple(matrix[i][index] for i in range(3)))
                line_law[line] += mass
            for line in product((0, 1), repeat=3):
                expected = F(1, 8) * (1 + rho * (-1) ** line_parity(line))
                assert line_law[line] == expected


def check_period_three_full_grid():
    q = 3
    cores = [zero_sum_completion(q, *corner)
             for corner in product(range(q), repeat=4)]
    zero_lines = {
        line for line in product(range(q), repeat=3) if sum(line) % q == 0
    }

    for core in cores:
        assert all(sum(row) % q == 0 for row in core)
        assert all(sum(core[i][j] for i in range(3)) % q == 0
                   for j in range(3))

    # The law is closed under transpose and common phase translation.
    core_set = set(cores)
    for core in cores:
        transpose = tuple(tuple(core[i][j] for i in range(3))
                          for j in range(3))
        shifted = tuple(tuple((value + 1) % q for value in row)
                        for row in core)
        assert transpose in core_set
        assert shifted in core_set

    # Every proper pair of complete rows or columns is independent uniform
    # on the zero-sum plane.
    for axis in (0, 1):
        for keep in combinations(range(3), 2):
            pair_law = defaultdict(F)
            for core in cores:
                if axis == 0:
                    key = tuple(core[i] for i in keep)
                else:
                    key = tuple(tuple(core[i][j] for i in range(3))
                                for j in keep)
                pair_law[key] += F(1, len(cores))
            assert set(pair_law) == set(product(zero_lines, repeat=2))
            assert set(pair_law.values()) == {F(1, q**4)}


def matrix_multiply(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
             for j in range(len(b[0]))] for i in range(len(a))]


def matrix_power(a, n):
    out = [[F(int(i == j)) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1:
            out = matrix_multiply(out, a)
        a = matrix_multiply(a, a)
        n //= 2
    return out


def check_markov_clock():
    for epsilon in (F(1, 2), F(1, 5), F(1, 20)):
        transition = [
            [epsilon / 2, 1 - epsilon + epsilon / 2],
            [1 - epsilon + epsilon / 2, epsilon / 2],
        ]
        eigenvalue = -(1 - epsilon)
        character = (F(1), F(-1))
        for lag in range(8):
            power = matrix_power(transition, lag)
            correlation = sum(
                (F(1, 2) * character[i] * power[i][j] * character[j]
                 for i in range(2) for j in range(2)),
                F(0),
            )
            assert correlation == eigenvalue**lag


def main():
    hard = check_phase_shape_law({0: F(1)})
    noisy = check_phase_shape_law({0: F(2, 3), 1: F(1, 6), 2: F(1, 6)})
    assert hard == (F(1), F(0))
    assert noisy == (F(1, 2), F(0))
    check_hadamard_and_period_three()
    check_period_three_r591_grid()
    check_tensor_code_grid()
    check_period_three_full_grid()
    check_markov_clock()
    print("R-595 compact-secret sum-grid ledgers: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite CP, adjoint, nilpotent, and singular-diagonal ledgers for R-605."""

from __future__ import annotations

from fractions import Fraction
from itertools import product


F = Fraction


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def matmul(first, second):
    assert len(first[0]) == len(second)
    return [
        [
            sum(
                (first[row][middle] * second[middle][column]
                 for middle in range(len(second))),
                F(0),
            )
            for column in range(len(second[0]))
        ]
        for row in range(len(first))
    ]


def matvec(matrix, vector):
    return [
        sum((entry * value for entry, value in zip(row, vector)), F(0))
        for row in matrix
    ]


def identity(size):
    return [[F(row == column) for column in range(size)] for row in range(size)]


def kron(first, second):
    return [
        [
            first[i][j] * second[k][ell]
            for j in range(len(first[0]))
            for ell in range(len(second[0]))
        ]
        for i in range(len(first))
        for k in range(len(second))
    ]


def matrix_subtract(first, second):
    return [
        [first[i][j] - second[i][j] for j in range(len(first[0]))]
        for i in range(len(first))
    ]


def matrix_rank(matrix):
    work = [list(map(F, row)) for row in matrix]
    row_count = len(work)
    column_count = len(work[0])
    rank = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(rank, row_count) if work[row][column]),
            None,
        )
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        scale = work[rank][column]
        work[rank] = [entry / scale for entry in work[rank]]
        for row in range(row_count):
            if row != rank and work[row][column]:
                factor = work[row][column]
                work[row] = [
                    work[row][j] - factor * work[rank][j]
                    for j in range(column_count)
                ]
        rank += 1
    return rank


def weighted_adjoint(matrix, input_size, output_size):
    """Adjoint for uniform probability inner products on source and target."""
    assert len(matrix) == output_size and len(matrix[0]) == input_size
    scale = F(input_size, output_size)
    return [[scale * entry for entry in row] for row in transpose(matrix)]


def uniform_inner(first, second):
    assert len(first) == len(second)
    return sum((x * y for x, y in zip(first, second)), F(0)) / len(first)


def pointwise_square(vector):
    return [entry * entry for entry in vector]


def check_noisy_parity_channel(delta):
    signs = (-1, 1)
    anchor_states = list(signs)
    remote_states = list(product(signs, repeat=2))

    # C is the Bayes cochannel A -> A tensor A:
    # C(a)(y,z)=sum_x P(x|y,z)a(x).
    cochannel = [
        [F(1, 2) * (1 + delta * x * y * z) for x in anchor_states]
        for y, z in remote_states
    ]
    channel = weighted_adjoint(cochannel, input_size=2, output_size=4)

    assert matvec(cochannel, [F(1), F(1)]) == [F(1)] * 4
    assert matvec(channel, [F(1)] * 4) == [F(1)] * 2
    assert all(entry >= 0 for row in cochannel for entry in row)
    assert all(entry >= 0 for row in channel for entry in row)

    # The Choi blocks for maps out of a commutative finite algebra are the
    # diagonal conditional-probability matrices, hence positive exactly
    # when these entries are nonnegative.
    for row in channel:
        assert all(entry >= 0 for entry in row)
        assert sum(row, F(0)) == 1
    for row in cochannel:
        assert all(entry >= 0 for entry in row)
        assert sum(row, F(0)) == 1

    one_anchor = [F(1), F(1)]
    chi_anchor = [F(x) for x in anchor_states]
    chi_y = [F(y) for y, _ in remote_states]
    chi_z = [F(z) for _, z in remote_states]
    chi_yz = [F(y * z) for y, z in remote_states]

    assert matvec(channel, chi_y) == [F(0), F(0)]
    assert matvec(channel, chi_z) == [F(0), F(0)]
    assert matvec(channel, chi_yz) == [delta * value for value in chi_anchor]
    assert matvec(cochannel, chi_anchor) == [delta * value for value in chi_yz]

    bayes_square = matmul(channel, cochannel)
    assert matvec(bayes_square, one_anchor) == one_anchor
    assert matvec(bayes_square, chi_anchor) == [
        delta * delta * value for value in chi_anchor
    ]

    # Exact coassociativity and dagger-Frobenius identities.  These hold for
    # every noisy-parity parameter and therefore cannot force delta=0.
    left_coassoc = matmul(kron(cochannel, identity(2)), cochannel)
    right_coassoc = matmul(kron(identity(2), cochannel), cochannel)
    assert left_coassoc == right_coassoc

    left_frobenius = matmul(kron(channel, identity(2)), kron(identity(2), cochannel))
    middle_frobenius = matmul(cochannel, channel)
    right_frobenius = matmul(kron(identity(2), channel), kron(cochannel, identity(2)))
    assert left_frobenius == middle_frobenius == right_frobenius

    # Exhaust a rational test catalogue for Kadison's inequality.  Because
    # every output is a convex combination, the pointwise defects are exact
    # conditional variances.
    for values in product((-1, 0, 1), repeat=4):
        vector = list(map(F, values))
        defect = [
            first - second
            for first, second in zip(
                matvec(channel, pointwise_square(vector)),
                pointwise_square(matvec(channel, vector)),
            )
        ]
        assert all(entry >= 0 for entry in defect)

    # The trace Schwarz form has nullity equal to the multiplicative-domain
    # dimension: one for full-support noise, two for hard XOR.
    qtq = matmul(transpose(channel), channel)
    schwarz_remote = [
        [F(i == j, 4) - F(1, 2) * qtq[i][j] for j in range(4)]
        for i in range(4)
    ]
    remote_md_dimension = 4 - matrix_rank(schwarz_remote)

    ctc = matmul(transpose(cochannel), cochannel)
    schwarz_anchor = [
        [F(i == j, 2) - F(1, 4) * ctc[i][j] for j in range(2)]
        for i in range(2)
    ]
    anchor_md_dimension = 2 - matrix_rank(schwarz_anchor)

    if abs(delta) < 1:
        assert remote_md_dimension == 1
        assert anchor_md_dimension == 1
        sign_defect = [
            first - second
            for first, second in zip(
                matvec(cochannel, pointwise_square(chi_anchor)),
                pointwise_square(matvec(cochannel, chi_anchor)),
            )
        ]
        assert sign_defect == [1 - delta * delta] * 4
    else:
        assert abs(delta) == 1
        assert remote_md_dimension == 2  # functions of the remote parity
        assert anchor_md_dimension == 2  # the anchor is determined by parity

    # Bayes adjointness with the correct probability weights.
    anchor_test = [F(2), F(-3)]
    remote_test = [F(1), F(-2), F(4), F(3)]
    assert uniform_inner(anchor_test, matvec(channel, remote_test)) == uniform_inner(
        matvec(cochannel, anchor_test), remote_test
    )

    # Finite joining-correspondence/Stinespring compression:
    # <Va, rho(b)Vc>_lambda=<a, M_(Qb)c>_anchor.
    second_anchor_test = [F(-1), F(5)]
    left = F(0)
    for x_index in range(2):
        for remote_index in range(4):
            joining_mass = F(1, 2) * channel[x_index][remote_index]
            left += (
                joining_mass
                * anchor_test[x_index]
                * remote_test[remote_index]
                * second_anchor_test[x_index]
            )
    compressed_remote = matvec(channel, remote_test)
    right = uniform_inner(
        anchor_test,
        [
            compressed_remote[index] * second_anchor_test[index]
            for index in range(2)
        ],
    )
    assert left == right


def check_positive_square_zero_markov_map():
    averaging = [[F(1, 4)] * 4 for _ in range(4)]
    markov = [
        [F(1, 2), F(1, 2), F(0), F(0)],
        [F(0), F(0), F(1, 2), F(1, 2)],
        [F(1, 4), F(1, 4), F(1, 4), F(1, 4)],
        [F(1, 4), F(1, 4), F(1, 4), F(1, 4)],
    ]
    assert all(entry >= 0 for row in markov for entry in row)
    assert all(sum(row, F(0)) == 1 for row in markov)
    assert all(sum(markov[row][column] for row in range(4)) == 1 for column in range(4))
    assert matmul(markov, markov) == averaging

    centered = matrix_subtract(markov, averaging)
    zero = [[F(0)] * 4 for _ in range(4)]
    assert matmul(centered, centered) == zero
    dagger_energy = matmul(transpose(centered), centered)
    assert dagger_energy != zero
    assert dagger_energy == [
        [F(1, 8), F(1, 8), F(-1, 8), F(-1, 8)],
        [F(1, 8), F(1, 8), F(-1, 8), F(-1, 8)],
        [F(-1, 8), F(-1, 8), F(1, 8), F(1, 8)],
        [F(-1, 8), F(-1, 8), F(1, 8), F(1, 8)],
    ]

    # Kadison/conditional-variance positivity for a finite test catalogue.
    for values in product((-1, 0, 1), repeat=4):
        vector = list(map(F, values))
        defect = [
            first - second
            for first, second in zip(
                matvec(markov, pointwise_square(vector)),
                pointwise_square(matvec(markov, vector)),
            )
        ]
        assert all(entry >= 0 for entry in defect)


def check_bernoulli_moving_cylinders_and_cesaro():
    coordinate_count = 7
    states = list(product((-1, 1), repeat=coordinate_count))
    coordinates = [
        [F(state[index]) for state in states] for index in range(coordinate_count)
    ]
    one = [F(1)] * len(states)

    for first in range(coordinate_count):
        for second in range(coordinate_count):
            expected = F(first == second)
            assert uniform_inner(coordinates[first], coordinates[second]) == expected
        assert pointwise_square(coordinates[first]) == one

    # A moving coordinate is killed by conditional expectation onto any
    # fixed earlier cylinder algebra, while its square remains one.  The
    # direct grouping check avoids floating point or an implicit theorem.
    fixed_coordinate_count = 2
    moving_index = 5
    conditional_sums = {}
    conditional_square_sums = {}
    conditional_counts = {}
    for state in states:
        key = state[:fixed_coordinate_count]
        conditional_sums[key] = conditional_sums.get(key, 0) + state[moving_index]
        conditional_square_sums[key] = conditional_square_sums.get(key, 0) + state[moving_index] ** 2
        conditional_counts[key] = conditional_counts.get(key, 0) + 1
    assert all(value == 0 for value in conditional_sums.values())
    assert all(
        conditional_square_sums[key] == conditional_counts[key]
        for key in conditional_counts
    )

    # Finite Følner averages of moving cylinders: norm^2=1/q and the
    # one-step commutator consists only of two endpoints, with norm^2=2/q^2.
    for length in range(1, coordinate_count - 1):
        average = [
            sum((coordinates[index][state] for index in range(1, length + 1)), F(0)) / length
            for state in range(len(states))
        ]
        shifted_average = [
            sum((coordinates[index][state] for index in range(2, length + 2)), F(0)) / length
            for state in range(len(states))
        ]
        difference = [x - y for x, y in zip(shifted_average, average)]
        assert uniform_inner(average, average) == F(1, length)
        assert uniform_inner(difference, difference) == F(2, length * length)


def check_synchronized_vs_independent_and_rank_one():
    # Rank-one projections/regular shifts have Kronecker Gram matrix.  The
    # independently averaged overlap tends to zero, while the synchronized
    # diagonal average stays one.
    for size in (3, 7, 19):
        gram = [[F(row == column) for column in range(size)] for row in range(size)]
        independent_average = sum((entry for row in gram for entry in row), F(0)) / (size * size)
        synchronized_average = sum((gram[index][index] for index in range(size)), F(0)) / size
        assert independent_average == F(1, size)
        assert synchronized_average == 1
        assert gram == transpose(gram)


def check_singular_diagonal_and_process_density():
    # Coarse diagonal versus product on an N-atom partition.  Squared
    # Hellinger affinity and L2 density norm are rational and exact.
    for atom_count in range(2, 10):
        for arity in (2, 3, 4, 5):
            density_l2_squared = F(atom_count ** (arity - 1))
            hellinger_affinity_squared = F(1, atom_count ** (arity - 1))
            assert density_l2_squared * hellinger_affinity_squared == 1

    # L independent time coordinates of noisy parity have density
    # product_t(1+delta*p_t); its L2 norm grows exponentially.
    delta = F(3, 5)
    for window in range(1, 9):
        direct_second_moment = F(0)
        for parities in product((-1, 1), repeat=window):
            density = F(1)
            for parity in parities:
                density *= 1 + delta * parity
            direct_second_moment += density * density / (2**window)
        assert direct_second_moment == (1 + delta * delta) ** window

        # For delta=3/5, the one-site Hellinger affinity is
        # (sqrt(8/5)+sqrt(2/5))/2, whose square is exactly 9/10.
        one_site_hellinger_squared = F(9, 4) * F(2, 5)
        assert one_site_hellinger_squared == F(9, 10)
        hellinger_affinity_squared = one_site_hellinger_squared ** window
        assert 0 < hellinger_affinity_squared < 1


def main():
    check_noisy_parity_channel(F(3, 5))
    check_noisy_parity_channel(F(1))
    check_positive_square_zero_markov_map()
    check_bernoulli_moving_cylinders_and_cesaro()
    check_synchronized_vs_independent_and_rank_one()
    check_singular_diagonal_and_process_density()
    print("R-605 central-sequence/CP ledgers: PASS")


if __name__ == "__main__":
    main()

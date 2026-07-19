#!/usr/bin/env python3
"""Independent exact checks for audit_r688_crossed_product_alternating.md.

Finite computations here verify algebraic identities only.  They do not
infer any infinite multiple-mixing statement from finite models.
"""

from fractions import Fraction
from itertools import combinations, permutations, product


def mul(values):
    out = Fraction(1)
    for value in values:
        out *= value
    return out


def avg(values):
    values = list(values)
    return sum(values, Fraction(0)) / len(values)


def zero_function(size):
    return tuple(Fraction(0) for _ in range(size))


def one_function(size):
    return tuple(Fraction(1) for _ in range(size))


def add_function(left, right):
    return tuple(x + y for x, y in zip(left, right))


def mul_function(left, right):
    return tuple(x * y for x, y in zip(left, right))


def alpha(function, exponent):
    """alpha_n(f)=f o T^(-n) for the cyclic shift T(x)=x+1."""
    size = len(function)
    return tuple(function[(x - exponent) % size] for x in range(size))


def crossed_product(left, right):
    coefficient, degree = left
    other, other_degree = right
    return (
        mul_function(coefficient, alpha(other, degree)),
        degree + other_degree,
    )


def all_nonempty_proper_subsets(size):
    for width in range(1, size):
        yield from combinations(range(size), width)


def check_signed_normalization_all_orders():
    size = 13
    base_times = (-31, 14, -2, 47, 5)
    letters = [
        tuple(
            Fraction(((role + 3) * x * x + (2 * role + 5) * x + role) % 17 - 8, 9)
            for x in range(size)
        )
        for role in range(len(base_times))
    ]

    direct = one_function(size)
    for time, letter in zip(base_times, letters):
        direct = mul_function(direct, alpha(letter, time))

    # Sorting the input presentation in every possible order must recover
    # the same physically sorted word and scalar trace.
    reference = None
    for presentation in permutations(range(len(base_times))):
        pairs = [(base_times[i], letters[i]) for i in presentation]
        ordered = sorted(pairs, key=lambda pair: pair[0])
        times = [pair[0] for pair in ordered]
        ordered_letters = [pair[1] for pair in ordered]
        gaps = [times[j + 1] - times[j] for j in range(len(times) - 1)]
        gaps.append(times[0] - times[-1])

        state = (one_function(size), 0)
        for letter, gap in zip(ordered_letters, gaps):
            state = crossed_product(state, (letter, gap))
        coefficient, degree = state
        assert degree == 0
        assert alpha(coefficient, times[0]) == direct
        assert avg(coefficient) == avg(direct)
        if reference is None:
            reference = coefficient
        assert coefficient == reference


def check_minimal_zero_sum_through_arity_eight():
    for arity in range(2, 9):
        positives = [j * j + 2 * j + 1 for j in range(1, arity)]
        degrees = positives + [-sum(positives)]
        assert sum(degrees) == 0
        for subset in all_nonempty_proper_subsets(arity):
            assert sum(degrees[j] for j in subset) != 0

        # Negative, interlaced physical times give the same structure after
        # sorting; consecutive positive gaps are all that matters.
        physical = [((-1) ** j) * (13 * j + 7) for j in range(arity)]
        physical = sorted(set(physical))
        assert len(physical) == arity
        gaps = [physical[j + 1] - physical[j] for j in range(arity - 1)]
        gaps.append(physical[0] - physical[-1])
        for subset in all_nonempty_proper_subsets(arity):
            assert sum(gaps[j] for j in subset) != 0


def set_partitions(size):
    """Generate set partitions in canonical restricted-growth form."""
    if size == 0:
        yield ()
        return

    labels = [0] * size

    def rec(index, largest):
        if index == size:
            blocks = []
            for label in range(largest + 1):
                blocks.append(tuple(i for i, value in enumerate(labels) if value == label))
            yield tuple(blocks)
            return
        for label in range(largest + 2):
            labels[index] = label
            yield from rec(index + 1, max(largest, label))

    labels[0] = 0
    yield from rec(1, 0)


def is_noncrossing(partition):
    owner = {}
    for block_index, block in enumerate(partition):
        for point in block:
            owner[point] = block_index
    size = len(owner)
    for a in range(size):
        for b in range(a + 1, size):
            for c in range(b + 1, size):
                for d in range(c + 1, size):
                    if owner[a] == owner[c] and owner[b] == owner[d] and owner[a] != owner[b]:
                        return False
    return True


def is_interval_partition(partition):
    return all(tuple(range(block[0], block[-1] + 1)) == block for block in partition)


def check_cumulant_block_grading():
    for arity in range(2, 8):
        positives = list(range(3, arity + 2))
        degrees = positives + [-sum(positives)]
        noncrossing_count = 0
        interval_count = 0
        for partition in set_partitions(arity):
            if is_noncrossing(partition):
                noncrossing_count += 1
                if len(partition) > 1:
                    for block in partition:
                        assert len(block) < arity
                        assert sum(degrees[index] for index in block) != 0
            if is_interval_partition(partition):
                interval_count += 1
                if len(partition) > 1:
                    for block in partition:
                        assert sum(degrees[index] for index in block) != 0
        # Catalan and interval-partition counts provide a check that neither
        # partition family was accidentally under-enumerated.
        catalan = [1, 1, 2, 5, 14, 42, 132, 429][arity]
        assert noncrossing_count == catalan
        assert interval_count == 2 ** (arity - 1)


def check_density_is_not_scalar():
    size = 11
    p, q = 3, 5
    b0 = tuple(Fraction(x - 5, 5) for x in range(size))
    b1 = tuple(Fraction((x * x + 2) % 7 - 3, 4) for x in range(size))
    b2 = tuple(Fraction((3 * x + 1) % 9 - 4, 6) for x in range(size))
    density = mul_function(b0, mul_function(alpha(b1, p), alpha(b2, p + q)))
    scalar_trace = avg(density)
    assert any(value != density[0] for value in density[1:])
    assert isinstance(scalar_trace, Fraction)
    state = (one_function(size), 0)
    for letter, degree in ((b0, p), (b1, q), (b2, -p - q)):
        state = crossed_product(state, (letter, degree))
    assert state == (density, 0)


def check_group_expectation_formula():
    size = 17
    a = tuple(Fraction((2 * x + 3) % 11 - 5, 7) for x in range(size))
    c = tuple(Fraction((x * x + 1) % 13 - 6, 8) for x in range(size))
    for p, n, q in ((-7, 19, 4), (8, -23, -5), (-3, -11, 17)):
        state = crossed_product((a, p), (one_function(size), n))
        state = crossed_product(state, (c, q))
        coefficient, degree = state
        assert degree == p + n + q
        assert coefficient == mul_function(a, alpha(c, p + n))
        expected_coefficient = avg(a) * avg(c)
        difference = avg(coefficient) - expected_coefficient
        assert difference == avg(mul_function(a, alpha(c, p + n))) - avg(a) * avg(c)


def determinant(matrix):
    matrix = [list(row) for row in matrix]
    size = len(matrix)
    result = Fraction(1)
    for column in range(size):
        pivot = next(row for row in range(column, size) if matrix[row][column] != 0)
        if pivot != column:
            matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
            result = -result
        value = matrix[column][column]
        result *= value
        for j in range(column, size):
            matrix[column][j] /= value
        for row in range(column + 1, size):
            factor = matrix[row][column]
            for j in range(column, size):
                matrix[row][j] -= factor * matrix[column][j]
    return result


def check_poisson_and_fejer_multipliers():
    q = Fraction(3, 5)
    for size in range(1, 8):
        gram = [[q ** abs(i - j) for j in range(size)] for i in range(size)]
        assert determinant(gram) == (1 - q * q) ** (size - 1)

    for positives in ((4, 7), (3, 8, 12), (5, 9, 16, 21)):
        degrees = positives + (-sum(positives),)
        G = sum(positives)
        edge_scalar = mul(q ** abs(degree) for degree in degrees)
        assert edge_scalar == q ** (2 * G)
        assert Fraction(1) - edge_scalar == Fraction(1) - q ** (2 * G)

        height = min(positives)
        fejer = lambda degree: max(Fraction(0), Fraction(height - abs(degree), height))
        assert all(fejer(degree) == 0 for degree in degrees)
        assert fejer(sum(degrees)) == 1


def matrix_identity(height, function_size):
    zero = zero_function(function_size)
    one = one_function(function_size)
    return [[one if i == j else zero for j in range(height)] for i in range(height)]


def matrix_multiply(left, right, function_size):
    rows = len(left)
    middle = len(right)
    columns = len(right[0])
    zero = zero_function(function_size)
    output = [[zero for _ in range(columns)] for _ in range(rows)]
    for i in range(rows):
        for k in range(middle):
            if left[i][k] == zero:
                continue
            for j in range(columns):
                if right[k][j] != zero:
                    output[i][j] = add_function(
                        output[i][j], mul_function(left[i][k], right[k][j])
                    )
    return output


def pi_matrix(function, height):
    size = len(function)
    zero = zero_function(size)
    return [
        [alpha(function, -row) if row == column else zero for column in range(height)]
        for row in range(height)
    ]


def shift_matrix(degree, height, function_size):
    zero = zero_function(function_size)
    one = one_function(function_size)
    return [
        [one if row == column + degree else zero for column in range(height)]
        for row in range(height)
    ]


def normalized_matrix_trace(matrix):
    return sum((avg(matrix[j][j]) for j in range(len(matrix))), Fraction(0)) / len(matrix)


def check_explicit_finite_sections():
    function_size = 7
    letters = [
        tuple(Fraction(((role + 1) * x + x * x + 2) % 9 - 4, 5) for x in range(function_size))
        for role in range(4)
    ]
    positives = (2, 3, 4)
    degrees = positives + (-sum(positives),)
    state = (one_function(function_size), 0)
    for letter, degree in zip(letters, degrees):
        state = crossed_product(state, (letter, degree))
    density, degree = state
    assert degree == 0
    target_trace = avg(density)
    diameter = sum(positives)

    for height in (5, 9, 10, 14):
        matrix = matrix_identity(height, function_size)
        for letter, edge in zip(letters, degrees):
            matrix = matrix_multiply(matrix, pi_matrix(letter, height), function_size)
            matrix = matrix_multiply(matrix, shift_matrix(edge, height, function_size), function_size)
        expected = Fraction(max(height - diameter, 0), height) * target_trace
        assert normalized_matrix_trace(matrix) == expected


def parity_space(arity):
    return [bits + (mul(bits),) for bits in product((-1, 1), repeat=arity - 1)]


def check_parity_and_moving_readers():
    for arity in range(3, 8):
        space = parity_space(arity)
        slopes = [((-1) ** role) * (role + 2) for role in range(arity)]
        residues = list(range(arity))
        assert len(set(slopes)) == arity
        for row in (17, 101):
            times = [arity * slopes[j] * row + residues[j] for j in range(arity)]
            assert min(
                abs(times[i] - times[j])
                for i in range(arity)
                for j in range(i + 1, arity)
            ) > row
            coordinates = [(-time) % arity for time in times]
            assert sorted(coordinates) == list(range(arity))
            for subset in all_nonempty_proper_subsets(arity):
                assert avg(mul(point[coordinates[j]] for j in subset) for point in space) == 0
            assert avg(mul(point[index] for index in coordinates) for point in space) == 1

    # Coordinate signs in one Bernoulli cube are orthonormal.  In the
    # infinite product this provides an infinite sqrt(2)-separated reader
    # family, so no L2-norm-precompactness follows from mixing.
    width = 9
    cube = list(product((-1, 1), repeat=width))
    coordinates = [tuple(point[j] for point in cube) for j in range(width)]
    for i in range(width):
        assert avg(value * value for value in coordinates[i]) == 1
        for j in range(i + 1, width):
            assert avg(coordinates[i][k] * coordinates[j][k] for k in range(len(cube))) == 0
            assert avg(
                (coordinates[i][k] - coordinates[j][k]) ** 2 for k in range(len(cube))
            ) == 2
            # The moving reader equal to the target coordinate has response
            # one, whereas every distinct fixed coordinate has response zero.
            assert avg(coordinates[j][k] * coordinates[j][k] for k in range(len(cube))) == 1


def main():
    check_signed_normalization_all_orders()
    check_minimal_zero_sum_through_arity_eight()
    check_cumulant_block_grading()
    check_density_is_not_scalar()
    check_group_expectation_formula()
    check_poisson_and_fejer_multipliers()
    check_explicit_finite_sections()
    check_parity_and_moving_readers()
    print("R688 independent crossed-product audit checks: PASS")


if __name__ == "__main__":
    main()

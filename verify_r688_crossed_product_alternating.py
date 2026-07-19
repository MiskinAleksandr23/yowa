#!/usr/bin/env python3
"""Exact finite checks for crossed_product_alternating_r688.md.

This script checks only finite algebraic identities.  It does not treat a
finite model as evidence for an infinite multiple-mixing limit.
"""

from fractions import Fraction
from itertools import combinations, product


def prod(values):
    out = 1
    for value in values:
        out *= value
    return out


def mean(values):
    values = list(values)
    return sum(values, Fraction(0)) / len(values)


def subsets(size, proper=False):
    upper = size if proper else size + 1
    for width in range(1, upper):
        yield from combinations(range(size), width)


def alpha_cyclic(function, time, size):
    """alpha_time(f)=f o T^(-time), for T(x)=x+1 mod size."""
    return tuple(function[(x - time) % size] for x in range(size))


def pointwise_mul(left, right):
    return tuple(a * b for a, b in zip(left, right))


def crossed_multiply(left, right, size):
    """(a u^n)(b u^m)=a alpha_n(b)u^(n+m)."""
    a, n = left
    b, m = right
    return pointwise_mul(a, alpha_cyclic(b, n, size)), n + m


def check_signed_word_identity():
    size = 11
    times = (17, -8, 3, -21)
    letters = []
    for role in range(len(times)):
        letters.append(
            tuple(
                Fraction(((role + 2) * x * x + (3 * role + 1) * x + 2) % 13 - 6, 7)
                for x in range(size)
            )
        )

    direct = tuple(Fraction(1) for _ in range(size))
    for time, letter in zip(times, letters):
        direct = pointwise_mul(direct, alpha_cyclic(letter, time, size))

    ordered = sorted(zip(times, letters), key=lambda item: item[0])
    ordered_times = [item[0] for item in ordered]
    ordered_letters = [item[1] for item in ordered]
    base = ordered_times[0]
    normalized = tuple(Fraction(1) for _ in range(size))
    for time, letter in ordered:
        normalized = pointwise_mul(
            normalized, alpha_cyclic(letter, time - base, size)
        )

    assert alpha_cyclic(normalized, base, size) == direct
    assert mean(normalized) == mean(direct)

    gaps = [
        ordered_times[j + 1] - ordered_times[j]
        for j in range(len(times) - 1)
    ]
    gaps.append(ordered_times[0] - ordered_times[-1])
    state = (tuple(Fraction(1) for _ in range(size)), 0)
    for letter, gap in zip(ordered_letters, gaps):
        state = crossed_multiply(state, (letter, gap), size)
    coefficient, degree = state
    assert degree == 0
    assert coefficient == normalized


def check_minimal_zero_sum():
    positive_gap_lists = [
        [2, 5],
        [1, 4, 9],
        [7, 7, 11, 19],
        [3, 8, 13, 21, 34, 55],
    ]
    for positives in positive_gap_lists:
        gaps = positives + [-sum(positives)]
        assert sum(gaps) == 0
        for subset in subsets(len(gaps), proper=True):
            assert sum(gaps[j] for j in subset) != 0


def parity_space(arity):
    return [bits + (prod(bits),) for bits in product((-1, 1), repeat=arity - 1)]


def parity_moment(space, coordinates):
    return mean(prod(point[index] for index in coordinates) for point in space)


def check_parity_tables():
    for arity in range(3, 8):
        space = parity_space(arity)
        for subset in subsets(arity, proper=True):
            assert parity_moment(space, subset) == 0
        assert parity_moment(space, tuple(range(arity))) == 1


def sigma(point):
    return point[1:] + point[:1]


def sigma_inverse(point):
    return point[-1:] + point[:-1]


def suspension_step(state, height):
    point, level = state
    if level < height - 1:
        return point, level + 1
    return sigma(point), 0


def suspension_inverse_step(state, height):
    point, level = state
    if level > 0:
        return point, level - 1
    return sigma_inverse(point), height - 1


def suspension_power(state, exponent, height):
    step = suspension_step if exponent >= 0 else suspension_inverse_step
    for _ in range(abs(exponent)):
        state = step(state, height)
    return state


def check_one_generator_suspension():
    for arity, height in ((3, 5), (4, 7), (6, 4)):
        space = parity_space(arity)
        states = [(point, level) for point in space for level in range(height)]

        for state in states:
            assert suspension_power(state, height, height) == (sigma(state[0]), state[1])

        def shifted_sign(state, role):
            moved = suspension_power(state, -role * height, height)
            return moved[0][0]

        for subset in subsets(arity, proper=True):
            value = mean(
                prod(shifted_sign(state, role) for role in subset)
                for state in states
            )
            assert value == 0
        value = mean(
            prod(shifted_sign(state, role) for role in range(arity))
            for state in states
        )
        assert value == 1


def check_fixed_signed_residue_rows():
    for arity in range(3, 8):
        space = parity_space(arity)
        slopes = [((-1) ** role) * (role + 1) for role in range(arity)]
        assert len(set(slopes)) == arity
        residues = list(reversed(range(arity)))

        previous_minimum = None
        for row in (20, 200):
            times = [arity * slopes[i] * row + residues[i] for i in range(arity)]
            minimum = min(
                abs(times[i] - times[j])
                for i in range(arity)
                for j in range(i + 1, arity)
            )
            if previous_minimum is not None:
                assert minimum > previous_minimum
            previous_minimum = minimum

            coordinate_indices = [(-time) % arity for time in times]
            assert sorted(coordinate_indices) == list(range(arity))
            for subset in subsets(arity, proper=True):
                moment = mean(
                    prod(point[coordinate_indices[i]] for i in subset)
                    for point in space
                )
                assert moment == 0
            top = mean(
                prod(point[index] for index in coordinate_indices) for point in space
            )
            assert top == 1


def check_cumulant_grading_r3_r4():
    for positive_gaps in ([5, 12], [3, 8, 14]):
        gaps = list(positive_gaps) + [-sum(positive_gaps)]
        for subset in subsets(len(gaps), proper=True):
            # E_A of the corresponding crossed-product subword is zero
            # because this Fourier degree is nonzero.
            assert sum(gaps[index] for index in subset) != 0
        assert sum(gaps) == 0


def fejer(degree, height):
    if abs(degree) >= height:
        return Fraction(0)
    return Fraction(height - abs(degree), height)


def check_fourier_multiplier_defects():
    q = Fraction(2, 3)
    for positives in ([4, 9], [2, 5, 11], [7, 10, 13, 19]):
        gaps = list(positives) + [-sum(positives)]
        total_variation = sum(abs(gap) for gap in gaps)
        assert total_variation == 2 * sum(positives)

        full_multiplier = q ** abs(sum(gaps))
        factorwise_multiplier = prod(q ** abs(gap) for gap in gaps)
        assert full_multiplier == 1
        assert factorwise_multiplier == q ** total_variation
        assert full_multiplier - factorwise_multiplier == 1 - q ** total_variation

        height = min(positives)
        assert all(fejer(gap, height) == 0 for gap in gaps)
        assert fejer(sum(gaps), height) == 1


def check_finite_section_path_count():
    for times, height in (
        ((-17, -4, 9), 41),
        ((-23, -3, 8, 29), 80),
        ((5, 16, 44, 71, 103), 160),
    ):
        base = times[0]
        partials = [time - base for time in times] + [0]
        diameter = times[-1] - times[0]
        surviving = [
            start
            for start in range(height)
            if all(0 <= start - partial < height for partial in partials)
        ]
        assert len(surviving) == max(height - diameter, 0)

        short_height = diameter
        surviving_short = [
            start
            for start in range(short_height)
            if all(0 <= start - partial < short_height for partial in partials)
        ]
        assert not surviving_short


def check_bernoulli_pair_and_reader_grams():
    width = 8
    cube = list(product((-1, 1), repeat=width))
    coordinate_vectors = [tuple(point[index] for point in cube) for index in range(width)]

    for i in range(width):
        assert mean(value * value for value in coordinate_vectors[i]) == 1
        for j in range(i + 1, width):
            inner = mean(
                coordinate_vectors[i][k] * coordinate_vectors[j][k]
                for k in range(len(cube))
            )
            assert inner == 0
            distance_squared = mean(
                (coordinate_vectors[i][k] - coordinate_vectors[j][k]) ** 2
                for k in range(len(cube))
            )
            assert distance_squared == 2

    # For a centered Bernoulli sign w and a nonzero shift n,
    # gamma=<w,alpha_n(w)>=0.  Thus the formal crossed-product unitary
    # y_n=w u^n w has ||y_n-E_B(y_n)||_2^2=1-|gamma|^2=1.
    gamma = mean(point[0] * point[1] for point in cube)
    assert gamma == 0
    assert 1 - gamma * gamma == 1


def main():
    check_signed_word_identity()
    check_minimal_zero_sum()
    check_parity_tables()
    check_one_generator_suspension()
    check_fixed_signed_residue_rows()
    check_cumulant_grading_r3_r4()
    check_fourier_multiplier_defects()
    check_finite_section_path_count()
    check_bernoulli_pair_and_reader_grams()
    print("R688 crossed-product, cumulant, multiplier, and parity checks: PASS")


if __name__ == "__main__":
    main()

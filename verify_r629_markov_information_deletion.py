#!/usr/bin/env python3
"""Exact finite ledgers for R-629 (Fractions only).

The checker verifies:
  * U^{-n} E_{A_S} U^n = E_{A_{S-n}} with the report's orientation;
  * the conditional-expectation Dirichlet and classification identities;
  * random-site and independent-mask Walsh multipliers;
  * the locally vanishing, nonsummable rare-mask bound;
  * constants as the standard Bernoulli deletion core;
  * identity leave-one kernels for a redundant overlapping-pair generator;
  * identity leave-one kernels for a deterministic parity constraint;
  * commutation, and hence failure of escape, for stationary-density noise.

These are finite algebra checks. No numerical mixing approximation is used.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product


Vector = list[Fraction]
Matrix = list[list[Fraction]]
Point = tuple[int, ...]


def all_subsets(size: int):
    for count in range(size + 1):
        for subset in combinations(range(size), count):
            yield frozenset(subset)


def states(size: int) -> list[Point]:
    return list(product((-1, 1), repeat=size))


def identity(size: int) -> Matrix:
    return [
        [Fraction(int(i == j)) for j in range(size)]
        for i in range(size)
    ]


def transpose(matrix: Matrix) -> Matrix:
    return [list(row) for row in zip(*matrix)]


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return [
        [
            sum(
                (left[i][k] * right[k][j] for k in range(len(right))),
                Fraction(0),
            )
            for j in range(len(right[0]))
        ]
        for i in range(len(left))
    ]


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return [
        sum((entry * value for entry, value in zip(row, vector)), Fraction(0))
        for row in matrix
    ]


def add_weighted(terms: list[tuple[Fraction, Matrix]]) -> Matrix:
    rows = len(terms[0][1])
    cols = len(terms[0][1][0])
    return [
        [
            sum((weight * matrix[i][j] for weight, matrix in terms), Fraction(0))
            for j in range(cols)
        ]
        for i in range(rows)
    ]


def power(matrix: Matrix, exponent: int) -> Matrix:
    if exponent < 0:
        return power(transpose(matrix), -exponent)
    out = identity(len(matrix))
    step = matrix
    while exponent:
        if exponent % 2:
            out = matmul(out, step)
        step = matmul(step, step)
        exponent //= 2
    return out


def mean(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0)) / len(left)


def norm_sq(vector: Vector) -> Fraction:
    return inner(vector, vector)


def conditional_expectation(
    omega: list[Point], key
) -> Matrix:
    """Uniform conditional expectation onto the fibres of key."""

    fibres: dict[object, list[int]] = {}
    for index, point in enumerate(omega):
        fibres.setdefault(key(point), []).append(index)
    matrix: Matrix = []
    for point in omega:
        fibre = fibres[key(point)]
        row = [
            Fraction(int(index in fibre), len(fibre))
            for index in range(len(omega))
        ]
        matrix.append(row)
    return matrix


def coordinate_erasure(omega: list[Point], erased: frozenset[int]) -> Matrix:
    kept = tuple(index for index in range(len(omega[0])) if index not in erased)
    return conditional_expectation(
        omega, lambda point: tuple(point[index] for index in kept)
    )


def right_shift(point: Point) -> Point:
    """T(point)_k = point_(k-1), so P_k=T^k P_0 reads point_k."""

    return (point[-1],) + point[:-1]


def inverse_right_shift(point: Point) -> Point:
    return point[1:] + (point[0],)


def koopman_u(omega: list[Point]) -> Matrix:
    """U f=f o T^{-1}."""

    location = {point: index for index, point in enumerate(omega)}
    matrix: Matrix = []
    for point in omega:
        target = location[inverse_right_shift(point)]
        matrix.append(
            [Fraction(int(index == target)) for index in range(len(omega))]
        )
    return matrix


def assert_bistochastic(matrix: Matrix) -> None:
    one = Fraction(1)
    assert all(sum(row, Fraction(0)) == one for row in matrix)
    assert all(
        sum((matrix[i][j] for i in range(len(matrix))), Fraction(0)) == one
        for j in range(len(matrix[0]))
    )
    assert all(entry >= 0 for row in matrix for entry in row)


def walsh(omega: list[Point], subset: frozenset[int]) -> Vector:
    return [
        Fraction(
            product_value(point[index] for index in subset)
        )
        for point in omega
    ]


def product_value(values) -> int:
    out = 1
    for value in values:
        out *= value
    return out


def scale(vector: Vector, scalar: Fraction) -> Vector:
    return [scalar * value for value in vector]


def check_orientation() -> None:
    width = 4
    omega = states(width)
    u = koopman_u(omega)
    erased = frozenset((0, 2))
    kernel = coordinate_erasure(omega, erased)
    for n in range(-5, 6):
        conjugate = matmul(power(u, -n), matmul(kernel, power(u, n)))
        shifted = frozenset((index - n) % width for index in erased)
        expected = coordinate_erasure(omega, shifted)
        assert conjugate == expected


def check_energy_and_classification() -> None:
    omega = states(4)
    kernel = coordinate_erasure(omega, frozenset((1, 3)))
    f = [
        Fraction(3 * point[0] - 2 * point[1] + point[2] * point[3], 5)
        for point in omega
    ]
    kf = matvec(kernel, f)
    residual = [x - y for x, y in zip(f, kf)]
    projection_energy = norm_sq(residual)
    dirichlet = inner(residual, f)
    coupling_energy = sum(
        (
            kernel[i][j] * (f[j] - f[i]) ** 2
            for i in range(len(omega))
            for j in range(len(omega))
        ),
        Fraction(0),
    ) / (2 * len(omega))
    assert projection_energy == dirichlet == coupling_energy

    event = [
        int(point[0] * point[1] * point[2] == 1 or point[3] == 1)
        for point in omega
    ]
    indicator = [Fraction(value) for value in event]
    conditional = matvec(kernel, indicator)
    e_value = norm_sq([x - y for x, y in zip(indicator, conditional)])

    # The exact best fibrewise classifier error.
    fibres: dict[tuple[int, int], list[int]] = {}
    for index, point in enumerate(omega):
        key = (point[0], point[2])
        fibres.setdefault(key, []).append(index)
    mistakes = 0
    for fibre in fibres.values():
        positives = sum(event[index] for index in fibre)
        mistakes += min(positives, len(fibre) - positives)
    d_value = Fraction(mistakes, len(omega))
    assert e_value <= d_value <= 2 * e_value


def check_single_site_walsh() -> None:
    width = 4
    omega = states(width)
    weights = [Fraction(value, 10) for value in (1, 2, 3, 4)]
    kernels = [
        coordinate_erasure(omega, frozenset((index,)))
        for index in range(width)
    ]
    kernel = add_weighted(list(zip(weights, kernels)))
    assert_bistochastic(kernel)

    # All 2^width Walsh characters form a basis. Only the empty one is fixed.
    for subset in all_subsets(width):
        character = walsh(omega, subset)
        eigenvalue = 1 - sum((weights[index] for index in subset), Fraction(0))
        assert matvec(kernel, character) == scale(character, eigenvalue)
        assert (eigenvalue == 1) == (len(subset) == 0)

    # Check the shifted multiplier with the exact conjugation orientation.
    u = koopman_u(omega)
    for n in range(-4, 5):
        conjugate = matmul(power(u, -n), matmul(kernel, power(u, n)))
        for subset in all_subsets(width):
            character = walsh(omega, subset)
            eigenvalue = 1 - sum(
                (weights[(index + n) % width] for index in subset), Fraction(0)
            )
            assert matvec(conjugate, character) == scale(character, eigenvalue)


def mask_weight(mask: frozenset[int], probabilities: list[Fraction]) -> Fraction:
    out = Fraction(1)
    for index, probability in enumerate(probabilities):
        out *= probability if index in mask else 1 - probability
    return out


def check_independent_mask_walsh() -> None:
    width = 4
    omega = states(width)
    probabilities = [
        Fraction(1, 2),
        Fraction(1, 3),
        Fraction(1, 4),
        Fraction(1, 5),
    ]
    terms = []
    for mask in all_subsets(width):
        terms.append(
            (
                mask_weight(mask, probabilities),
                coordinate_erasure(omega, mask),
            )
        )
    kernel = add_weighted(terms)
    assert_bistochastic(kernel)

    for subset in all_subsets(width):
        character = walsh(omega, subset)
        eigenvalue = product_value(
            1 - probabilities[index] for index in subset
        )
        assert matvec(kernel, character) == scale(character, eigenvalue)
        assert (eigenvalue == 1) == (len(subset) == 0)


def check_rare_mask_bound() -> None:
    """Exact nonsummable model a_j=1/(j+2): local loss tends to zero."""

    finite_support = (0, 2, 5)
    previous_loss = None
    for n in range(1, 101):
        probabilities = [Fraction(1, n + index + 2) for index in finite_support]
        multiplier = product_value(1 - value for value in probabilities)
        loss = 1 - multiplier
        union_bound = sum(probabilities, Fraction(0))
        coarse_bound = Fraction(len(finite_support), n + 2)
        assert 0 < loss <= union_bound <= coarse_bound
        if previous_loss is not None:
            assert loss < previous_loss
        previous_loss = loss

    # Harmonic deletion probabilities are nonsummable, verified by a strict
    # lower bound on dyadic blocks rather than floating-point approximation.
    for power_index in range(1, 9):
        start = 2**power_index
        block = sum(
            (Fraction(1, j + 2) for j in range(start, 2 * start)),
            Fraction(0),
        )
        assert block >= Fraction(start, 2 * start + 1)
        assert block > Fraction(1, 3)


def overlapping_pair_key(point: Point, omitted: int):
    width = len(point)
    return tuple(
        (point[index], point[(index + 1) % width])
        for index in range(width)
        if index != omitted
    )


def check_redundant_generator() -> None:
    width = 4
    omega = states(width)
    ident = identity(len(omega))
    for omitted in range(width):
        redundant = conditional_expectation(
            omega,
            lambda point, omitted=omitted: overlapping_pair_key(point, omitted),
        )
        assert redundant == ident
        ordinary = coordinate_erasure(omega, frozenset((omitted,)))
        assert ordinary != ident


def check_parity_constraint() -> None:
    """Finite deterministic constraint: every one-site heat bath is identity."""

    width = 5
    omega = [
        point for point in states(width)
        if product_value(point) == 1
    ]
    ident = identity(len(omega))
    for omitted in range(width):
        kernel = coordinate_erasure(omega, frozenset((omitted,)))
        assert kernel == ident

    # Two erased signs retain one parity degree of freedom.
    assert coordinate_erasure(omega, frozenset((0, 1))) != ident


def check_stationary_density_commutes() -> None:
    width = 4
    omega = states(width)
    probability = Fraction(1, 3)
    probabilities = [probability] * width
    terms = [
        (
            mask_weight(mask, probabilities),
            coordinate_erasure(omega, mask),
        )
        for mask in all_subsets(width)
    ]
    kernel = add_weighted(terms)
    u = koopman_u(omega)
    assert matmul(kernel, u) == matmul(u, kernel)
    assert kernel != identity(len(omega))


def run() -> None:
    check_orientation()
    check_energy_and_classification()
    check_single_site_walsh()
    check_independent_mask_walsh()
    check_rare_mask_bound()
    check_redundant_generator()
    check_parity_constraint()
    check_stationary_density_commutes()
    print("R-629 exact Markov information-deletion checks passed")


if __name__ == "__main__":
    run()

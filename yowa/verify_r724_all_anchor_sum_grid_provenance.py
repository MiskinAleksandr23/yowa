#!/usr/bin/env python3
"""Exact checks for R-724 all-anchor sum-grid Gram provenance."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path


Vector = tuple[Fraction, ...]


def dot(x: Vector, y: Vector) -> Fraction:
    assert len(x) == len(y)
    return sum((a * b for a, b in zip(x, y)), Fraction())


def add(x: Vector, y: Vector) -> Vector:
    assert len(x) == len(y)
    return tuple(a + b for a, b in zip(x, y))


def scale(a: Fraction, x: Vector) -> Vector:
    return tuple(a * b for b in x)


def gram(vectors: tuple[Vector, ...]) -> tuple[tuple[Fraction, ...], ...]:
    return tuple(tuple(dot(x, y) for y in vectors) for x in vectors)


def role_support_ledger() -> None:
    cells = tuple(product(range(3), repeat=2))
    assert len(cells) == 9
    for a, b in cells:
        row = {(a, j) for j in range(3)}
        column = {(i, b) for i in range(3)}
        crossing = row.symmetric_difference(column)
        expected = (
            {(a, j) for j in range(3) if j != b}
            | {(i, b) for i in range(3) if i != a}
        )
        assert crossing == expected
        assert len(crossing) == 4

        # After translating the center, the column is the outer a-rooted
        # arm and the row is the inner b-rooted arm.
        rooted = {
            *(('outer', i, a) for i in range(3) if i != a),
            *(('inner', j, b) for j in range(3) if j != b),
        }
        assert len(rooted) == 4
        assert sum(label[0] == 'outer' for label in rooted) == 2
        assert sum(label[0] == 'inner' for label in rooted) == 2


def check_decomposition(rho: Fraction, residuals: tuple[Vector, ...]) -> None:
    dimension = len(residuals[0])
    g = (Fraction(1),) + (Fraction(0),) * (dimension - 1)
    assert dot(g, g) == 1
    assert all(dot(g, v) == 0 for v in residuals)

    responses = tuple(add(scale(rho, g), v) for v in residuals)
    assert all(dot(g, h) == rho for h in responses)
    matrix = gram(responses)
    residual_gram = gram(residuals)

    for i, j in product(range(3), repeat=2):
        assert matrix[i][j] == rho * rho + residual_gram[i][j]
        assert matrix[i][j] == matrix[j][i]
    for coefficients in product(range(-2, 3), repeat=3):
        quadratic = sum(
            Fraction(coefficients[i])
            * residual_gram[i][j]
            * Fraction(coefficients[j])
            for i, j in product(range(3), repeat=2)
        )
        combined = tuple(
            sum(
                Fraction(coefficients[i]) * residuals[i][k]
                for i in range(3)
            )
            for k in range(dimension)
        )
        assert quadratic == dot(combined, combined)
        assert quadratic >= 0


def gram_and_equality_ledger() -> None:
    zero = Fraction(0)
    e1 = (zero, Fraction(1), zero, zero)
    e2 = (zero, zero, Fraction(1), zero)
    e3 = (zero, zero, zero, Fraction(1))
    residuals = (e1, e2, e3)
    check_decomposition(Fraction(2, 5), residuals)
    check_decomposition(Fraction(-2, 5), residuals)

    # One diagonal equality v_0=0 forces row and column 0 to the baseline.
    baseline_rho = Fraction(-3, 7)
    residuals_one_pure = ((zero,) * 4, e2, add(e2, e3))
    check_decomposition(baseline_rho, residuals_one_pure)
    responses = tuple(
        add((baseline_rho, zero, zero, zero), v)
        for v in residuals_one_pure
    )
    matrix = gram(responses)
    baseline = baseline_rho * baseline_rho
    assert matrix[0][0] == baseline
    assert all(matrix[0][j] == baseline for j in range(3))
    assert all(matrix[i][0] == baseline for i in range(3))
    assert matrix[1][1] > baseline

    # All nine baseline values are equivalent to all residuals vanishing.
    pure = ((zero,) * 4,) * 3
    check_decomposition(Fraction(3, 5), pure)
    pure_responses = ((Fraction(3, 5), zero, zero, zero),) * 3
    pure_matrix = gram(pure_responses)
    assert all(x == Fraction(9, 25) for row in pure_matrix for x in row)

    # An off-diagonal equality alone is only residual orthogonality.
    orthogonal = (e1, e2, e3)
    matrix = gram(tuple(add((Fraction(1, 4), zero, zero, zero), v) for v in orthogonal))
    assert matrix[0][1] == Fraction(1, 16)
    assert matrix[0][0] > Fraction(1, 16)


def shared_edge_pattern() -> None:
    rho = Fraction(3, 5)
    residual_size = Fraction(4, 5)
    zero = Fraction(0)
    g = (Fraction(1), zero, zero, zero)
    residuals = (
        (zero, residual_size, zero, zero),
        (zero, zero, residual_size, zero),
        (zero, zero, zero, residual_size),
    )
    responses = tuple(add(scale(rho, g), v) for v in residuals)
    matrix = gram(responses)
    for i, j in product(range(3), repeat=2):
        assert matrix[i][j] == (Fraction(1) if i == j else rho * rho)


def conditional_star_model() -> None:
    # Uniform latent state on the three-bit cube.  The four Walsh signs
    # g,e_0,e_1,e_2 are orthonormal.  Conditional arm-product signs with
    # means h_i are independent given the full latent state.
    states = tuple(product((-1, 1), repeat=3))
    weight = Fraction(1, len(states))
    rho = Fraction(1, 4)
    tau = Fraction(1, 4)

    def g(x: tuple[int, int, int]) -> int:
        return x[0]

    def e(i: int, x: tuple[int, int, int]) -> int:
        return (x[1], x[2], x[1] * x[2])[i]

    h = tuple(
        tuple(rho * g(x) + tau * e(i, x) for x in states)
        for i in range(3)
    )
    assert all(abs(value) <= 1 for row in h for value in row)
    assert all(
        sum((weight * g(x) * h[i][k] for k, x in enumerate(states)), Fraction())
        == rho
        for i in range(3)
    )

    matrix = tuple(
        tuple(
            sum((weight * h[i][k] * h[j][k] for k in range(len(states))), Fraction())
            for j in range(3)
        )
        for i in range(3)
    )
    for i, j in product(range(3), repeat=2):
        expected = rho * rho + (tau * tau if i == j else 0)
        assert matrix[i][j] == expected

    # Explicitly enumerate two conditionally independent arm-product signs.
    # The complete line parities are g(x) times those arm signs.
    for i, j in product(range(3), repeat=2):
        total = Fraction()
        first_line = Fraction()
        second_line = Fraction()
        via_star = Fraction()
        for k, x in enumerate(states):
            for arm_i, arm_j in product((-1, 1), repeat=2):
                probability = (
                    weight
                    * (1 + arm_i * h[i][k])
                    * (1 + arm_j * h[j][k])
                    / 4
                )
                assert probability >= 0
                line_i = g(x) * arm_i
                line_j = g(x) * arm_j
                total += probability
                first_line += probability * line_i
                second_line += probability * line_j
                via_star += probability * line_i * line_j
        assert total == 1
        assert first_line == rho
        assert second_line == rho
        assert via_star == matrix[i][j]


def scope_markers() -> None:
    primary = Path(__file__).with_name(
        "all_anchor_sum_grid_provenance_r724.md"
    ).read_text()
    required = (
        "take `n` to infinity with `m` fixed",
        "Only after (2.2) has been evaluated",
        "No two weak limits were exchanged",
        "same nested subsequence",
        "one pair `(m_N,n_N)`",
        "kappa_x^[a](dy_column) kappa_x^[b](dy_row)",
        "M-rho^2 J>=0",
        "one diagonal equality forces",
        "all nine M_(ab)=rho^2",
        "rho` is allowed to have either sign",
        "complex phase observables",
        "need not be Hermitian or positive",
        "does not solve the B0/full",
        "not a proof of response purity",
    )
    for marker in required:
        assert marker in primary, marker


def main() -> None:
    role_support_ledger()
    gram_and_equality_ledger()
    shared_edge_pattern()
    conditional_star_model()
    scope_markers()
    print("R-724 all-anchor sum-grid provenance checks: PASS")
    print("all 9 crossings: one inner-then-outer chronology, mixed Gram matrix")
    print("M-rho^2 J PSD; all-nine rho^2 iff all three responses are pure")


if __name__ == "__main__":
    main()

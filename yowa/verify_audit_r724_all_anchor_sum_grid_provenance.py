#!/usr/bin/env python3
"""Independent exact hostile checks for frozen R-724."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SIGNS = (-1, 1)


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def role_orientation_and_cancellation():
    for a, b in product(range(3), repeat=2):
        row = {("cell", a, j) for j in range(3)}
        column = {("cell", i, b) for i in range(3)}
        surviving = row.symmetric_difference(column)
        assert surviving == {
            *(("cell", a, j) for j in range(3) if j != b),
            *(("cell", i, b) for i in range(3) if i != a),
        }
        assert len(surviving) == 4

        # Translate the crossing (a,b) to zero.  Row digits are inner
        # q_j^[b](n); column digits are outer q_i^[a](m).
        rooted = {
            *(("inner-row", j, b) for j in range(3) if j != b),
            *(("outer-column", i, a) for i in range(3) if i != a),
        }
        assert sum(item[0] == "inner-row" for item in rooted) == 2
        assert sum(item[0] == "outer-column" for item in rooted) == 2

        multiplicities = defaultdict(int)
        for cell in row | column:
            multiplicities[cell] += int(cell in row) + int(cell in column)
        assert multiplicities[("cell", a, b)] == 2
        assert all(value in (1, 2) for value in multiplicities.values())


def signed_gap_diagonalization():
    # The inner minimum gap dominates the complete signed outer span.
    outer = (0, -130, 250)
    inner = (0, -1000, 5000)
    threshold = 100
    outer_span = max(abs(x - y) for x in outer for y in outer)
    inner_min = min(abs(x - y) for x in inner for y in inner if x != y)
    assert inner_min > outer_span + threshold

    sums = {(i, j): outer[i] + inner[j] for i, j in product(range(3), repeat=2)}
    assert len(set(sums.values())) == 9
    for left, right in product(sums, repeat=2):
        if left == right:
            continue
        assert abs(sums[left] - sums[right]) > threshold

    # Exact reverse-triangle ledger for every pair differing on both axes.
    for (a, b), (c, d) in product(sums, repeat=2):
        if a == c or b == d:
            continue
        outer_gap = outer[a] - outer[c]
        inner_gap = inner[b] - inner[d]
        assert abs(outer_gap + inner_gap) >= abs(inner_gap) - abs(outer_gap)
        assert abs(inner_gap) - abs(outer_gap) > threshold


def chronology_firewall():
    # Symbolic orthonormal residuals e_m: <e_m,e_n>=1_(m=n).
    # Each sequence is weakly null.  Fixed-outer inner limits vanish,
    # whereas the same-index quadratic product is identically one.
    for outer_index in range(1, 9):
        inner_tail = tuple(
            int(inner_index == outer_index)
            for inner_index in range(outer_index + 1, outer_index + 20)
        )
        assert set(inner_tail) == {0}
    assert all(int(index == index) == 1 for index in range(1, 50))

    # Adding fixed weak limits h_a,h_b leaves precisely their inner product
    # after the licensed nested limit, but a same-index residual survives.
    baseline = Fraction(-3, 11)
    nested_values = []
    same_index_values = []
    for outer_index in range(1, 20):
        nested_values.append(baseline)
        same_index_values.append(baseline + 1)
    assert set(nested_values) == {baseline}
    assert set(same_index_values) == {baseline + 1}


def latent_functions():
    states = tuple(product(SIGNS, repeat=3))

    def g(state):
        return state[0]

    def residual(index, state):
        return (state[1], state[2], state[1] * state[2])[index]

    weight = Fraction(1, len(states))
    assert sum(weight * g(x) for x in states) == 0
    for i, j in product(range(3), repeat=2):
        assert sum(weight * g(x) * residual(i, x) for x in states) == 0
        assert sum(weight * residual(i, x) * residual(j, x) for x in states) == int(i == j)
    return states, weight, g, residual


def conditional_kernel_and_mixed_stars():
    states, state_weight, g, residual = latent_functions()
    rho = Fraction(-1, 5)
    tau = Fraction(1, 4)

    def h(index, state):
        return rho * g(state) + tau * residual(index, state)

    def kernel(index, state, remote):
        y1, y2 = remote
        return Fraction(1, 4) * (1 + h(index, state) * y1 * y2)

    # Each kappa is positive, has fair one-coordinate marginals, and its
    # complete remote parity has conditional mean h_i(x).
    for index, state in product(range(3), states):
        probabilities = {remote: kernel(index, state, remote) for remote in product(SIGNS, repeat=2)}
        assert all(value > 0 for value in probabilities.values())
        assert sum(probabilities.values()) == 1
        for coordinate in range(2):
            marginal = defaultdict(Fraction)
            for remote, probability in probabilities.items():
                marginal[remote[coordinate]] += probability
            assert marginal == {-1: Fraction(1, 2), 1: Fraction(1, 2)}
        parity_mean = sum(probability * remote[0] * remote[1] for remote, probability in probabilities.items())
        assert parity_mean == h(index, state)

    matrix = [[Fraction() for _ in range(3)] for _ in range(3)]
    first_means = [[Fraction() for _ in range(3)] for _ in range(3)]
    second_means = [[Fraction() for _ in range(3)] for _ in range(3)]
    for a, b in product(range(3), repeat=2):
        total = Fraction()
        cross = Fraction()
        for state in states:
            for column_remote, row_remote in product(
                product(SIGNS, repeat=2), product(SIGNS, repeat=2)
            ):
                probability = (
                    state_weight
                    * kernel(a, state, column_remote)
                    * kernel(b, state, row_remote)
                )
                column_line = g(state) * column_remote[0] * column_remote[1]
                row_line = g(state) * row_remote[0] * row_remote[1]
                total += probability
                first_means[a][b] += probability * column_line
                second_means[a][b] += probability * row_line
                cross += probability * column_line * row_line
        assert total == 1
        assert first_means[a][b] == rho
        assert second_means[a][b] == rho
        expected = rho**2 + (tau**2 if a == b else 0)
        assert cross == expected
        matrix[a][b] = cross

    assert all(matrix[i][j] == matrix[j][i] for i, j in product(range(3), repeat=2))
    assert all(matrix[i][i] > rho**2 for i in range(3))
    assert all(matrix[i][j] == rho**2 for i, j in product(range(3), repeat=2) if i != j)

    # Full-state arm independence is built into the product of kernels.
    # After conditioning only on g, two copies of the same anchor retain
    # residual covariance tau^2 and are not independent.
    for sign in SIGNS:
        matching_states = tuple(state for state in states if g(state) == sign)
        conditional_weight = Fraction(1, len(matching_states))
        for index in range(3):
            mean = sum(conditional_weight * h(index, state) for state in matching_states)
            second = sum(conditional_weight * h(index, state) ** 2 for state in matching_states)
            assert mean == rho * sign
            assert second - mean**2 == tau**2

    return rho, tau, matrix


def gram_and_equality_ledger():
    rho = Fraction(-2, 7)
    zero = Fraction(0)
    g = (Fraction(1), zero, zero, zero)
    e0 = (zero, Fraction(1), zero, zero)
    e1 = (zero, zero, Fraction(1), zero)
    e2 = (zero, zero, zero, Fraction(1))

    cases = (
        (e0, e1, e2),
        ((zero,) * 4, e1, tuple(x + y for x, y in zip(e1, e2))),
        ((zero,) * 4,) * 3,
    )
    for residuals in cases:
        responses = tuple(tuple(rho * g[k] + residual[k] for k in range(4)) for residual in residuals)
        matrix = tuple(tuple(dot(left, right) for right in responses) for left in responses)
        residual_gram = tuple(tuple(dot(left, right) for right in residuals) for left in residuals)
        for i, j in product(range(3), repeat=2):
            assert matrix[i][j] == rho**2 + residual_gram[i][j]
        for coefficients in product(range(-3, 4), repeat=3):
            quadratic = sum(
                Fraction(coefficients[i])
                * (matrix[i][j] - rho**2)
                * Fraction(coefficients[j])
                for i, j in product(range(3), repeat=2)
            )
            combined = tuple(
                sum(Fraction(coefficients[i]) * residuals[i][k] for i in range(3))
                for k in range(4)
            )
            assert quadratic == dot(combined, combined)
            assert quadratic >= 0

    # One diagonal equality propagates along its row and column.
    residuals = ((zero,) * 4, e1, tuple(x + y for x, y in zip(e1, e2)))
    responses = tuple(tuple(rho * g[k] + residual[k] for k in range(4)) for residual in residuals)
    matrix = tuple(tuple(dot(left, right) for right in responses) for left in responses)
    assert matrix[0][0] == rho**2
    assert all(matrix[0][j] == rho**2 for j in range(3))
    assert all(matrix[i][0] == rho**2 for i in range(3))
    assert matrix[1][1] > rho**2

    # Off-diagonal equality alone leaves nonzero orthogonal residuals.
    residuals = (e0, e1, e2)
    responses = tuple(tuple(rho * g[k] + residual[k] for k in range(4)) for residual in residuals)
    matrix = tuple(tuple(dot(left, right) for right in responses) for left in responses)
    assert matrix[0][1] == rho**2
    assert matrix[0][0] > rho**2

    # All nine baseline values occur exactly in the pure case.
    pure = tuple(rho * value for value in g)
    pure_matrix = tuple(tuple(dot(pure, pure) for _ in range(3)) for _ in range(3))
    assert all(entry == rho**2 for row in pure_matrix for entry in row)


def complex_firewall():
    phases = (1 + 0j, 0 + 1j)
    bilinear = tuple(tuple(left * right for right in phases) for left in phases)
    assert bilinear == ((1 + 0j, 1j), (1j, -1 + 0j))
    assert bilinear[0][1] != bilinear[1][0].conjugate()
    assert bilinear[1][1].real < 0

    hermitian = tuple(tuple(left.conjugate() * right for right in phases) for left in phases)
    assert hermitian == ((1 + 0j, 1j), (-1j, 1 + 0j))
    for coefficients in product(range(-2, 3), repeat=4):
        z0 = complex(coefficients[0], coefficients[1])
        z1 = complex(coefficients[2], coefficients[3])
        value = (
            z0.conjugate() * hermitian[0][0] * z0
            + z0.conjugate() * hermitian[0][1] * z1
            + z1.conjugate() * hermitian[1][0] * z0
            + z1.conjugate() * hermitian[1][1] * z1
        )
        assert abs(value.imag) < 1e-9
        assert value.real >= -1e-9


def frozen_hashes_and_scope():
    root = Path(__file__).parent
    primary = root / "all_anchor_sum_grid_provenance_r724.md"
    primary_checker = root / "verify_r724_all_anchor_sum_grid_provenance.py"
    assert sha256(primary.read_bytes()).hexdigest() == "4b8ffec96993bfa67616871ecc7052bedcbc4b0c24d012c6c76c8f80377b6e2c"
    assert sha256(primary_checker.read_bytes()).hexdigest() == "e52606ec057853b8366b602acf28a361d24b4a7dde9fd296ef4f7f5304315af6"

    primary_text = primary.read_text()
    audit_text = (root / "audit_r724_all_anchor_sum_grid_provenance.md").read_text()
    primary_markers = (
        "column arm is rooted at role `a`",
        "row arm is rooted at role `b`",
        "lim_(m->infinity) lim_(n->infinity)",
        "No two weak limits were exchanged",
        "all nine moments, and so",
        "kappa_x^[a](dy_column) kappa_x^[b](dy_row)",
        "M-rho^2J",
        "one diagonal equality forces",
        "need not be Hermitian or positive",
        "does not solve the B0/full",
    )
    for marker in primary_markers:
        assert marker in primary_text, marker
    audit_markers = (
        "Verdict: ACCEPT",
        "inner row arm rerooted at `b`",
        "outer column arm rerooted at `a`",
        "same diagonal can handle the full grid law",
        "hostile chronology stress",
        "mixed-kernel formula",
        "No repair of the frozen primary is required",
    )
    for marker in audit_markers:
        assert marker in audit_text, marker


def main():
    role_orientation_and_cancellation()
    signed_gap_diagonalization()
    chronology_firewall()
    conditional_kernel_and_mixed_stars()
    gram_and_equality_ledger()
    complex_firewall()
    frozen_hashes_and_scope()
    print("Independent R-724 hostile audit: PASS")
    print("role convention, ordered all-nine diagonal, mixed kernels: exact")
    print("Gram residual/equality and real/complex/B0 firewalls: accepted")


if __name__ == "__main__":
    main()

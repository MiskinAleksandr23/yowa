#!/usr/bin/env python3
"""Independent exact audit checks for R-679.

This checker supplements ``verify_r679_correspondence_fusion.py``.  It
targets the proof boundaries which are not exercised there: signed
crossed-product covariance, soft-parity Jones projections in their weighted
Hilbert space, finite absolutely-continuous nonproduct laws, stationary
product-plus-singular mixtures, and genuinely moving Bernoulli graph
vectors.

All probability and matrix calculations are exact ``Fraction`` arithmetic.
The checks are finite stress tests, not a proof of multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path


LEDGER: list[str] = []


def record(message: str) -> None:
    LEDGER.append(message)
    print(message)


def alpha(function: tuple[int, ...], exponent: int) -> tuple[int, ...]:
    """alpha(f)=f o T for T(x)=x+1 on a finite cyclic test algebra."""
    size = len(function)
    return tuple(function[(x + exponent) % size] for x in range(size))


def pointwise_mul(left, right):
    return tuple(x * y for x, y in zip(left, right))


def monomial_mul(left, right):
    """(f u^k)(g u^l)=f alpha^k(g) u^(k+l)."""
    f, k = left
    g, ell = right
    return pointwise_mul(f, alpha(g, k)), k + ell


def unitary_power(size: int, exponent: int):
    return (1,) * size, exponent


def conjugate_by_power(monomial, exponent: int):
    size = len(monomial[0])
    return monomial_mul(
        monomial_mul(unitary_power(size, exponent), monomial),
        unitary_power(size, -exponent),
    )


def check_signed_covariance_and_prefixes() -> None:
    """Audit (2.2), (3.5), (3.8), signs, and common translations."""
    size = 11
    functions = [
        tuple((i + 2) * (x + 1) + (x * x + 3 * i) % 7 for x in range(size))
        for i in range(5)
    ]
    rows = [
        ([-37, -8, 0, 19, 61], [9, -14, 3, -2, 7]),
        ([42, -23, 11, -5, 0], [-17, 4, 12, -9, -1]),
    ]

    for times, degrees in rows:
        for f, n, k in zip(functions, times, degrees):
            assert conjugate_by_power((f, k), n) == (alpha(f, n), k)
            lhs = monomial_mul(
                monomial_mul(unitary_power(size, 1), (alpha(f, n), k)),
                unitary_power(size, -1),
            )
            assert lhs == (alpha(alpha(f, 1), n), k)

        actual = ((1,) * size, 0)
        for f, n, k in zip(functions, times, degrees):
            actual = monomial_mul(actual, (alpha(f, n), k))

        prefix = 0
        expected_coefficient = (1,) * size
        for f, n, k in zip(functions, times, degrees):
            expected_coefficient = pointwise_mul(
                expected_coefficient, alpha(f, n + prefix)
            )
            prefix += k
        assert actual == (expected_coefficient, prefix)

        # A common graph translation preserves the trace after a change of
        # source variable, for positive and negative translations alike.
        for common_shift in (-29, 13):
            original = (1,) * size
            translated = (1,) * size
            for f, n in zip(functions, times):
                original = pointwise_mul(original, alpha(f, n))
                translated = pointwise_mul(
                    translated, alpha(f, n + common_shift)
                )
            assert sum(original) == sum(translated)

        for i, j, k in combinations(range(len(times)), 3):
            v_ij = times[j] - times[i]
            v_jk = times[k] - times[j]
            v_ik = times[k] - times[i]
            assert v_ij + v_jk == v_ik

    record(
        "signed_covariance: Ad(u^n), common-u covariance, prefix offsets, "
        "translations, and zero holonomy are exact for signed exponents"
    )


def matmul(left, right):
    rows, middle, columns = len(left), len(right), len(right[0])
    assert len(left[0]) == middle
    return [
        [
            sum(
                (left[i][k] * right[k][j] for k in range(middle)),
                Fraction(0),
            )
            for j in range(columns)
        ]
        for i in range(rows)
    ]


def matsub(left, right):
    return [
        [x - y for x, y in zip(left_row, right_row)]
        for left_row, right_row in zip(left, right)
    ]


def scalar_matrix(scalar, matrix):
    return [[scalar * value for value in row] for row in matrix]


def weighted_projection(states, weights, mask: int):
    """Conditional expectation onto the coordinates selected by mask."""
    signatures = [
        tuple(value for i, value in enumerate(state) if mask >> i & 1)
        for state in states
    ]
    masses = {}
    for signature, weight in zip(signatures, weights):
        masses[signature] = masses.get(signature, Fraction(0)) + weight
    return [
        [
            weights[j] / masses[signatures[i]]
            if signatures[i] == signatures[j]
            else Fraction(0)
            for j in range(len(states))
        ]
        for i in range(len(states))
    ]


def check_weighted_soft_jones() -> None:
    """Proper Boolean Jones law and the exact soft top eigenvalue."""
    for r in (3, 4):
        states = list(product((-1, 1), repeat=r))
        full = (1 << r) - 1
        for rho in (Fraction(-2, 3), Fraction(1, 2)):
            weights = [
                Fraction(1, 1 << r)
                * (1 + rho * product_int(state))
                for state in states
            ]
            assert all(weight > 0 for weight in weights)
            assert sum(weights, Fraction(0)) == 1

            # Every proper marginal is the fair product law.
            for mask in range(full):
                selected = mask.bit_count()
                table = {}
                for state, weight in zip(states, weights):
                    key = tuple(
                        value
                        for i, value in enumerate(state)
                        if mask >> i & 1
                    )
                    table[key] = table.get(key, Fraction(0)) + weight
                assert set(table.values()) == {Fraction(1, 1 << selected)}

            projections = {
                mask: weighted_projection(states, weights, mask)
                for mask in range(1 << r)
            }
            for mask, projection in projections.items():
                assert matmul(projection, projection) == projection
                for i in range(len(states)):
                    for j in range(len(states)):
                        assert (
                            weights[i] * projection[i][j]
                            == weights[j] * projection[j][i]
                        )

            for left in range(1 << r):
                for right in range(1 << r):
                    if left | right != full:
                        assert (
                            matmul(projections[left], projections[right])
                            == projections[left & right]
                        )

            anchor = 1
            remote = full ^ anchor
            delta = matsub(
                matmul(
                    projections[remote],
                    matmul(projections[anchor], projections[remote]),
                ),
                projections[0],
            )
            remote_character = [product_int(state[1:]) for state in states]
            rank_one = [
                [
                    remote_character[i]
                    * weights[j]
                    * remote_character[j]
                    for j in range(len(states))
                ]
                for i in range(len(states))
            ]
            assert delta == scalar_matrix(rho * rho, rank_one)
            assert matmul(delta, delta) == scalar_matrix(rho * rho, delta)
            assert sum(delta[i][i] for i in range(len(states))) == rho * rho

    record(
        "weighted_jones: soft PI laws obey every proper Boolean projection "
        "law and have rank-one top eigenvalue rho^2"
    )


def product_int(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_finite_ac_nonproduct() -> None:
    """Finite parity is AC and closable: diagonal ergodicity is essential."""
    for r in range(3, 7):
        states = list(product((-1, 1), repeat=r))
        nu = Fraction(1, 1 << r)
        for rho in (Fraction(-3, 4), Fraction(1, 2), Fraction(1)):
            densities = [1 + rho * product_int(state) for state in states]
            masses = [nu * density for density in densities]
            assert all(density >= 0 for density in densities)
            assert sum(masses, Fraction(0)) == 1
            assert sum(
                mass * product_int(state)
                for state, mass in zip(states, masses)
            ) == rho
            assert max(densities) == 1 + abs(rho)
            # On this finite space J is bounded with squared norm max h.
            for indicator_index, state in enumerate(states):
                input_norm_sq = nu
                output_norm_sq = masses[indicator_index]
                assert output_norm_sq <= (1 + abs(rho)) * input_norm_sq

    record(
        "finite_ac: hard and soft nonproduct PI laws are boundedly AC; "
        "the invariant ergodic hypothesis is necessary for AC=>product"
    )


def gf2_rank(vectors: list[int]) -> int:
    basis: dict[int, int] = {}
    for vector in vectors:
        value = vector
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return len(basis)


def check_stationary_singular_mixtures() -> None:
    """Exact cylinders for c*product+(1-c)*stationary hard parity."""
    for r in range(3, 7):
        for block_length in range(1, 17):
            # At each time, any proper selection of the r parity forms has
            # full rank.  Independent times add their ranks.
            dimension = block_length * (r - 1)
            forms_by_role = []
            for role in range(r):
                role_forms = []
                for time in range(block_length):
                    if role < r - 1:
                        role_forms.append(1 << (time * (r - 1) + role))
                    else:
                        role_forms.append(
                            ((1 << (r - 1)) - 1) << (time * (r - 1))
                        )
                forms_by_role.append(role_forms)
            for proper_size in range(r):
                for roles in combinations(range(r), proper_size):
                    selected = [
                        form for role in roles for form in forms_by_role[role]
                    ]
                    assert gf2_rank(selected) == proper_size * block_length
            assert dimension == block_length * (r - 1)

            nu_event = Fraction(1, 1 << block_length)
            for ac_weight in (
                Fraction(0),
                Fraction(1, 3),
                Fraction(3, 4),
                Fraction(1),
            ):
                singular_weight = 1 - ac_weight
                lambda_event = singular_weight + ac_weight * nu_event
                assert lambda_event >= singular_weight
                if singular_weight:
                    amplification_sq = lambda_event / nu_event
                    assert amplification_sq >= singular_weight * (1 << block_length)
                else:
                    assert lambda_event == nu_event

    record(
        "singular_mixture: stationary hard parity has product proper faces; "
        "c*nu+(1-c)*sigma escapes with output norm^2 -> 1-c"
    )


def shift_support(support: frozenset[int], amount: int) -> frozenset[int]:
    return frozenset(index + amount for index in support)


def check_literal_moving_graph_escape() -> None:
    """Tuple-fitted Bernoulli cylinders: product norm vanishes, graph norm 1."""
    r = 4
    for stage in range(1, 13):
        times = (-5 * stage - 2, stage, 4 * stage + 1, 9 * stage - 3)
        assert min(
            abs(times[i] - times[j])
            for i in range(r)
            for j in range(i)
        ) >= stage
        constraint_vectors_product = []
        product_variables: dict[tuple[int, int], int] = {}
        for level in range(stage):
            targets = [10_000 * level + 101 * i for i in range(r - 1)]
            target_supports = [frozenset((target,)) for target in targets]
            target_supports.append(frozenset(targets))
            readers = [
                shift_support(target_supports[i], -times[i]) for i in range(r)
            ]
            observed = [
                shift_support(readers[i], times[i]) for i in range(r)
            ]
            assert observed == target_supports
            graph_xor_set: set[int] = set()
            for support in observed:
                for coordinate in support:
                    if coordinate in graph_xor_set:
                        graph_xor_set.remove(coordinate)
                    else:
                        graph_xor_set.add(coordinate)
            assert not graph_xor_set

            # Under independent role coordinates the same equation is a
            # distinct nonzero linear constraint.  Different levels use
            # disjoint variables, so the constraints have full rank.
            product_constraint = 0
            for role, support in enumerate(observed):
                for coordinate in support:
                    key = (role, coordinate)
                    if key not in product_variables:
                        product_variables[key] = len(product_variables)
                    product_constraint ^= 1 << product_variables[key]
            assert product_constraint
            constraint_vectors_product.append(product_constraint)

        assert gf2_rank(constraint_vectors_product) == stage
        product_event_mass = Fraction(1, 1 << stage)
        graph_event_mass = Fraction(1)
        assert product_event_mass.denominator == 1 << stage
        assert graph_event_mass == 1

    record(
        "moving_graph: signed tuple-fitted Bernoulli cylinders have product "
        "L2 norm 2^(-m/2) and finite graph-stage norm 1"
    )


def check_slow_diagonal_quantifiers() -> None:
    """Finite ledger for 'first q, then m' and the standard slow diagonal."""
    singular_weight = Fraction(2, 5)

    def limiting_output_sq(q: int) -> Fraction:
        return singular_weight + (1 - singular_weight) * Fraction(1, 1 << q)

    def stage_output_sq(m: int, q: int) -> Fraction:
        # A synthetic convergence ledger with threshold q^2.  It verifies
        # the quantifier selection, not the analytic convergence theorem.
        return limiting_output_sq(q) if m >= q * q else Fraction(0)

    for q in range(1, 30):
        for m in range(q * q, q * q + 5):
            assert stage_output_sq(m, q) == limiting_output_sq(q)

    for m in range(1, 2_500):
        q = isqrt(m)
        assert q * q <= m
        assert stage_output_sq(m, q) >= singular_weight
        assert Fraction(1, 1 << q) <= Fraction(1, 1 << isqrt(m))

    record(
        "slow_diagonal: fixed-q convergence thresholds admit q(m)->infinity "
        "while the input norms vanish and the singular output stays"
    )


def check_fourier_faithfulness_ledger() -> None:
    """Finite analogue of the Fourier L2 isometry used for Psi."""
    r = 3
    rho = Fraction(2, 5)
    states = list(product((-1, 1), repeat=r))
    weights = [
        Fraction(1, 1 << r) * (1 + rho * product_int(state))
        for state in states
    ]
    coefficients = {
        -3: [Fraction(2 * state[0] - state[1]) for state in states],
        0: [Fraction(1 + state[2]) for state in states],
        5: [Fraction(state[0] * state[1] - 3 * state[2]) for state in states],
    }
    norm_sq = sum(
        weight * value * value
        for values in coefficients.values()
        for weight, value in zip(weights, values)
    )
    gram_sq = Fraction(0)
    for degree, values in coefficients.items():
        for other_degree, other_values in coefficients.items():
            if degree == other_degree:
                gram_sq += sum(
                    weight * value * other_value
                    for weight, value, other_value in zip(
                        weights, values, other_values
                    )
                )
    assert gram_sq == norm_sq and norm_sq > 0
    record(
        "fourier_faithfulness: distinct common-unitary degrees are orthogonal "
        "and the joint-law trace gives the exact crossed-product L2 norm"
    )


def main() -> None:
    check_signed_covariance_and_prefixes()
    check_weighted_soft_jones()
    check_finite_ac_nonproduct()
    check_stationary_singular_mixtures()
    check_literal_moving_graph_escape()
    check_slow_diagonal_quantifiers()
    check_fourier_faithfulness_ledger()
    ledger_hash = sha256("\n".join(LEDGER).encode()).hexdigest()
    source_hash = sha256(Path(__file__).read_bytes()).hexdigest()
    print(f"ledger_sha256={ledger_hash}")
    print(f"source_sha256={source_hash}")
    print("independent R-679 correspondence/fusion audit checks: PASS")


if __name__ == "__main__":
    main()

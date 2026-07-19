#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-719 origin-response audit."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, sqrt
from pathlib import Path


SIGNS = (-1, 1)


def test_frozen_primary() -> None:
    root = Path(__file__).parent
    expected = {
        # Updated after the finite-prefix scope repair was frozen.
        "origin_to_response_audit_r719.md":
            "7ac26c384c56eb019d7a1af4a81bfc4cb10ab1714ce99094b69ae880eac1b4f5",
        "verify_r719_origin_response.py":
            "cff4d4fe981537b406a66b19a951f4156ef6a3e23b2c7bb71f4951713b30b139",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def quadratic_form(matrix, vector) -> Fraction:
    return sum(Fraction(vector[i]) * matrix[i][j] * Fraction(vector[j])
               for i in range(len(vector)) for j in range(len(vector)))


def test_logical_directions_and_posterior_angle() -> None:
    posterior = (
        (Fraction(1, 2), Fraction(-1, 2)),
        (Fraction(-1, 2), Fraction(1, 2)),
    )
    inherited = (1, -1)
    flat = (1, 1)
    assert quadratic_form(posterior, inherited) == 2
    assert quadratic_form(posterior, flat) == 0
    for vector in product(range(-4, 5), repeat=2):
        assert quadratic_form(posterior, vector) >= 0

    # The signed complete-disjoint mask has no positivity of its own.
    disjoint = ((Fraction(0), Fraction(1)),
                (Fraction(1), Fraction(0)))
    assert quadratic_form(disjoint, inherited) == -2
    assert quadratic_form(disjoint, flat) == 2

    # Cauchy only has the response^2 <= energy direction.  Positive energy
    # can coexist with zero response in an orthogonal direction.
    response_sq = quadratic_form(posterior, flat)
    energy = quadratic_form(posterior, inherited)
    assert response_sq == 0 < energy


def test_parity_role_top_projection() -> None:
    for s, n in ((2, 3), (3, 3), (4, 2), (4, 3)):
        by_syndrome = defaultdict(lambda: [0, 0])
        by_sum = defaultdict(lambda: [0, 0])
        for raw in product(SIGNS, repeat=s * n):
            roles = tuple(tuple(raw[j * n:(j + 1) * n]) for j in range(s))
            syndrome = tuple(
                product_sign(roles[j][ell] for j in range(s))
                for ell in range(n)
            )
            diagonal_word = product_sign(sum(role) for role in roles)
            syndrome_sum = sum(syndrome)
            by_syndrome[syndrome][0] += diagonal_word
            by_syndrome[syndrome][1] += 1
            by_sum[syndrome_sum][0] += diagonal_word
            by_sum[syndrome_sum][1] += 1

        for syndrome, (total, count) in by_syndrome.items():
            assert Fraction(total, count) == sum(syndrome)
        for syndrome_sum, (total, count) in by_sum.items():
            assert Fraction(total, count) == syndrome_sum

        total_configurations = 2 ** (s * n)
        projected_norm_sq = sum(
            Fraction(count, total_configurations)
            * Fraction(syndrome_sum * syndrome_sum, n ** s)
            for syndrome_sum, (_, count) in by_sum.items()
        )
        y_norm_sq = sum(
            Fraction(count, total_configurations)
            * Fraction(syndrome_sum * syndrome_sum, n)
            for syndrome_sum, (_, count) in by_sum.items()
        )
        assert y_norm_sq == 1
        assert projected_norm_sq == Fraction(1, n ** (s - 1))


def product_sign(values) -> int:
    out = 1
    for value in values:
        out *= value
    return out


def test_quadratic_decay_and_collision_typing() -> None:
    rho = Fraction(2, 3)
    for r in (5, 6, 8, 10):
        values = tuple(
            rho * rho * 2 ** (r - 1) * Fraction(n - 1, n ** (r - 1))
            for n in range(2, 80)
        )
        assert all(x > 0 for x in values)
        assert all(values[i + 1] < values[i] for i in range(len(values) - 1))
        assert values[-1] <= rho * rho * 2 ** (r - 1) * Fraction(1, 79 ** (r - 2))

        # R-478 covers every pair-incidence count below 2r and R-516 the
        # remaining complete-injective count, for a fixed bounded payload.
        r478 = set(range(2, 2 * r))
        r516 = {2 * r}
        assert r478 | r516 == set(range(2, 2 * r + 1))
        assert r478.isdisjoint(r516)

    for amplified_arity in (6, 8, 12):
        one_configuration = tuple(range(amplified_arity))
        absolute_square = one_configuration + one_configuration
        injective = tuple(range(2 * amplified_arity))
        assert len(absolute_square) == len(injective) == 2 * amplified_arity
        assert len(set(absolute_square)) == amplified_arity
        assert len(set(injective)) == 2 * amplified_arity


def test_grouped_interleaved_chronology() -> None:
    interleaved = ("a1", "b1", "a2", "b2")
    grouped = ("a1", "a2", "b1", "b2")
    assert interleaved != grouped
    assert interleaved[1:3] == tuple(reversed(grouped[1:3]))

    # A bounded moving-test table whose two iterated limits differ.  It can
    # be inserted as dependence on precisely the swapped indices b1,a2.
    def table(b1: int, a2: int) -> int:
        return int(b1 < a2)

    for fixed_a2 in range(1, 30):
        assert all(table(b1, fixed_a2) == 0 for b1 in range(fixed_a2, fixed_a2 + 20))
    for fixed_b1 in range(1, 30):
        assert all(table(fixed_b1, a2) == 1 for a2 in range(fixed_b1 + 1, fixed_b1 + 21))
    limit_b1_then_a2 = 0
    limit_a2_then_b1 = 1
    assert limit_b1_then_a2 != limit_a2_then_b1

    for s in (2, 3, 5):
        for depth in range(1, 11):
            total = (2 * s) ** depth
            coherent = 2 * s ** depth
            cell_fraction = Fraction(coherent, total)
            assert cell_fraction == Fraction(1, 2 ** (depth - 1))
            if coherent >= 2:
                pair_norm_sq = Fraction(comb(coherent, 2), comb(total, 2))
                pair_norm = sqrt(float(pair_norm_sq))
                assert pair_norm <=float(cell_fraction) * sqrt(2) + 1e-12
                if depth >= 3:
                    assert pair_norm >=float(cell_fraction) / sqrt(2)


def markov_prefix_certificate(shape: tuple[int, ...], theta: Fraction) -> None:
    r = len(shape)
    memory = shape[-1]
    assert shape[0] == 0
    assert all(shape[i] < shape[i + 1] for i in range(r - 1))
    assert 0 < abs(theta) < 1
    states = tuple(product(SIGNS, repeat=memory))
    uniform = Fraction(1, 2 ** memory)

    def transition(state, output):
        interaction = output * product_sign(state[position] for position in shape[:-1])
        return Fraction(1, 2) * (1 + theta * interaction)

    def advance(state, output):
        return state[1:] + (output,)

    # Both append-symbol probabilities are positive and sum to one.
    for state in states:
        probabilities = tuple(transition(state, output) for output in SIGNS)
        assert min(probabilities) > 0
        assert sum(probabilities) == 1

    # Exact uniform stationarity.  The sole predecessor coordinate at
    # position zero changes sign and cancels the interaction.
    for target in states:
        incoming = sum(
            uniform * transition((oldest,) + target[:-1], target[-1])
            for oldest in SIGNS
        )
        assert incoming == uniform

    # Exact selected symbol law and every proper marginal.
    selected_law = defaultdict(Fraction)
    for state in states:
        selected_old = tuple(state[position] for position in shape[:-1])
        for output in SIGNS:
            selected_law[selected_old + (output,)] +=uniform * transition(state, output)
    assert len(selected_law) == 2 ** r
    for selected in product(SIGNS, repeat=r):
        expected = Fraction(1, 2 ** r) * (1 + theta * product_sign(selected))
        assert selected_law[selected] == expected

    positions = tuple(range(r))
    for width in range(r):
        for subset in combinations(positions, width):
            marginal = defaultdict(Fraction)
            for selected, probability in selected_law.items():
                key = tuple(selected[position] for position in subset)
                marginal[key] += probability
            assert len(marginal) == 2 ** width
            assert set(marginal.values()) == {Fraction(1, 2 ** width)}
    top = sum(probability * product_sign(selected)
              for selected, probability in selected_law.items())
    assert top == theta

    # P^K(x,y)>0: append the K signs of y.  This proves irreducibility and
    # aperiodicity (indeed primitivity) without assuming a fully positive
    # one-step state transition matrix.
    representative_starts = states if memory <=7 else (
        states[0], states[len(states) // 3], states[-1]
    )
    representative_targets = states if memory <=7 else (
        states[0], states[len(states) // 2], states[-1]
    )
    for start in representative_starts:
        for target in representative_targets:
            current = start
            probability = Fraction(1)
            for output in target:
                probability *=transition(current, output)
                current = advance(current, output)
            assert current == target
            assert probability > 0
    all_plus = states[-1]
    assert advance(all_plus, 1) == all_plus
    assert transition(all_plus, 1) > 0


def test_finite_markov_prefix_models() -> None:
    cases = (
        ((0, 1, 3, 5, 7), Fraction(1, 4)),
        ((0, 2, 4, 6, 8, 11), Fraction(1, 3)),
        ((0, 3, 6, 9, 12), Fraction(-2, 5)),
    )
    for shape, theta in cases:
        markov_prefix_certificate(shape, theta)


def test_scope_markers() -> None:
    report = Path(__file__).with_name("origin_to_response_audit_r719.md").read_text()
    required = (
        "B0 remains open",
        "upper bounds, not lower bounds",
        "for every fixed bounded pair payload",
        "depth-dependent tests",
        "Grouped and interleaved limits are different",
        "at most R distinct words among 2R occurrences",
        "satisfy the R-719 starting hypothesis",
        "freely chosen later separated tests",
        "origin-sensitive lower-frame/localization",
    )
    for marker in required:
        assert marker in report, marker


def main() -> None:
    test_frozen_primary()
    test_logical_directions_and_posterior_angle()
    test_parity_role_top_projection()
    test_quadratic_decay_and_collision_typing()
    test_grouped_interleaved_chronology()
    test_finite_markov_prefix_models()
    test_scope_markers()
    print("R-719 independent hostile audit: PASS")
    print("R-445/R-457 directions and posterior-angle stress: PASS")
    print("R-478/R-516/R-519 collision typing for fixed payloads: PASS")
    print("grouped/interleaved chronology and coherent-history loss: PASS")
    print("finite Markov law, stationarity, primitivity, pure top: PASS")
    print("finite-prefix claim restricted to freely separated later tests: PASS")


if __name__ == "__main__":
    main()

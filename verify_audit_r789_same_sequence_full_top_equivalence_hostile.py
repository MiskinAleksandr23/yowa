#!/usr/bin/env python3
"""Independent hostile checks for frozen R-789.

This checker pins the primary bundle, verifies a finite same-sequence star
shadow, recomputes three-remote Hoeffding exhaustion, checks the complete
complex top polynomial and covariance identity, audits all 8(r-1)
occurrences in a signed triangular time table, and fully enumerates the
Z/3Z stress.  It does not prove the open cofinal graph-top factorization or
any multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r789_same_sequence_full_top_equivalence_audit.md"
AUDIT = ROOT / "audit_r789_same_sequence_full_top_equivalence_hostile.md"

PINNED = {
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "verify_r789_same_sequence_full_top_equivalence_audit.py":
        "e9dd35856d127d32a770b70ff8f021e3c47851c0443f55dc18a1cb1702d70f17",
    "same_sequence_full_top_equivalence_r789.sha256":
        "4c89fadea7316ab487c9ac02818f6bb8dd900fea2ca7485d45baebdce508e449",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "verify_r788_strict_cofinal_two_leaf_product_gate.py":
        "34890e0bcfe2405994c08b4dee9155269f2e819a18e3ce80e69289be5d416997",
    "strict_cofinal_two_leaf_product_gate_r788.sha256":
        "bdcec7637f82b4ee5c220c76f9df42ada63e83d07800b7e13006520e00bde90b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_finite_same_sequence_star_shadow() -> None:
    # Independent Bernoulli coordinates at one anchor and s distinct times
    # give the exact finite cylinder shadow of the nested graph-row proof.
    alphabet = range(3)
    phi = (Fraction(2), Fraction(-1), Fraction(4))
    tests = (
        (Fraction(1), Fraction(3), Fraction(-2)),
        (Fraction(-1), Fraction(2), Fraction(5)),
        (Fraction(4), Fraction(0), Fraction(-3)),
        (Fraction(2), Fraction(-5), Fraction(1)),
    )
    direct = Fraction(0)
    for values in product(alphabet, repeat=1 + len(tests)):
        term = phi[values[0]]
        for test, value in zip(tests, values[1:]):
            term *= test[value]
        direct += term / 3 ** len(values)
    expected = sum(phi, Fraction(0)) / 3
    for test in tests:
        expected *= sum(test, Fraction(0)) / 3
    assert direct == expected

    # The four rows are selected after a finite avoidance threshold and all
    # come from one explicit signed separated sequence.
    coefficients = (1, -3, 7)
    base = 101
    for threshold in (10, 10**3, 10**6):
        first_index = 1
        while base**first_index <= 10 * threshold:
            first_index += 1
        rows = tuple(first_index + 2 * v for v in range(4))
        times = [coefficient * base**row for row in rows for coefficient in coefficients]
        assert len(times) == len(set(times))
        assert min(abs(left - right) for left, right in combinations(times, 2)) > threshold


def secret_states(modulus: int, remotes: int):
    for remote in product(range(modulus), repeat=remotes):
        yield (sum(remote) % modulus,) + remote


def check_all_proper_marginals(modulus: int = 5, remotes: int = 3) -> None:
    states = tuple(secret_states(modulus, remotes))
    role_count = remotes + 1
    for subset_size in range(1, role_count):
        for subset in combinations(range(role_count), subset_size):
            counts: dict[tuple[int, ...], int] = {}
            for state in states:
                key = tuple(state[index] for index in subset)
                counts[key] = counts.get(key, 0) + 1
            assert len(counts) == modulus**subset_size
            assert set(counts.values()) == {modulus ** (remotes - subset_size)}


Key = tuple[int, ...]
Tensor = dict[Key, Fraction]


def mean_tensor(table: Tensor) -> Fraction:
    return sum(table.values(), Fraction(0)) / len(table)


def center_coordinate(table: Tensor, coordinate: int, modulus: int) -> Tensor:
    result: Tensor = {}
    for key, value in table.items():
        fiber_mean = sum(
            table[key[:coordinate] + (entry,) + key[coordinate + 1:]]
            for entry in range(modulus)
        ) / modulus
        result[key] = value - fiber_mean
    return result


def hoeffding_top(table: Tensor, modulus: int, remotes: int) -> Tensor:
    answer = table
    for coordinate in range(remotes):
        answer = center_coordinate(answer, coordinate, modulus)
    return answer


def q_sum_secret(table: Tensor, z: int, modulus: int, remotes: int) -> Fraction:
    compatible = [key for key in table if sum(key) % modulus == z]
    assert len(compatible) == modulus ** (remotes - 1)
    return sum((table[key] for key in compatible), Fraction(0)) / len(compatible)


def check_three_remote_top_exhaustion() -> None:
    modulus = 5
    remotes = 3
    check_all_proper_marginals(modulus, remotes)
    keys = tuple(product(range(modulus), repeat=remotes))
    table: Tensor = {
        key: Fraction(
            (7 * key[0] + 11 * key[1] + 13 * key[2]
             + 3 * key[0] * key[1] + 5 * key[1] * key[2]
             + 2 * key[0] * key[1] * key[2] + 4) % 31 - 15
        )
        for key in keys
    }
    top = hoeffding_top(table, modulus, remotes)
    overall = mean_tensor(table)

    for coordinate in range(remotes):
        other_coordinates = [index for index in range(remotes) if index != coordinate]
        for other_values in product(range(modulus), repeat=remotes - 1):
            fiber_sum = Fraction(0)
            for active in range(modulus):
                key_list = [0] * remotes
                key_list[coordinate] = active
                for index, value in zip(other_coordinates, other_values):
                    key_list[index] = value
                fiber_sum += top[tuple(key_list)]
            assert fiber_sum == 0

    # Exact Q=Theta+QP_top for a genuinely three-coordinate table.
    for z in range(modulus):
        assert q_sum_secret(table, z, modulus, remotes) == (
            overall + q_sum_secret(top, z, modulus, remotes)
        )


Gaussian = tuple[Fraction, Fraction]
ZERO: Gaussian = (Fraction(0), Fraction(0))


def gadd(left: Gaussian, right: Gaussian) -> Gaussian:
    return (left[0] + right[0], left[1] + right[1])


def gmul(left: Gaussian, right: Gaussian) -> Gaussian:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def gconj(value: Gaussian) -> Gaussian:
    return (value[0], -value[1])


def gscale(weight: Fraction, value: Gaussian) -> Gaussian:
    return (weight * value[0], weight * value[1])


def gabs2(value: Gaussian) -> Fraction:
    return value[0] ** 2 + value[1] ** 2


def weighted_gmean(values: tuple[Gaussian, ...], weights: tuple[Fraction, ...]) -> Gaussian:
    total = ZERO
    for weight, value in zip(weights, values):
        total = gadd(total, gscale(weight, value))
    return total


def weighted_mean(values: tuple[Fraction, ...], weights: tuple[Fraction, ...]) -> Fraction:
    return sum((weight * value for weight, value in zip(weights, values)), Fraction(0))


def weighted_inner(
    left: tuple[Fraction, ...],
    right: tuple[Fraction, ...],
    weights: tuple[Fraction, ...],
) -> Fraction:
    return sum(
        (weight * a * b for weight, a, b in zip(weights, left, right)),
        Fraction(0),
    )


def check_complex_top_polynomial_and_defect() -> None:
    weights = (Fraction(1, 10), Fraction(1, 5), Fraction(3, 10), Fraction(2, 5))
    assert sum(weights) == 1
    constants: tuple[Gaussian, ...] = (
        (Fraction(1, 2), Fraction(2, 3)),
        (Fraction(-3, 4), Fraction(5, 2)),
        (Fraction(7, 5), Fraction(-1, 3)),
        (Fraction(-2), Fraction(-4, 7)),
    )
    raw_responses: tuple[tuple[Gaussian, ...], ...] = (
        ((Fraction(2), Fraction(1)), (Fraction(-1), Fraction(3)),
         (Fraction(4), Fraction(-2)), (Fraction(0), Fraction(5))),
        ((Fraction(-3), Fraction(2)), (Fraction(5), Fraction(-1)),
         (Fraction(1), Fraction(4)), (Fraction(-2), Fraction(-3))),
        ((Fraction(7), Fraction(-2)), (Fraction(0), Fraction(1)),
         (Fraction(-4), Fraction(5)), (Fraction(3), Fraction(2))),
        ((Fraction(1), Fraction(-6)), (Fraction(2), Fraction(3)),
         (Fraction(-5), Fraction(-1)), (Fraction(4), Fraction(0))),
    )

    leaves: list[tuple[Fraction, ...]] = []
    squares: list[tuple[Fraction, ...]] = []
    alphas: list[Fraction] = []
    for constant, raw in zip(constants, raw_responses):
        response_mean = weighted_gmean(raw, weights)
        response = tuple(
            (value[0] - response_mean[0], value[1] - response_mean[1])
            for value in raw
        )
        assert weighted_gmean(response, weights) == ZERO
        amplitude = tuple(gadd(constant, value) for value in response)
        square = tuple(gabs2(value) for value in amplitude)
        alpha = weighted_mean(square, weights)
        direct = tuple(value - alpha for value in square)
        response_norm = weighted_mean(tuple(gabs2(value) for value in response), weights)
        polynomial = tuple(
            2 * gmul(gconj(constant), value)[0] + gabs2(value) - response_norm
            for value in response
        )
        assert direct == polynomial
        leaves.append(direct)
        squares.append(square)
        alphas.append(alpha)

    barycenter = tuple(
        sum((leaf[index] for leaf in leaves), Fraction(0)) / len(leaves)
        for index in range(len(weights))
    )
    barycenter_norm = weighted_inner(barycenter, barycenter, weights)
    covariance_average = sum(
        (weighted_inner(left, right, weights) for left in leaves for right in leaves),
        Fraction(0),
    ) / len(leaves) ** 2
    assert barycenter_norm == covariance_average

    four_replica_defect = sum(
        (
            weighted_mean(
                tuple(a * b for a, b in zip(squares[i], squares[j])), weights
            )
            - alphas[i] * alphas[j]
        )
        for i in range(len(leaves))
        for j in range(len(leaves))
    ) / len(leaves) ** 2
    assert four_replica_defect == barycenter_norm


def cantor_starts(depth: int) -> tuple[int, ...]:
    return tuple(
        sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in product((0, 1), repeat=depth - 1)
    )


def check_all_occurrences_and_triangular_separation() -> None:
    role_coefficients = (1, -3, 7)
    remote_count = len(role_coefficients)
    base = 101
    for depth in range(2, 8):
        c_value = (3**depth - 1) // 2
        threshold = (3 ** (depth - 1) + 1) // 2
        starts = cantor_starts(depth)
        row_indices = tuple(3 * depth + 2 * replica for replica in range(4))
        for x in starts:
            for y in starts:
                addresses = (x, x, y, y)
                physical: list[int] = []
                for row, address in zip(row_indices, addresses):
                    for coefficient in role_coefficients:
                        graph_time = coefficient * base**row
                        physical.extend((graph_time + address, graph_time + c_value - address))
                assert len(physical) == 8 * remote_count
                assert len(physical) == len(set(physical))
                assert min(
                    abs(left - right) for left, right in combinations(physical, 2)
                ) >= threshold

        size = len(starts)
        for radius in range(6):
            near = sum(abs(x - y) <= radius for x in starts for y in starts)
            assert near <= (2 * radius + 1) * size


def check_z3_stress_full_enumeration() -> None:
    alphabet = range(3)
    triples = tuple(((a + b) % 3, a, b) for a, b in product(alphabet, repeat=2))
    for left, right in ((0, 1), (0, 2), (1, 2)):
        counts = {(a, b): 0 for a in alphabet for b in alphabet}
        for triple in triples:
            counts[(triple[left], triple[right])] += 1
        assert set(counts.values()) == {1}

    h = (Fraction(2), Fraction(-1), Fraction(-1))

    def f(a: int, b: int) -> Fraction:
        return h[(a + b) % 3]

    assert all(sum((f(a, b) for b in alphabet), Fraction(0)) == 0 for a in alphabet)
    assert all(sum((f(a, b) for a in alphabet), Fraction(0)) == 0 for b in alphabet)

    q = tuple(
        sum((f(a, (z - a) % 3) for a in alphabet), Fraction(0)) / 3
        for z in alphabet
    )
    assert q == h
    second = sum((value**2 for value in q), Fraction(0)) / 3
    fourth = sum((value**4 for value in q), Fraction(0)) / 3
    centered_square = tuple(value**2 - second for value in q)
    assert second == 2
    assert fourth == 6
    assert centered_square == h
    assert fourth - second**2 == 2

    # Direct four-relative-power moment: four conditionally iid remote pairs.
    direct_fourth = Fraction(0)
    for z in alphabet:
        compatible = tuple((a, (z - a) % 3) for a in alphabet)
        for replicas in product(compatible, repeat=4):
            term = Fraction(1)
            for a, b in replicas:
                term *= f(a, b)
            direct_fourth += term / (3 * 3**4)
    assert direct_fourth == fourth


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    primary_required = (
        "same-sequence relative-power lemma",
        "QF=int Fdnu+QP_topF",
        "final equivalence itself is a normal-form restatement",
        "does not lower its arity, prove a new estimate",
        "not as closure of an analytic gate",
        "new proved content is\nPropositions 1.1 and 2.1",
        "8(r-1)",
        "It remains\nopen",
        "No universal multiple-mixing theorem",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "PASS with no primary repair",
        "normal-form restatement",
        "Same-sequence relative powers",
        "Exact proper-face exhaustion",
        "The complete top polynomial",
        "Occurrence count and chronology",
        "The `Z/3Z` stress",
        "FALSE",
        "OPEN.",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "final equivalence itself is an analytic reduction",
        "G_same-sequence-Cantor-top-square-factorization;             PROVED",
        "R-789 proves universal multiple mixing",
        "same-sequence provenance proves decay",
    )
    for marker in forbidden:
        assert marker not in primary
        assert marker not in audit


def main() -> None:
    check_pins()
    check_finite_same_sequence_star_shadow()
    check_three_remote_top_exhaustion()
    check_complex_top_polynomial_and_defect()
    check_all_occurrences_and_triangular_separation()
    check_z3_stress_full_enumeration()
    check_scope_contract()
    print("R-789 hostile audit checks: PASS")
    print("Certified: relative-power shadow, 3-remote top exhaustion, complex polynomial, 8(r-1) times, Z3 stress")
    print("Scope: normal-form restatement only; cofinal graph-top factorization remains OPEN")


if __name__ == "__main__":
    main()


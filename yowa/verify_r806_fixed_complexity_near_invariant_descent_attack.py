#!/usr/bin/env python3
"""Exact finite checks for R-806.

The checker verifies Cesaro endpoint telescoping, the half-tower boundary
and fixed-degree product Fejer firewall, the dynamic full-top parity
self-joining, the corrected 4->8->4 incidence ledger, a fixed Walsh-character
positive model, and report scope.  It does not prove literal fixed-color
graph spectral dispersion, the centered cofinal gate, packet persistence,
or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r806_fixed_complexity_near_invariant_descent_attack.md"

PINNED = {
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "r797_metastable_double_cesaro_fusion_attack.md":
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r801_crossed_partition_source_tensor_decay_audit.md":
        "99e83e19d9bc73bdd36796933400f7b2cc22402047d06f5584d5568484844861",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "centered_four_row_cesaro_interchange_attack_r803.sha256":
        "0749513d9f23d51606950222b9ea163c0006993795fbcac483c2c06c94dea361",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def inner(left: tuple[F, ...], right: tuple[F, ...]) -> F:
    assert len(left) == len(right)
    return sum((a * b for a, b in zip(left, right)), F(0)) / len(left)


def shift(vector: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(vector)
    return tuple(vector[(x + amount) % size] for x in range(size))


def check_cesaro_endpoint_telescoping() -> None:
    raw = tuple(F((7 * x + 2) % 17 - 8) for x in range(31))
    mean = sum(raw, F(0)) / len(raw)
    vector = tuple(value - mean for value in raw)
    assert sum(vector, F(0)) == 0

    for length in (1, 2, 5, 13):
        average = tuple(
            sum((shift(vector, a)[x] for a in range(1, length + 1)), F(0)) / length
            for x in range(len(vector))
        )
        left = tuple(a - b for a, b in zip(shift(average, 1), average))
        right = tuple(
            (a - b) / length
            for a, b in zip(shift(vector, length + 1), shift(vector, 1))
        )
        assert left == right
        assert inner(left, left) <= F(4, length**2) * inner(vector, vector)


def check_half_tower_fixed_degree_firewall() -> None:
    # Exact cyclic half-tower model for the boundary calculation.  The
    # report invokes the Rokhlin lemma to realize the same estimate inside
    # one fixed Bernoulli mixing transformation.
    height = 20_000
    half = height // 2
    h = tuple(F(1, 2) if x < half else F(-1, 2) for x in range(height))
    assert sum(h, F(0)) == 0
    base_norm_sq = inner(h, h)
    assert base_norm_sq == F(1, 4)
    one_step_difference = tuple(a - b for a, b in zip(shift(h, 1), h))
    assert inner(one_step_difference, one_step_difference) == F(2, height)

    degree = 4
    average_length = 20

    correlations = {
        lag: inner(shift(h, lag), h)
        for lag in range(-(average_length - 1), average_length)
    }

    for lag in range(average_length):
        assert correlations[lag] == base_norm_sq - F(lag, height)

    # Independence of the D lanes raises the one-lane correlation to D.
    energy = sum(
        (correlations[a - b] ** degree
         for a in range(1, average_length + 1)
         for b in range(1, average_length + 1)),
        F(0),
    ) / average_length**2
    product_norm_sq = base_norm_sq**degree
    assert energy > product_norm_sq / 2
    # Thus ||A_M H|| exceeds ||H||/sqrt(2), uniformly at this scale.

    # Every role face vanishes in the independent-lane model because at
    # least one centered lane is integrated out.
    assert sum(h, F(0)) / height == 0


def all_sign_sequences(length: int):
    return tuple(product((-1, 1), repeat=length))


def check_dynamic_parity_joining() -> None:
    coordinate_count = 4
    time_count = 3
    sequences = all_sign_sequences(time_count)
    states = []
    for secret in (-1, 1):
        for free in product(sequences, repeat=coordinate_count - 1):
            last = tuple(
                secret * free[0][t] * free[1][t] * free[2][t]
                for t in range(time_count)
            )
            coordinates = free + (last,)
            top = tuple(
                coordinates[0][t] * coordinates[1][t]
                * coordinates[2][t] * coordinates[3][t]
                for t in range(time_count)
            )
            assert top == (secret,) * time_count
            states.append((secret, coordinates))

    total = len(states)
    assert sum(secret for secret, _coordinates in states) == 0

    # Every strict coordinate subcollection is the uniform product process
    # over the whole finite time block, not merely at one time.
    for subset_size in range(1, coordinate_count):
        for subset in combinations(range(coordinate_count), subset_size):
            counts = {}
            for _secret, coordinates in states:
                key = tuple(coordinates[index] for index in subset)
                counts[key] = counts.get(key, 0) + 1
            expected_outcomes = 2 ** (subset_size * time_count)
            assert len(counts) == expected_outcomes
            assert set(counts.values()) == {total // expected_outcomes}


def check_correct_four_eight_four_ledger() -> None:
    groups = range(4)
    roles = range(3)
    copies = (0, 1)
    half = {(group, role) for group in groups for role in roles}
    doubled = {(group, role, copy) for group, role in half for copy in copies}
    grouped = {(group, role) for group, role, _copy in doubled}
    assert len(half) == 4 * len(tuple(roles))
    assert len(doubled) == 8 * len(tuple(roles))
    assert len(grouped) == 4 * len(tuple(roles))
    assert {role for _group, role in grouped} == set(roles)
    assert all(sum(role == candidate for _group, role in grouped) == 4
               for candidate in roles)


def check_fixed_walsh_character_model() -> None:
    support = frozenset((lane, time) for lane, time in ((0, 0), (1, 7), (2, 19), (3, 31)))
    average_length = 50
    translates = tuple(
        frozenset((lane, time + amount) for lane, time in support)
        for amount in range(1, average_length + 1)
    )
    assert len(set(translates)) == average_length
    gram_sum = sum(
        left == right for left in translates for right in translates
    )
    assert F(gram_sum, average_length**2) == F(1, average_length)


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "**open.**",
        "v_j=w_j/||w_j||_2",
        "weakly-null approximate invariant sequences",
        "not an equality case",
        "fixed additive graph complexity",
        "exact `4 -> 8 -> 4` incidence ledger",
        "every original remote role remains",
        "x^(q)_t=c product_(i=1)^(q-1) x^(i)_t",
        "every strict subcollection",
        "f_top(x_1,...,x_q)=product_(i=1)^q x_i(0)=c",
        "one-`t`, uniformly bounded, fixed-degree moving-color firewall",
        "d=4m",
        "uses no majority function",
        "factor color `h_l` changes with `l`",
        "not a literal fixed-color graph row",
        "not asserted to be an off-diagonal graph cluster",
        "g_literal-fixed-color-full-top-spectral-dispersion",
        "fixed colors + literal off-diagonal graph origin together; open",
        "not proved",
        "not obtained",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "g_literal-fixed-color-full-top-spectral-dispersion; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "rokhlin tower product is a literal fixed-color graph row",
        "dynamic parity joining is an off-diagonal graph cluster",
        "multiple mixing; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_cesaro_endpoint_telescoping()
    check_half_tower_fixed_degree_firewall()
    check_dynamic_parity_joining()
    check_correct_four_eight_four_ledger()
    check_fixed_walsh_character_model()
    check_report_scope()
    print("R806 fixed-complexity near-invariant descent checks: OPEN")
    print("Certified: tower degree-only firewall, parity joining, 4->8->4 ledger")
    print("Remaining: literal fixed-color same-sequence spectral dispersion")


if __name__ == "__main__":
    main()

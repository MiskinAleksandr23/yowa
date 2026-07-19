#!/usr/bin/env python3
"""Independent checks for R-878, the hostile audit of frozen R-875.

The checker independently builds the common-root multirow law, exhausts its
controlled marginals at two arities, verifies the nonproduct 2s face, complex-
conjugated pure cumulant, Schur and full-middle-conditioning residuals, and a
finite iid-time Walsh/reroot shadow.  It also audits the primary checker's
unusual repeated-index and constant regressions and enforces open scope.

It does not prove the same-one-T zero-entropy cumulant-Schur release, the
least-order induction step, universal multiple mixing, or Rokhlin's theorem.
"""

from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r875_arbitrary_arity_strict_gate_direct_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r875_arbitrary_arity_strict_gate_direct_attack.py"
AUDIT = ROOT / "audit_r875_arbitrary_arity_strict_gate_direct_hostile.md"

PINNED = {
    "arbitrary_arity_strict_gate_direct_attack_r875.sha256":
        "7c482493d1bb13a276c0480e95791187e191be86d1c9377b84de1fd3b9e94eb7",
    "r875_arbitrary_arity_strict_gate_direct_attack.md":
        "834a3d457572f0cfe6dcd17942bd082b7185d62423cc89cdbade793e1733a47b",
    "verify_r875_arbitrary_arity_strict_gate_direct_attack.py":
        "5e98db82137cbfba3a4e5e29448db86543bf7a3ed85b67d53f7b219662c38099",
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_direct_scalar_return_r873.sha256":
        "99b2073b2a0c072212cf4ec6bc305e701c4fc2026474deabf3cea1db3555986b",
}


Law = dict[tuple[int, ...], F]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = sha256(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def build_multirow_law(s: int, rows: int, rho: F) -> Law:
    law: Law = {}
    fair_count = 1 + rows * (s - 1)
    for fair_values in product((-1, 1), repeat=fair_count):
        root = fair_values[0]
        masks = fair_values[1:]
        for biases in product((-1, 1), repeat=rows):
            mass = F(1, 2 ** fair_count)
            for bias in biases:
                mass *= (1 + rho * bias) / 2
            point = [root]
            cursor = 0
            for row in range(rows):
                row_masks = masks[cursor:cursor + s - 1]
                cursor += s - 1
                point.extend(row_masks)
                point.append(root * biases[row] * sign_product(row_masks))
            key = tuple(point)
            law[key] = law.get(key, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def packet(s: int, row: int) -> tuple[int, ...]:
    start = 1 + row * s
    return tuple(range(start, start + s))


def marginal(law: Law, indices: tuple[int, ...]):
    output = {}
    for point, mass in law.items():
        value = tuple(point[index] for index in indices)
        output[value] = output.get(value, F(0)) + mass
    return output


def moment(law: Law, indices: tuple[int, ...]):
    return sum((mass * sign_product(point[index] for index in indices)
                for point, mass in law.items()), F(0))


def check_all_controlled_marginals_and_2s_face() -> None:
    rho = F(3, 8)
    for s in (2, 3):
        rows = 3
        law = build_multirow_law(s, rows, rho)
        coordinates = tuple(range(1 + rows * s))
        for size in range(s + 1):
            for subset in combinations(coordinates, size):
                got = marginal(law, subset)
                assert len(got) == 2 ** size
                assert all(mass == F(1, 2 ** size)
                           for mass in got.values())

        left = packet(s, 0)
        right = packet(s, 1)
        for row_packet in (left, right):
            row_law = marginal(law, row_packet)
            assert all(mass == F(1, 2 ** s) for mass in row_law.values())

        two_row_law = marginal(law, left + right)
        uniform_mass = F(1, 2 ** (2 * s))
        assert any(mass != uniform_mass for mass in two_row_law.values())
        assert moment(law, left + right) == rho * rho


def complex_reader_moment(law: Law, variables: tuple[tuple[int, complex], ...]):
    total = 0j
    for point, mass in law.items():
        value = 1 + 0j
        for index, coefficient in variables:
            value *= coefficient * point[index]
        total += float(mass) * value
    return total


def complex_cumulant(law: Law, variables: tuple[tuple[int, complex], ...]):
    @lru_cache(maxsize=None)
    def cached_moment(keys: tuple[int, ...]):
        selected = tuple(variables[index] for index in keys)
        return complex_reader_moment(law, selected)

    @lru_cache(maxsize=None)
    def cached_cumulant(keys: tuple[int, ...]):
        first = keys[0]
        rest = keys[1:]
        answer = cached_moment(keys)
        for extra_count in range(len(rest)):
            for extra in combinations(rest, extra_count):
                block = (first,) + extra
                chosen = set(extra)
                complement = tuple(index for index in rest if index not in chosen)
                answer -= cached_cumulant(block) * cached_moment(complement)
        return answer

    return cached_cumulant(tuple(range(len(variables))))


def check_complex_conjugated_pure_cumulant() -> None:
    s = 3
    rho = F(2, 7)
    law = build_multirow_law(s, 2, rho)
    left = packet(s, 0)
    right = packet(s, 1)
    phases = (1j, -1 + 0j, -1j)

    variables = tuple((index, phases[position].conjugate())
                      for position, index in enumerate(left))
    variables += tuple((index, phases[position])
                       for position, index in enumerate(right))

    for size in range(1, s + 1):
        for subset in combinations(range(2 * s), size):
            selected = tuple(variables[index] for index in subset)
            assert abs(complex_reader_moment(law, selected)) < 1e-12

    full_moment = complex_reader_moment(law, variables)
    full_cumulant = complex_cumulant(law, variables)
    expected = float(rho * rho)
    assert abs(full_moment - expected) < 1e-12
    assert abs(full_cumulant - expected) < 1e-12


def check_schur_and_full_middle_conditioning() -> None:
    s = 3
    rho = F(3, 8)
    theta = rho * rho
    law = build_multirow_law(s, 3, rho)
    packets = tuple(packet(s, row) for row in range(3))

    c01 = moment(law, packets[0] + packets[1])
    c12 = moment(law, packets[1] + packets[2])
    c02 = moment(law, packets[0] + packets[2])
    g1 = moment(law, packets[1] + packets[1])
    assert (c01, c12, c02, g1) == (theta, theta, theta, F(1))
    assert c02 - c01 * c12 / g1 == theta * (1 - theta)

    middle_coordinates = packets[1]
    for middle_vector in product((-1, 1), repeat=s):
        denominator = F(0)
        left_mean = F(0)
        right_mean = F(0)
        cross_mean = F(0)
        for point, mass in law.items():
            if tuple(point[index] for index in middle_coordinates) != middle_vector:
                continue
            h_left = sign_product(point[index] for index in packets[0])
            h_right = sign_product(point[index] for index in packets[2])
            denominator += mass
            left_mean += mass * h_left
            right_mean += mass * h_right
            cross_mean += mass * h_left * h_right
        left_mean /= denominator
        right_mean /= denominator
        cross_mean /= denominator
        h_middle = sign_product(middle_vector)
        assert left_mean == theta * h_middle
        assert right_mean == theta * h_middle
        assert cross_mean == theta
        assert cross_mean - left_mean * right_mean == theta * (1 - theta)


def one_row_law(s: int, rho: F):
    return {
        point: F(1, 2 ** (s + 1)) * (1 + rho * sign_product(point))
        for point in product((-1, 1), repeat=s + 1)
    }


def check_reroot_and_iid_walsh_shadow() -> None:
    s = 2
    rho = F(4, 9)
    single = one_row_law(s, rho)
    roles = tuple(range(s + 1))
    for permutation in permutations(roles):
        for point, mass in single.items():
            assert single[tuple(point[index] for index in permutation)] == mass

    # Two iid times, conditional remote Walsh response for every pair of
    # time sets.  Flatten each point time-major.
    time_law = {}
    for first, second in product(single, repeat=2):
        time_law[first + second] = single[first] * single[second]

    def index(time: int, role: int) -> int:
        return time * (s + 1) + role

    time_sets = ((), (0,), (1,), (0, 1))
    for remote_sets in product(time_sets, repeat=s):
        for root_path in product((-1, 1), repeat=2):
            denominator = F(0)
            numerator = F(0)
            for point, mass in time_law.items():
                if any(point[index(time, 0)] != root_path[time]
                       for time in range(2)):
                    continue
                value = 1
                for role, selected_times in enumerate(remote_sets, start=1):
                    for time in selected_times:
                        value *= point[index(time, role)]
                denominator += mass
                numerator += mass * value
            got = numerator / denominator
            if remote_sets[0] == remote_sets[1]:
                selected = remote_sets[0]
                expected = rho ** len(selected)
                expected *= sign_product(root_path[time] for time in selected)
            else:
                expected = F(0)
            assert got == expected


def check_text_scope_and_primary_regressions() -> None:
    primary = PRIMARY.read_text()
    checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()
    primary_flat = " ".join(primary.split())
    audit_flat = " ".join(audit.split())

    required_primary = (
        "pure joint cumulant of order `2s`",
        "Every nontrivial partition of `2s` indices has a block of size at most `s`",
        "bar X_(1,i_l),...,bar X_(s,i_l)",
        "The Schur term in (0.3) is a difference between one `2s`-cumulant",
        "Constants are not killed",
        "Currying does not evade this fact",
        "Rerooting produces strict channels, not an inverse",
        "It is the rank-one Hilbert projection onto one whole `s`-packet vector",
        "full conditional covariance equals the rank-one Schur residual",
        "every selection of at most `s` variables",
        "marginal containing all remote variables from two complete rows is not product",
        "E[product_(a=1)^s Y_(a,E_a) | (X_t)_t]",
        "full law is invariant under every permutation",
        "The shift has positive entropy",
        "construction is not a graph counterexample",
        "2s-cumulant Schur release (0.3);                               OPEN",
        "least-order induction step / universal multiple mixing;           OPEN",
        "Rokhlin's theorem;                                                 OPEN.",
    )
    for phrase in required_primary:
        assert phrase in primary or phrase in primary_flat, phrase

    # Audit the intentionally strange primary checks.
    assert "moment(law, indices + indices) == 1" in checker
    assert "extra_set = set(extra)" in checker
    assert "if point[0] == x) / px == 1" in checker
    assert "for s in (3,):" in checker
    assert "for s in (3, 4):" in checker

    required_audit = (
        "PASS / PURE `2s`-CUMULANT TYPING CORRECT",
        "The `2s` remote face is deliberately nonproduct",
        "Cov(H_i,H_k|Y_j)=theta(1-theta)>0",
        "primary checker regression semantics;                          PASS",
        "Rokhlin's theorem;                                             OPEN",
    )
    for phrase in required_audit:
        assert phrase in audit or phrase in audit_flat, phrase

    forbidden = (
        "2s-cumulant Schur release (0.3);                               PROVED",
        "R-875 proves the induction step",
        "R-875 proves Rokhlin",
        "proper-face Markov channel is zero",
        "P_j is conditional expectation onto a coordinate face",
        "positive entropy counterexample to Rokhlin",
        "two complete rows have a product remote face",
    )
    for phrase in forbidden:
        assert phrase not in primary, phrase


def main() -> None:
    check_provenance()
    check_all_controlled_marginals_and_2s_face()
    check_complex_conjugated_pure_cumulant()
    check_schur_and_full_middle_conditioning()
    check_reroot_and_iid_walsh_shadow()
    check_text_scope_and_primary_regressions()
    print("R-878 hostile audit of R-875: PASS (2s-cumulant Schur gate open)")


if __name__ == "__main__":
    main()

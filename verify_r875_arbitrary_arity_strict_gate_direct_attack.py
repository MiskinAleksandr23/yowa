#!/usr/bin/env python3
"""Deterministic exact checks for R-875.

The checker verifies the multirow Rademacher firewall, its lower marginal
table, pure top cumulants, strict Gram/Schur and conditional-covariance
formulas, one-row reroot symmetry, and a finite iid-time Walsh channel.

It does not prove the same-one-T zero-entropy 2s-cumulant Schur release,
the least-order induction step, universal multiple mixing, or Rokhlin's
theorem.
"""

from __future__ import annotations

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r875_arbitrary_arity_strict_gate_direct_attack.md"

PINNED = {
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_direct_scalar_return_r873.sha256":
        "99b2073b2a0c072212cf4ec6bc305e701c4fc2026474deabf3cea1db3555986b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def multirow_law(s: int, rows: int, rho: F):
    """Return law of (X, Y_(1,0),...,Y_(s,rows-1))."""
    law = {}
    fair_count = 1 + rows * (s - 1)
    for fair in product((-1, 1), repeat=fair_count):
        x = fair[0]
        masks = fair[1:]
        for bs in product((-1, 1), repeat=rows):
            mass = F(1, 2**fair_count)
            for b in bs:
                mass *= (1 + rho * b) / 2
            point = [x]
            cursor = 0
            for row in range(rows):
                row_masks = masks[cursor:cursor + s - 1]
                cursor += s - 1
                ys = list(row_masks)
                ys.append(x * bs[row] * sign_product(row_masks))
                point.extend(ys)
            key = tuple(point)
            law[key] = law.get(key, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    out = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        out[key] = out.get(key, F(0)) + mass
    return out


def moment(law, indices) -> F:
    return sum(
        (mass * sign_product(point[index] for index in indices)
         for point, mass in law.items()),
        F(0),
    )


def packet_indices(s: int, row: int):
    start = 1 + row * s
    return tuple(range(start, start + s))


def cumulant(law, indices) -> F:
    @lru_cache(maxsize=None)
    def cached_moment(key):
        if not key:
            return F(1)
        return moment(law, key)

    @lru_cache(maxsize=None)
    def cached_cumulant(key):
        # Separate the block containing the first index.  The sum of all
        # cumulant products on its complement is that complement's moment.
        first = key[0]
        rest = key[1:]
        answer = cached_moment(key)
        for extra_count in range(len(rest)):
            for extra in combinations(rest, extra_count):
                block = (first,) + extra
                extra_set = set(extra)
                complement = tuple(value for value in rest
                                   if value not in extra_set)
                answer -= (cached_cumulant(block)
                           * cached_moment(complement))
        return answer

    return cached_cumulant(tuple(sorted(indices)))


def check_lower_faces_and_multirow_schur() -> None:
    rho = F(2, 5)
    theta = rho * rho
    for s in (3,):
        rows = 3
        law = multirow_law(s, rows, rho)
        all_indices = tuple(range(1 + rows * s))

        # Exhaust all marginals of at most s labels in the smallest target
        # arity.  The report's independent-mask proof is uniform in s.
        subsets = (
            subset
            for size in range(s + 1)
            for subset in combinations(all_indices, size)
        )
        for subset in subsets:
            got = marginal(law, subset)
            assert len(got) == 2 ** len(subset)
            assert all(mass == F(1, 2 ** len(subset))
                       for mass in got.values())

        packets = packet_indices(s, 0), packet_indices(s, 1), packet_indices(s, 2)
        for indices in packets:
            assert moment(law, indices) == 0
            assert moment(law, indices + indices) == 1
            assert moment(law, (0,) + indices) == rho
        for left, right in combinations(packets, 2):
            assert moment(law, left + right) == theta

        residual = (moment(law, packets[0] + packets[2])
                    - moment(law, packets[0] + packets[1])
                    * moment(law, packets[1] + packets[2]))
        assert residual == theta * (1 - theta) > 0

        # Full conditional covariance given the middle packet sign H_1.
        for middle in (-1, 1):
            denominator = F(0)
            left_mean = F(0)
            right_mean = F(0)
            cross_mean = F(0)
            for point, mass in law.items():
                hs = [sign_product(point[index] for index in packet)
                      for packet in packets]
                if hs[1] != middle:
                    continue
                denominator += mass
                left_mean += mass * hs[0]
                right_mean += mass * hs[2]
                cross_mean += mass * hs[0] * hs[2]
            left_mean /= denominator
            right_mean /= denominator
            cross_mean /= denominator
            assert left_mean == theta * middle
            assert right_mean == theta * middle
            assert cross_mean == theta
            assert cross_mean - left_mean * right_mean == theta * (1 - theta)


def check_pure_top_cumulants() -> None:
    rho = F(1, 3)
    for s in (3, 4):
        law = multirow_law(s, 2, rho)
        left = packet_indices(s, 0)
        right = packet_indices(s, 1)
        full = left + right

        # Every controlled proper block moment is zero.
        for size in range(1, s + 1):
            for subset in combinations(full, size):
                assert moment(law, subset) == 0

        assert moment(law, full) == rho * rho
        assert cumulant(law, full) == rho * rho
        root_top = (0,) + left
        assert cumulant(law, root_top) == rho


def one_row_law(s: int, rho: F):
    law = {}
    for point in product((-1, 1), repeat=s + 1):
        law[point] = F(1, 2 ** (s + 1)) * (
            1 + rho * sign_product(point)
        )
    return law


def check_reroot_symmetry_and_missing_roles() -> None:
    rho = F(3, 7)
    for s in (3, 4, 5):
        law = one_row_law(s, rho)
        assert sum(law.values(), F(0)) == 1
        coordinates = tuple(range(s + 1))
        for permutation in permutations(coordinates):
            for point, mass in law.items():
                permuted = tuple(point[index] for index in permutation)
                assert law[permuted] == mass

        # Constants survive; every nonempty proper centered remote
        # character has zero conditional response.
        for x in (-1, 1):
            px = sum(mass for point, mass in law.items() if point[0] == x)
            assert px == F(1, 2)
            assert sum(mass for point, mass in law.items()
                       if point[0] == x) / px == 1
            for size in range(1, s):
                for subset in combinations(range(1, s + 1), size):
                    value = sum(
                        mass * sign_product(point[index] for index in subset)
                        for point, mass in law.items() if point[0] == x
                    ) / px
                    assert value == 0
            full = tuple(range(1, s + 1))
            value = sum(
                mass * sign_product(point[index] for index in full)
                for point, mass in law.items() if point[0] == x
            ) / px
            assert value == rho * x


def process_block_law(s: int, times: int, rho: F):
    single = one_row_law(s, rho)
    states = list(single)
    law = {}
    for time_points in product(states, repeat=times):
        mass = F(1)
        flattened = []
        for point in time_points:
            mass *= single[point]
            flattened.extend(point)
        law[tuple(flattened)] = mass
    return law


def process_index(time: int, role: int, s: int) -> int:
    return time * (s + 1) + role


def check_iid_time_walsh_channel() -> None:
    s = 3
    times = 2
    rho = F(2, 5)
    law = process_block_law(s, times, rho)

    # Every proper collection of complete role processes is fair product.
    for size in range(s + 1):
        for roles in combinations(range(s + 1), size):
            indices = tuple(process_index(t, role, s)
                            for role in roles for t in range(times))
            got = marginal(law, indices)
            assert len(got) == 2 ** (times * size)
            assert all(mass == F(1, 2 ** (times * size))
                       for mass in got.values())

    time_sets = tuple(
        tuple(t for t in range(times) if mask & (1 << t))
        for mask in range(1 << times)
    )
    for remote_sets in product(time_sets, repeat=s):
        for x_path in product((-1, 1), repeat=times):
            denominator = F(0)
            numerator = F(0)
            for point, mass in law.items():
                if any(point[process_index(t, 0, s)] != x_path[t]
                       for t in range(times)):
                    continue
                denominator += mass
                character = 1
                for role, selected_times in enumerate(remote_sets, start=1):
                    for t in selected_times:
                        character *= point[process_index(t, role, s)]
                numerator += mass * character
            got = numerator / denominator
            if all(selected == remote_sets[0] for selected in remote_sets):
                selected = remote_sets[0]
                expected = rho ** len(selected)
                expected *= sign_product(x_path[t] for t in selected)
            else:
                expected = F(0)
            assert got == expected


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "NO SCHUR RELEASE PROVED",
        "pure joint cumulant of order `2s`",
        "Every nontrivial partition of `2s` indices has a block of size at most `s`",
        "G_zero-entropy-same-T-s-packet-2s-cumulant-Schur-release(s)",
        "Every proper-face channel is expectation onto constants",
        "Constants are not killed",
        "Currying does not evade this fact",
        "It is the rank-one Hilbert projection onto one whole `s`-packet vector",
        "theta(1-theta)>0",
        "E[product_(a=1)^s Y_(a,E_a) | (X_t)_t]",
        "The shift has positive entropy",
        "The construction is not a graph counterexample",
        "same-one-T zero-entropy chronology\n ->2s-cumulant Schur release (0.3);                               OPEN",
        "least-order induction step / universal multiple mixing;           OPEN",
        "Rokhlin's theorem;                                                 OPEN.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "2s-cumulant Schur release (0.3);                               PROVED",
        "R-875 proves the induction step",
        "R-875 proves Rokhlin",
        "proper-face Markov channel is zero",
        "positive entropy counterexample to Rokhlin",
        "P_j is conditional expectation onto a coordinate face",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_lower_faces_and_multirow_schur()
    check_pure_top_cumulants()
    check_reroot_symmetry_and_missing_roles()
    check_iid_time_walsh_channel()
    check_scope()
    print("R-875 arbitrary-arity strict-gate direct-attack checks: PASS")


if __name__ == "__main__":
    main()

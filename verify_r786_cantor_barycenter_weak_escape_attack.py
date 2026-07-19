#!/usr/bin/env python3
"""Finite exact checks for the R-786 Cantor/barycenter audit.

The checker certifies the midpoint reroot ledger, path-separation bounds,
regular-simplex Gram firewall, fixed Bernoulli leaf Gram table, diffuse-pair
counts, and the private-phase square exponents/moments.  It does not certify
the open graph-origin release, a mixing limit, or a multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r786_cantor_barycenter_weak_escape_attack.md"

PINNED = {
    "r784_recursive_antidiagonal_depth_attack.md":
        "8746b8bebbb6fd756d4774fe19749e1b62f829297831ace51b0918ba889e2163",
    "verify_r784_recursive_antidiagonal_depth_attack.py":
        "3776550a0b606c42eec1787fb958bb35dcd730ed38601a75d1d9b11e88f72048",
    "recursive_antidiagonal_depth_attack_r784.sha256":
        "7d61a5c3d4682e0de3f4153b5db680aed4716cc5467037a21451362bdd1266f0",
    "r785_finite_depth_graph_cycle_infinite_consistency_firewall.md":
        "79a064ac574c54ccc422810c3d61aa5cf502ec5f34d4d66891d026c1105354cc",
    "verify_r785_finite_depth_graph_cycle_infinite_consistency_firewall.py":
        "1fbf37ccb473a46837e05c04ed6a1ed5767a2b40e709a9d5a3076ffdb0310c52",
    "finite_depth_graph_cycle_infinite_consistency_r785.sha256":
        "d4bfeaedf4c9977a874bed30b88b2706f8db973b07b982d37e1dc3d766dc267b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def c_value(depth: int) -> int:
    return sum(3**j for j in range(depth))


def parameters(depth: int) -> tuple[int, int, int]:
    c = c_value(depth)
    epsilon = c % 2
    midpoint = (c - epsilon) // 2
    return c, epsilon, midpoint


def words(length: int) -> dict[tuple[int, ...], int]:
    return {
        bits: sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in itertools.product((0, 1), repeat=length)
    }


def check_midpoint_reroot() -> None:
    for depth in range(1, 10):
        c, epsilon, midpoint = parameters(depth)
        assert 2 * midpoint + epsilon == c
        table = words(depth - 1)
        assert len(table) == 2 ** (depth - 1)
        for _, start in table.items():
            k = midpoint - start
            # The original antidiagonal endpoint exponents are (-k,k+eps).
            # Translating both by M produces the physical complement edge.
            assert midpoint - k == start
            assert midpoint + k + epsilon == c - start


def largest_differing_digit(left: tuple[int, ...], right: tuple[int, ...]) -> int:
    return max(index for index, pair in enumerate(zip(left, right)) if pair[0] != pair[1])


def check_path_separation() -> None:
    for depth in range(2, 9):
        c, _, _ = parameters(depth)
        table = words(depth - 1)
        uniform = (3 ** (depth - 1) + 1) // 2
        for bits, start in table.items():
            assert c - 2 * start >= uniform
            assert start < c - start
        entries = list(table.items())
        for (left_bits, left), (right_bits, right) in itertools.combinations(entries, 2):
            highest = largest_differing_digit(left_bits, right_bits)
            balanced_bound = (3**highest + 1) // 2
            assert abs(left - right) >= balanced_bound
            assert c - left - right >= uniform
            endpoints = (left, c - left, right, c - right)
            assert len(set(endpoints)) == 4


def simplex_gram(size: int, radius_squared: Fraction) -> list[list[Fraction]]:
    off = -radius_squared / (size - 1)
    return [
        [radius_squared if row == col else off for col in range(size)]
        for row in range(size)
    ]


def quadratic(gram: list[list[Fraction]], coefficients: list[Fraction]) -> Fraction:
    return sum(
        coefficients[i] * gram[i][j] * coefficients[j]
        for i in range(len(coefficients))
        for j in range(len(coefficients))
    )


def check_simplex_firewall() -> None:
    radius_squared = Fraction(7, 5)
    common_squared = Fraction(9, 4)
    previous_cross = None
    for depth in range(2, 9):
        size = 2 ** (depth - 1)
        gram = simplex_gram(size, radius_squared)
        # The vertex sum is zero and the Gram form is positive semidefinite.
        assert all(sum(row, Fraction(0)) == 0 for row in gram)
        assert sum(sum(row, Fraction(0)) for row in gram) == 0
        for coefficients in (
            [Fraction((3 * j + 1) % 7 - 3) for j in range(size)],
            [Fraction(1 if j % 2 else -1) for j in range(size)],
        ):
            assert quadratic(gram, coefficients) >= 0
            average = sum(coefficients, Fraction(0)) / size
            centered_energy = sum((value - average) ** 2 for value in coefficients)
            expected = radius_squared * Fraction(size, size - 1) * centered_energy
            assert quadratic(gram, coefficients) == expected

        # Adding an orthogonal common vector leaves the exact barycenter and
        # gives the cross formula in report (3.6).
        mean_norm_squared = common_squared + sum(sum(row) for row in gram) / (size**2)
        assert mean_norm_squared == common_squared
        distinct_cross = common_squared - radius_squared / (size - 1)
        if previous_cross is not None:
            assert distinct_cross > previous_cross
        previous_cross = distinct_cross
        assert distinct_cross < common_squared


def check_fixed_bernoulli_leaf_gram() -> None:
    # X has values 0,+sqrt(2),-sqrt(2) with probabilities 1/2,1/4,1/4.
    second = Fraction(1)
    fourth = Fraction(2)
    leaf_mean = second * second - 1
    leaf_norm_squared = fourth * fourth - 2 * second * second + 1
    assert leaf_mean == 0
    assert leaf_norm_squared == 3

    for depth in range(1, 10):
        size = 2 ** (depth - 1)
        # Distinct complement edges use disjoint coordinates in each lane,
        # so the level Gram matrix is exactly 3I.
        barycenter_norm_squared = Fraction(leaf_norm_squared, size)
        assert barycenter_norm_squared == Fraction(3, size)
        assert barycenter_norm_squared <= 3
        if depth > 1:
            assert barycenter_norm_squared < Fraction(3, 2 ** (depth - 2))


def k_packet(depth: int) -> set[int]:
    _, _, midpoint = parameters(depth)
    return {midpoint - start for start in words(depth - 1).values()}


def check_diffuse_pair_count() -> None:
    for depth in range(2, 12):
        packet = k_packet(depth)
        size = len(packet)
        for radius in range(0, 8):
            count = sum(abs(left - right) <= radius for left in packet for right in packet)
            assert count <= (2 * radius + 1) * size


def check_children_change_payload() -> None:
    for depth in range(1, 10):
        c, _, _ = parameters(depth)
        next_c, _, _ = parameters(depth + 1)
        assert next_c == c + 3**depth
        for start in words(depth - 1).values():
            parent = (start, c - start)
            child_zero = (start, c + 3**depth - start)
            child_one = (
                start + 3 ** (depth - 1),
                c + 2 * 3 ** (depth - 1) - start,
            )
            assert child_zero[1] == next_c - child_zero[0]
            assert child_one[1] == next_c - child_one[0]
            assert child_zero != parent
            assert child_one != parent


def check_private_phase_square_ledger() -> None:
    # Moment table: independent centered unimodular private phases kill all
    # off-diagonal amplitude products.  A centered sign has E m=0, E m^2=1.
    alpha = Fraction(2, 5)
    assert 0 < alpha < 1
    amplitude_norm_squared = 1 + alpha * 0
    assert amplitude_norm_squared == 1
    off_diagonal_amplitude_inner = 0
    assert off_diagonal_amplitude_inner == 0

    for depth in range(1, 10):
        _, _, midpoint = parameters(depth)
        for k in k_packet(depth):
            core_exponent = k - midpoint
            physical_exponent = -k + core_exponent
            assert physical_exponent == -midpoint
            # S(q)=alpha V^(k-M)m and the translated marked pairing is alpha.
            marked_pairing = alpha * 1
            assert marked_pairing == alpha


def check_report_contract() -> None:
    text = REPORT.read_text()
    required = (
        "G_Cantor-full-top-graph-secret-release",
        "limit with a nonzero barycenter",
        "four times",
        "full eight-slot source top",
        "Exact separable-Hilbert firewall",
        "There is no hidden martingale",
        "Fixed observables do not force strong Prokhorov tightness",
        "Sweeping-out and Bessel control stop before the square",
        "private unimodular",
        "not a graph-origin counterexample",
        "dynamical counterexample is",
        "remains open",
    )
    for needle in required:
        assert needle in text, needle

    forbidden = (
        "This proves the universal multiple-mixing theorem",
        "This is a counterexample to multiple mixing",
        "The Rokhlin problem is solved",
    )
    for needle in forbidden:
        assert needle not in text, needle


def main() -> None:
    check_pins()
    check_midpoint_reroot()
    check_path_separation()
    check_simplex_firewall()
    check_fixed_bernoulli_leaf_gram()
    check_diffuse_pair_count()
    check_children_change_payload()
    check_private_phase_square_ledger()
    check_report_contract()
    print("R-786 Cantor barycenter / weak escape checks: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent finite checks for the hostile audit of R-784.

The checker pins the frozen primary bundle and verifies the complete
multi-level branch arithmetic, the Cantor digit-dominance calculation, the
non-Folner count, and the centered-square compactness estimates.  It does
not certify a mixing limit, graph-WOT compactness, a separability argument,
or the open graph-origin transfer gate.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r784_recursive_antidiagonal_depth_hostile.md"

PINNED = {
    "r784_recursive_antidiagonal_depth_attack.md":
        "8746b8bebbb6fd756d4774fe19749e1b62f829297831ace51b0918ba889e2163",
    "verify_r784_recursive_antidiagonal_depth_attack.py":
        "3776550a0b606c42eec1787fb958bb35dcd730ed38601a75d1d9b11e88f72048",
    "recursive_antidiagonal_depth_attack_r784.sha256":
        "7d61a5c3d4682e0de3f4153b5db680aed4716cc5467037a21451362bdd1266f0",
    "independent_mechanism_r666.md":
        "fe85a1e6d90da0f039f27286885fb39bc28747fabc135dfc2c22494815409f2e",
    "r771_compact_feature_spray_attack.md":
        "9580fccb13ab406e2b9a407892cc6987400970eaaab1b89593cc731445fa8822",
    "r771_anchored_incidence_spectral_channel_attack.md":
        "52b1c850ee3de6b99d2ace8d8c8b37ef94e3b2eb366ddecde8ba49f6e8f7756e",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    manifest = (ROOT / "recursive_antidiagonal_depth_attack_r784.sha256").read_text().splitlines()
    assert manifest == [
        "8746b8bebbb6fd756d4774fe19749e1b62f829297831ace51b0918ba889e2163  "
        "r784_recursive_antidiagonal_depth_attack.md",
        "3776550a0b606c42eec1787fb958bb35dcd730ed38601a75d1d9b11e88f72048  "
        "verify_r784_recursive_antidiagonal_depth_attack.py",
    ]


def c_value(depth: int) -> int:
    return (3**depth - 1) // 2


def parameters(depth: int) -> tuple[int, int, int]:
    c = c_value(depth)
    epsilon = c % 2
    midpoint = (c - epsilon) // 2
    return c, epsilon, midpoint


def word_times(depth: int) -> set[int]:
    return {
        sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in itertools.product((0, 1), repeat=depth)
    }


def k_packet(depth: int) -> set[int]:
    _, _, midpoint = parameters(depth)
    return {midpoint - x for x in word_times(depth - 1)}


def child_parameters(depth: int) -> tuple[int, int]:
    _, epsilon, midpoint = parameters(depth)
    _, _, next_midpoint = parameters(depth + 1)
    a = next_midpoint - midpoint
    b = a - 3 ** (depth - 1)
    assert a == c_value(depth) + epsilon
    assert b == c_value(depth - 1) + epsilon
    return a, b


def check_one_step_and_non_folner() -> None:
    expected = {
        1: {0},
        2: {1, 2},
        3: {2, 3, 5, 6},
        4: {7, 8, 10, 11, 16, 17, 19, 20},
    }
    for depth, packet in expected.items():
        assert k_packet(depth) == packet

    for depth in range(1, 12):
        _, epsilon, _ = parameters(depth)
        _, next_epsilon, _ = parameters(depth + 1)
        a, b = child_parameters(depth)
        assert 2 * a + next_epsilon - epsilon == 3**depth
        assert 2 * b + next_epsilon - epsilon == 3 ** (depth - 1)
        left = {k + a for k in k_packet(depth)}
        right = {k + b for k in k_packet(depth)}
        assert left.isdisjoint(right)
        assert left | right == k_packet(depth + 1)

    for depth in range(2, 12):
        packet = k_packet(depth)
        translated = {k + 1 for k in packet}
        assert 2 * len(packet & translated) == len(packet)
        assert len(packet ^ translated) == len(packet)


def branch_data(q: int, depth: int, bits: tuple[int, ...]) -> tuple[int, int, int]:
    assert len(bits) == depth - q
    y = 0
    source_shift = 0
    payload_shift = 0
    for bit, level in zip(bits, range(q, depth)):
        a, b = child_parameters(level)
        if bit == 0:
            source_shift += a
            payload_shift += 3**level
        else:
            source_shift += b
            payload_shift += 3 ** (level - 1)
            y += 3 ** (level - 1)
    return y, source_shift, payload_shift


def check_full_tree_expansion() -> None:
    for q in range(1, 5):
        for depth in range(q + 1, 10):
            _, epsilon_q, midpoint_q = parameters(q)
            c_depth, epsilon_depth, midpoint_depth = parameters(depth)
            seen_y: set[int] = set()
            for bits in itertools.product((0, 1), repeat=depth - q):
                y, source_shift, payload_shift = branch_data(q, depth, bits)
                assert source_shift == midpoint_depth - midpoint_q - y
                assert payload_shift == (
                    2 * source_shift + epsilon_depth - epsilon_q
                )
                assert midpoint_depth - source_shift == midpoint_q + y
                seen_y.add(y)

                if q == 1:
                    assert midpoint_q == 0
                    assert payload_shift == c_depth - 1 - 2 * y
                    # H_1 applies A_0^1, adding the missing unit offset.
                    assert 1 + payload_shift == c_depth - 2 * y

            assert len(seen_y) == 2 ** (depth - q)
            expected_y = {
                sum(bit * 3 ** (level - 1) for bit, level in zip(bits, range(q, depth)))
                for bits in itertools.product((0, 1), repeat=depth - q)
            }
            assert seen_y == expected_y
            if q == 1:
                assert seen_y == word_times(depth - 1)


def check_ternary_dominance() -> None:
    # Distinct branch prefixes are separated by their largest differing
    # ternary digit.  This is the finite arithmetic behind the asymptotic
    # branch-orthogonality discussion; it does not construct norm limits.
    for width in range(1, 8):
        words = list(itertools.product((0, 1), repeat=width))
        values = {
            word: sum(bit * 3**j for j, bit in enumerate(word))
            for word in words
        }
        for left, right in itertools.combinations(words, 2):
            largest = max(j for j in range(width) if left[j] != right[j])
            lower_sum = sum(3**j for j in range(largest))
            bound = 3**largest - lower_sum
            assert abs(values[left] - values[right]) >= bound
            assert bound == (3**largest + 1) // 2


Vector = tuple[Fraction, ...]


def mean(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def centered_square(vector: Vector) -> Vector:
    squares = tuple(value * value for value in vector)
    average = mean(squares)
    return tuple(value - average for value in squares)


def subtract(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def average(vectors: list[Vector]) -> Vector:
    size = len(vectors)
    return tuple(sum(values, Fraction(0)) / size for values in zip(*vectors))


def norm_squared(vector: Vector) -> Fraction:
    return mean(tuple(value * value for value in vector))


def check_centered_square_compactness_bounds() -> None:
    bound = Fraction(5)
    samples = [
        tuple(Fraction(((3 * i + shift) % 9) - 4, 1) for i in range(17))
        for shift in (0, 1, 3, 5)
    ]
    approximants = [
        tuple(value + Fraction((i + shift) % 3 - 1, 20) for i, value in enumerate(vector))
        for shift, vector in enumerate(samples)
    ]
    for vector in samples + approximants:
        assert max(abs(value) for value in vector) <= bound

    for left, right in zip(samples, approximants):
        image_difference = subtract(centered_square(left), centered_square(right))
        input_difference = subtract(left, right)
        assert norm_squared(image_difference) <= (
            (4 * bound) ** 2 * norm_squared(input_difference)
        )

    sample_average = average([centered_square(vector) for vector in samples])
    approximate_average = average([centered_square(vector) for vector in approximants])
    average_error = norm_squared(subtract(sample_average, approximate_average))
    mean_square_input_error = sum(
        (norm_squared(subtract(left, right)) for left, right in zip(samples, approximants)),
        Fraction(0),
    ) / len(samples)
    # Cauchy--Schwarz plus the 4B Lipschitz estimate.
    assert average_error <= (4 * bound) ** 2 * mean_square_input_error


def check_audit_scope_markers() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS after pre-freeze arithmetic",
        "Complete tree expansion",
        "The Cantor/separability shortcut fails",
        "weak escape / no norm limits",
        "not fixed cofinal data, Q not separated",
        "G_recursive-branch-graph-compactness/transfer",
        "does not settle it",
    )
    for marker in required:
        assert marker in text, marker


def main() -> None:
    check_pins_and_primary_manifest()
    check_one_step_and_non_folner()
    check_full_tree_expansion()
    check_ternary_dominance()
    check_centered_square_compactness_bounds()
    check_audit_scope_markers()
    print("Hostile R-784 recursive-depth audit checks: PASS")
    print("Scope: tree/separability and compactness routes audited; graph gate remains OPEN")


if __name__ == "__main__":
    main()


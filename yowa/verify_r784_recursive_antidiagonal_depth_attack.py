#!/usr/bin/env python3
"""Exact finite checks for the R-784 recursive antidiagonal-depth audit.

The checker certifies the ternary/midpoint recursion, its full gauge and
marked-scalar identities, the non-Folner count, and the finite stress
calculations.  It does not certify a mixing limit, graph-WOT provenance, or
the open compactness/transfer gate.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r784_recursive_antidiagonal_depth_attack.md"

PINNED = {
    "independent_mechanism_r666.md":
        "fe85a1e6d90da0f039f27286885fb39bc28747fabc135dfc2c22494815409f2e",
    "r771_compact_feature_spray_attack.md":
        "9580fccb13ab406e2b9a407892cc6987400970eaaab1b89593cc731445fa8822",
    "r771_anchored_incidence_spectral_channel_attack.md":
        "52b1c850ee3de6b99d2ace8d8c8b37ef94e3b2eb366ddecde8ba49f6e8f7756e",
    "r781_antidiagonal_midpoint_graph_release_attack.md":
        "194998d005e6a6615b29899a4e8d67e5dab722ac490fb47c952ea7f4ebb4ba47",
    "r782_invariant_reroot_mirror_tail_attack.md":
        "834257dd177e3038f06a60704af4b9e3b59f1111d9ed78ff181a09639fb4c9a2",
    "r783_literal_coboundary_global_mirror_sum_attack.md":
        "50e2fbb148988e3b7703c525c93b9d39a723c18b33c65d53820038d552cc30e8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def c_value(depth: int) -> int:
    return sum(3**j for j in range(depth))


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


def check_integer_recursion() -> None:
    expected = {
        1: {0},
        2: {1, 2},
        3: {2, 3, 5, 6},
        4: {7, 8, 10, 11, 16, 17, 19, 20},
    }
    for depth, packet in expected.items():
        assert k_packet(depth) == packet

    for depth in range(1, 13):
        c, epsilon, midpoint = parameters(depth)
        assert c == (3**depth - 1) // 2
        assert epsilon == depth % 2
        assert 2 * midpoint + epsilon == c

        packet = k_packet(depth)
        starts = word_times(depth - 1)
        assert len(packet) == 2 ** (depth - 1)
        assert packet == {midpoint - start for start in starts}
        assert min(packet) == midpoint - c_value(depth - 1)
        assert 4 * min(packet) == 3 ** (depth - 1) + 1 - 2 * epsilon
        for start in starts:
            k = midpoint - start
            end = c - start
            assert start == midpoint - k
            assert end == midpoint + k + epsilon
            assert end - start == 2 * k + epsilon
            reversed_k = -k - epsilon
            assert end == midpoint - reversed_k
            assert start == midpoint + reversed_k + epsilon

    for depth in range(1, 12):
        c, epsilon, midpoint = parameters(depth)
        _, next_epsilon, next_midpoint = parameters(depth + 1)
        a = next_midpoint - midpoint
        b = a - 3 ** (depth - 1)
        assert next_epsilon == 1 - epsilon
        assert a == c + epsilon
        assert b == c_value(depth - 1) + epsilon
        assert 2 * a + next_epsilon - epsilon == 3**depth
        assert 2 * b + next_epsilon - epsilon == 3 ** (depth - 1)
        left = {k + a for k in k_packet(depth)}
        right = {k + b for k in k_packet(depth)}
        assert left.isdisjoint(right)
        assert left | right == k_packet(depth + 1)


def check_non_folner_count() -> None:
    for depth in range(2, 13):
        packet = k_packet(depth)
        shifted = {k + 1 for k in packet}
        assert len(packet & shifted) * 2 == len(packet)
        assert len(packet ^ shifted) == len(packet)
        # The l1 distance of the two uniform probability masses is one.
        l1_distance = Fraction(len(packet ^ shifted), len(packet))
        assert l1_distance == 1


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    q = len(vector)
    return tuple(vector[(index + amount) % q] for index in range(q))


def pointwise(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def scale(scalar: Fraction, vector: Vector) -> Vector:
    return tuple(scalar * value for value in vector)


def mean(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return mean(pointwise(left, right))


def norm_squared(vector: Vector) -> Fraction:
    return inner(vector, vector)


def centered_square(vector: Vector) -> Vector:
    square = pointwise(vector, vector)
    return tuple(value - mean(square) for value in square)


def markov_q(vector: Vector) -> Vector:
    # A nonmultiplicative circulant Markov operator; it commutes with shift.
    return scale(Fraction(1, 2), add(vector, shift(vector, 1)))


def a_vector(k: int, offset: int, f: Vector, g: Vector) -> Vector:
    return pointwise(shift(f, -k), shift(g, k + offset))


def phi(k: int, offset: int, f: Vector, g: Vector) -> Vector:
    response = markov_q(a_vector(k, offset, f, g))
    return centered_square(response)


def h_vector(depth: int, f: Vector, g: Vector) -> Vector:
    _, epsilon, _ = parameters(depth)
    vectors = [phi(k, epsilon, f, g) for k in k_packet(depth)]
    total = tuple(Fraction(0) for _ in f)
    for vector in vectors:
        total = add(total, vector)
    return scale(Fraction(1, len(vectors)), total)


def check_full_functional_recursion() -> None:
    q = 43
    f = tuple(Fraction(((7 * j + 3) % 11) - 5, 7) for j in range(q))
    g = tuple(Fraction(((5 * j + 1) % 13) - 6, 9) for j in range(q))
    m = tuple(Fraction(((3 * j + 2) % 7) - 3, 5) for j in range(q))
    m = tuple(value - mean(m) for value in m)

    # Check the raw exponent/gauge identity and the centered-square recursion.
    for depth in range(1, 6):
        _, epsilon, midpoint = parameters(depth)
        _, next_epsilon, next_midpoint = parameters(depth + 1)
        a = next_midpoint - midpoint
        b = a - 3 ** (depth - 1)
        branches = ((a, 3**depth), (b, 3 ** (depth - 1)))
        for k in k_packet(depth):
            assert shift(phi(k, epsilon, f, g), 1) == phi(
                k - 1, epsilon, f, shift(g, 2)
            )
            for child_shift, payload_shift in branches:
                direct = a_vector(k + child_shift, next_epsilon, f, g)
                gauged = shift(
                    a_vector(k, epsilon, f, shift(g, payload_shift)),
                    -child_shift,
                )
                assert direct == gauged

        translated_h = shift(h_vector(depth, f, g), 1)
        translated_sum = tuple(Fraction(0) for _ in f)
        for k in k_packet(depth):
            translated_sum = add(
                translated_sum,
                phi(k - 1, epsilon, f, shift(g, 2)),
            )
        translated_sum = scale(Fraction(1, len(k_packet(depth))), translated_sum)
        assert translated_h == translated_sum

        # Exact Hilbert-energy expansion in the moving payloads R_k.
        packet = k_packet(depth)
        r_vectors = {
            k: phi(0, epsilon, f, shift(g, 2 * k))
            for k in packet
        }
        for k in packet:
            assert phi(k, epsilon, f, g) == shift(r_vectors[k], -k)
        energy = sum(
            inner(r_vectors[k], shift(r_vectors[l], k - l))
            for k in packet
            for l in packet
        ) / (len(packet) ** 2)
        assert energy == norm_squared(h_vector(depth, f, g))

        left = h_vector(depth + 1, f, g)
        right = scale(
            Fraction(1, 2),
            add(
                shift(h_vector(depth, f, shift(g, 3**depth)), -a),
                shift(h_vector(depth, f, shift(g, 3 ** (depth - 1))), -b),
            ),
        )
        assert left == right

        # Exact marked scalar recursion.
        c_left = inner(shift(m, -next_midpoint), left)
        c_right = Fraction(1, 2) * (
            inner(
                shift(m, -midpoint),
                h_vector(depth, f, shift(g, 3**depth)),
            )
            + inner(
                shift(m, -(midpoint + 3 ** (depth - 1))),
                h_vector(depth, f, shift(g, 3 ** (depth - 1))),
            )
        )
        assert c_left == c_right


def check_centered_square_lipschitz() -> None:
    q = tuple(Fraction(((5 * j + 1) % 17) - 8, 9) for j in range(31))
    r = tuple(Fraction(((7 * j + 4) % 19) - 9, 10) for j in range(31))
    bound = max(max(map(abs, q)), max(map(abs, r)))
    difference = tuple(a - b for a, b in zip(centered_square(q), centered_square(r)))
    input_difference = tuple(a - b for a, b in zip(q, r))
    assert norm_squared(difference) <= (4 * bound) ** 2 * norm_squared(input_difference)


def antidiagonal_fourier(modulus: int, a: int, b: int) -> int:
    return int((a - b) % modulus == 0)


def reflection_conjugate(modulus: int, n: int, basis_index: int) -> int:
    # U^n R U^-n maps e_k to e_(2n-k).
    return (2 * n - basis_index) % modulus


def check_r666_stress() -> None:
    modulus = 1009
    for depth in range(1, 8):
        packet = k_packet(depth)
        assert sum(antidiagonal_fourier(modulus, k, k) for k in packet) == len(packet)

    fixed = 17
    assert all(antidiagonal_fourier(modulus, a, fixed) == 0 for a in range(100, 200))
    assert all(antidiagonal_fourier(modulus, fixed, b) == 0 for b in range(100, 200))

    n = 23
    # R(U^n R U^-n) and (U^n R U^-n)R shift in opposite directions.
    for k in range(modulus):
        r_then_rn = (-reflection_conjugate(modulus, n, k)) % modulus
        rn_then_r = reflection_conjugate(modulus, n, (-k) % modulus)
        assert r_then_rn == (k - 2 * n) % modulus
        assert rn_then_r == (k + 2 * n) % modulus
    assert any(
        (k - 2 * n) % modulus != (k + 2 * n) % modulus
        for k in range(modulus)
    )


def check_same_t_moving_vector_stress() -> None:
    # Finite support version of S^n -> 0 WOT on each fixed catalogue while
    # the moving vector S^-n e_0 follows the graph power exactly.
    fixed_catalogue = set(range(-5, 6))
    for n in (20, 40, 80, 160):
        shifted_catalogue = {index + n for index in fixed_catalogue}
        assert shifted_catalogue.isdisjoint(fixed_catalogue)
        moving_input_location = -n
        output_location = moving_input_location + n
        assert output_location == 0


def sign_sum_distribution(length: int) -> dict[int, Fraction]:
    return {
        2 * plus - length: Fraction(comb(length, plus), 2**length)
        for plus in range(length + 1)
    }


def clipped(value: Fraction) -> Fraction:
    return max(Fraction(-1), min(Fraction(1), value))


def clipped_moment(length: int, power: int) -> Fraction:
    # length is a square below, so sqrt(length) is integral.
    root = int(length**0.5)
    assert root * root == length
    return sum(
        probability * clipped(Fraction(total, root)) ** power
        for total, probability in sign_sum_distribution(length).items()
    )


def clipped_shift_difference(length: int, amount: int) -> Fraction:
    root = int(length**0.5)
    assert root * root == length
    shared = sign_sum_distribution(length - amount)
    boundary = sign_sum_distribution(amount)
    answer = Fraction(0)
    for common_sum, p_common in shared.items():
        for left_sum, p_left in boundary.items():
            for right_sum, p_right in boundary.items():
                left = clipped(Fraction(common_sum + left_sum, root))
                right = clipped(Fraction(common_sum + right_sum, root))
                answer += p_common * p_left * p_right * (left - right) ** 2
    return answer


def check_clipped_block_cutoff_ingredients() -> None:
    length = 16
    second = clipped_moment(length, 2)
    fourth = clipped_moment(length, 4)
    assert second > 0
    # After L2 normalization, the square is nonconstant.
    assert fourth > second * second
    h_norm_sq = (fourth / (second * second)) ** 2 - 1
    assert h_norm_sq > 0

    for amount in (1, 2, 3, 4):
        difference = clipped_shift_difference(length, amount)
        # One-Lipschitz clipping and cancellation of the common block.
        assert difference <= Fraction(2 * amount, length)
        normalized_difference = difference / second
        assert normalized_difference > 0


def check_report_scope_markers() -> None:
    text = REPORT.read_text()
    required = (
        "K_(d+1)=(K_d+a_d) disjoint_union (K_d+b_d)",
        "H_(d+1)(xi)",
        "G_recursive-branch-graph-compactness/transfer",
        "R-666 anti-diagonal",
        "data depend on D, Q not separated graph",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for marker in required:
        assert marker in text, marker


def main() -> None:
    check_pins()
    check_integer_recursion()
    check_non_folner_count()
    check_full_functional_recursion()
    check_centered_square_lipschitz()
    check_r666_stress()
    check_same_t_moving_vector_stress()
    check_clipped_block_cutoff_ingredients()
    check_report_scope_markers()
    print("R-784 recursive antidiagonal-depth checks: PASS")
    print("Scope: exact finite identities/stresses only; graph compactness gate remains OPEN")


if __name__ == "__main__":
    main()

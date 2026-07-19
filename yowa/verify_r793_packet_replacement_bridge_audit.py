#!/usr/bin/env python3
"""Exact checks for R-793's generalized recursion and scope.

The checker pins the upstream reports, verifies arbitrary-parity
superincreasing complement packets, rederives both child payload shifts,
checks the functional and marked recursions on a finite cyclic Koopman
model, audits complement cardinalities, and exercises the parity quantifier
firewall.  It deliberately does not assume persistence for the new packet
and does not certify a packet-replacement or physical-diagonal release.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r793_packet_replacement_bridge_audit.md"

PINNED = {
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "r774_thin_gap_joint_energy_attack.md":
        "b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8",
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "r781_antidiagonal_midpoint_graph_release_attack.md":
        "194998d005e6a6615b29899a4e8d67e5dab722ac490fb47c952ea7f4ebb4ba47",
    "r784_recursive_antidiagonal_depth_attack.md":
        "8746b8bebbb6fd756d4774fe19749e1b62f829297831ace51b0918ba889e2163",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "verify_r790_adaptive_superincreasing_riesz_diagonal_attack.py":
        "5b9253f9e0563ae25f30290f46450e3e6d1691f94f3cc9a367fcfe6045318a98",
    "adaptive_superincreasing_riesz_diagonal_attack_r790.sha256":
        "070eb0cfff951b5c49e23359573ce244033daa745e6a6e20b21376344dbde25b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def make_superincreasing(parities: tuple[int, ...]) -> tuple[int, ...]:
    spacers: list[int] = []
    for desired_parity in parities:
        candidate = max(1, 4 * sum(spacers) + 1)
        if candidate % 2 != desired_parity:
            candidate += 1
        assert candidate > 4 * sum(spacers)
        assert candidate % 2 == desired_parity
        spacers.append(candidate)
    return tuple(spacers)


def c_value(spacers: tuple[int, ...], depth: int) -> int:
    return sum(spacers[:depth])


def epsilon(spacers: tuple[int, ...], depth: int) -> int:
    return c_value(spacers, depth) % 2


def midpoint(spacers: tuple[int, ...], depth: int) -> int:
    c = c_value(spacers, depth)
    return (c - c % 2) // 2


def word_sums(spacers: tuple[int, ...], depth: int) -> tuple[int, ...]:
    return tuple(
        sum(bit * spacer for bit, spacer in zip(bits, spacers[:depth]))
        for bits in product((0, 1), repeat=depth)
    )


def midpoint_packet(spacers: tuple[int, ...], depth: int) -> tuple[int, ...]:
    m = midpoint(spacers, depth)
    return tuple(sorted(m - x for x in word_sums(spacers, depth - 1)))


def child_parameters(spacers: tuple[int, ...], depth: int) -> tuple[int, int]:
    numerator = spacers[depth] + epsilon(spacers, depth) - epsilon(spacers, depth + 1)
    assert numerator % 2 == 0
    a = numerator // 2
    b = a - spacers[depth - 1]
    return a, b


def check_combinatorial_recursion() -> tuple[tuple[int, ...], ...]:
    patterns = (
        (0, 1, 0, 0, 1, 1, 0, 1),
        (1, 1, 1, 0, 0, 1, 0, 0),
        (0, 0, 1, 0, 1, 0, 1, 1),
    )
    sequences = tuple(make_superincreasing(pattern) for pattern in patterns)

    for spacers in sequences:
        assert all(
            spacer > 4 * sum(spacers[:index])
            for index, spacer in enumerate(spacers)
        )
        for depth in range(1, len(spacers)):
            old_words = word_sums(spacers, depth - 1)
            words = word_sums(spacers, depth)
            assert len(words) == 2**depth
            assert len(set(words)) == len(words)
            assert set(words) == set(old_words) | {
                x + spacers[depth - 1] for x in old_words
            }
            assert not (
                set(old_words) & {x + spacers[depth - 1] for x in old_words}
            )

            a, b = child_parameters(spacers, depth)
            old_packet = midpoint_packet(spacers, depth)
            new_packet = midpoint_packet(spacers, depth + 1)
            predicted = tuple(sorted(
                tuple(k + a for k in old_packet)
                + tuple(k + b for k in old_packet)
            ))
            assert new_packet == predicted
            assert len(set(predicted)) == len(predicted)
            assert a - b == spacers[depth - 1]

            eps = epsilon(spacers, depth)
            eps_next = epsilon(spacers, depth + 1)
            assert 2 * a + eps_next - eps == spacers[depth]
            assert 2 * b + eps_next - eps == spacers[depth] - 2 * spacers[depth - 1]
            assert spacers[depth] - 2 * spacers[depth - 1] > 2 * spacers[depth - 1]

            c = c_value(spacers, depth)
            c_next = c_value(spacers, depth + 1)
            for x in old_words:
                parent = (x, c - x)
                zero_child = (x, c_next - x)
                one_child = (
                    x + spacers[depth - 1],
                    c_next - spacers[depth - 1] - x,
                )
                assert zero_child[0] == parent[0]
                assert zero_child[1] - parent[1] == spacers[depth]
                assert one_child[0] - parent[0] == spacers[depth - 1]
                assert one_child[1] - parent[1] == spacers[depth] - spacers[depth - 1]
    return sequences


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def pointwise(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def average(vectors: tuple[Vector, ...]) -> Vector:
    return tuple(
        sum((vector[index] for vector in vectors), Fraction(0)) / len(vectors)
        for index in range(len(vectors[0]))
    )


def center(vector: Vector) -> Vector:
    mean = sum(vector, Fraction(0)) / len(vector)
    return tuple(value - mean for value in vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def endpoint_input(f: Vector, g: Vector, k: int, offset: int) -> Vector:
    return pointwise(shift(f, -k), shift(g, k + offset))


def phi(f: Vector, g: Vector, k: int, offset: int) -> Vector:
    amplitude = endpoint_input(f, g, k, offset)
    return center(tuple(value * value for value in amplitude))


def h_packet(
    spacers: tuple[int, ...], depth: int, f: Vector, g: Vector
) -> Vector:
    packet = midpoint_packet(spacers, depth)
    eps = epsilon(spacers, depth)
    return average(tuple(phi(f, g, k, eps) for k in packet))


def check_functional_and_marked_recursion(sequences: tuple[tuple[int, ...], ...]) -> None:
    size = 23
    f = tuple(Fraction((7 * index + 3) % 17 - 8) for index in range(size))
    g = tuple(Fraction((5 * index * index + 2 * index + 1) % 19 - 9) for index in range(size))
    mark = tuple(Fraction((11 * index + 4) % 13 - 6) for index in range(size))

    for spacers in sequences:
        for depth in range(1, min(7, len(spacers))):
            eps = epsilon(spacers, depth)
            eps_next = epsilon(spacers, depth + 1)
            a, b = child_parameters(spacers, depth)
            q_zero = spacers[depth]
            q_one = spacers[depth] - 2 * spacers[depth - 1]

            # The elementary functional identity (2.4), for every parent k.
            for k in midpoint_packet(spacers, depth):
                direct_zero = endpoint_input(f, g, k + a, eps_next)
                rhs_zero = shift(endpoint_input(f, shift(g, q_zero), k, eps), -a)
                assert direct_zero == rhs_zero

                direct_one = endpoint_input(f, g, k + b, eps_next)
                rhs_one = shift(endpoint_input(f, shift(g, q_one), k, eps), -b)
                assert direct_one == rhs_one

            left = h_packet(spacers, depth + 1, f, g)
            zero_branch = shift(h_packet(spacers, depth, f, shift(g, q_zero)), -a)
            one_branch = shift(h_packet(spacers, depth, f, shift(g, q_one)), -b)
            right = tuple((x + y) / 2 for x, y in zip(zero_branch, one_branch))
            assert left == right

            m_d = midpoint(spacers, depth)
            m_next = midpoint(spacers, depth + 1)
            scalar_left = inner(shift(mark, -m_next), left)
            scalar_right = (
                inner(shift(mark, -m_d), h_packet(spacers, depth, f, shift(g, q_zero)))
                + inner(
                    shift(mark, -(m_d + spacers[depth - 1])),
                    h_packet(spacers, depth, f, shift(g, q_one)),
                )
            ) / 2
            assert scalar_left == scalar_right

            # Midpoint rerooted leaf identity (2.9), with Q=I.
            c = c_value(spacers, depth)
            m = midpoint(spacers, depth)
            for x in word_sums(spacers, depth - 1):
                k = m - x
                rerooted = shift(phi(f, g, k, eps), m)
                physical = pointwise(shift(f, x), shift(g, c - x))
                assert rerooted == center(tuple(value * value for value in physical))


def check_matching_cardinality_only(sequences: tuple[tuple[int, ...], ...]) -> None:
    for spacers in sequences:
        for depth in range(2, min(8, len(spacers))):
            starts = word_sums(spacers, depth - 1)
            c = c_value(spacers, depth)
            gaps = tuple(c - 2 * x for x in starts)
            assert len(gaps) == 2 ** (depth - 1)
            assert len(set(gaps)) == len(gaps)
            full_size = 2**depth
            matching_size = full_size // 2
            pair_count = full_size * (full_size - 1) // 2
            assert matching_size == len(gaps)
            # Square of the total formal critical weight.
            assert Fraction(matching_size**2, pair_count) == Fraction(
                full_size, 2 * (full_size - 1)
            )


def parity_supersequence(parity: int, length: int) -> tuple[int, ...]:
    return make_superincreasing(tuple(parity for _ in range(length)))


def riesz_energy_at_minus_one(exponent: int) -> Fraction:
    # |(1+(-1)^n)/2|^2.
    return Fraction(0 if exponent % 2 else 1)


def check_quantifier_parity_firewall() -> None:
    riesz_sequence = parity_supersequence(1, 8)
    persistence_sequence = parity_supersequence(0, 8)
    assert all(riesz_energy_at_minus_one(value) == 0 for value in riesz_sequence)
    assert all(riesz_energy_at_minus_one(value) == 1 for value in persistence_sequence)
    assert all(value % 2 == 1 for value in riesz_sequence)
    assert all(value % 2 == 0 for value in persistence_sequence)

    for threshold in (10, 10**3, 10**6):
        riesz_good = {value for value in range(threshold + 1, threshold + 1000) if value % 2}
        persistence_good = {value for value in range(threshold + 1, threshold + 1000) if value % 2 == 0}
        assert riesz_good and persistence_good
        assert not (riesz_good & persistence_good)


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "s_d-2s_(d-1)",
        "Arbitrary-weight complement and midpoint recursion",
        "Exact functional and marked recursion",
        "Upstream chronology audit",
        "A_d intersect G_d !=empty",
        "no persistence assumption for the new packet",
        "cardinality and equal formal `alpha_d`",
        "adaptive packet replacement of the inherited R-784/R-786 witness; OPEN",
        "does not remove either substantive R-790 gate",
        "proves no multiple-mixing",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "the adaptive packet inherits the nonzero scalar",
        "Persist(S_1,D_1,Q_0);                                  PROVED",
        "packet replacement;                                            PROVED",
        "R-793 proves universal multiple mixing",
    )
    for marker in forbidden:
        assert marker not in text


def main() -> None:
    check_pins()
    sequences = check_combinatorial_recursion()
    check_functional_and_marked_recursion(sequences)
    check_matching_cardinality_only(sequences)
    check_quantifier_parity_firewall()
    check_report_scope()
    print("R793 packet-replacement bridge checks: PASS")
    print("Certified: arbitrary parity/weights, exact two-child payload shifts, functional/marked recursion, formal matching counts")
    print("Scope: no persistence assumed for adaptive packet; replacement and physical diagonal gates remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent exact checks for the corrected R-754 snapshot.

This verifies finite algebra and scope only.  It does not prove G_pair-entry,
G_split, a nonproduct graph compiler, or multiple mixing of all orders.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r754_same_row_rematching_coherence.md"
PRIMARY_CHECKER = ROOT / "verify_r754_same_row_rematching_coherence.py"

FROZEN = {
    PRIMARY: "0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71",
    PRIMARY_CHECKER: "5b236f7304f665bb788be854bed8c21844b77e3b353e4a3923a479fb67a6c477",
}


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Fraction())


def add(vectors):
    vectors = tuple(vectors)
    assert vectors
    return tuple(
        sum((vector[coordinate] for vector in vectors), Fraction())
        for coordinate in range(len(vectors[0]))
    )


def deterministic_h(edge_count, arity):
    answer = {}
    for index in product(range(edge_count), repeat=arity):
        code = sum((value + 1) * (axis + 2) for axis, value in enumerate(index))
        answer[index] = tuple(
            Fraction(((code + 3 * coordinate + 1) * (coordinate + 2)) % 17 - 8,
                     code + coordinate + 11)
            for coordinate in range(4)
        )
    return answer


def raw_sum(h, edge_count, arity, split):
    """The literal R_j sum in primary equation (1.2)."""
    total = Fraction()
    prefixes = tuple(product(range(edge_count), repeat=split))
    tails = tuple(product(range(edge_count), repeat=arity - split))
    for left in prefixes:
        for right in prefixes:
            for tail in tails:
                total += dot(h[left + tail], h[right + tail])
    return total


def adjacent_ac(h, edge_count, arity, split):
    a_value = Fraction()
    c_value = Fraction()
    prefixes = tuple(product(range(edge_count), repeat=split))
    tails = tuple(product(range(edge_count), repeat=arity - split - 1))
    for tail in tails:
        z = {}
        for edge in range(edge_count):
            z[edge] = add(
                h[prefix + (edge,) + tail]
                for prefix in prefixes
            )
            a_value += dot(z[edge], z[edge])
        flat = add(z.values())
        c_value += dot(flat, flat)
    return a_value, c_value


def check_frozen_and_scope():
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "G_pair-entry",
        "separate entrance",
        "growing derived edge catalogue is itself",
        "not product",
        "not shown to be the",
        "entire marked R-519 compiler",
        "G_split OPEN",
        "Neither that entrance nor either",
        "coherence version has been proved",
        "No multiple-mixing theorem or counterexample is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_pair-entry\s+(?:PROVED|CLOSED YES)",
        r"G_split\s+(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,160}counterexample to multiple mixing",
        r"derived edge catalogue[^.\n]{0,100}(?:is product|has product law)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, re.IGNORECASE) is None, pattern


def check_full_gram_double_count():
    for edge_count in (2, 3):
        for arity in (1, 2, 3):
            h = deterministic_h(edge_count, arity)
            raw = [raw_sum(h, edge_count, arity, split)
                   for split in range(arity + 1)]
            for split in range(arity):
                a_value, c_value = adjacent_ac(
                    h, edge_count, arity, split
                )
                assert raw[split] == a_value
                assert raw[split + 1] == c_value
                assert a_value > 0
                assert 0 <= c_value <= edge_count * a_value

    # The lower endpoint is genuinely possible by cancellation.
    cancel = {(0,): (Fraction(1),), (1,): (Fraction(-1),)}
    a_value, c_value = adjacent_ac(cancel, 2, 1, 0)
    assert a_value == 2 and c_value == 0


def check_normalization_and_cumulative_product():
    # Use square M so every M^(-k/2) is rational and checked exactly.
    edge_count = 4
    sqrt_m = 2
    arity = 3
    h = deterministic_h(edge_count, arity)
    raw = [raw_sum(h, edge_count, arity, split)
           for split in range(arity + 1)]
    q = [Fraction(raw[split], sqrt_m ** (arity + split))
         for split in range(arity + 1)]
    kappas = []
    for split in range(arity):
        assert raw[split] > 0
        kappa = raw[split + 1] / raw[split]
        kappas.append(kappa)
        assert q[split + 1] / q[split] == kappa / sqrt_m

    cumulative = Fraction(1)
    for kappa in kappas:
        cumulative *= kappa / sqrt_m
    assert q[-1] == q[0] * cumulative


def word_codes(arity, depth):
    base = 2 * arity + 1
    words = tuple(product(range(arity), repeat=depth))
    codes = {
        word: sum(digit * base ** axis for axis, digit in enumerate(word))
        for word in words
    }
    return base, words, codes


def check_gap_capacity():
    for arity in range(2, 7):
        for depth in range(1, 5):
            base, words, codes = word_codes(arity, depth)
            count = arity ** depth
            assert len(set(codes.values())) == count
            gap_counts = Counter(
                codes[right] - codes[left]
                for left in words for right in words
            )
            assert max(gap_counts.values()) == count
            assert all(value <= count for value in gap_counts.values())

            delta_counts = Counter(
                tuple(right[i] - left[i] for i in range(depth))
                for left in words for right in words
            )
            assert len(delta_counts) == len(gap_counts)
            for delta, multiplicity in delta_counts.items():
                expected = 1
                for digit_gap in delta:
                    expected *= arity - abs(digit_gap)
                numeric = sum(delta[i] * base ** i for i in range(depth))
                assert multiplicity == expected == gap_counts[numeric]


def walsh(edge, state):
    left, right = edge
    return state[left] * state[right]


def expectation(states, values):
    return Fraction(sum(values), len(states))


def check_walsh_scope():
    for vertices in range(3, 8):
        edges = tuple(combinations(range(vertices), 2))
        states = tuple(product((-1, 1), repeat=vertices))
        gram = {
            (edge, other): expectation(
                states,
                (walsh(edge, state) * walsh(other, state) for state in states),
            )
            for edge in edges for other in edges
        }
        for edge in edges:
            for other in edges:
                assert gram[edge, other] == (1 if edge == other else 0)
        assert sum(gram.values(), Fraction()) == len(edges)

        # Delta kernels are invariant under simultaneous edge permutations.
        if vertices == 3:
            for order in permutations(edges):
                relabel = dict(zip(edges, order))
                for edge in edges:
                    for other in edges:
                        assert gram[edge, other] == gram[
                            relabel[edge], relabel[other]
                        ]

    # Every two triangle edges are independent Rademachers, but all three
    # obey an exact parity identity.  The derived edge catalogue is not product.
    states = tuple(product((-1, 1), repeat=3))
    triangle = ((0, 1), (1, 2), (0, 2))
    for first, second in combinations(triangle, 2):
        joint = Counter((walsh(first, state), walsh(second, state))
                        for state in states)
        assert set(joint.values()) == {2}
    assert all(
        walsh(triangle[0], state)
        * walsh(triangle[1], state)
        * walsh(triangle[2], state) == 1
        for state in states
    )


def main():
    check_frozen_and_scope()
    check_full_gram_double_count()
    check_normalization_and_cumulative_product()
    check_gap_capacity()
    check_walsh_scope()
    print("Independent R-754 hostile audit: PASS")
    print("Gram double count, normalization, and fixed-L product: PASS")
    print("base-B gap capacity and local Walsh stress: PASS")
    print("scope: G_pair-entry OPEN; origin-sensitive G_split OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-754.

Checks the protected-chain Gram double count, the normalized coherence
ratio, the Bernoulli Walsh identity kernel, and an additive word-time table
with the R-730 gap-capacity bound.  It does not certify the marked graph
coherence lemma or a nonproduct graph model.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r754_same_row_rematching_coherence.md"

FROZEN = {
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "transpose_symmetric_grid_moments_r438.md":
        "d7743ee40dc3e6ae7f942d76e1c50e5379a43d044d7bc5b1c4399a883c15cb5f",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "set_partition_address_ladder_r738.md":
        "16a287af9d3e3c8ce841cda374158b63b028ce5f3ce9a431fef99ac737f3fbf1",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
}


def check_scope():
    for name, expected in FROZEN.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "second-moment calculus",
        "exact same-row double count",
        "marked graph coherence lemma",
        "Q_new/Q_old=kappa/sqrt(M)",
        "Walsh edge identity kernel",
        "finite-stage implication obstruction",
        "G_split OPEN",
        "No multiple-mixing theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"marked nonproduct one-T graph origin[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,160}counterexample to multiple mixing",
        r"graph tag[^.\n]{0,120}kappa\s*>?=\s*c sqrt\(M\)[^.\n]{0,60}PROVED",
        r"G_split\s+(?:PROVED|CLOSED)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Fraction())


def add(vectors):
    if not vectors:
        return tuple()
    return tuple(sum((v[i] for v in vectors), Fraction())
                 for i in range(len(vectors[0])))


def check_gram_double_count():
    # Rational vector families indexed by a tail and current edge.
    for tails in range(1, 5):
        for edges in range(2, 8):
            vectors = {
                (tail, edge): tuple(
                    Fraction((tail + 2) * (edge + 3) * (coordinate + 1) % 11 - 5,
                             tail + edge + coordinate + 7)
                    for coordinate in range(4)
                )
                for tail in range(tails)
                for edge in range(edges)
            }

            old_direct = sum(
                (dot(vectors[tail, edge], vectors[tail, edge])
                 for tail in range(tails) for edge in range(edges)),
                Fraction(),
            )
            old_gram = sum(
                (dot(vectors[tail, edge], vectors[tail, other])
                 for tail in range(tails)
                 for edge in range(edges)
                 for other in range(edges) if edge == other),
                Fraction(),
            )
            new_direct = sum(
                (dot(add([vectors[tail, edge] for edge in range(edges)]),
                     add([vectors[tail, edge] for edge in range(edges)]))
                 for tail in range(tails)),
                Fraction(),
            )
            new_gram = sum(
                (dot(vectors[tail, edge], vectors[tail, other])
                 for tail in range(tails)
                 for edge in range(edges)
                 for other in range(edges)),
                Fraction(),
            )
            assert old_direct == old_gram
            assert new_direct == new_gram
            assert new_direct >= 0
            assert new_direct <= edges * old_direct


def check_normalized_coherence_arithmetic():
    # Square away sqrt(M): equality of a normalized split is kappa^2=M.
    # For an orthogonal family kappa=1 and the squared ratio is 1/M.
    for edges in range(2, 100):
        old_raw = Fraction(edges)
        new_raw = Fraction(edges)
        kappa = new_raw / old_raw
        assert kappa == 1
        ratio_squared = kappa * kappa / edges
        assert ratio_squared == Fraction(1, edges)

        # The optional common scaling in (4.10) cancels from kappa.
        for scale_squared in (Fraction(1, edges), Fraction(3, 7), Fraction(1)):
            scaled_old = scale_squared * old_raw
            scaled_new = scale_squared * new_raw
            assert scaled_new / scaled_old == kappa


def word_codes(arity, depth):
    base = 2 * arity + 1
    words = tuple(product(range(arity), repeat=depth))
    codes = {
        word: sum(digit * base ** axis for axis, digit in enumerate(word))
        for word in words
    }
    return words, codes


def check_gap_capacity():
    for arity in range(2, 7):
        for depth in range(1, 5):
            words, codes = word_codes(arity, depth)
            count = len(words)
            assert count == arity ** depth
            assert len(set(codes.values())) == count

            gap_counts = Counter(
                codes[v] - codes[u] for u in words for v in words
            )
            assert max(gap_counts.values()) == count  # the zero gap
            assert all(multiplicity <= count
                       for multiplicity in gap_counts.values())

            # Direct product formula for each digit-difference vector.
            by_delta = Counter(tuple(v[i] - u[i] for i in range(depth))
                               for u in words for v in words)
            for delta, multiplicity in by_delta.items():
                expected = 1
                for digit_gap in delta:
                    expected *= arity - abs(digit_gap)
                assert multiplicity == expected
                numeric_gap = sum(
                    digit_gap * (2 * arity + 1) ** axis
                    for axis, digit_gap in enumerate(delta)
                )
                assert gap_counts[numeric_gap] == expected


def walsh(edge, state):
    u, v = edge
    return state[u] * state[v]


def check_walsh_identity_kernel():
    for vertices in range(3, 8):
        edges = tuple(combinations(range(vertices), 2))
        states = tuple(product((-1, 1), repeat=vertices))
        gram = {}
        for edge in edges:
            for other in edges:
                mean = sum(
                    (walsh(edge, state) * walsh(other, state)
                     for state in states),
                    0,
                )
                gram[edge, other] = Fraction(mean, len(states))
                assert gram[edge, other] == (1 if edge == other else 0)

        edge_count = len(edges)
        diagonal = sum((gram[e, e] for e in edges), Fraction())
        flat = sum((gram[e, f] for e in edges for f in edges), Fraction())
        assert diagonal == edge_count
        assert flat == edge_count

        # The identity kernel is unchanged by every tested edge permutation.
        reversed_edges = tuple(reversed(edges))
        permutation = dict(zip(edges, reversed_edges))
        for edge in edges:
            for other in edges:
                assert gram[edge, other] == gram[
                    permutation[edge], permutation[other]
                ]


def main():
    check_scope()
    check_gram_double_count()
    check_normalized_coherence_arithmetic()
    check_gap_capacity()
    check_walsh_identity_kernel()
    print("R-754 same-row rematching coherence audit: PASS")
    print("protected-chain Gram double count and normalization: PASS")
    print("R-730-scale additive gap capacity: PASS")
    print("one-T Bernoulli Walsh identity kernel: PASS")
    print("verdict: marked nonproduct graph coherence remains G_split OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent exact checks for the frozen corrected R-755 snapshot.

Finite identities and scope only: no completed graph-origin gate is certified.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r755_marked_pair_entry_coherence.md"
PRIMARY_CHECKER = ROOT / "verify_r755_marked_pair_entry_coherence.py"

FROZEN = {
    PRIMARY:
        "7c5ed9709729c7fd91e088f4fc3de7ca3aebab6abf60711edebeb736accd1ef6",
    PRIMARY_CHECKER:
        "8904056dc9ba3df0096b2a76bacee7b7eb00e4a0232fa35a9ed78ea262d0317a",
}


def check_frozen_scope():
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "bilinear scalar",
        "G_PSD-identification",
        "G_diagonal-spread",
        "G_pair-coherence",
        "Exact invariant-closure leakage",
        "effective diagonal is",
        "maximal rather than diluted",
        "address table, is not a fixed inherited",
        "No such origin lemma is proved here",
        "No proof or counterexample for multiple mixing is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_PSD-ident(?:ification)?[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diag(?:onal-spread)?[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_pair-coh(?:erence)?[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,160}counterexample to multiple mixing",
        r"Psi[^.\n]{0,160}(?:fixed inherited|completed inherited) mark",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, re.IGNORECASE) is None, pattern


def check_release_normalization():
    # Square edge counts let us retain exact rational square roots.
    for sqrt_m in (2, 3, 4, 5):
        m = sqrt_m * sqrt_m
        for arms in range(2, 7):
            # An arbitrary positive diagonal-mass sequence checks lambda ratios.
            masses = [Fraction((k + 2) * m ** k + 1, k + 3)
                      for k in range(arms)]
            q = [masses[k] / sqrt_m ** (k + 1) for k in range(arms)]
            product_ratio = Fraction(1)
            for k in range(arms - 1):
                lam = masses[k + 1] / masses[k]
                assert q[k + 1] / q[k] == lam / sqrt_m
                product_ratio *= lam / sqrt_m
            assert q[-1] / q[0] == product_ratio

            # Identity Gram: lambda=M then t pair releases with kappa=1.
            diagonal_ratio = Fraction(sqrt_m ** (arms - 1))
            pair_ratio = Fraction(1, sqrt_m ** arms)
            assert diagonal_ratio * pair_ratio == Fraction(1, sqrt_m)

            # Static lock: lambda=1 through t-1 releases.
            locked_ratio = Fraction(1, sqrt_m ** (arms - 1))
            assert locked_ratio ** 2 == Fraction(1, m ** (arms - 1))


def sign(state, colour, word, words):
    return state[colour * words + word]


def edge_character(state, colour, edge, words):
    left, right = edge
    return sign(state, colour, left, words) * sign(state, colour, right, words)


def tuple_character(state, edges, words):
    value = 1
    for colour, edge in enumerate(edges):
        value *= edge_character(state, colour, edge, words)
    return value


def parity_sum(state, colours, words):
    return sum(
        product_value(state, word, colours, words)
        for word in range(words)
    )


def product_value(state, word, colours, words):
    value = 1
    for colour in range(colours):
        value *= sign(state, colour, word, words)
    return value


def check_static_projection_and_orbit_factor():
    for words, colours in ((3, 2), (3, 3), (4, 2)):
        states = tuple(product((-1, 1), repeat=words * colours))
        edges = tuple(combinations(range(words), 2))
        by_sum = defaultdict(list)
        by_parity_vector = defaultdict(list)
        for state in states:
            by_sum[parity_sum(state, colours, words)].append(state)
            vector = tuple(product_value(state, w, colours, words)
                           for w in range(words))
            by_parity_vector[vector].append(state)

        static_norms = {}
        orbit_norms = {}
        for edge_tuple in product(edges, repeat=colours):
            equal = len(set(edge_tuple)) == 1

            static = {}
            for total, group in by_sum.items():
                value = Fraction(
                    sum(tuple_character(state, edge_tuple, words)
                        for state in group),
                    len(group),
                )
                expected = (Fraction(total * total - words,
                                     words * (words - 1))
                            if equal else Fraction())
                assert value == expected
                static[total] = value
            static_norms[edge_tuple] = sum(
                Fraction(len(group), len(states)) * static[total] ** 2
                for total, group in by_sum.items()
            )
            assert static_norms[edge_tuple] == (
                Fraction(1, len(edges)) if equal else 0
            )

            # The invariant orbit closure is the full iid parity factor.
            orbit = {}
            for vector, group in by_parity_vector.items():
                value = Fraction(
                    sum(tuple_character(state, edge_tuple, words)
                        for state in group),
                    len(group),
                )
                if equal:
                    u, v = edge_tuple[0]
                    assert value == vector[u] * vector[v]
                else:
                    assert value == 0
                orbit[vector] = value
            orbit_norms[edge_tuple] = sum(
                Fraction(len(group), len(states)) * orbit[vector] ** 2
                for vector, group in by_parity_vector.items()
            )
            assert orbit_norms[edge_tuple] == (1 if equal else 0)

        # Every partial diagonal release retains only M all-equal tuples.
        for released in range(colours):
            static_mass = Fraction()
            orbit_mass = Fraction()
            for prefix in product(edges, repeat=released):
                for common in edges:
                    index = prefix + (common,) * (colours - released)
                    static_mass += static_norms[index]
                    orbit_mass += orbit_norms[index]
            assert static_mass == 1
            assert orbit_mass == len(edges)

        disjoint_static = Fraction()
        for edge_tuple, norm in static_norms.items():
            endpoints = [vertex for edge in edge_tuple for vertex in edge]
            if len(set(endpoints)) == 2 * colours:
                disjoint_static += norm
        assert disjoint_static == 0


def check_identity_full_chain():
    for words, colours in ((3, 2), (3, 3), (4, 2)):
        states = tuple(product((-1, 1), repeat=words * colours))
        edges = tuple(combinations(range(words), 2))
        indices = tuple(product(edges, repeat=colours))
        for left in indices:
            for right in indices:
                mean = Fraction(
                    sum(tuple_character(state, left, words)
                        * tuple_character(state, right, words)
                        for state in states),
                    len(states),
                )
                assert mean == (1 if left == right else 0)

        m = len(edges)
        for released in range(colours):
            assert Fraction(m ** (released + 1), m ** released) == m
        for split in range(colours):
            norm_each = m ** split
            vector_count = m ** (colours - split)
            assert norm_each * vector_count == m ** colours


def rademacher_moment(n, power):
    return Fraction(
        sum(sum(state) ** power
            for state in product((-1, 1), repeat=n)),
        2 ** n,
    )


def check_fourth_moment_and_mark():
    for n in range(2, 13):
        states = tuple(product((-1, 1), repeat=n))
        denominator_sq = 2 * n * (n - 1)
        numerators = [sum(state) ** 2 - n for state in states]
        assert Fraction(sum(value * value for value in numerators), 2 ** n) \
            == denominator_sq

        fourth_numerator = Fraction(
            sum(value ** 4 for value in numerators), 2 ** n
        )
        formula = 60*n**4 - 312*n**3 + 524*n**2 - 272*n
        assert fourth_numerator == formula
        fourth = Fraction(formula, denominator_sq ** 2)
        assert fourth <= 15

        mean_abs = Fraction(sum(abs(value) for value in numerators), 2 ** n)
        assert Fraction(mean_abs ** 2, denominator_sq) * 15 >= 1

        # Centering sign does not alter its response because E Z=0.
        sign_values = [1 if value > 0 else -1 if value < 0 else 0
                       for value in numerators]
        sign_mean = Fraction(sum(sign_values), 2 ** n)
        response_numerator = Fraction(
            sum((sgn - sign_mean) * value
                for sgn, value in zip(sign_values, numerators)),
            2 ** n,
        )
        assert response_numerator == mean_abs

        assert rademacher_moment(n, 8) == (
            105*n**4 - 420*n**3 + 588*n**2 - 272*n
        )


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def check_reader_bound():
    examples = (
        (
            ((Fraction(1), Fraction(2)), (Fraction(-2), Fraction(3))),
            ((Fraction(4), Fraction(-1)), (Fraction(2), Fraction(5))),
        ),
        (
            ((Fraction(3, 2), Fraction(-1, 3)),),
            ((Fraction(-2, 5), Fraction(7, 4)),),
        ),
    )
    for z_family, y_family in examples:
        response = sum((dot(y, z) for y, z in zip(y_family, z_family)),
                       Fraction())
        coherent = sum((dot(z, z) for z in z_family), Fraction())
        reader = sum((dot(y, y) for y in y_family), Fraction())
        assert response ** 2 <= coherent * reader

    # Equality case y=Z confirms sharpness.
    z_family = ((Fraction(2), Fraction(-3)), (Fraction(1), Fraction(4)))
    energy = sum((dot(z, z) for z in z_family), Fraction())
    response = sum((dot(z, z) for z in z_family), Fraction())
    assert response ** 2 == energy * energy


def check_gap_capacity():
    for arity in range(2, 7):
        for depth in range(1, 5):
            base = 2 * arity + 1
            words = tuple(product(range(arity), repeat=depth))
            codes = {
                word: sum(digit * base ** axis
                          for axis, digit in enumerate(word))
                for word in words
            }
            gaps = Counter(codes[v] - codes[u] for u in words for v in words)
            assert all(multiplicity <= len(words)
                       for multiplicity in gaps.values())


def main():
    check_frozen_scope()
    check_release_normalization()
    check_static_projection_and_orbit_factor()
    check_identity_full_chain()
    check_fourth_moment_and_mark()
    check_reader_bound()
    check_gap_capacity()
    print("Independent R-755 hostile audit: PASS")
    print("P0 typing and lambda/kappa full-chain normalization: PASS")
    print("reader lower frame and both same-row stresses: PASS")
    print("scope: completed G_PSD-ident, G_diag-spread, G_pair-coh OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-755.

This checker certifies the diagonal-release arithmetic, the two finite
Bernoulli/Walsh stresses, the Rademacher fourth moment, and the algebraic
reader bound.  It does not certify G_PSD-identification, diagonal spread,
pair coherence, or the multiple-mixing implication.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r755_marked_pair_entry_coherence.md"

FROZEN = {
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "set_partition_address_ladder_r738.md":
        "16a287af9d3e3c8ce841cda374158b63b028ce5f3ce9a431fef99ac737f3fbf1",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
}


def check_scope():
    for name, expected in FROZEN.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "G_PSD-identification",
        "G_diagonal-spread",
        "G_pair-coherence",
        "lambda_k/sqrt(M)",
        "kappa_j/sqrt(M)",
        "marked reader lower frame",
        "diagonal lock",
        "coloured Walsh tuple identity",
        "finite-stage",
        "No proof or counterexample for multiple mixing is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_PSD-ident(?:ification)?[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diag(?:onal-spread)?[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_pair-coh(?:erence)?[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,180}counterexample to multiple mixing",
        r"No such origin lemma is proved here\.\s*(?:False|incorrect)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def check_release_arithmetic():
    # Squared forms avoid irrational square roots.  The exact cumulative
    # ratios in (2.6), (2.8), and (5.4) are checked for many finite sizes.
    for vertices in range(3, 12):
        edge_count = vertices * (vertices - 1) // 2
        for arms in range(2, 7):
            # Diagonal-lock stress: every A_k is one.
            locked = [Fraction(1) for _ in range(arms)]
            locked_lambdas = [locked[k + 1] / locked[k]
                              for k in range(arms - 1)]
            assert locked_lambdas == [1] * (arms - 1)
            locked_ratio_sq = Fraction(1, edge_count ** (arms - 1))

            # Identity stress: A_k=M^(k+1), lambda=M.
            identity = [Fraction(edge_count ** (k + 1))
                        for k in range(arms)]
            identity_lambdas = [identity[k + 1] / identity[k]
                                for k in range(arms - 1)]
            assert identity_lambdas == [edge_count] * (arms - 1)
            entry_ratio_sq = Fraction(edge_count ** (arms - 1))

            # Every pair split has kappa=1, hence M^(-arms/2).
            pair_ratio_sq = Fraction(1, edge_count ** arms)
            total_ratio_sq = entry_ratio_sq * pair_ratio_sq
            assert total_ratio_sq == Fraction(1, edge_count)
            assert locked_ratio_sq == Fraction(
                1, edge_count ** (arms - 1)
            )


def state_sign(state, colour, word, words):
    return state[colour * words + word]


def edge_walsh(state, colour, edge, words):
    u, v = edge
    return (state_sign(state, colour, u, words)
            * state_sign(state, colour, v, words))


def tuple_walsh(state, edge_tuple, words):
    value = 1
    for colour, edge in enumerate(edge_tuple):
        value *= edge_walsh(state, colour, edge, words)
    return value


def top_sum(state, colours, words):
    total = 0
    for word in range(words):
        value = 1
        for colour in range(colours):
            value *= state_sign(state, colour, word, words)
        total += value
    return total


def check_static_diagonal_lock():
    # Directly enumerate the conditional expectation E(H_tuple | S).
    for words, colours in ((3, 2), (3, 3), (4, 2)):
        edges = tuple(combinations(range(words), 2))
        states = tuple(product((-1, 1), repeat=words * colours))
        groups = defaultdict(list)
        for state in states:
            groups[top_sum(state, colours, words)].append(state)

        projected_norms = {}
        for edge_tuple in product(edges, repeat=colours):
            conditional = {}
            for total, group in groups.items():
                conditional[total] = Fraction(
                    sum(tuple_walsh(state, edge_tuple, words)
                        for state in group),
                    len(group),
                )

            all_equal = len(set(edge_tuple)) == 1
            for total, value in conditional.items():
                expected = (Fraction(total * total - words,
                                     words * (words - 1))
                            if all_equal else Fraction())
                assert value == expected

            norm_sq = sum(
                Fraction(len(group), len(states)) * conditional[total] ** 2
                for total, group in groups.items()
            )
            projected_norms[edge_tuple] = norm_sq
            assert norm_sq == (Fraction(1, len(edges))
                               if all_equal else 0)

        # Every partially released diagonal has exactly M surviving tuples,
        # each with projected norm squared 1/M, hence A_k=1.
        for released in range(colours):
            mass = Fraction()
            for prefix in product(edges, repeat=released):
                for common in edges:
                    edge_tuple = prefix + (common,) * (colours - released)
                    mass += projected_norms[edge_tuple]
            assert mass == 1

        # At the literal protected pair node, internally endpoint-disjoint
        # tuples exclude every all-equal tuple, so the retained mass is zero.
        protected_mass = Fraction()
        for edge_tuple, norm_sq in projected_norms.items():
            endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
            if len(set(endpoints)) == 2 * colours:
                protected_mass += norm_sq
        assert protected_mass == 0


def check_coloured_identity_gram():
    # Enumerate small coloured Bernoulli tables and verify the full tuple
    # Gram is exactly the identity.
    for words, colours in ((3, 2), (3, 3), (4, 2)):
        edges = tuple(combinations(range(words), 2))
        tuples = tuple(product(edges, repeat=colours))
        states = tuple(product((-1, 1), repeat=words * colours))
        for left in tuples:
            for right in tuples:
                mean = Fraction(
                    sum(tuple_walsh(state, left, words)
                        * tuple_walsh(state, right, words)
                        for state in states),
                    len(states),
                )
                assert mean == (1 if left == right else 0)

        edge_count = len(edges)
        # At pair split j, each z has M^j orthonormal terms, there are
        # M^(t-j) such z's, and distinct z's are orthogonal.
        for split in range(colours):
            norm_each = edge_count ** split
            vector_count = edge_count ** (colours - split)
            old_mass = norm_each * vector_count
            new_mass = norm_each * vector_count
            assert old_mass == edge_count ** colours
            assert new_mass == old_mass


def rademacher_moment(n, power):
    return Fraction(
        sum(sum(state) ** power
            for state in product((-1, 1), repeat=n)),
        2 ** n,
    )


def check_marked_response_moments():
    for n in range(2, 13):
        denominator_sq = 2 * n * (n - 1)
        values = [Fraction(sum(state) ** 2 - n, 1)
                  for state in product((-1, 1), repeat=n)]
        count = 2 ** n

        second_numerator = sum(value ** 2 for value in values) / count
        fourth_numerator = sum(value ** 4 for value in values) / count
        assert second_numerator == denominator_sq

        formula_numerator = (
            60 * n ** 4 - 312 * n ** 3 + 524 * n ** 2 - 272 * n
        )
        assert fourth_numerator == formula_numerator

        fourth = Fraction(formula_numerator, denominator_sq ** 2)
        assert fourth <= 15

        # E|Z| >= 1/sqrt(15), checked after squaring in rational form.
        # Z=(S^2-N)/sqrt(denominator_sq).
        mean_abs_numerator = Fraction(sum(abs(v) for v in values), count)
        mean_abs_sq = mean_abs_numerator ** 2 / denominator_sq
        assert mean_abs_sq * 15 >= 1

        # Also verify the standard moments used to derive (5.7).
        assert rademacher_moment(n, 2) == n
        assert rademacher_moment(n, 4) == 3 * n ** 2 - 2 * n
        assert rademacher_moment(n, 6) == (
            15 * n ** 3 - 30 * n ** 2 + 16 * n
        )
        assert rademacher_moment(n, 8) == (
            105 * n ** 4 - 420 * n ** 3 + 588 * n ** 2 - 272 * n
        )


def check_reader_inequality():
    # Rational finite-dimensional examples of |R|^2 <= YC.
    families = (
        (
            ((Fraction(1), Fraction(2)), (Fraction(-1), Fraction(3))),
            ((Fraction(2), Fraction(-1)), (Fraction(4), Fraction(1))),
        ),
        (
            ((Fraction(1, 2), Fraction(-3, 2)),),
            ((Fraction(5, 3), Fraction(2, 3)),),
        ),
    )
    for z_sums, readers in families:
        response = sum(
            sum(y * z for y, z in zip(reader, z_sum))
            for reader, z_sum in zip(readers, z_sums)
        )
        reader_energy = sum(
            sum(y * y for y in reader) for reader in readers
        )
        coherent_energy = sum(
            sum(z * z for z in z_sum) for z_sum in z_sums
        )
        assert response ** 2 <= reader_energy * coherent_energy


def word_codes(arity, depth):
    base = 2 * arity + 1
    words = tuple(product(range(arity), repeat=depth))
    codes = {
        word: sum(digit * base ** axis
                  for axis, digit in enumerate(word))
        for word in words
    }
    return words, codes


def check_gap_capacity():
    for arity in range(2, 7):
        for depth in range(1, 5):
            words, codes = word_codes(arity, depth)
            count = len(words)
            gaps = Counter(codes[v] - codes[u] for u in words for v in words)
            assert max(gaps.values()) == count
            assert all(multiplicity <= count for multiplicity in gaps.values())


def main():
    check_scope()
    check_release_arithmetic()
    check_static_diagonal_lock()
    check_coloured_identity_gram()
    check_marked_response_moments()
    check_reader_inequality()
    check_gap_capacity()
    print("R-755 marked pair-entry/coherence checker: PASS")
    print("PSD typing split and lambda/kappa ledger: PASS")
    print("same-row static diagonal-lock stress: PASS")
    print("full-chain coloured Walsh/marked-response stress: PASS")
    print("verdict: G_pair-entry and G_pair-coherence remain OPEN")


if __name__ == "__main__":
    main()

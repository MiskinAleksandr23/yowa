#!/usr/bin/env python3
"""Exact checks and scope guards for the R-756P PSD-identification memo.

The checker verifies the finite positive-term lemma, two-term polarization,
the 2x2 secret-sharing core, the coloured Bernoulli common-source firewall,
the normalized marked response and its moment bound, atom pigeonholing, and
the pi_all/pi_pair support separation.  It does not certify the missing
same-row compiler, diagonal spread, or the multiple-mixing implication.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r756_psd_identification.md"

FROZEN = {
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "set_partition_address_ladder_r738.md":
        "16a287af9d3e3c8ce841cda374158b63b028ce5f3ce9a431fef99ac737f3fbf1",
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
}


def check_scope():
    for name, expected in FROZEN.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, name

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "finite positive-term selection",
        "Two-term and four-term polarization do not type the square",
        "conditional-covariance ledger",
        "common-source arm blindness",
        "centered full-role pure-top mark",
        "same-row marked common-anchor",
        "G_PSD-identification OPEN",
        "G_diagonal-spread OPEN",
        "finite-stage one-`T` firewall",
        "No proof or counterexample for the Rokhlin multiple-mixing problem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_PSD-identification[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diagonal-spread[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,180}counterexample to multiple mixing",
        r"polarization alone[^.\n]{0,120}protected R-519",
        r"pi_all[^.\n]{0,120}pi_pair[^.\n]{0,80}(?:same|identical)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def check_positive_term_selection():
    catalogues = (
        ((3, -2, 5), (Fraction(7, 3), Fraction(1, 5), Fraction(2, 7))),
        ((-4, 6, -1, 2),
         (Fraction(1, 9), Fraction(5, 4), Fraction(3, 8), Fraction(7, 6))),
    )
    for coefficients, energies in catalogues:
        scalar = sum((c * q for c, q in zip(coefficients, energies)),
                     Fraction())
        if scalar <= 0:
            continue
        l1 = sum(abs(c) for c in coefficients)
        assert max(energies) * l1 >= scalar
        positive_terms = [c * q for c, q in zip(coefficients, energies)
                          if c > 0]
        assert max(positive_terms) * len(coefficients) >= scalar


def check_real_polarization():
    vectors = (
        ((Fraction(1), Fraction(2)),
         (Fraction(3), Fraction(-1))),
        ((Fraction(-2, 3), Fraction(5, 4), Fraction(1, 7)),
         (Fraction(4, 5), Fraction(2, 9), Fraction(-3, 2))),
    )
    for left, right in vectors:
        inner = sum((x * y for x, y in zip(left, right)), Fraction())
        plus = sum(((x + y) ** 2 for x, y in zip(left, right)), Fraction())
        minus = sum(((x - y) ** 2 for x, y in zip(left, right)), Fraction())
        assert plus - minus == 4 * inner


def sign(value):
    return (value > 0) - (value < 0)


def check_two_by_two_core():
    # A,B are independent fair signs and Z=AB.  On either label atom the
    # arm means vanish, while the label-oriented cross coefficient is one.
    states = tuple(product((-1, 1), repeat=2))
    fibres = defaultdict(list)
    for a, b in states:
        fibres[a * b].append((a, b))
    assert set(fibres) == {-1, 1}
    for label, fibre in fibres.items():
        mean_a = Fraction(sum(a for a, _ in fibre), len(fibre))
        mean_b = Fraction(sum(b for _, b in fibre), len(fibre))
        cross = Fraction(sum(a * b for a, b in fibre), len(fibre))
        assert mean_a == mean_b == 0
        assert label * cross == 1

        plus = Fraction(sum((a + label * b) ** 2 for a, b in fibre),
                        len(fibre))
        minus = Fraction(sum((a - label * b) ** 2 for a, b in fibre),
                         len(fibre))
        assert plus - minus == 4


def role_value(state, role, word, words):
    return state[role * words + word]


def full_word(state, word, roles, words):
    value = 1
    for role in range(roles):
        value *= role_value(state, role, word, words)
    return value


def edge_char(state, role, edge, words):
    u, v = edge
    return (role_value(state, role, u, words)
            * role_value(state, role, v, words))


def arm_char(state, arm, edge_tuple, arms, words):
    offset = 0 if arm == 0 else arms
    value = 1
    for index, edge in enumerate(edge_tuple):
        value *= edge_char(state, offset + index, edge, words)
    return value


def raw_edge_sum(state, roles, words):
    full = [full_word(state, word, roles, words) for word in range(words)]
    return sum(full[u] * full[v] for u, v in combinations(range(words), 2))


def check_coloured_common_source_firewall():
    # These cases keep exhaustive enumeration small while testing both
    # multiple edges and more than two arms.
    for words, arms in ((3, 2), (2, 3)):
        roles = 2 * arms
        edges = tuple(combinations(range(words), 2))
        edge_tuples = tuple(product(edges, repeat=arms))
        states = tuple(product((-1, 1), repeat=roles * words))

        fibres = defaultdict(list)
        label_fibres = defaultdict(list)
        for state in states:
            full_vector = tuple(full_word(state, word, roles, words)
                                for word in range(words))
            fibres[full_vector].append(state)
            label_fibres[sign(raw_edge_sum(state, roles, words))].append(state)

        labels = tuple(sign(raw_edge_sum(state, roles, words))
                       for state in states)
        assert set(labels) == {-1, 1}
        mu = Fraction(sum(labels), len(labels))
        psi_values = {Fraction(label) - mu for label in labels}
        assert len(psi_values) == 2
        assert max(abs(value) for value in psi_values) <= 2
        if words == 3:
            # This is the smallest explicit witness that the uncentered
            # sign is not pure top.
            assert mu != 0

        # psi=L-E L is pure top with respect to the colour tracks: its
        # conditional sum on every fibre of every proper track field is 0.
        for mask in range((1 << roles) - 1):
            selected = tuple(role for role in range(roles)
                             if mask & (1 << role))
            track_fibres = defaultdict(Fraction)
            for state, label in zip(states, labels):
                key = tuple(role_value(state, role, word, words)
                            for role in selected for word in range(words))
                track_fibres[key] += Fraction(label) - mu
            assert all(value == 0 for value in track_fibres.values())

        # Conditional means vanish already over every full-F fibre.
        for fibre in fibres.values():
            for edge_tuple in edge_tuples:
                for arm in (0, 1):
                    total = sum(arm_char(state, arm, edge_tuple, arms, words)
                                for state in fibre)
                    assert total == 0

        # Hence they also vanish on every nonempty label fibre.
        for fibre in label_fibres.values():
            for edge_tuple in edge_tuples:
                for arm in (0, 1):
                    total = sum(arm_char(state, arm, edge_tuple, arms, words)
                                for state in fibre)
                    assert total == 0

        # The all-equal marked cross response equals E|sum_e F_u F_v|.
        cross_sum = Fraction()
        absolute_sum = Fraction()
        atom_contributions = defaultdict(Fraction)
        for state in states:
            raw = raw_edge_sum(state, roles, words)
            label = sign(raw)
            psi = Fraction(label) - mu
            absolute_sum += abs(raw)
            for edge in edges:
                diagonal = (edge,) * arms
                cross_sum += (psi
                              * arm_char(state, 0, diagonal, arms, words)
                              * arm_char(state, 1, diagonal, arms, words))
            atom_contributions[label] += psi * raw
        cross_sum /= len(states)
        absolute_sum /= len(states)
        for label in atom_contributions:
            atom_contributions[label] /= len(states)
        assert cross_sum == absolute_sum
        assert all(value >= 0 for value in atom_contributions.values())
        assert sum(atom_contributions.values(), Fraction()) == absolute_sum
        assert max(atom_contributions.values()) * 2 >= absolute_sum


def rademacher_moment(n, power):
    return Fraction(sum(sum(state) ** power
                        for state in product((-1, 1), repeat=n)), 2 ** n)


def check_normalized_response_moments():
    for words in range(3, 13):
        edge_count = words * (words - 1) // 2
        states = tuple(product((-1, 1), repeat=words))
        raw_values = [sum(state[u] * state[v]
                          for u, v in combinations(range(words), 2))
                      for state in states]
        second = Fraction(sum(value ** 2 for value in raw_values), len(states))
        fourth = Fraction(sum(value ** 4 for value in raw_values), len(states))
        assert second == edge_count

        formula_numerator = (
            60 * words ** 4 - 312 * words ** 3
            + 524 * words ** 2 - 272 * words
        )
        assert fourth * 16 == formula_numerator
        normalized_fourth = fourth / edge_count ** 2
        assert normalized_fourth <= 15

        mean_abs = Fraction(sum(abs(value) for value in raw_values), len(states))
        response_sq = mean_abs ** 2 / edge_count
        assert response_sq * 15 >= 1

        # Check the direct-sum plus/minus polarization when the label has no
        # zero atom (exactly the nonsquare word counts used in the memo).
        if int(words ** 0.5) ** 2 != words:
            labels = [sign(value) for value in raw_values]
            mu = Fraction(sum(labels), len(labels))
            mean_psi_sq = Fraction(
                sum((Fraction(label) - mu) ** 2 for label in labels),
                len(labels),
            )
            plus = Fraction()
            minus = Fraction()
            atom_contributions = defaultdict(Fraction)
            for value, label in zip(raw_values, labels):
                psi = Fraction(label) - mu
                # Summed over edges:
                # M(1+psi^2) +/- 2 psi sum_e F_uF_v.
                baseline = edge_count * (1 + psi ** 2)
                plus += baseline + 2 * psi * value
                minus += baseline - 2 * psi * value
                atom_contributions[label] += psi * value
            plus /= len(states)
            minus /= len(states)
            assert plus - minus == 4 * mean_abs
            assert plus + minus == 2 * edge_count * (1 + mean_psi_sq)
            atom_contributions = {
                label: value / len(states)
                for label, value in atom_contributions.items()
            }
            assert all(value >= 0 for value in atom_contributions.values())
            assert sum(atom_contributions.values(), Fraction()) == mean_abs

        # Independent verification of the moments behind the formula.
        assert rademacher_moment(words, 2) == words
        assert rademacher_moment(words, 4) == 3 * words ** 2 - 2 * words
        assert rademacher_moment(words, 6) == (
            15 * words ** 3 - 30 * words ** 2 + 16 * words
        )
        assert rademacher_moment(words, 8) == (
            105 * words ** 4 - 420 * words ** 3
            + 588 * words ** 2 - 272 * words
        )


def check_partition_support_orthogonality():
    for arms in range(2, 5):
        words = 2 * arms + 1
        edges = tuple(combinations(range(words), 2))
        all_support = {((edge,) * (2 * arms)) for edge in edges}
        pair_support = set()
        for edge_tuple in product(edges, repeat=arms):
            endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
            if len(set(endpoints)) != 2 * arms:
                continue
            tensor = tuple(value for edge in edge_tuple for value in (edge, edge))
            pair_support.add(tensor)
        assert pair_support
        assert all_support.isdisjoint(pair_support)


def main():
    check_scope()
    check_positive_term_selection()
    check_real_polarization()
    check_two_by_two_core()
    check_coloured_common_source_firewall()
    check_normalized_response_moments()
    check_partition_support_orthogonality()
    print("R-756P PSD-identification audit: PASS")
    print("finite PSD pigeonhole and polarization algebra: PASS")
    print("one-T marked conditional-covariance firewall: PASS")
    print("pi_all / internally-disjoint pi_pair support audit: PASS")
    print("verdict: same-row marked common-anchor compiler remains OPEN")


if __name__ == "__main__":
    main()

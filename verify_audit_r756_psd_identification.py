#!/usr/bin/env python3
"""Independent exact hostile checks for the frozen corrected R-756P files.

The script checks finite selection and polarization, the centered Bernoulli
firewall, arbitrary-tuple flip parity, source/atom typing, one-T word gaps,
and pi_all versus internally-disjoint pi_pair support.  It does not certify
the missing completed-origin compiler or diagonal-spread lemma.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r756_psd_identification.md"
PRIMARY_CHECKER = ROOT / "verify_r756_psd_identification.py"

FROZEN = {
    PRIMARY:
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
    PRIMARY_CHECKER:
        "cbb3d9999b843dff80eaec87fe6d472e8f47c31320c5091cec4c357a9984da64",
}


def check_frozen_scope():
    for path, expected in FROZEN.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "psi=L-mu",
        "centered full-role pure-top mark",
        "sigma(psi) subset mathcal C subset mathcal F",
        "claim does not cover an arbitrary physical R-519 cut",
        "G_PSD-identification OPEN",
        "G_diagonal-spread OPEN",
        "sqrt(M)(1+E psi^2)",
        "Q_l=(1-l mu)E[1_(C_l)|x|]>=0",
        "No theorem or counterexample for multiple mixing is asserted",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_PSD-identification[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diagonal-spread[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,180}counterexample to multiple mixing",
        r"every (?:possible )?(?:physical )?R-519 cut[^.\n]{0,120}zero",
        r"E\[\(A_e\+LB_e\)\^2\]",
        r"Q_l=E\[1_\(C_l\)\|x\|\]",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, re.IGNORECASE) is None, pattern


def check_positive_selection():
    coefficients = (-2, -1, 0, 1, 2)
    energies = (Fraction(), Fraction(1, 3), Fraction(1), Fraction(5, 2))
    for c_tuple in product(coefficients, repeat=3):
        for q_tuple in product(energies, repeat=3):
            scalar = sum((c * q for c, q in zip(c_tuple, q_tuple)),
                         Fraction())
            if scalar <= 0:
                continue
            l1 = sum(abs(c) for c in c_tuple)
            assert l1 > 0
            assert max(q_tuple) * l1 >= scalar
            positive = [c * q for c, q in zip(c_tuple, q_tuple) if c > 0]
            assert positive
            assert max(positive) * len(c_tuple) >= scalar


def gaussian_add(left, right):
    return left[0] + right[0], left[1] + right[1]


def gaussian_neg(value):
    return -value[0], -value[1]


def gaussian_i(value):
    return -value[1], value[0]


def norm_sq(vector):
    return sum((real * real + imag * imag for real, imag in vector),
               Fraction())


def inner(left, right):
    # Convention: linear in the first entry.
    real = sum((xr * yr + xi * yi
                for (xr, xi), (yr, yi) in zip(left, right)), Fraction())
    imag = sum((xi * yr - xr * yi
                for (xr, xi), (yr, yi) in zip(left, right)), Fraction())
    return real, imag


def check_complex_polarization():
    examples = (
        (
            ((Fraction(1), Fraction(2)), (Fraction(-3), Fraction(1, 2))),
            ((Fraction(4), Fraction(-1)), (Fraction(2, 3), Fraction(5))),
        ),
        (
            ((Fraction(-2, 5), Fraction(7, 4)),),
            ((Fraction(9, 2), Fraction(-1, 3)),),
        ),
    )
    for left, right in examples:
        real, imag = inner(left, right)
        plus = tuple(gaussian_add(x, y) for x, y in zip(left, right))
        minus = tuple(gaussian_add(x, gaussian_neg(y))
                      for x, y in zip(left, right))
        plus_i = tuple(gaussian_add(x, gaussian_i(y))
                       for x, y in zip(left, right))
        minus_i = tuple(gaussian_add(x, gaussian_neg(gaussian_i(y)))
                        for x, y in zip(left, right))
        assert norm_sq(plus) - norm_sq(minus) == 4 * real
        assert norm_sq(plus_i) - norm_sq(minus_i) == 4 * imag


def raw_edge_sum(signs):
    return sum(signs[u] * signs[v]
               for u, v in combinations(range(len(signs)), 2))


def sign(value):
    return (value > 0) - (value < 0)


def check_moments_centering_atoms_and_baseline():
    for words in range(3, 13):
        states = tuple(product((-1, 1), repeat=words))
        raws = tuple(raw_edge_sum(state) for state in states)
        size = len(states)
        edges = words * (words - 1) // 2

        assert Fraction(sum(raws), size) == 0
        assert Fraction(sum(value ** 2 for value in raws), size) == edges
        numerator = (
            60 * words ** 4 - 312 * words ** 3
            + 524 * words ** 2 - 272 * words
        )
        fourth = Fraction(sum(value ** 4 for value in raws), size)
        assert 16 * fourth == numerator
        assert fourth / edges ** 2 <= 15

        is_square = isqrt(words) ** 2 == words
        assert any(value == 0 for value in raws) == is_square
        if is_square:
            continue

        labels = tuple(sign(value) for value in raws)
        assert set(labels) == {-1, 1}
        mu = Fraction(sum(labels), size)
        if words == 3:
            assert mu == Fraction(-1, 2)
        psi_values = tuple(Fraction(label) - mu for label in labels)
        assert Fraction(sum(psi_values), size) == 0
        assert len(set(psi_values)) == 2
        assert max(abs(value) for value in psi_values) <= 2

        mean_abs = Fraction(sum(abs(value) for value in raws), size)
        response = Fraction(
            sum(psi * value for psi, value in zip(psi_values, raws)), size
        )
        assert response == mean_abs
        assert mean_abs ** 2 * 15 >= edges

        atom = defaultdict(Fraction)
        atom_abs = defaultdict(Fraction)
        for label, psi, value in zip(labels, psi_values, raws):
            atom[label] += psi * value
            atom_abs[label] += abs(value)
        for label in atom:
            atom[label] /= size
            atom_abs[label] /= size
            assert atom[label] == (1 - label * mu) * atom_abs[label]
            assert atom[label] >= 0
        assert sum(atom.values(), Fraction()) == mean_abs
        assert max(atom.values()) * 2 >= mean_abs

        mean_psi_sq = Fraction(sum(value ** 2 for value in psi_values), size)
        plus = Fraction()
        minus = Fraction()
        for psi, value in zip(psi_values, raws):
            baseline = edges * (1 + psi ** 2)
            plus += baseline + 2 * psi * value
            minus += baseline - 2 * psi * value
        plus /= size
        minus /= size
        assert plus - minus == 4 * mean_abs
        assert plus + minus == 2 * edges * (1 + mean_psi_sq)


def coordinate(state, role, word, words):
    return state[role * words + word]


def full_word(state, word, roles, words):
    value = 1
    for role in range(roles):
        value *= coordinate(state, role, word, words)
    return value


def edge_character(state, role, edge, words):
    left, right = edge
    return (coordinate(state, role, left, words)
            * coordinate(state, role, right, words))


def arm_character(state, arm, edge_tuple, arms, words):
    offset = 0 if arm == 0 else arms
    value = 1
    for role, edge in enumerate(edge_tuple, start=offset):
        value *= edge_character(state, role, edge, words)
    return value


def check_flip_parity_for_arbitrary_tuples():
    # This is a state-free parity check, so repeated edges and shared
    # endpoints are all included without an exponential state enumeration.
    for words, arms in ((3, 2), (4, 3)):
        roles = 2 * arms
        edges = tuple(combinations(range(words), 2))
        for edge_tuple in product(edges, repeat=arms):
            for local_role, edge in enumerate(edge_tuple):
                for endpoint in edge:
                    # Ket flip, with the first bra colour auxiliary.
                    selected = local_role
                    auxiliary = arms
                    flip = {(selected, endpoint), (auxiliary, endpoint)}
                    ket_support = {
                        (role, word)
                        for role, role_edge in enumerate(edge_tuple)
                        for word in role_edge
                    }
                    assert len(flip & ket_support) % 2 == 1
                    for word in range(words):
                        full_support = {(role, word) for role in range(roles)}
                        assert len(flip & full_support) % 2 == 0

                    # Bra flip, with the first ket colour auxiliary.
                    selected = arms + local_role
                    auxiliary = 0
                    flip = {(selected, endpoint), (auxiliary, endpoint)}
                    bra_support = {
                        (arms + role, word)
                        for role, role_edge in enumerate(edge_tuple)
                        for word in role_edge
                    }
                    assert len(flip & bra_support) % 2 == 1
                    for word in range(words):
                        full_support = {(role, word) for role in range(roles)}
                        assert len(flip & full_support) % 2 == 0


def check_conditional_fibres_and_pure_top():
    words = 3
    arms = 2
    roles = 2 * arms
    edges = tuple(combinations(range(words), 2))
    edge_tuples = tuple(product(edges, repeat=arms))
    states = tuple(product((-1, 1), repeat=roles * words))

    full_fibres = defaultdict(list)
    label_fibres = defaultdict(list)
    labels = []
    for state in states:
        full_vector = tuple(full_word(state, word, roles, words)
                            for word in range(words))
        full_fibres[full_vector].append(state)
        raw = raw_edge_sum(full_vector)
        label = sign(raw)
        labels.append(label)
        label_fibres[label].append(state)
    mu = Fraction(sum(labels), len(labels))

    for fibre in full_fibres.values():
        for edge_tuple in edge_tuples:
            assert sum(arm_character(state, 0, edge_tuple, arms, words)
                       for state in fibre) == 0
            assert sum(arm_character(state, 1, edge_tuple, arms, words)
                       for state in fibre) == 0

    for fibre in label_fibres.values():
        for edge_tuple in edge_tuples:
            assert sum(arm_character(state, 0, edge_tuple, arms, words)
                       for state in fibre) == 0
            assert sum(arm_character(state, 1, edge_tuple, arms, words)
                       for state in fibre) == 0

    # Every proper complete-track field has zero conditional psi mean.
    for mask in range((1 << roles) - 1):
        selected = tuple(role for role in range(roles)
                         if mask & (1 << role))
        fibres = defaultdict(Fraction)
        for state, label in zip(states, labels):
            key = tuple(coordinate(state, role, word, words)
                        for role in selected for word in range(words))
            fibres[key] += Fraction(label) - mu
        assert all(value == 0 for value in fibres.values())


def check_one_t_word_gaps():
    for words in range(3, 11):
        scale = 17
        times = tuple(scale * 2 ** word for word in range(words))
        gaps = {
            times[right] - times[left]
            for left, right in combinations(range(words), 2)
        }
        assert len(gaps) == words * (words - 1) // 2
        assert min(gaps) >= scale


def disjoint_edge_tuples(vertices, arms):
    edges = tuple(combinations(vertices, 2))

    def extend(prefix, used):
        if len(prefix) == arms:
            yield tuple(prefix)
            return
        for edge in edges:
            if used.isdisjoint(edge):
                yield from extend(prefix + [edge], used | set(edge))

    yield from extend([], set())


def check_address_support():
    for arms in range(2, 5):
        vertices = tuple(range(2 * arms + 1))
        edges = tuple(combinations(vertices, 2))
        all_support = {(edge,) * (2 * arms) for edge in edges}

        pair_disjoint = set()
        for edge_tuple in disjoint_edge_tuples(vertices, arms):
            # Slot order: all ket roles, then all bra roles.
            pair_disjoint.add(edge_tuple + edge_tuple)
        assert pair_disjoint
        assert all_support.isdisjoint(pair_disjoint)

        # Without the endpoint-disjoint restriction, pi_pair does meet
        # pi_all at every all-equal edge tuple.
        unrestricted_intersection = {
            (edge,) * arms + (edge,) * arms for edge in edges
        }
        assert unrestricted_intersection == all_support


def main():
    check_frozen_scope()
    check_positive_selection()
    check_complex_polarization()
    check_moments_centering_atoms_and_baseline()
    check_flip_parity_for_arbitrary_tuples()
    check_conditional_fibres_and_pure_top()
    check_one_t_word_gaps()
    check_address_support()
    print("Independent R-756P hostile audit: PASS")
    print("finite PSD selection and polarization normalization: PASS")
    print("centered pure-top Bernoulli covariance firewall: PASS")
    print("arbitrary-tuple flips and source typing: PASS")
    print("pi_all / internally-disjoint pi_pair support: PASS")
    print("scope: G_PSD-identification and G_diagonal-spread remain OPEN")


if __name__ == "__main__":
    main()


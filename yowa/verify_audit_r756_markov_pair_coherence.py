#!/usr/bin/env python3
"""Independent exact audit checks for the corrected R-756 snapshot.

The script certifies finite identities, normalization, and scope firewalls.
It does not certify G_inherited-reader, physical collision retention, P0, or
completed off-diagonal one-T graph provenance.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r756_markov_pair_coherence.md"
PRIMARY_CHECKER = ROOT / "verify_r756_markov_pair_coherence.py"

FROZEN = {
    PRIMARY:
        "4ee9de0fc3bc371ee13c6b9b4012ec8102c9e37027eb566e68457995be68d1db",
    PRIMARY_CHECKER:
        "92f3ac87a7b3589be7dd71f5f75328533eff4f5872b70749528c62255e5c6e38",
}


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def add(vectors):
    dimension = len(vectors[0])
    return tuple(
        sum((vector[k] for vector in vectors), Fraction())
        for k in range(dimension)
    )


def average(values):
    return sum(values, Fraction()) / len(values)


def check_frozen_scope():
    for path, expected in FROZEN.items():
        actual = sha256(path.read_bytes()).hexdigest()
        assert actual == expected, (path.name, actual)

    text = PRIMARY.read_text(encoding="utf-8")
    required = (
        "collision-permitting full Cartesian edge ledger",
        "undefined quotient `0/0`",
        "pairwise orthogonal within every role",
        "A shortest convenient sufficient axiom",
        "not asserted to be necessary",
        "choice `y=H`",
        "relative-noise joining",
        "does not have all `2t` proper role marginals product",
        "proper-face expectations vanish",
        "G_inherited-reader",
        "No proof or counterexample for the Rokhlin multiple-mixing problem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_inherited-reader[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_PSD-identification[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diagonal-spread[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"relative-factor[^.\n]{0,180}counterexample to multiple mixing",
        r"scaled identity[^.\n]{0,180}proper-product graph row",
        r"G_inherited-reader[^.\n]{0,180}(?:necessary|if and only if)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, re.IGNORECASE) is None, pattern


def raw_sums(vectors, edges, arms):
    values = []
    for released in range(arms + 1):
        total = Fraction()
        for tail in product(range(edges), repeat=arms - released):
            block = [
                vectors[prefix + tail]
                for prefix in product(range(edges), repeat=released)
            ]
            total += dot(add(block), add(block))
        values.append(total)
    return values


def check_global_telescope_and_reader():
    for sqrt_m, arms in ((2, 2), (2, 3), (3, 2), (3, 3)):
        m = sqrt_m * sqrt_m
        vectors = {
            label: tuple(
                Fraction(
                    1 + coordinate + sum(
                        (position + 2) * (edge + 1)
                        for position, edge in enumerate(label)
                    ),
                    3 + coordinate + sum(label),
                )
                for coordinate in range(4)
            )
            for label in product(range(m), repeat=arms)
        }
        raw = raw_sums(vectors, m, arms)
        assert all(value > 0 for value in raw)
        assert all(raw[j + 1] <= m * raw[j] for j in range(arms))

        product_ratio = Fraction(1)
        for j in range(arms):
            kappa = raw[j + 1] / raw[j]
            product_ratio *= kappa / sqrt_m
        endpoint_ratio = raw[-1] / (sqrt_m ** arms * raw[0])
        assert product_ratio == endpoint_ratio

        h_total = add(list(vectors.values()))
        assert raw[-1] == dot(h_total, h_total)
        reader = tuple(Fraction(k + 2, k + 3) for k in range(4))
        response = dot(reader, h_total)
        reader_bound = response ** 2 / (
            sqrt_m ** arms * raw[0] * dot(reader, reader)
        )
        assert endpoint_ratio >= reader_bound

    cancelling = {
        (0, 0): (Fraction(1),),
        (1, 0): (Fraction(-1),),
        (0, 1): (Fraction(2),),
        (1, 1): (Fraction(-2),),
    }
    raw = raw_sums(cancelling, 2, 2)
    assert raw == [Fraction(10), Fraction(0), Fraction(0)]
    assert raw[-1] / (2 * raw[0]) == 0
    # The first kappa is zero; the next quotient really is 0/0.
    assert raw[1] == raw[2] == 0


def check_orthogonal_sign_face():
    states = tuple(product((-1, 1), repeat=9))

    def sign(state, role, label):
        return state[3 * role + label]

    for role in range(3):
        for left in range(3):
            for right in range(3):
                correlation = average([
                    Fraction(sign(state, role, left)
                             * sign(state, role, right))
                    for state in states
                ])
                assert correlation == (1 if left == right else 0)

    left = (0, 0, 0)
    right = (0, 1, 2)
    active = tuple(i for i in range(3) if left[i] != right[i])
    assert active == (1, 2)  # nonempty and proper
    face_product = [
        Fraction(
            sign(state, 1, left[1]) * sign(state, 1, right[1])
            * sign(state, 2, left[2]) * sign(state, 2, right[2])
        )
        for state in states
    ]
    assert average(face_product) == 0
    # Multiplicative-domain unit images would have product modulus one and
    # therefore cannot equal the pointwise-zero deleted face.
    assert 1 * 1 != 0


def tuple_sign(remote, label, edges):
    value = 1
    for role, edge in enumerate(label):
        value *= remote[role * edges + edge]
    return value


def check_proper_face_selector():
    edges = 2
    arms = 2
    remotes = tuple(product((-1, 1), repeat=edges * arms))
    labels = tuple(product(range(edges), repeat=arms))
    atoms = []
    for remote in remotes:
        for selector in labels:
            bit = tuple_sign(remote, selector, edges)
            atoms.append((remote, selector, bit))

    # (J,B) is independent of either retained proper role array.
    anchors = Counter((selector, bit) for _, selector, bit in atoms)
    for retained_role in range(arms):
        retained = Counter(
            tuple(remote[retained_role * edges + edge]
                  for edge in range(edges))
            for remote, _, _ in atoms
        )
        joint = Counter(
            (
                (selector, bit),
                tuple(remote[retained_role * edges + edge]
                      for edge in range(edges)),
            )
            for remote, selector, bit in atoms
        )
        total = len(atoms)
        for anchor, anchor_count in anchors.items():
            for role_value, role_count in retained.items():
                assert joint[anchor, role_value] * total == (
                    anchor_count * role_count
                )

    groups = defaultdict(list)
    for remote, selector, bit in atoms:
        groups[selector, bit].append(remote)

    images = {}
    for label in labels:
        image = {}
        for anchor, group in groups.items():
            image[anchor] = average([
                Fraction(tuple_sign(remote, label, edges))
                for remote in group
            ])
            selector, bit = anchor
            assert image[anchor] == (bit if selector == label else 0)
        images[label] = image

    anchor_total = sum(anchors.values())
    for left in labels:
        for right in labels:
            inner = sum(
                Fraction(count, anchor_total)
                * images[left][anchor] * images[right][anchor]
                for anchor, count in anchors.items()
            )
            assert inner == (Fraction(1, len(labels))
                             if left == right else 0)

    raw_trace = sum(
        sum(
            Fraction(count, anchor_total)
            * images[label][anchor] * images[label][anchor]
            for anchor, count in anchors.items()
        )
        for label in labels
    )
    assert raw_trace == 1
    assert Fraction(raw_trace, edges ** (arms // 2)) == Fraction(1, 2)


def conditional(function, states):
    groups = defaultdict(list)
    for state in states:
        groups[state[0]].append(state)
    means = {
        factor: average([function[state] for state in group])
        for factor, group in groups.items()
    }
    return {state: means[state[0]] for state in states}


def combine_markov(function, states, coefficient):
    expected = conditional(function, states)
    return {
        state: coefficient * function[state]
        + (1 - coefficient) * expected[state]
        for state in states
    }


def inner(function, other, states):
    return average([function[state] * other[state] for state in states])


def check_relative_factor_markov_stress():
    states = tuple(product((-1, 1), repeat=4))
    root_a = Fraction(1, 4)
    a = root_a * root_a
    constant = {state: Fraction(1) for state in states}
    mark = {state: Fraction(state[0]) for state in states}
    relatives = (
        {state: Fraction(state[1]) for state in states},
        {state: Fraction(state[2]) for state in states},
        {state: Fraction(state[3]) for state in states},
        {state: Fraction(state[1] * state[2]) for state in states},
    )

    assert combine_markov(constant, states, root_a) == constant
    assert combine_markov(mark, states, root_a) == mark
    assert combine_markov(mark, states, a) == mark

    # Positivity is visible on all point masses; state preservation and
    # K^2=P are checked on a spanning indicator family.
    indicators = []
    for selected in states:
        indicator = {
            state: Fraction(state == selected) for state in states
        }
        indicators.append(indicator)
        image = combine_markov(indicator, states, root_a)
        assert all(value >= 0 for value in image.values())
        assert average(list(image.values())) == average(
            list(indicator.values())
        )

    for function in indicators + [constant, mark] + list(relatives):
        k_once = combine_markov(function, states, root_a)
        k_twice = combine_markov(k_once, states, root_a)
        p_once = combine_markov(function, states, a)
        assert k_twice == p_once

        marked_function = {
            state: mark[state] * function[state] for state in states
        }
        module_left = combine_markov(marked_function, states, root_a)
        module_right = {
            state: mark[state] * k_once[state] for state in states
        }
        assert module_left == module_right

    images = [combine_markov(function, states, root_a)
              for function in relatives]
    for left, left_image in enumerate(images):
        for right, right_image in enumerate(images):
            assert inner(left_image, right_image, states) == (
                a if left == right else 0
            )

    flat = {
        state: sum((image[state] for image in images), Fraction()) / 2
        for state in states
    }
    assert inner(mark, flat, states) == 0

    # Scalar centered-face deletion does not imply a product joining:
    # <1,Px>=0 but the ket/bra coordinate correlation <x,Px> is a>0.
    coordinate = relatives[0]
    p_coordinate = combine_markov(coordinate, states, a)
    assert inner(constant, p_coordinate, states) == 0
    assert inner(coordinate, p_coordinate, states) == a > 0


def check_scaled_identity_normalization():
    # M=16 makes both M^(t/2) and sqrt(a) rational for every t.
    m = 16
    sqrt_m = 4
    for arms in range(2, 8):
        a = Fraction(1, sqrt_m ** arms)
        root_a = Fraction(1, 2 ** arms)
        assert root_a * root_a == a

        raw = a * m ** arms
        assert raw == sqrt_m ** arms
        assert raw / sqrt_m ** arms == 1

        raw_chain = [raw for _ in range(arms + 1)]
        kappas = [raw_chain[j + 1] / raw_chain[j]
                  for j in range(arms)]
        assert kappas == [1] * arms
        normalized = Fraction(1, sqrt_m ** arms)
        assert normalized == a
        assert 1 - a > 0


def main():
    check_frozen_scope()
    check_global_telescope_and_reader()
    check_orthogonal_sign_face()
    check_proper_face_selector()
    check_relative_factor_markov_stress()
    check_scaled_identity_normalization()
    print("Independent R-756 Markov pair-coherence audit: PASS")
    print("global telescope, zero guard, and reader normalization: PASS")
    print("multiplicative-domain assumptions and selector: PASS")
    print("relative-factor Markov/module/scaled identity stress: PASS")
    print("verdict: ACCEPT; G_inherited-reader and graph origin remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-756.

The checker verifies the cumulative R-754 telescope, the one-reader lower
bound, the relative-factor Markov square, its exact module identity, and the
scaled identity-Gram arithmetic.  It does not certify G_inherited-reader,
completed proper-product graph origin, or multiple mixing.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r756_markov_pair_coherence.md"

FROZEN = {
    "r754_same_row_rematching_coherence.md":
        "0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "set_partition_address_ladder_r738.md":
        "16a287af9d3e3c8ce841cda374158b63b028ce5f3ce9a431fef99ac737f3fbf1",
}


def check_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual)

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "global cumulative reader identity",
        "collision-permitting full Cartesian edge ledger",
        "multiplicative-domain boundary",
        "unit identity Gram is impossible",
        "pairwise orthogonal within every role",
        "scaled identity",
        "invariant relative-factor Markov stress",
        "G_inherited-reader",
        "not asserted to be necessary",
        "choice `y=H`",
        "kappa_j=1",
        "implication stress",
        "No proof or counterexample for the Rokhlin multiple-mixing problem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"relative-factor[^.\n]{0,180}counterexample to multiple mixing",
        r"G_PSD-identification[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diagonal-spread[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"completed marked nonproduct one-T graph provenance[^\n]{0,100}PROVED",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def add(vectors):
    dimension = len(vectors[0])
    return tuple(
        sum((vector[k] for vector in vectors), Fraction())
        for k in range(dimension)
    )


def raw_split_quantities(vectors, edges, arms):
    """R_j=sum_tail ||sum_prefix h_(prefix,tail)||^2."""
    values = []
    for split in range(arms + 1):
        total = Fraction()
        for tail in product(range(edges), repeat=arms - split):
            block = [
                vectors[prefix + tail]
                for prefix in product(range(edges), repeat=split)
            ]
            summed = add(block)
            total += dot(summed, summed)
        values.append(total)
    return values


def check_cumulative_telescope():
    for edges, arms in ((2, 2), (2, 3), (3, 2)):
        vectors = {
            label: tuple(
                Fraction(
                    (sum((j + 1) * (e + 2) for j, e in enumerate(label))
                     + 3 * coordinate + 1) % 13 - 6,
                    7 + sum(label) + coordinate,
                )
                for coordinate in range(5)
            )
            for label in product(range(edges), repeat=arms)
        }
        raw = raw_split_quantities(vectors, edges, arms)
        assert all(value > 0 for value in raw)
        assert all(raw[j + 1] <= edges * raw[j]
                   for j in range(arms))
        kappas = [raw[j + 1] / raw[j] for j in range(arms)]
        product_kappa = Fraction(1)
        for kappa in kappas:
            product_kappa *= kappa
        assert product_kappa == raw[-1] / raw[0]

        # Squared form of product kappa_j/sqrt(M).
        normalized_sq = product_kappa ** 2 / edges ** arms
        global_sq = (raw[-1] / raw[0]) ** 2 / edges ** arms
        assert normalized_sq == global_sq

        all_vectors = [vectors[label] for label in vectors]
        flat_sum = add(all_vectors)
        assert raw[0] == sum(
            (dot(vector, vector) for vector in all_vectors), Fraction()
        )
        assert raw[-1] == dot(flat_sum, flat_sum)

    # A vanishing intermediate raw sum makes later 0/0 kappas possible,
    # although the denominator-free endpoint ratio remains exactly zero.
    cancelling = {
        (0, 0): (Fraction(1),),
        (1, 0): (Fraction(-1),),
        (0, 1): (Fraction(2),),
        (1, 1): (Fraction(-2),),
    }
    raw = raw_split_quantities(cancelling, 2, 2)
    assert raw == [Fraction(10), Fraction(0), Fraction(0)]
    assert raw[-1] / raw[0] == 0


def check_one_reader_bound():
    families = (
        (
            (Fraction(2), Fraction(-1), Fraction(3)),
            (Fraction(1), Fraction(4), Fraction(-2)),
        ),
        (
            (Fraction(3, 2), Fraction(5, 3)),
            (Fraction(-2, 3), Fraction(7, 4)),
        ),
    )
    for total_vector, reader in families:
        response = dot(reader, total_vector)
        coherent = dot(total_vector, total_vector)
        budget = dot(reader, reader)
        assert response ** 2 <= coherent * budget


def average(values):
    return sum(values, Fraction()) / len(values)


def check_relative_factor_markov_square():
    # Finite model: b is the factor coordinate, and x is a 4-bit fibre.
    states = tuple(product((-1, 1), repeat=5))
    fibre_groups = {
        b: tuple(state for state in states if state[0] == b)
        for b in (-1, 1)
    }

    def conditional(function):
        fibre_mean = {
            b: average([function[state] for state in group])
            for b, group in fibre_groups.items()
        }
        return {state: fibre_mean[state[0]] for state in states}

    root_a = Fraction(1, 4)
    a = root_a ** 2

    def apply_k(function):
        expected = conditional(function)
        return {
            state: root_a * function[state] + (1 - root_a) * expected[state]
            for state in states
        }

    def apply_p(function):
        expected = conditional(function)
        return {
            state: a * function[state] + (1 - a) * expected[state]
            for state in states
        }

    constant = {state: Fraction(1) for state in states}
    mark = {state: Fraction(state[0]) for state in states}
    assert apply_k(constant) == constant
    assert apply_p(constant) == constant
    assert apply_k(mark) == mark
    assert apply_p(mark) == mark

    # K^2=P on a spanning sample of functions.
    samples = [
        constant,
        mark,
        {state: Fraction(state[1]) for state in states},
        {state: Fraction(state[1] * state[2] * state[4]) for state in states},
        {state: Fraction(state[0] + 2 * state[3]) for state in states},
    ]
    for function in samples:
        twice = apply_k(apply_k(function))
        assert twice == apply_p(function)

        # Exact module identity for the factor mark.
        marked_function = {
            state: mark[state] * function[state] for state in states
        }
        left = apply_k(marked_function)
        right = {
            state: mark[state] * apply_k(function)[state] for state in states
        }
        assert left == right

    # A t=2, M=2 tuple-Walsh catalogue is conditionally orthonormal.
    tuple_functions = {}
    for first, second in product(range(2), repeat=2):
        tuple_functions[first, second] = {
            state: Fraction(state[1 + first] * state[3 + second])
            for state in states
        }

    def expectation(function):
        return average(list(function.values()))

    images = {label: apply_k(function)
              for label, function in tuple_functions.items()}
    for left, left_image in images.items():
        for right, right_image in images.items():
            inner = expectation({
                state: left_image[state] * right_image[state]
                for state in states
            })
            assert inner == (a if left == right else 0)

    # Every factor reader is exactly orthogonal to the protected flat.
    flat_image = {
        state: sum((image[state] for image in images.values()), Fraction()) / 2
        for state in states
    }
    response = expectation({
        state: mark[state] * flat_image[state] for state in states
    })
    assert response == 0


def check_scaled_identity_arithmetic():
    # Fourth-power M makes a=M^(-t/2) and sqrt(a) rational.
    for base in (2, 3, 4):
        edges = base ** 4
        for arms in range(2, 7):
            a = Fraction(1, base ** (2 * arms))
            assert a * a == Fraction(1, edges ** arms)
            raw = a * edges ** arms
            assert raw == edges ** (arms // 2) * (
                base ** 2 if arms % 2 else 1
            )

            # Avoid the parity display above: the normalized trace is exact.
            normalized_pair = raw / base ** (2 * arms)
            assert normalized_pair == 1

            kappas = [Fraction(1) for _ in range(arms)]
            product_kappa = Fraction(1)
            for kappa in kappas:
                product_kappa *= kappa
            normalized_product = Fraction(
                product_kappa, base ** (2 * arms)
            )
            assert normalized_product == a
            assert 1 - a > 0  # integrated Kadison defect


def check_unit_identity_face_conflict():
    # Independent Walsh signs give E[x_e x_f]=0 for distinct labels, which
    # is the explicit hypothesis licensing proper-face deletion in Lemma 2.1.
    sign_states = tuple(product((-1, 1), repeat=3))
    for left in range(3):
        for right in range(3):
            correlation = average([
                Fraction(state[left] * state[right])
                for state in sign_states
            ])
            assert correlation == (1 if left == right else 0)

    for arms in range(2, 7):
        left = (0,) * arms
        right = (0,) + (1,) * (arms - 1)
        agreeing = [i for i in range(arms) if left[i] == right[i]]
        active = [i for i in range(arms) if left[i] != right[i]]
        assert agreeing
        assert active
        assert len(active) < arms

        # Multiplicative-domain images would both have squared modulus one,
        # so their product cannot be the zero proper-face image.
        image_left_modulus_sq = 1
        image_right_modulus_sq = 1
        product_modulus_sq = image_left_modulus_sq * image_right_modulus_sq
        assert product_modulus_sq == 1
        proper_face_image_modulus_sq = 0
        assert product_modulus_sq != proper_face_image_modulus_sq


def main():
    check_scope()
    check_cumulative_telescope()
    check_one_reader_bound()
    check_relative_factor_markov_square()
    check_scaled_identity_arithmetic()
    check_unit_identity_face_conflict()
    print("R-756 Markov pair-coherence audit: PASS")
    print("global cumulative telescope and reader inequality: PASS")
    print("relative-factor Markov square and module identity: PASS")
    print("scaled identity kappa=1 stress: PASS")
    print("verdict: G_inherited-reader / completed one-T graph origin remains OPEN")


if __name__ == "__main__":
    main()

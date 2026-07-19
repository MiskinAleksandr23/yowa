#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-757.

This checker independently tests finite common-map exchangeable extensions,
relative source factorization, complex arm-local polarization with the exact
constant, the collider/no-three-arm obstruction, and the corrected derived
moving-mark graph syntax.  Topological tightness, de Finetti itself, and the
open same-row origin gates remain mathematical (not computational) claims.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r757_covariance_transfer.md"
PRIMARY_CHECKER = ROOT / "verify_r757_covariance_transfer.py"
AUDIT = ROOT / "audit_r757_covariance_transfer.md"

FROZEN = {
    "zero_face_channel_layers_r151.md":
        "e0ed40993a4a6e70d449f4ab8baa4e25f5dd7e32ebcad3690a87ddbc60d7cff9",
    "conditional_square_reflection_r512.md":
        "b6e01d033d686021c1b1d7e63788b8024318b3565dca52df6e8d9dd7f95d3b75",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
    "r757_covariance_transfer.md":
        "b8669de04cd6f58733c1d1cdb8c415a3fea88738c370f2a9dbd2510063960e1c",
    "verify_r757_covariance_transfer.py":
        "61290304725dc56cd187ad59c5341567b2d29bd46a923b8c6c433c97ccda081f",
}


def check_frozen_and_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual, expected)

    primary = PRIMARY.read_text(encoding="utf-8")
    checker = PRIMARY_CHECKER.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    primary_required = (
        "rho_d^arm = protected two-arm marginal of eta_(d+1)",
        "**abstract** countable arm extension",
        "No extra physical graph arm",
        "joint-convergence\nhypothesis",
        "No unmarked\nlimit is silently upgraded to marked convergence",
        "Derived moving mark on a literal two-arm one-`T` row",
        "not a three-role off-diagonal joining",
        "not claimed to be logically necessary",
        "No proof or counterexample for the Rokhlin",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "ACCEPT after material scope correction",
        "there is no remaining\noff-by-one ambiguity",
        "post-limit conditional-iid",
        "SUFFICIENT FOR ROUTE",
        "NOT NECESSARY IN GENERAL",
        "No proof or counterexample",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        r"### 4\.1 Literal one-`T` realization",
        r"0,\s*n,\s*3n",
        r"G_mark-ext\s+(?:PROVED|CLOSED YES)",
        r"Theta_d is (?:a )?(?:visible|physical) anchor",
        r"marked coefficient[^.\n]{0,100}counterexample to multiple mixing",
    )
    for pattern in forbidden:
        assert re.search(pattern, primary, flags=re.IGNORECASE) is None, pattern

    assert "derived moving-mark augmentation" in checker
    assert "actual DER mark: OPEN" in checker


def tensor_law(kernel, degree):
    law = {}
    for word in product(tuple(kernel), repeat=degree):
        probability = Fraction(1)
        for symbol in word:
            probability *= kernel[symbol]
        law[word] = probability
    return law


def iid_mixture(weights, kernels, degree):
    result = defaultdict(Fraction)
    for source, weight in weights.items():
        for word, probability in tensor_law(kernels[source], degree).items():
            result[word] += weight * probability
    return dict(result)


def push_kernel(kernel, mapping):
    result = defaultdict(Fraction)
    for symbol, probability in kernel.items():
        result[mapping[symbol]] += probability
    return dict(result)


def push_word_law(law, mapping):
    result = defaultdict(Fraction)
    for word, probability in law.items():
        result[tuple(mapping[symbol] for symbol in word)] += probability
    return dict(result)


def marginalize_last(law):
    result = defaultdict(Fraction)
    for word, probability in law.items():
        result[word[:-1]] += probability
    return dict(result)


def check_two_depth_common_map_extension():
    weights = {0: Fraction(1, 6), 1: Fraction(1, 3), 2: Fraction(1, 2)}
    kernels = {
        0: {-2: Fraction(1, 2), 0: Fraction(1, 3), 3: Fraction(1, 6)},
        1: {-2: Fraction(1, 5), 0: Fraction(1, 5), 3: Fraction(3, 5)},
        2: {-2: Fraction(1, 4), 0: Fraction(1, 2), 3: Fraction(1, 4)},
    }
    first_map = {-2: -1, 0: 1, 3: 1}
    second_map = {-1: 7, 1: 9}

    first_kernels = {
        source: push_kernel(kernel, first_map)
        for source, kernel in kernels.items()
    }
    second_kernels = {
        source: push_kernel(kernel, second_map)
        for source, kernel in first_kernels.items()
    }

    for degree in range(2, 7):
        base = iid_mixture(weights, kernels, degree)
        stage_one = push_word_law(base, first_map)
        expected_one = iid_mixture(weights, first_kernels, degree)
        assert stage_one == expected_one

        stage_two = push_word_law(stage_one, second_map)
        expected_two = iid_mixture(weights, second_kernels, degree)
        assert stage_two == expected_two
        assert sum(stage_two.values(), Fraction()) == 1

        # Full finite permutation invariance and projective consistency.
        chosen_permutations = tuple(permutations(range(degree)))
        for word, probability in stage_two.items():
            for permutation in chosen_permutations:
                permuted = tuple(word[index] for index in permutation)
                assert stage_two[permuted] == probability
        if degree > 2:
            assert marginalize_last(stage_two) == iid_mixture(
                weights, second_kernels, degree - 1
            )


# Exact complex arithmetic as pairs of Fractions.
ZERO = (Fraction(), Fraction())


def cadd(left, right):
    return left[0] + right[0], left[1] + right[1]


def cscale(scale, value):
    return scale * value[0], scale * value[1]


def cmul(left, right):
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def cconj(value):
    return value[0], -value[1]


def abs2(value):
    return value[0] * value[0] + value[1] * value[1]


def conditional_mean(kernel, values):
    result = ZERO
    for symbol, probability in kernel.items():
        result = cadd(result, cscale(probability, values[symbol]))
    return result


def check_relative_source_and_complex_polarization():
    weights = {0: Fraction(2, 7), 1: Fraction(5, 7)}
    kernels = {
        0: {-1: Fraction(3, 4), 1: Fraction(1, 4)},
        1: {-1: Fraction(1, 5), 1: Fraction(4, 5)},
    }
    mark = {0: Fraction(3, 2), 1: Fraction(-2, 3)}
    bound = max(abs(value) for value in mark.values())
    # Four edges make the exact M^(-1/2) normalization rational.
    normalization = Fraction(1, 2)

    left = (
        {-1: (Fraction(1), Fraction(2)), 1: (Fraction(-2), Fraction(1))},
        {-1: (Fraction(3, 2), Fraction(-1)), 1: (Fraction(1), Fraction(3))},
        {-1: (Fraction(-1), Fraction(1, 3)), 1: (Fraction(4), Fraction(-2))},
        {-1: (Fraction(2), Fraction()), 1: (Fraction(-1, 2), Fraction(5, 2))},
    )
    right = (
        {-1: (Fraction(-1), Fraction(1)), 1: (Fraction(3), Fraction(-2))},
        {-1: (Fraction(2), Fraction(2)), 1: (Fraction(-3), Fraction(1, 2))},
        {-1: (Fraction(1, 4), Fraction(-2)), 1: (Fraction(2), Fraction(1))},
        {-1: (Fraction(-2), Fraction(3, 2)), 1: (Fraction(1), Fraction(-1))},
    )

    qx = {
        (source, edge): conditional_mean(kernels[source], left[edge])
        for source in weights for edge in range(len(left))
    }
    qy = {
        (source, edge): conditional_mean(kernels[source], right[edge])
        for source in weights for edge in range(len(right))
    }

    def scalar(current_qy):
        total = Fraction()
        for source, weight in weights.items():
            for edge in range(len(left)):
                product_value = cmul(qx[source, edge], cconj(current_qy[source, edge]))
                total += weight * mark[source] * product_value[0]
        return normalization * total

    raw = scalar(qy)
    if raw < 0:
        qy = {key: cscale(Fraction(-1), value) for key, value in qy.items()}
        raw = scalar(qy)
    assert raw > 0

    weighted = {}
    unweighted = {}
    for sign_name, positive_mark in (
        ("+", {source: max(mark[source], 0) for source in weights}),
        ("-", {source: max(-mark[source], 0) for source in weights}),
    ):
        for epsilon in (-1, 1):
            weighted[sign_name, epsilon] = normalization * sum(
                weights[source]
                * positive_mark[source]
                * abs2(cadd(qx[source, edge], cscale(Fraction(epsilon), qy[source, edge])))
                for source in weights for edge in range(len(left))
            )
            unweighted[epsilon] = normalization * sum(
                weights[source]
                * abs2(cadd(qx[source, edge], cscale(Fraction(epsilon), qy[source, edge])))
                for source in weights for edge in range(len(left))
            )
            assert weighted[sign_name, epsilon] <= bound * unweighted[epsilon]

    polarized = (
        weighted["+", 1] - weighted["+", -1]
        - weighted["-", 1] + weighted["-", -1]
    )
    assert polarized == 4 * raw
    assert weighted["+", 1] + weighted["-", -1] >= 4 * raw

    if weighted["+", 1] >= weighted["-", -1]:
        assert unweighted[1] >= 2 * raw / bound
    else:
        assert unweighted[-1] >= 2 * raw / bound

    # A source-previsible mark yields exchangeability at every finite degree.
    marked_law = defaultdict(Fraction)
    degree = 5
    for source, weight in weights.items():
        for word, probability in tensor_law(kernels[source], degree).items():
            marked_law[(mark[source], word)] += weight * probability
    for (fixed_mark, word), probability in marked_law.items():
        for permutation in permutations(range(degree)):
            permuted = tuple(word[index] for index in permutation)
            assert marked_law[(fixed_mark, permuted)] == probability


def check_collider_and_no_marked_extension():
    parity_states = tuple((y * z, y, z) for y, z in product((-1, 1), repeat=2))

    for coordinates in ((0, 1), (0, 2), (1, 2)):
        counts = defaultdict(int)
        for state in parity_states:
            counts[tuple(state[index] for index in coordinates)] += 1
        assert len(counts) == 4 and set(counts.values()) == {1}

    assert sum(m * y * z for m, y, z in parity_states) == 4
    assert sum(m for m, _, _ in parity_states) == 0

    # The unmarked iid source is trivial: both conditional arm means are zero,
    # but the marked covariance is one.
    assert sum(y for _, y, _ in parity_states) == 0
    assert sum(z for _, _, z in parity_states) == 0

    compatible = []
    for state in product((-1, 1), repeat=4):
        m, y1, y2, y3 = state
        if all(m == left * right for left, right in ((y1, y2), (y1, y3), (y2, y3))):
            compatible.append(state)
    assert compatible == [(1, -1, -1, -1), (1, 1, 1, 1)]
    assert all(state[0] == 1 for state in compatible)


def check_two_arm_graph_syntax():
    for n in range(1, 257):
        graph_times = (n, 3 * n)
        assert graph_times[1] - graph_times[0] == 2 * n
        for y, z in product((-1, 1), repeat=2):
            derived_mark = y * z
            assert derived_mark * y * z == 1


def main():
    check_frozen_and_scope()
    check_two_depth_common_map_extension()
    check_relative_source_and_complex_polarization()
    check_collider_and_no_marked_extension()
    check_two_arm_graph_syntax()
    print("Independent R-757 covariance-transfer hostile audit: PASS")
    print("Actual DER marked extension, spread, and pair coherence: OPEN")


if __name__ == "__main__":
    main()

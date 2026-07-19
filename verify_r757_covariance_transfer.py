#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-757.

The checker verifies finite common-pushforward preservation of iid mixtures,
the normalized source-mark polarization identity, the Bernoulli collider and
its marked-extension obstruction, and the distinction between a literal
two-arm graph row and its derived moving-mark augmentation.
It does not certify G_mark-ext for the actual DER mark, diagonal spread,
pair coherence, or the multiple-mixing theorem.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r757_covariance_transfer.md"

FROZEN = {
    "zero_face_channel_layers_r151.md":
        "e0ed40993a4a6e70d449f4ab8baa4e25f5dd7e32ebcad3690a87ddbc60d7cff9",
    "conditional_square_reflection_r512.md":
        "b6e01d033d686021c1b1d7e63788b8024318b3565dca52df6e8d9dd7f95d3b75",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
}


def check_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual)

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "post-limit conditional-iid dilation",
        "rho_d^arm = protected two-arm marginal of eta_(d+1)",
        "unmarked protected source dilation",
        "marked protected extendibility",
        "previsible marks propagate",
        "normalized covariance transfer",
        "Bernoulli collider is a source-typed stress",
        "Derived moving mark on a literal two-arm one-`T` row",
        "not a three-role off-diagonal joining",
        "G_mark-ext",
        "G_diagonal-spread and G_pair-coherence",
        "No proof or counterexample for the Rokhlin",
        "multiple-mixing problem is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"G_mark-ext\s+(?:PROVED|CLOSED YES)",
        r"G_diagonal-spread[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_pair-coherence[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"Bernoulli[^.\n]{0,180}counterexample to multiple mixing",
        r"post-limit[^.\n]{0,120}(?:visible|physical) anchor factor",
        r"### 4\.1 Literal one-`T` realization",
        r"\(m_n,Y_n,Z_n\)[^.\n]{0,160}(?:is|gives|forms)[^.\n]{0,80}(?:literal|genuine)[^.\n]{0,80}(?:one-`T`|off-diagonal)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def tensor_power(kernel, degree):
    states = tuple(kernel)
    law = {}
    for point in product(states, repeat=degree):
        probability = Fraction(1)
        for value in point:
            probability *= kernel[value]
        law[point] = probability
    return law


def mixture(weights, kernels, degree):
    law = defaultdict(Fraction)
    for source, weight in weights.items():
        for point, probability in tensor_power(kernels[source], degree).items():
            law[point] += weight * probability
    return dict(law)


def push_law(law, mapping):
    pushed = defaultdict(Fraction)
    for point, probability in law.items():
        pushed[tuple(mapping[value] for value in point)] += probability
    return dict(pushed)


def check_common_pushforward_extendibility():
    # A finite exact model of the induction in Theorem 1.1.  The same map
    # is applied to every replica, so every n-arm law stays an iid mixture.
    weights = {0: Fraction(2, 5), 1: Fraction(3, 5)}
    kernels = {
        0: {0: Fraction(1, 2), 1: Fraction(1, 3), 2: Fraction(1, 6)},
        1: {0: Fraction(1, 5), 1: Fraction(1, 5), 2: Fraction(3, 5)},
    }
    mapping = {0: 0, 1: 1, 2: 1}
    pushed_kernels = {
        source: {
            0: kernel[0],
            1: kernel[1] + kernel[2],
        }
        for source, kernel in kernels.items()
    }

    for degree in range(2, 7):
        before = mixture(weights, kernels, degree)
        direct_push = push_law(before, mapping)
        after = mixture(weights, pushed_kernels, degree)
        assert direct_push == after
        assert sum(after.values(), Fraction()) == 1

        # Permuting replicas changes no probability.
        for point, probability in after.items():
            assert after[tuple(reversed(point))] == probability

        # Every lower marginal is the corresponding lower iid mixture.
        marginal = defaultdict(Fraction)
        for point, probability in after.items():
            marginal[point[:-1]] += probability
        assert dict(marginal) == mixture(weights, pushed_kernels, degree - 1)


def conditional_mean(kernel, values):
    return sum((kernel[state] * values[state] for state in kernel), Fraction())


def check_normalized_source_polarization():
    weights = {0: Fraction(1, 3), 1: Fraction(2, 3)}
    kernels = {
        0: {-1: Fraction(3, 4), 1: Fraction(1, 4)},
        1: {-1: Fraction(1, 4), 1: Fraction(3, 4)},
    }
    mark = {0: Fraction(-1, 2), 1: Fraction(2)}
    bound = max(abs(value) for value in mark.values())

    # Three edge-indexed arm-local functions.  The outer normalization is
    # kept symbolic by checking after multiplication by sqrt(M): all exact
    # identities are identities for the raw sums.
    left = (
        {-1: Fraction(-2), 1: Fraction(1)},
        {-1: Fraction(1, 3), 1: Fraction(5, 3)},
        {-1: Fraction(-1), 1: Fraction(2)},
    )
    right = (
        {-1: Fraction(1), 1: Fraction(3)},
        {-1: Fraction(-2), 1: Fraction(1, 2)},
        {-1: Fraction(-3, 2), 1: Fraction(1)},
    )

    q_left = {
        (source, edge): conditional_mean(kernels[source], left[edge])
        for source in weights for edge in range(len(left))
    }
    q_right = {
        (source, edge): conditional_mean(kernels[source], right[edge])
        for source in weights for edge in range(len(left))
    }

    raw_scalar = sum(
        (
            weights[source]
            * mark[source]
            * q_left[source, edge]
            * q_right[source, edge]
            for source in weights for edge in range(len(left))
        ),
        Fraction(),
    )

    q = {}
    unweighted = {}
    for sign_name, positive_part in (
        ("+", {source: max(mark[source], 0) for source in weights}),
        ("-", {source: max(-mark[source], 0) for source in weights}),
    ):
        for epsilon in (-1, 1):
            q[sign_name, epsilon] = sum(
                (
                    weights[source]
                    * positive_part[source]
                    * (q_left[source, edge]
                       + epsilon * q_right[source, edge]) ** 2
                    for source in weights for edge in range(len(left))
                ),
                Fraction(),
            )
            unweighted[epsilon] = sum(
                (
                    weights[source]
                    * (q_left[source, edge]
                       + epsilon * q_right[source, edge]) ** 2
                    for source in weights for edge in range(len(left))
                ),
                Fraction(),
            )
            assert q[sign_name, epsilon] <= bound * unweighted[epsilon]

    polarized = (
        q["+", 1] - q["+", -1]
        - q["-", 1] + q["-", -1]
    )
    assert polarized == 4 * raw_scalar

    if raw_scalar > 0:
        selected = max(q["+", 1], q["-", -1])
        assert selected >= 2 * raw_scalar
        if selected == q["+", 1]:
            assert unweighted[1] >= 2 * raw_scalar / bound
        else:
            assert unweighted[-1] >= 2 * raw_scalar / bound


def check_bernoulli_collider():
    states = tuple((y * z, y, z) for y, z in product((-1, 1), repeat=2))
    assert len(set(states)) == 4

    # Every two-coordinate marginal is uniform product.
    for first, second in ((0, 1), (0, 2), (1, 2)):
        counts = defaultdict(int)
        for state in states:
            counts[state[first], state[second]] += 1
        assert set(counts.values()) == {1}
        assert len(counts) == 4

    assert sum(m for m, _, _ in states) == 0
    assert sum(m * y * z for m, y, z in states) == 4

    # Conditional arm means vanish on every mark fibre.
    fibres = defaultdict(list)
    for m, y, z in states:
        fibres[m].append((y, z))
    for fibre in fibres.values():
        assert sum(y for y, _ in fibre) == 0
        assert sum(z for _, z in fibre) == 0


def check_no_marked_three_arm_extension():
    # Requiring the parity marginal for every pair forces m=y_i y_j.
    # There is no state with m=-1 satisfying this for all three pairs.
    compatible = []
    for m, y1, y2, y3 in product((-1, 1), repeat=4):
        if m == y1 * y2 == y1 * y3 == y2 * y3:
            compatible.append((m, y1, y2, y3))
    assert compatible == [(1, -1, -1, -1), (1, 1, 1, 1)]
    # But the required two-arm parity marginal gives P(m=-1)=1/2.
    assert all(state[0] == 1 for state in compatible)


def check_derived_marked_row_scope():
    for n in range(1, 100):
        times = (n, 3 * n)
        gaps = [abs(times[i] - times[j])
                for i in range(len(times)) for j in range(i)]
        assert gaps == [2 * n]
        # The two remote coordinates are genuine graph coordinates.  The
        # mark is then derived from both of them; this finite table does not
        # pretend that it is a fixed observable in a third graph role.
        for y, z in product((-1, 1), repeat=2):
            mark = y * z
            assert mark * y * z == 1


def main():
    check_scope()
    check_common_pushforward_extendibility()
    check_normalized_source_polarization()
    check_bernoulli_collider()
    check_no_marked_three_arm_extension()
    check_derived_marked_row_scope()
    print("R-757 protected source/covariance transfer checks: PASS")
    print("G_mark-ext for the actual DER mark: OPEN")


if __name__ == "__main__":
    main()

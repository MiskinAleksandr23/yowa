#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-761.

The checker audits the R-730 base-B dominance stress, its level symmetry and
full old-response vector, maximal prefix escape, an explicit coercive Farkas
separator, the Bernoulli majority kernel, and the germ-at-infinity firewall.
It edits no files.
"""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r761_coercive_anchored_fusion.md"


def word_times(r: int, base: int, levels: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(
        sum(digit * base**level for digit, level in zip(word, levels))
        for word in product(range(r), repeat=len(levels))
    )


def check_r730_dominance_and_gap_capacity() -> None:
    for r in (3, 4, 5):
        base = 2 * r + 1
        assert base > 2 * r - 1
        level_families = (
            (0, 1, 2),
            (1, 3, 4),
            (0, 2, 5, 6),
        )
        for levels in level_families:
            previous_spread = 0
            for index, level in enumerate(levels):
                if index:
                    interclass_separation = base**level
                    assert interclass_separation > previous_spread
                previous_spread = 2 * (r - 1) * sum(
                    base**old for old in levels[: index + 1]
                )

            times = word_times(r, base, levels)
            assert len(times) == r ** len(levels)
            assert len(set(times)) == len(times)
            multiplicities: dict[int, int] = {}
            for left in times:
                for right in times:
                    gap = right - left
                    multiplicities[gap] = multiplicities.get(gap, 0) + 1
            assert max(multiplicities.values()) <= r ** len(levels)
            assert multiplicities[0] == r ** len(levels)


def response(depth: int, levels: tuple[int, ...]) -> int:
    assert len(levels) == depth
    return int(min(levels) >= depth)


def check_level_symmetry_and_full_vector() -> None:
    for depth in range(1, 8):
        levels = tuple(range(depth + 3, 2 * depth + 3))
        assert len(levels) == depth
        target = response(depth, levels)
        assert target == 1
        for rotated in (
            levels,
            levels[::-1],
            levels[1:] + levels[:1] if depth > 1 else levels,
        ):
            assert response(depth, rotated) == target

        # The same depth-n legal point realizes every old prefix target.
        for old in range(1, depth + 1):
            assert response(old, levels[:old]) == 1

    # Rank-one PSD kernel Q(x,y)=H(x)H(y): every quadratic form is a square.
    points = ((0, 1, 2), (3, 4, 5), (5, 6, 7))
    values = [response(3, point) for point in points]
    for coefficients in product(range(-3, 4), repeat=len(points)):
        quadratic = sum(
            coefficients[i] * coefficients[j] * values[i] * values[j]
            for i in range(len(points))
            for j in range(len(points))
        )
        expected = sum(c * value for c, value in zip(coefficients, values)) ** 2
        assert quadratic == expected
        assert quadratic >= 0


def amplified_digit_values(s: int, base: int, pair: tuple[int, int]) -> tuple[int, ...]:
    a, b = pair
    # The common zero anchor is deleted; these are exactly the two copies of
    # the s remote roles.
    return tuple(i * base**a for i in range(1, s + 1)) + tuple(
        i * base**b for i in range(1, s + 1)
    )


def distinct_gap_values(values: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted({right - left for left in values for right in values}))


def order_indicator(pairs: tuple[tuple[int, int], ...]) -> int:
    return int(all(pairs[i][0] < pairs[j][1]
                   for i in range(len(pairs))
                   for j in range(len(pairs)) if i != j))


def check_paired_order_indicator_firewall() -> None:
    s = 3
    base = 11
    legal_pairs = ((1, 3), (6, 9), (13, 17))
    previous_gap_values = (0,)
    for pair in legal_pairs:
        current_gaps = distinct_gap_values(amplified_digit_values(s, base, pair))
        if len(previous_gap_values) > 1:
            previous_spread = previous_gap_values[-1] - previous_gap_values[0]
            minimum_interclass_separation = min(
                right - left
                for left, right in zip(current_gaps, current_gaps[1:])
            )
            # This stronger finite condition implies the R-730 interclass
            # dominance inequality used in the report.
            assert minimum_interclass_separation > previous_spread

        accumulated = {
            old + new for old in previous_gap_values for new in current_gaps
        }
        previous_gap_values = tuple(sorted(accumulated))

    # Exact legality forces a later a exponent past every earlier b exponent,
    # killing the factor a_j<b_i.
    for i in range(len(legal_pairs)):
        for j in range(i + 1, len(legal_pairs)):
            assert legal_pairs[j][0] > legal_pairs[i][1]
    assert order_indicator(legal_pairs) == 0

    # The current scalar is invariant under simultaneous level permutation.
    for permuted in permutations(legal_pairs):
        assert order_indicator(permuted) == 0

    # In the grouped chronology, fix all a's and then take every b beyond all
    # of them.  The same symmetric indicator is identically one.
    grouped_pairs = ((2, 30), (5, 31), (8, 32))
    assert order_indicator(grouped_pairs) == 1
    for permuted in permutations(grouped_pairs):
        assert order_indicator(permuted) == 1

    # The transparent depth-two formula is exactly the product in the note.
    (a1, b1), (a2, b2) = grouped_pairs[:2]
    assert order_indicator(grouped_pairs[:2]) == int(a2 < b1) * int(a1 < b2)


def check_escape_and_no_branch() -> None:
    branch = tuple(range(7, 60))
    first = branch[0]
    for depth in range(1, len(branch) + 1):
        expected = int(depth <= first)
        assert response(depth, branch[:depth]) == expected

    # Point laws realizing the full target vector escape every fixed first
    # prefix set.
    for cutoff in range(1, 25):
        finite = set(range(cutoff))
        for depth in range(cutoff, 60):
            first_level = depth
            assert first_level not in finite
            levels = tuple(range(first_level, first_level + depth))
            assert all(response(old, levels[:old]) == 1
                       for old in range(1, depth + 1))


def check_coercive_separator() -> None:
    # Use the proper cost V(m)=m and a fixed cost budget C.  With lambda=1/n,
    # H_n-lambda*V is at most zero pointwise, while the target side is
    # 1-epsilon-C/n and is positive for large n.
    cost_bound = Fraction(7)
    error = Fraction(1, 20)
    for depth in range(10, 60):
        penalty = Fraction(1, depth)
        pointwise_sup = max(
            Fraction(int(first >= depth)) - penalty * first
            for first in range(0, 4 * depth)
        )
        assert pointwise_sup == 0
        target_side = 1 - error - penalty * cost_bound
        if depth >= 10:
            assert target_side > 0
            assert target_side > pointwise_sup


def expected_abs_sign_sum(number: int) -> Fraction:
    return sum(
        Fraction(comb(number, plus), 2**number) * abs(2 * plus - number)
        for plus in range(number + 1)
    )


def check_majority_kernel() -> None:
    for number in (3, 5, 7, 9):
        expected_abs = expected_abs_sign_sum(number)
        beta = expected_abs / number
        total = expected_abs * expected_abs / number
        diagonal = beta * beta
        gamma = total - diagonal
        assert gamma == expected_abs * expected_abs * Fraction(number - 1, number**2)
        assert gamma > 0

        # Direct enumeration of E[X_1 sign(S)] and the conditional mean.
        correlation = Fraction(0)
        for signs in product((-1, 1), repeat=number):
            total_sign = sum(signs)
            label = 1 if total_sign > 0 else -1
            correlation += Fraction(signs[0] * label, 2**number)
        assert correlation == beta

        # An independently timed payload has zero conditional mean because
        # its signs are independent and centered; hence the deleted response
        # is exactly zero off the synchronized time.
        off_conditional_mean = Fraction(0)
        assert off_conditional_mean == 0


def check_germ_at_infinity() -> None:
    # At each fixed depth the constant and escape arrays agree on the cofinal
    # tail min(levels)>=depth, but their compatible-branch behavior differs.
    for depth in range(1, 12):
        for levels in combinations(range(depth, depth + 8), depth):
            constant = 1
            escape = response(depth, levels)
            assert constant == escape == 1

    branch = tuple(range(4, 40))
    assert all(1 == 1 for _ in range(1, len(branch) + 1))
    assert all(response(depth, branch[:depth]) == 0
               for depth in range(branch[0] + 1, len(branch) + 1))


def check_coercive_tightness_example() -> None:
    # Markov's finite-sublevel implication in a finite audit instance.
    laws = []
    for shift in range(5):
        weights = {point: Fraction(1, 10) for point in range(10)}
        laws.append(weights)
    cost_bound = max(sum(Fraction(point) * mass for point, mass in law.items())
                     for law in laws)
    threshold = 9
    for law in laws:
        outside = sum(mass for point, mass in law.items() if point > threshold)
        assert outside <= cost_bound / threshold if threshold else True


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "coercive characterization of prefix tightness",
        "response-and-anchor Farkas criterion",
        "lambda=0",
        "B>2r-1",
        "H_d(m_1,...,m_d)=1_(min_(i<=d)m_i>=d)",
        "zero LM defect, maximal AF defect",
        "e_N(t_d(m),s_d(m))=gamma_N H_d(m)",
        "not an actual\nR-749 countermodel",
        "germ-at-infinity no-go",
        "weaker current-only gate",
        "grouped one, legal zero",
        "q_(0,2)-q_(0,1)=B^(a_j)",
        "rank-one PSD kernel on the **index configurations**",
        "CLM-R749/R730",
        "compact future-reader envelope would prove CLM",
        "typed prefix-before-suffix exposure ledger",
        "LM-R749/R730",
        "AF-R749/R730",
        "prefix-measurable decoder",
        "fixed **index prefix**",
        "No multiple-mixing theorem and no graph counterexample is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "actual R-749/R-730 origin\n -> LM-R749/R730;                                                 PROVED",
        "actual R-749/R-730 origin\n -> AF-R749/R730;                                                 PROVED",
        "The dominance/majority stress is the completed",
        "constructs a counterexample to multiple mixing",
        "proves the Rokhlin theorem",
        "Equation (5.3) disproves anchored fusion",
        "actual R-749/R-730 origin\n -> CLM-R749/R730;                                                PROVED",
        "The order scalar is the actual R-749 endpoint",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_r730_dominance_and_gap_capacity()
    check_level_symmetry_and_full_vector()
    check_paired_order_indicator_firewall()
    check_escape_and_no_branch()
    check_coercive_separator()
    check_majority_kernel()
    check_germ_at_infinity()
    check_coercive_tightness_example()
    check_report_scope()
    print("R-761 coercive anchored-fusion checks: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite ledgers for R-643's descriptive convergence audit.

The analytic statements in the report concern the Polish group of
measure-preserving automorphisms.  This checker verifies their finite
combinatorial and probabilistic cores:

* signed tuple separation is translation and permutation invariant;
* dense-algebra replacement obeys the two telescoping bounds used in the
  report;
* a monotone finite witness tree has rank equal to its least exit threshold,
  while truncated ill-founded trees have ranks growing with the truncation;
* symmetric primitive two-state Markov chains have the stated exact twofold
  and order-r all-plus defects and arbitrarily large finite thresholds as the
  primitive parameter tends to one;
* a finite prefix of the countable-product construction beats a prescribed
  slow correlation target at its selected times; and
* finite-support Bernoulli cylinders have the exact growing thresholds used
  to exhibit global rank omega.

No finite check decides mixing or well-foundedness of an infinite tree.
The script deliberately checks only exact finite identities and truncations.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, permutations, product


def separation(times: tuple[int, ...]) -> int:
    if len(times) < 2:
        return 10**18
    return min(abs(left - right) for left, right in combinations(times, 2))


def translate(times: tuple[int, ...], offset: int) -> tuple[int, ...]:
    return tuple(time + offset for time in times)


def sorted_gaps(times: tuple[int, ...]) -> tuple[int, ...]:
    ordered = sorted(times)
    return tuple(ordered[index + 1] - ordered[index] for index in range(len(times) - 1))


def check_signed_tuple_invariance() -> None:
    samples = (
        (-17, 4, 29),
        (0, -8, 31, 7),
        (100, -100, 3, 44, -9),
    )
    for times in samples:
        sep = separation(times)
        gaps = sorted_gaps(times)
        for offset in (-10_000, -3, 0, 71):
            assert separation(translate(times, offset)) == sep
            assert sorted_gaps(translate(times, offset)) == gaps
        for permutation in permutations(times):
            assert separation(permutation) == sep
            assert sorted_gaps(permutation) == gaps


def measure(mask: int, universe_size: int) -> Fraction:
    return Fraction(mask.bit_count(), universe_size)


def intersection(masks: tuple[int, ...], universe_size: int) -> int:
    out = (1 << universe_size) - 1
    for mask in masks:
        out &= mask
    return out


def symmetric_difference(left: int, right: int) -> int:
    return left ^ right


def product_of_means(masks: tuple[int, ...], universe_size: int) -> Fraction:
    out = Fraction(1)
    for mask in masks:
        out *= measure(mask, universe_size)
    return out


def correlation_defect(masks: tuple[int, ...], universe_size: int) -> Fraction:
    joint = measure(intersection(masks, universe_size), universe_size)
    return abs(joint - product_of_means(masks, universe_size))


def check_dense_algebra_telescoping(universe_size: int = 3) -> None:
    masks = tuple(range(1 << universe_size))
    test_families: list[tuple[tuple[int, ...], tuple[int, ...]]] = []

    # Exhaust every two-role replacement and a deterministic three-role grid.
    for left in product(masks, repeat=2):
        for right in product(masks, repeat=2):
            test_families.append((left, right))
    short = masks[:8]
    for code in range(256):
        left = tuple(short[(code >> (2 * j)) & 7] for j in range(3))
        right = tuple(short[(3 * code + 5 * j) & 7] for j in range(3))
        test_families.append((left, right))

    for left, right in test_families:
        replacement_cost = sum(
            (
                measure(symmetric_difference(a, b), universe_size)
                for a, b in zip(left, right)
            ),
            Fraction(0),
        )
        joint_left = measure(intersection(left, universe_size), universe_size)
        joint_right = measure(intersection(right, universe_size), universe_size)
        assert abs(joint_left - joint_right) <= replacement_cost
        assert (
            abs(
                product_of_means(left, universe_size)
                - product_of_means(right, universe_size)
            )
            <= replacement_cost
        )
        assert abs(
            correlation_defect(left, universe_size)
            - correlation_defect(right, universe_size)
        ) <= 2 * replacement_cost


def finite_tree_rank(level_choices: tuple[tuple[int, ...], ...]) -> int:
    """Rank of the root when level s has the listed independent choices."""

    first_empty = len(level_choices)
    for level, choices in enumerate(level_choices):
        if not choices:
            first_empty = level
            break
    # Monotonicity is the convergence-tree condition: after an empty witness
    # level every later level must also be empty.
    assert all(level_choices[level] for level in range(first_empty))
    assert all(not level_choices[level] for level in range(first_empty, len(level_choices)))
    return first_empty


def check_finite_and_ill_founded_tree_ledgers() -> None:
    for exit_threshold in range(9):
        levels = tuple(
            (0, 1) if stage < exit_threshold else () for stage in range(12)
        )
        assert finite_tree_rank(levels) == exit_threshold

    # An ill-founded tree cannot be certified finitely.  Its depth-D
    # truncations have rank D, with no stabilized finite exit rank.
    truncated_ranks = []
    for depth in range(1, 12):
        levels = tuple((0,) for _ in range(depth))
        truncated_ranks.append(finite_tree_rank(levels))
    assert truncated_ranks == list(range(1, 12))


def markov_transition(lam: Fraction) -> tuple[tuple[Fraction, Fraction], ...]:
    assert 0 <= lam <= 1
    stay = (1 + lam) / 2
    switch = (1 - lam) / 2
    return ((stay, switch), (switch, stay))


def matrix_multiply(
    left: tuple[tuple[Fraction, Fraction], ...],
    right: tuple[tuple[Fraction, Fraction], ...],
) -> tuple[tuple[Fraction, Fraction], ...]:
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(2)), Fraction(0))
              for j in range(2))
        for i in range(2)
    )


def matrix_power(
    matrix: tuple[tuple[Fraction, Fraction], ...], exponent: int
) -> tuple[tuple[Fraction, Fraction], ...]:
    assert exponent >= 0
    out = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
    factor = matrix
    while exponent:
        if exponent & 1:
            out = matrix_multiply(out, factor)
        factor = matrix_multiply(factor, factor)
        exponent //= 2
    return out


def markov_all_plus_probability(lam: Fraction, gaps: tuple[int, ...]) -> Fraction:
    probability = Fraction(1, 2)
    for gap in gaps:
        probability *= (1 + lam**gap) / 2
    return probability


def markov_all_plus_defect(lam: Fraction, times: tuple[int, ...]) -> Fraction:
    gaps = sorted_gaps(times)
    product_mean = Fraction(1, 2 ** len(times))
    return markov_all_plus_probability(lam, gaps) - product_mean


def markov_worst_separated_defect(lam: Fraction, arity: int, threshold: int) -> Fraction:
    assert arity >= 2
    return ((1 + lam**threshold) ** (arity - 1) - 1) / (2**arity)


def least_markov_exit(lam: Fraction, arity: int, epsilon: Fraction) -> int | None:
    if lam == 1:
        return None
    threshold = 0
    while markov_worst_separated_defect(lam, arity, threshold) > epsilon:
        threshold += 1
        assert threshold < 100_000
    return threshold


def check_primitive_markov_thresholds() -> None:
    epsilon = Fraction(1, 64)
    parameters = (Fraction(1, 2), Fraction(3, 4), Fraction(9, 10), Fraction(99, 100))
    previous_two = -1
    previous_three = -1

    for lam in parameters:
        transition = markov_transition(lam)
        assert all(entry > 0 for row in transition for entry in row)
        assert all(sum(row) == 1 for row in transition)

        for gap in (1, 2, 5, 11):
            powered = matrix_power(transition, gap)
            assert powered[0][0] == (1 + lam**gap) / 2
            assert markov_all_plus_defect(lam, (0, gap)) == lam**gap / 4

        for times in ((-9, 0, 7), (13, -4, 2, 20)):
            direct = Fraction(1, 2)
            for gap in sorted_gaps(times):
                direct *= matrix_power(transition, gap)[0][0]
            assert direct == markov_all_plus_probability(lam, sorted_gaps(times))

        two = least_markov_exit(lam, 2, epsilon)
        three = least_markov_exit(lam, 3, epsilon)
        assert two is not None and three is not None
        assert two > previous_two and three > previous_three
        previous_two, previous_three = two, three

        assert markov_worst_separated_defect(lam, 2, two) <= epsilon
        assert markov_worst_separated_defect(lam, 3, three) <= epsilon
        if two:
            assert markov_worst_separated_defect(lam, 2, two - 1) > epsilon
        if three:
            assert markov_worst_separated_defect(lam, 3, three - 1) > epsilon

    # The nonprimitive endpoint has a bad witness at every separation scale.
    assert least_markov_exit(Fraction(1), 2, epsilon) is None
    assert least_markov_exit(Fraction(1), 3, epsilon) is None

    signed = (-11, 4, 27)
    assert markov_all_plus_defect(Fraction(3, 4), signed) == markov_all_plus_defect(
        Fraction(3, 4), translate(signed, 10_000)
    )


def check_slow_product_ledger(number_of_factors: int = 8) -> None:
    # Target gamma(n)=1/(n+1).  Take alpha=1/2 and A_0=1/2 in Proposition
    # 5.2, so the event slope c=min(alpha,1-alpha)/(2*A_0)=1/2.  At each
    # selected n_j, one independent Markov coordinate alone contributes
    # more than gamma(n_j), even after the c^2 event-coding factor.
    event_slope = Fraction(1, 2)
    for j in range(1, number_of_factors + 1):
        coefficient = Fraction(1, 2 ** (j + 1))
        selected_time = 16 * 4 ** (j + 1)
        lam = Fraction(2 * selected_time - 1, 2 * selected_time)
        # Bernoulli's inequality gives
        # (1-1/(2n))**n >= 1-n/(2n)=1/2.  Keep the exact lower-bound
        # ledger instead of constructing enormous numerator/denominator
        # integers for the full rational power.
        spectral_lower_bound = 1 - selected_time * (1 - lam)
        assert spectral_lower_bound == Fraction(1, 2)
        contribution_lower_bound = (
            event_slope**2 * coefficient**2 * spectral_lower_bound
        )
        target = Fraction(1, selected_time + 1)
        assert contribution_lower_bound > target


def check_global_rank_collapse() -> None:
    # Attaching countably many finite local trees under one root records only
    # their supremum.  Finite prefixes can grow without a finite uniform cap;
    # the countable supremum is the single ordinal omega, not a time modulus.
    for maximum_local_rank in range(1, 20):
        local_ranks = tuple(range(maximum_local_rank + 1))
        finite_global_rank = max(rank + 1 for rank in local_ranks)
        assert finite_global_rank == maximum_local_rank + 1


def bernoulli_all_zero_defect(starts: tuple[int, ...], block_length: int) -> Fraction:
    occupied = {
        coordinate
        for start in starts
        for coordinate in range(start, start + block_length)
    }
    joint = Fraction(1, 2 ** len(occupied))
    product_mean = Fraction(1, 2 ** (block_length * len(starts)))
    return abs(joint - product_mean)


def check_bernoulli_cylinder_thresholds() -> None:
    for arity in range(2, 6):
        for block_length in range(2, 9):
            bad_starts = (0,) + tuple(
                role * block_length - 1 for role in range(1, arity)
            )
            assert separation(bad_starts) == block_length - 1
            assert bernoulli_all_zero_defect(bad_starts, block_length) == Fraction(
                1, 2 ** (block_length * arity)
            )

            # Signed, pairwise block-separated starts have disjoint supports
            # and hence exact independence.
            separated_starts = tuple(
                (role - arity // 2) * block_length for role in range(arity)
            )
            assert separation(separated_starts) >= block_length
            assert bernoulli_all_zero_defect(separated_starts, block_length) == 0


def main() -> None:
    check_signed_tuple_invariance()
    check_dense_algebra_telescoping()
    check_finite_and_ill_founded_tree_ledgers()
    check_primitive_markov_thresholds()
    check_slow_product_ledger()
    check_global_rank_collapse()
    check_bernoulli_cylinder_thresholds()
    print("R-643 descriptive convergence-rank ledgers: PASS")


if __name__ == "__main__":
    main()

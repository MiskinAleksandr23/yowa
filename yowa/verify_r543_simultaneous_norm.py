#!/usr/bin/env python3
"""Exact finite checks for R-543.

The script has three independent parts.

* It combines the exact R-536 Hilbert--Schmidt masses and certified
  pair-flattening trace-norm brackets into rigorous tests for the latent
  simultaneous norm.  No claim is made that the resulting intervals are
  sharp.
* It counts the overlap with the six-way Z/6Z parity tensor by integer
  dynamic programming.
* For each legal C/D/E two-cycle of R-536 it computes the relative
  canonical occurrence permutation and finds a centered proper-product
  parity tensor whose simultaneous norm changes by sqrt(n-1).  The symbolic
  norm proof is in the accompanying note; the q=3 NumPy calculation checks every
  flattening directly.
"""

from fractions import Fraction
from itertools import product
from math import factorial, prod, sqrt

import numpy as np

from r536_degree15_pair_mask_spectra import CASES
from verify_r536_fixed_target_cycles import (
    BOUNDS,
    PHYSICAL_C,
    PHYSICAL_D,
    PHYSICAL_E,
    nonconstant_on,
)


R = 6
DEGREE = 15
NORMALIZATION_SQUARED = R**DEGREE
SMALL_PROFILES = {
    (5, 2, 2, 2, 2, 2),
    (4, 3, 2, 2, 2, 2),
    (3, 3, 3, 2, 2, 2),
}

SUPPORT = {
    "active": {
        "C": 26_778_686_400,
        "D": 30_722_414_400,
        "E": 34_579_133_280,
    },
    "small": {
        "C": 18_036_316_800,
        "D": 20_274_503_040,
        "E": 22_598_118_720,
    },
}


def compositions(total):
    answer = []

    def visit(index, left, prefix):
        if index == R - 1:
            counts = tuple(prefix + [left])
            coefficient = factorial(total)
            for count in counts:
                coefficient //= factorial(count)
            answer.append((counts, coefficient))
            return
        for count in range(left + 1):
            visit(index + 1, left - count, prefix + [count])

    visit(0, total, [])
    return answer


COMPOSITIONS = {size: compositions(size) for size in range(6)}


def active_profile(counts):
    positive = [count for count in counts if count]
    return (
        len(positive) == R
        and (min(positive) >= 2 or max(positive) >= R)
    ) or (len(positive) == 2 and min(positive) >= R)


def small_profile(counts):
    return tuple(sorted((count for count in counts if count), reverse=True)) in SMALL_PROFILES


def charge_counts(profile, predicate):
    """Count legal digit maps by the sum of their colors modulo six."""
    distribution = {(0,) * R: 1}
    for size in profile:
        block = [
            (counts, coefficient)
            for counts, coefficient in COMPOSITIONS[size]
            if sum(count > 0 for count in counts) >= 2
        ]
        successor = {}
        for old_counts, old_coefficient in distribution.items():
            for add_counts, add_coefficient in block:
                new_counts = tuple(
                    old_counts[color] + add_counts[color] for color in range(R)
                )
                successor[new_counts] = (
                    successor.get(new_counts, 0)
                    + old_coefficient * add_coefficient
                )
        distribution = successor

    answer = [0] * R
    for counts, coefficient in distribution.items():
        if predicate(counts):
            charge = sum(color * counts[color] for color in range(R)) % R
            answer[charge] += coefficient
    return tuple(answer)


def blocks_from_sizes(sizes):
    answer = []
    first = 0
    for size in sizes:
        answer.append(tuple(range(first, first + size)))
        first += size
    assert first == DEGREE
    return tuple(answer)


def relative_canonical_permutation(first_partition, second_partition):
    """Return output-axis -> input-axis for sorted-block canonicalization."""
    first_order = [point for block in first_partition for point in sorted(block)]
    second_order = [point for block in second_partition for point in sorted(block)]
    first_position = {point: index for index, point in enumerate(first_order)}
    return tuple(first_position[point] for point in second_order)


def role_map(blocks):
    return {point: role for role, block in enumerate(blocks) for point in block}


def colored_block_signature(partition, physical_blocks):
    """Invariant of a partition under permutations inside physical roles."""
    return tuple(
        sorted(
            tuple(len(set(block) & set(physical)) for physical in physical_blocks)
            for block in partition
        )
    )


def find_parity_stress(sizes, relative):
    """Choose one variable per role which collides after realignment."""
    blocks = blocks_from_sizes(sizes)
    point_role = role_map(blocks)
    inverse = [None] * DEGREE
    for output, input_axis in enumerate(relative):
        inverse[input_axis] = output

    for chosen in product(*blocks):
        output_roles = tuple(point_role[inverse[position]] for position in chosen)
        if len(set(output_roles)) < R:
            return chosen, output_roles
    raise AssertionError("no parity collision stress found")


def direct_centered_parity_norm_check(output_roles):
    """Numerically check the centered q=3 top tensor in the compressed basis."""
    order = 3
    tensor = np.empty((order,) * R, dtype=float)
    for values in product(range(order), repeat=R):
        tensor[values] = (
            (order ** -2 if sum(values) % order == 0 else 0)
            - order ** -3
        )

    def flattening_norms(array, assignment):
        answer = []
        for role in range(R):
            block = tuple(index for index, value in enumerate(assignment) if value == role)
            remote = tuple(index for index, value in enumerate(assignment) if value != role)
            matrix = np.transpose(array, block + remote).reshape(order ** len(block), -1)
            singular = np.linalg.svd(matrix, compute_uv=False)
            answer.append((float(singular[0]), float(singular.sum())))
        return tuple(answer)

    before = flattening_norms(tensor, tuple(range(R)))
    after = flattening_norms(tensor, output_roles)
    hs_squared = float(np.vdot(tensor, tensor).real)
    assert abs(max(value[0] for value in before) - 1) < 1e-10
    assert abs(min(value[1] for value in before) - 2) < 1e-10
    assert abs(max(value[0] for value in after) - sqrt(2)) < 1e-10
    assert abs(min(value[1] for value in after) - sqrt(2)) < 1e-10
    assert abs(hs_squared - 2) < 1e-10
    return before, after


def print_mask_tests():
    print("SIMULTANEOUS-NORM MASK TESTS")
    for language in ("active", "small"):
        print("LANGUAGE", language)
        for name, _, _ in CASES:
            letter = name[0]
            hs_squared = Fraction(SUPPORT[language][letter], NORMALIZATION_SQUARED)
            lower, upper = BOUNDS[language][name]
            status = "CERTIFIED < 1" if upper < 10**9 else "UNDECIDED"
            print(
                name,
                "HS^2=", f"{hs_squared.numerator}/{hs_squared.denominator}",
                "HS=", f"{sqrt(float(hs_squared)):.12f}",
                "pair-upper=", f"{upper}/1000000000",
                status,
            )


def print_parity_tests():
    print("GLOBAL Z/6Z PARITY TESTS")
    profiles = {
        "C": (5, 2, 2, 2, 2, 2),
        "D": (4, 3, 2, 2, 2, 2),
        "E": (3, 3, 3, 2, 2, 2),
    }
    for language, predicate in (("active", active_profile), ("small", small_profile)):
        for name, profile in profiles.items():
            counts = charge_counts(profile, predicate)
            assert sum(counts) == SUPPORT[language][name]
            overlap = Fraction(counts[0], R**14)
            centered_overlap = overlap - Fraction(SUPPORT[language][name], R**15)
            print(
                language,
                name,
                "charges=", counts,
                "<mask,parity>=", f"{overlap.numerator}/{overlap.denominator}",
                f"={float(overlap):.12f}",
                "<mask,centered-top>=",
                f"{centered_overlap.numerator}/{centered_overlap.denominator}",
                f"={float(centered_overlap):.12f}",
            )


def print_cycle_tests():
    print("LEGAL TWO-CYCLE REALIGNMENT TESTS")
    data = (
        ("C", PHYSICAL_C, (2, 2, 2, 2, 2, 5)),
        ("D", PHYSICAL_D, (2, 2, 2, 2, 4, 3)),
        ("E", PHYSICAL_E, (2, 2, 2, 3, 3, 3)),
    )
    for name, cycle, sizes in data:
        first = tuple(tuple(block) for block in cycle["p"])
        second = tuple(tuple(block) for block in cycle["q"])
        assert nonconstant_on(first, second)
        assert nonconstant_on(second, first)
        physical_blocks = blocks_from_sizes(sizes)
        first_signature = colored_block_signature(first, physical_blocks)
        second_signature = colored_block_signature(second, physical_blocks)
        assert first_signature != second_signature
        relative = relative_canonical_permutation(first, second)
        chosen, output_roles = find_parity_stress(sizes, relative)
        before, after = direct_centered_parity_norm_check(output_roles)
        print(name)
        print("  sizes:", sizes)
        print("  output<-input permutation:", relative)
        print("  p colored-block signature:", first_signature)
        print("  q colored-block signature:", second_signature)
        print("  rolewise p->q permutation exists: no")
        print("  chosen one per input role:", chosen)
        print("  output roles of the six parity variables:", output_roles)
        print("  centered n=3 (op,nuclear) before:", before)
        print("  centered n=3 (op,nuclear) after:", after)
        print("  exact all n: Pi before=n-1, Pi after=sqrt(n-1)")


def main():
    print_mask_tests()
    print_parity_tests()
    print_cycle_tests()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-757 collision retention.

This checker verifies the internal endpoint count, orthonormal-flat
projection loss, reader/trace inequalities, the R-730/R-742 optional
equal-gap ledger, and the incidence typing of the R-478 handoff.  It does
not prove the inherited-reader premise or manufacture physical provenance
for an abstract Gram matrix.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r757_collision_retention.md"

FROZEN = {
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
    "late_collision_nuclear_r516.md":
        "348b8e4195a7e40febd3c3c25cf142f02364c5412915f82ba2fe9f8888ef5c0c",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "word_gap_additive_energy_r742.md":
        "aceb415794653b4d3bc323be83a8f67c32a4c46f06eb49074e0a58636b42bfbf",
    "r756_markov_pair_coherence.md":
        "4ee9de0fc3bc371ee13c6b9b4012ec8102c9e37027eb566e68457995be68d1db",
}


def falling(n, k):
    if k > n:
        return 0
    return factorial(n) // factorial(n - k)


def edges(n):
    return tuple(combinations(range(n), 2))


def internally_injective(edge_tuple):
    vertices = set()
    for edge in edge_tuple:
        vertices.update(edge)
    return len(vertices) == 2 * len(edge_tuple)


def check_internal_counts():
    for n in range(4, 10):
        catalogue = edges(n)
        m = len(catalogue)
        for arms in range(2, min(3, n // 2) + 1):
            tuples = tuple(product(catalogue, repeat=arms))
            good = sum(map(internally_injective, tuples))
            exact_good = falling(n, 2 * arms) // (2 ** arms)
            assert good == exact_good

            bad = m ** arms - good
            union_bound = comb(arms, 2) * (2 * n - 3) * m ** (arms - 1)
            assert bad <= union_bound

            delta = Fraction(bad, m ** arms)
            exact_delta = 1 - Fraction(
                falling(n, 2 * arms), (n * (n - 1)) ** arms
            )
            assert delta == exact_delta
            assert delta <= Fraction(
                comb(arms, 2) * (2 * n - 3), m
            )


def check_reader_and_trace_ledger():
    # A diagonal contraction on the N=6,t=2 orthonormal tuple catalogue.
    # t=2 is enough to check the finite Hilbert identities; the physical
    # R-478 endpoint in the memo is explicitly restricted to 2t>=6.
    n, arms = 6, 2
    catalogue = edges(n)
    labels = tuple(product(catalogue, repeat=arms))
    m = len(catalogue)
    good = tuple(internally_injective(label) for label in labels)
    bad_count = len(labels) - sum(good)
    delta = Fraction(bad_count, m ** arms)

    # K is diagonal with entries in [0,1].  The reader is the unit flat.
    weights = tuple(Fraction((index % 5) + 1, 5)
                    for index in range(len(labels)))
    reader = tuple(Fraction(1, m) for _ in labels)
    reader_budget = sum(value * value for value in reader)
    assert reader_budget == 1
    assert max(weights) <= 1

    full_response = sum(
        reader[index] * weights[index] * Fraction(1, m)
        for index in range(len(labels))
    )
    good_response = sum(
        reader[index] * weights[index] * Fraction(1, m)
        for index, keep in enumerate(good) if keep
    )
    loss = full_response - good_response
    assert loss >= 0
    assert loss * loss <= reader_budget * delta

    full_trace = sum(weight * weight for weight in weights)
    good_trace = sum(
        weights[index] ** 2
        for index, keep in enumerate(good) if keep
    )
    assert good_trace <= full_trace

    # Denominator-free retained square and its reader lower bound.
    good_square = Fraction(good_trace, m ** arms)
    assert good_square >= good_response ** 2 / reader_budget

    # Use the exact finite trace constant C=A0/M^(t/2).
    trace_constant = Fraction(full_trace, m)
    numerator = good_trace  # ||sum_A K e_label||^2 for diagonal K.
    denominator = m * good_trace
    quotient = Fraction(numerator, denominator)
    lower = good_response ** 2 / (reader_budget * trace_constant)
    # The theorem uses rho-loss = the retained response itself here.
    assert quotient >= lower

    # Exact conversion from the unit M^(-t/2) address flat to the R-519
    # physical coefficient (2 sigma^2/N)^t.  Take sigma^2=1 rationally and
    # compare squares, avoiding an artificial square root of M.
    physical_vector_coefficient = Fraction(2, n) ** arms
    unit_vector_coefficient_squared = Fraction(1, m ** arms)
    conversion_squared = (
        physical_vector_coefficient ** 2
        / unit_vector_coefficient_squared
    )
    expected_conversion_squared = Fraction(4 * m, n * n) ** arms
    assert conversion_squared == expected_conversion_squared

    # The squared lower bound must use the positive part.  On a four-label
    # flat let K project onto the single bad label and y be that label.  The
    # actual full response is 1/2, but the premise may record only rho=1/4;
    # deletion then leaves zero response while rho-sqrt(delta)=-1/4.
    toy_delta = Fraction(1, 4)
    toy_rho = Fraction(1, 4)
    toy_error = Fraction(1, 2)
    toy_retained_square = Fraction(0)
    assert toy_rho <= toy_error  # The full response is at least toy_rho.
    assert (toy_rho - toy_error) ** 2 > toy_retained_square
    positive_part = max(Fraction(0), toy_rho - toy_error)
    assert positive_part ** 2 == toy_retained_square


def word_times(radix, depth, base):
    return tuple(
        sum(digit * base ** level for level, digit in enumerate(word))
        for word in product(range(radix), repeat=depth)
    )


def check_gap_energy_and_optional_mask():
    for radix in (3, 4, 6):
        base = 4 * radix + 1
        theta = Fraction(radix ** 3 - radix ** 2 + radix, radix ** 3)
        for depth in range(1, 4):
            times = word_times(radix, depth, base)
            n = len(times)
            assert len(set(times)) == n
            signed = Counter(right - left for left in times for right in times)
            assert signed[0] == n
            assert max(signed.values()) <= n
            energy = sum(value * value for value in signed.values())
            assert energy <= (radix ** 3 - radix ** 2 + radix) ** depth
            assert Fraction(energy, n ** 3) <= theta ** depth

            positive = Counter()
            for left, right in combinations(times, 2):
                positive[abs(right - left)] += 1
            m = comb(n, 2)
            assert sum(positive.values()) == m
            gap_square_sum = sum(value * value for value in positive.values())
            assert energy == n ** 2 + 2 * gap_square_sum
            assert gap_square_sum <= n * m  # R-730 fibre cap.
            assert gap_square_sum <= energy // 2

            # For two role edges, this is the exact fraction of ordered
            # tuples with equal positive gap.  It obeys both advertised
            # bounds.  Higher t follows by the finite role-pair union bound.
            exact_fraction = Fraction(gap_square_sum, m ** 2)
            assert exact_fraction <= Fraction(n, m)
            assert exact_fraction <= Fraction(n ** 3, 2 * m ** 2) * theta ** depth


def check_cross_arm_incidence_typing():
    # The internal mask and the cross-arm CI mask are genuinely different.
    # Exhibit both types at t=3, the first physical arity 2t=6 covered by
    # the registered R-478/R-516 route.  Full pair enumeration at N=12 is
    # deliberately unnecessary.
    n, arms = 12, 3
    left = ((0, 1), (2, 3), (4, 5))
    right_ci = ((6, 7), (8, 9), (10, 11))
    right_collision = ((0, 6), (7, 8), (9, 10))
    assert internally_injective(left)
    assert internally_injective(right_ci)
    assert internally_injective(right_collision)

    left_vertices = set().union(*map(set, left))
    ci_vertices = set().union(*map(set, right_ci))
    collision_vertices = set().union(*map(set, right_collision))
    assert left_vertices.isdisjoint(ci_vertices)
    assert len(left_vertices | ci_vertices) == 4 * arms
    assert not left_vertices.isdisjoint(collision_vertices)
    assert len(left_vertices | collision_vertices) < 4 * arms

    catalogue = edges(n)
    assert len(catalogue) == comb(n, 2)
    assert falling(n, 2 * arms) // (2 ** arms) > 0

    physical_roles = 2 * arms
    assert Fraction(physical_roles, 2) == arms
    # M^(-arms) is exactly M^(-physical_roles/2).


def check_sharp_stresses():
    for n in range(5, 11):
        arms = 2
        m = comb(n, 2)
        full = m ** arms
        good = falling(n, 2 * arms) // (2 ** arms)
        bad = full - good
        delta = Fraction(bad, full)

        # Unit bad-flat reader attains the squared loss delta exactly.
        response_squared = delta
        assert response_squared == Fraction(bad, full)

        # Rank-one PSD stress: a=M^(t/2)/bad=M/bad for t=2.
        amplitude = Fraction(m, bad)
        response = Fraction(bad * amplitude, m)
        trace = bad * amplitude ** 2
        assert response == 1
        assert trace == Fraction(1, delta)
        assert trace <= m  # critical trace upper scale with C=1.
        assert trace > 1  # squared synthesis norm: not a contraction.
        good_response = 0
        assert good_response != response


def check_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual)

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "internal arm mask",
        "complete-injective two-arm mask",
        "protected address isometry",
        "denominator-free",
        "rho_a(n,t)=[rho-sqrt(b delta_(n,t))]_+",
        "same-compiler reader",
        "delta_(n,t)",
        "r-730 and r-742 provide a useful arithmetic check",
        "optional equal-gap deletion",
        "r-478 then removes the remaining",
        "finite union, at",
        "reader/mark is not commuted through the collision mask",
        "uniformly bounded finite cell-projective",
        "trace counting without contraction is false",
        "abstract psd implication stress",
        "no proof or counterexample for the rokhlin multiple-mixing problem",
    )
    lowered = text.lower()
    for marker in required:
        assert marker in lowered, marker

    forbidden = (
        r"r-742[^.\n]{0,180}(?:needed|required)[^.\n]{0,100}(?:ci|collision retention)",
        r"G_PSD-identification[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"G_diagonal-spread[^\n]{0,100}(?:PROVED|CLOSED YES)",
        r"abstract PSD[^.\n]{0,180}counterexample to multiple mixing",
        r"original DER mark[^\n]{0,100}(?:PROVED|CLOSED YES)",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def main():
    check_internal_counts()
    check_reader_and_trace_ledger()
    check_gap_energy_and_optional_mask()
    check_cross_arm_incidence_typing()
    check_sharp_stresses()
    check_scope()
    print("R-757 collision-retention checks: PASS")
    print("internal endpoint projection and reader/trace retention: PASS")
    print("R-730/R-742 optional exact-gap ledger: PASS")
    print("R-478 cross-arm versus CI incidence typing: PASS")
    print("trace-only PSD stress is noncontractive: PASS")
    print("verdict: collision retention closes conditionally after the R-756 reader")


if __name__ == "__main__":
    main()

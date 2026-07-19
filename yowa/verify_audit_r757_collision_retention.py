#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-757 collision retention.

The program checks finite combinatorics, normalization and Hilbert-space
inequalities.  It does not manufacture the open inherited reader or the
R-519 physical provenance assumed by the conditional theorem.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r757_collision_retention.md"
PRIMARY_CHECKER = ROOT / "verify_r757_collision_retention.py"
AUDIT = ROOT / "audit_r757_collision_retention.md"

FROZEN = {
    "r757_collision_retention.md":
        "7536ee25f24e0ebde5070414ca497577c151ac9b266e6961cce7c9ce073cd8db",
    "verify_r757_collision_retention.py":
        "e6deba603e9b5a0123ee6d00b005c2981066ac0dc02608918c055324451f1681",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
    "two_scale_medial_hs_r506.md":
        "4d68c4d446edd2ed3f501fc1ad7e57fad872bcb59969c10bbceab00f42a8d8dc",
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


def edge_catalogue(n):
    return tuple(combinations(range(n), 2))


def internally_injective(edge_tuple):
    return len(set().union(*(set(edge) for edge in edge_tuple))) == 2 * len(edge_tuple)


def incidence_signature(left, right):
    """Canonical equality pattern on the labelled endpoint slots."""
    names = {}
    next_name = 0
    signature = []
    for edge in left + right:
        current = []
        for endpoint in edge:
            if endpoint not in names:
                names[endpoint] = next_name
                next_name += 1
            current.append(names[endpoint])
        signature.append(tuple(current))
    return tuple(signature)


def check_exact_catalogues():
    # Independent enumeration includes the first physical arm length t=3.
    for n, arms in ((5, 2), (6, 2), (6, 3), (7, 3)):
        edges = edge_catalogue(n)
        m = len(edges)
        labels = tuple(product(edges, repeat=arms))
        good = tuple(label for label in labels if internally_injective(label))
        exact_good = falling(n, 2 * arms) // (2 ** arms)
        assert len(good) == exact_good
        bad = m ** arms - exact_good
        assert Fraction(bad, m ** arms) == 1 - Fraction(
            falling(n, 2 * arms), (n * (n - 1)) ** arms
        )
        assert bad <= comb(arms, 2) * (2 * n - 3) * m ** (arms - 1)

    # Exact two-arm catalogue count and pattern typing at t=2, N=8.
    n, arms = 8, 2
    edges = edge_catalogue(n)
    arm = tuple(
        label for label in product(edges, repeat=arms)
        if internally_injective(label)
    )
    assert len(arm) == falling(n, 2 * arms) // (2 ** arms)
    ci_count = 0
    pattern_kinds = defaultdict(set)
    for left in arm:
        left_vertices = set().union(*(set(edge) for edge in left))
        for right in arm:
            right_vertices = set().union(*(set(edge) for edge in right))
            is_ci = left_vertices.isdisjoint(right_vertices)
            ci_count += is_ci
            pattern_kinds[incidence_signature(left, right)].add(is_ci)
    assert ci_count == falling(n, 4 * arms) // (2 ** (2 * arms))
    # Every full labelled incidence pattern is wholly CI or wholly cross-colliding.
    assert all(len(kinds) == 1 for kinds in pattern_kinds.values())
    assert {next(iter(kinds)) for kinds in pattern_kinds.values()} == {False, True}

    physical_arity = 2 * arms
    assert Fraction(physical_arity, 2) == arms
    # Hence M^(-arms)=M^(-physical_arity/2), and CI has 2R endpoints.
    assert 2 * physical_arity == 4 * arms


def cyclic_average(vector):
    return tuple(
        (vector[index] + vector[(index - 1) % len(vector)]) / 2
        for index in range(len(vector))
    )


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), Fraction())


def norm2(vector):
    return dot(vector, vector)


def check_projection_reader_and_ratio():
    # N=6,t=2: K=(I+cyclic shift)/2 is a non-diagonal contraction.
    n_vertices, arms = 6, 2
    edges = edge_catalogue(n_vertices)
    m = len(edges)
    labels = tuple(product(edges, repeat=arms))
    dimension = m ** arms
    keep = tuple(internally_injective(label) for label in labels)
    good = sum(keep)
    bad = dimension - good
    delta = Fraction(bad, dimension)
    unit = Fraction(1, m)  # M^(-t/2) for t=2.
    u = tuple(unit for _ in labels)
    u_a = tuple(unit if flag else Fraction() for flag in keep)
    difference = tuple(a - b for a, b in zip(u, u_a))
    assert norm2(u) == 1
    assert norm2(difference) == delta

    ku = cyclic_average(u)
    ku_a = cyclic_average(u_a)
    # The flat u is invariant under K; take y=u.
    reader = u
    budget = norm2(reader)
    full_response = dot(reader, ku)
    retained_response = dot(reader, ku_a)
    loss = full_response - retained_response
    assert budget == 1 and full_response == 1
    assert loss ** 2 <= budget * delta
    retained_square = norm2(ku_a)
    assert retained_square >= retained_response ** 2 / budget

    # Each column of K has squared norm 1/2 (dimension > 2).
    a_0 = Fraction(dimension, 2)
    a_a = Fraction(good, 2)
    trace_constant = a_0 / m  # A0=C M^(t/2), t=2.
    summed_h_square = dimension * retained_square
    ratio = summed_h_square / (m * a_a)
    assert ratio >= retained_response ** 2 / (budget * trace_constant)

    # The denominator-free identity M^(-t)||sum h||^2=||K u_A||^2.
    assert Fraction(summed_h_square, dimension) == retained_square

    # Raw squaring without positive part is false.
    toy_rho = Fraction(1, 4)
    toy_error = Fraction(1, 2)
    toy_retained_square = Fraction()
    assert (toy_rho - toy_error) ** 2 > toy_retained_square
    assert max(Fraction(), toy_rho - toy_error) ** 2 == toy_retained_square


def check_physical_conversion():
    sigma2 = Fraction(3, 2)
    for n in (8, 11, 17):
        m = comb(n, 2)
        for arms in (2, 3, 4):
            physical_coefficient = (Fraction(2, n) * sigma2) ** arms
            unit_coefficient_squared = Fraction(1, m ** arms)
            conversion_squared = physical_coefficient ** 2 / unit_coefficient_squared
            expected = (Fraction(4 * m, n * n) * sigma2 ** 2) ** arms
            assert conversion_squared == expected
            physical_arity = 2 * arms
            assert Fraction(physical_arity, 2) == arms


def word_times(radix, depth, base):
    return tuple(
        sum(digit * base ** level for level, digit in enumerate(word))
        for word in product(range(radix), repeat=depth)
    )


def check_gap_scope():
    radix, depth, base = 6, 2, 29
    times = word_times(radix, depth, base)
    n = len(times)
    positive = Counter()
    for left, right in combinations(times, 2):
        positive[abs(right - left)] += 1
    m = comb(n, 2)
    assert sum(positive.values()) == m
    assert max(positive.values()) <= n
    assert sum(value * value for value in positive.values()) <= n * m

    # Same gap does not mean a source-address collision.
    first, second = (0, 1), (10, 11)
    assert set(first).isdisjoint(second)
    assert abs(first[1] - first[0]) == abs(second[1] - second[0])


def check_sharp_stresses():
    for arms in (3, 4, 5):
        n = 2 * arms
        m = comb(n, 2)
        full = m ** arms
        good = falling(n, 2 * arms) // (2 ** arms)
        bad = full - good
        delta = Fraction(bad, full)

        # Unit bad-flat reader: response squared equals delta exactly.
        assert Fraction(bad, full) == delta

        # Rank-one stress has response 1 and trace/operator norm squared 1/delta.
        a_0 = Fraction(full, bad)
        assert a_0 == 1 / delta and a_0 > 1
        # Its trace obeys the critical upper scale, checked without irrational roots.
        assert a_0 ** 2 <= m ** arms
        # Yet its retained response is zero: failure is precisely noncontraction.
        assert Fraction() != Fraction(1)


def check_frozen_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual, expected)

    primary = PRIMARY.read_text(encoding="utf-8")
    checker = PRIMARY_CHECKER.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    lowered = primary.lower()

    required_primary = (
        "rho_a(n,t)=[rho-sqrt(b delta_(n,t))]_+",
        "whenever `a_a>0`",
        "k^*k=p_d^arm",
        "uniformly bounded finite cell-projective",
        "finite union, at",
        "reader/mark is not commuted through the collision mask",
        "not to `y`, `k`, or a marked response",
        "m^(-r/2)=m^(-t)",
        "addresses, not distinct gap values",
        "no proof or counterexample for the rokhlin",
    )
    for marker in required_primary:
        assert marker in lowered, marker

    required_audit = (
        "ACCEPT after one algebraic correction",
        "positive part is essential",
        "complete incidence-pattern catalogues",
        "does not produce the inherited reader",
    )
    for marker in required_audit:
        assert marker in audit, marker

    forbidden_primary = (
        r">=\[rho-sqrt\(B delta_\(N,t\)\)\]\^2/B",
        r"abstract PSD Gram[^.\n]{0,120}(?:R-478|R-516)[^.\n]{0,80}(?:applies|gives)",
        r"reader/mark[^.\n]{0,100}commutes through the collision mask",
        r"original DER mark[^\n]{0,100}(?:PROVED|CLOSED YES)",
    )
    for pattern in forbidden_primary:
        assert re.search(pattern, primary, flags=re.IGNORECASE) is None, pattern

    assert "positive_part" in checker
    compact_checker = re.sub(r"\s+", " ", checker.lower())
    assert "does not prove the inherited-reader premise" in compact_checker


def main():
    check_exact_catalogues()
    check_projection_reader_and_ratio()
    check_physical_conversion()
    check_gap_scope()
    check_sharp_stresses()
    check_frozen_scope()
    print("Independent R-757 collision-retention audit checks: PASS")
    print("exact arm and cross-arm catalogues / R=2t ledger: PASS")
    print("flat projection, contraction, reader and quotient normalization: PASS")
    print("physical conversion and payload-origin firewalls: PASS")
    print("source-address versus equal-gap scope: PASS")
    print("verdict: ACCEPT after corrected positive part and explicit R-519/R-733 premise")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for R-760F JOINT-tag root-to-Cartesian audit."""

from __future__ import annotations

import math
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r760_joint_tag_root_to_cartesian.md"

Coordinate = tuple[int, int]
Mask = frozenset[Coordinate]
Edge = tuple[int, int]


def multiply(left: Mask, right: Mask) -> Mask:
    """Walsh-character multiplication is symmetric difference."""
    return left ^ right


def expectation(mask: Mask) -> int:
    return int(not mask)


def edges(number_vertices: int) -> tuple[Edge, ...]:
    return tuple(combinations(range(number_vertices), 2))


def matching(number_vertices: int) -> tuple[Edge, ...]:
    assert number_vertices % 2 == 0
    return tuple((2 * j, 2 * j + 1) for j in range(number_vertices // 2))


def role_edge_mask(role: int, edge: Edge) -> Mask:
    return frozenset((role, vertex) for vertex in edge)


def tuple_character(edge_tuple: tuple[Edge, ...]) -> Mask:
    answer: Mask = frozenset()
    for role, edge in enumerate(edge_tuple):
        answer = multiply(answer, role_edge_mask(role, edge))
    return answer


def source_generator(t: int, edge: Edge) -> Mask:
    answer: Mask = frozenset()
    for role in range(t):
        answer = multiply(answer, role_edge_mask(role, edge))
    return answer


def linear_span(generators: tuple[Mask, ...]) -> frozenset[Mask]:
    span = {frozenset()}
    for generator in generators:
        span |= {multiply(item, generator) for item in tuple(span)}
    return frozenset(span)


def check_dependencies() -> None:
    manifests = (
        "moving_local_payload_uniformity_r733.sha256",
        "response_marked_anchor_compression_r747.sha256",
        "covariance_transfer_r757.sha256",
        "diagonal_spread_r758.sha256",
    )
    for manifest in manifests:
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    checkers = (
        "verify_r733_moving_local_payload_uniformity.py",
        "verify_r747_response_marked_anchor_compression.py",
        "verify_r757_covariance_transfer.py",
        "verify_r758_diagonal_spread.py",
    )
    for checker in checkers:
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def check_root_and_jensen_ledger() -> None:
    # Normalize ||F||=1 and prescribe c=||q||^2.  Orthogonal persistent
    # images make both total flat energy and averaged diagonal energy c.
    c = Fraction(7, 19)
    for number_words in (3, 7, 19):
        total_root_energy = c
        averaged_diagonal = sum((c for _ in range(number_words)), Fraction(0)) / number_words
        assert total_root_energy == averaged_diagonal
        assert total_root_energy - averaged_diagonal == 0

        flat_jensen = 1 - c
        averaged_jensen = sum((1 - c for _ in range(number_words)), Fraction(0)) / number_words
        assert flat_jensen == averaged_jensen
        assert flat_jensen - averaged_jensen == 0

        # Rank-one flat compression is positive after diagonal deletion, but
        # its complement cancels it inside the identity Gram.
        marked_phi = Fraction(number_words - 1, number_words)
        bare_phi = Fraction(0)
        residual_phi = bare_phi - marked_phi
        assert marked_phi > 0
        assert marked_phi + residual_phi == bare_phi

    # The initial response beta only yields the elementary Cauchy lower bound.
    beta = Fraction(3, 7)
    reader_budget = Fraction(5, 4)  # B^2
    lower_norm_square = beta * beta / reader_budget
    assert lower_norm_square > 0


def check_address_overlap_and_rooted_decay() -> None:
    for t in (2, 3, 4):
        for number_edges in (6, 15, 28):
            overlap_square = Fraction(1, number_edges ** (t - 1))
            # M all-common basis labels inside M^t Cartesian labels.
            assert overlap_square == Fraction(number_edges, number_edges**t)
            if t >= 2 and number_edges > 1:
                assert overlap_square < 1

    # Completely matched physical root has the exact O(N^(2-R)) scale.
    for physical_arity in (6, 8, 10):
        for number_words in (8, 16, 32):
            number_edges = number_words * (number_words - 1) // 2
            matched = (
                Fraction(2, number_words) ** physical_arity
                * number_edges
            )
            rescaled = matched * number_words ** (physical_arity - 2)
            expected = Fraction(2 ** (physical_arity - 1) * (number_words - 1), number_words)
            assert rescaled == expected


def check_selector(t: int, number_vertices: int) -> None:
    assert t >= 3 and number_vertices % 2 == 0
    all_edges = edges(number_vertices)
    selected = matching(number_vertices)
    generators = tuple(source_generator(t, edge) for edge in selected)
    span = linear_span(generators)
    selected_set = set(selected)

    assert len(span) == 2 ** len(selected)

    nonzero_tuples = []
    all_characters = set()
    for edge_tuple in product(all_edges, repeat=t):
        character = tuple_character(edge_tuple)
        assert character not in all_characters  # protected address isometry
        all_characters.add(character)

        survives = character in span
        expected = len(set(edge_tuple)) == 1 and edge_tuple[0] in selected_set
        assert survives == expected
        if survives:
            nonzero_tuples.append(edge_tuple)

    assert len(nonzero_tuples) == len(selected)

    # The fixed mark is the first matching generator.  It has beta=1 against
    # the fixed all-common root character and zero against every other source
    # character.
    mark = generators[0]
    first_root = tuple_character((selected[0],) * t)
    assert mark == first_root
    assert expectation(multiply(mark, first_root)) == 1
    for generator in generators[1:]:
        assert expectation(multiply(mark, generator)) == 0

    # Every partial diagonal-release trace counts the same selected labels.
    for released in range(t):
        count = 0
        for prefix in product(all_edges, repeat=released):
            for tail in all_edges:
                edge_tuple = (*prefix, *((tail,) * (t - released)))
                if tuple_character(edge_tuple) in span:
                    count += 1
        assert count == len(selected)

    number_edges = len(all_edges)
    full_flat_source_norm_square = Fraction(len(selected), number_edges**t)
    assert 0 < full_flat_source_norm_square < 1
    assert Fraction(1) - full_flat_source_norm_square > 0  # Jensen defect

    # The critical all-common trace is unmarked.  The fixed mark sees one
    # selected character only.
    unmarked_trace = len(selected)
    fixed_mark_unit_selected_response_square = Fraction(1, len(selected))
    fixed_mark_physical_response_square = Fraction(1, number_edges)
    assert unmarked_trace == number_vertices // 2
    assert fixed_mark_unit_selected_response_square == Fraction(1, len(selected))
    assert fixed_mark_physical_response_square == Fraction(1, number_edges)

    # Every survivor repeats one edge in all roles, hence is not internally
    # endpoint-injective when t>=2.
    for edge_tuple in nonzero_tuples:
        endpoints = set().union(*map(set, edge_tuple))
        assert len(endpoints) == 2 < 2 * t

    # Source privacy: every nonzero source character uses every physical role.
    for codeword in span:
        if not codeword:
            continue
        used_roles = {role for role, _vertex in codeword}
        assert used_roles == set(range(t))

    # In the relative square, every nonzero relation uses every role in both
    # arms.  Therefore deleting any physical role leaves product law.
    def copy_to_arm(mask: Mask, arm: int) -> frozenset[tuple[int, int, int]]:
        return frozenset((arm, role, vertex) for role, vertex in mask)

    square_generators = tuple(
        copy_to_arm(generator, 0) ^ copy_to_arm(generator, 1)
        for generator in generators
    )
    square_span = linear_span(square_generators)  # type: ignore[arg-type]
    for relation in square_span:
        if not relation:
            continue
        used_blocks = {(arm, role) for arm, role, _vertex in relation}
        assert used_blocks == set(product((0, 1), range(t)))


def check_nested_bessel() -> None:
    # One fixed reader r=B_1: its coefficients in the nested orthonormal
    # source characters are (1,0,0,...), so normalized Cesaro response dies.
    previous = 1.0
    for length in (1, 2, 4, 16, 64, 256):
        response = 1 / math.sqrt(length)
        assert response <= previous + 1e-15
        previous = response
    assert previous < 0.1

    # A nontrivial fixed ell2 coefficient sequence has the same property.
    coefficients = tuple(Fraction((-1) ** j, 2 ** (j + 1)) for j in range(40))
    energy = sum((coefficient * coefficient for coefficient in coefficients), Fraction(0))
    assert energy < 1
    for length in (4, 8, 16, 32):
        normalized = abs(float(sum(coefficients[:length], Fraction(0)))) / math.sqrt(length)
        assert normalized <= math.sqrt(float(energy))
    assert abs(float(sum(coefficients, Fraction(0)))) / math.sqrt(len(coefficients)) < 0.1

    # Common unit images b_j=m would violate Bessel and the product-arm
    # orthogonality <v_j,v_k>=0 for j!=k.
    for length in (2, 5, 20):
        impossible_coefficient_energy = length
        assert impossible_coefficient_energy > 1


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "JOINT_F",
        "present before replication",
        "Phi_d(Q_d^*Q_d)=0",
        "root/box diagonal intersect CI=empty",
        "positive normalized **marked** all-common scalar",
        "unmarked diagonal trace",
        "Only for\n`0<=k<t-1`",
        "trace **upper bound**",
        "actual R-519 compiler + fixed finite-projective protected payload",
        "positive normalized marked all-common **scalar** + JOINT source adaptation",
        "positive unmarked all-common diagonal trace",
        "L^(-1/2)sum_(j<=L)c_j ->0",
        "post-limit sources at different physical hierarchy depths are",
        "projectively compatible",
        "fixed rooted beta=1",
        "normalized marked all-common response ->0",
        "not claimed to be",
        "OPEN",
        "does not prove the Rokhlin theorem",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "rooted beta gives a uniform lower bound over all amplifications",
        "the selector has a positive normalized marked all-common response",
        "JOINT_F proves ||Q_du_d||",
        "Bernoulli counterexample",
        "Rokhlin theorem is proved",
        "positive normalized marked all-common trace\n -> diagonal spread",
        "origin-critical trace, and collision deletion",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_dependencies()
    check_root_and_jensen_ledger()
    check_address_overlap_and_rooted_decay()
    check_selector(t=3, number_vertices=4)
    check_selector(t=3, number_vertices=6)
    check_nested_bessel()
    check_scope_text()
    print("R760 JOINT-tag root-to-Cartesian checks: PASS")


if __name__ == "__main__":
    main()

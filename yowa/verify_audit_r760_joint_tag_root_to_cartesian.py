#!/usr/bin/env python3
"""Independent finite checks for the hostile R-760F audit.

The checker pins the corrected primary snapshot, reruns its checker, and
independently audits the persistent Gram subtraction, address normalization,
release indexing, fixed-selector Walsh code, proper faces, and the separation
between a fixed rooted mark and a normalized marked all-common entrance.
It does not prove the open graph-origin spreading lemma.
"""

from __future__ import annotations

import math
import subprocess
import sys
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r760_joint_tag_root_to_cartesian.md"
PRIMARY_CHECKER = ROOT / "verify_r760_joint_tag_root_to_cartesian.py"
AUDIT = ROOT / "audit_r760_joint_tag_root_to_cartesian.md"

FROZEN = {
    "r760_joint_tag_root_to_cartesian.md":
        "c64c586b4c461a3ea837fb098a052a1dd4b2c84f5887b0927d57fec400d3c2fb",
    "verify_r760_joint_tag_root_to_cartesian.py":
        "0b4c17848d339b176dc2f47a70d2e2064cec446ad20848a31855214b52701eb0",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_primary_and_registered_dependencies() -> None:
    for name, expected in FROZEN.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)

    subprocess.run(
        ["sha256sum", "-c", "joint_tag_root_to_cartesian_r760.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(PRIMARY_CHECKER)],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_root_and_persistent_subtraction() -> None:
    # Cauchy's lower bound is positive but contains no growing-address factor.
    beta = Fraction(5, 17)
    reader_norm_square = Fraction(9, 4)
    assert beta * beta / reader_norm_square > 0

    # Orthogonal persistent images give identical total and diagonal energy.
    source_norm_square = Fraction(11, 23)
    for number_words in (2, 5, 17, 101):
        total = source_norm_square
        diagonal = sum(
            (source_norm_square for _ in range(number_words)),
            Fraction(0),
        ) / number_words
        assert total == diagonal
        assert total - diagonal == 0

        total_defect = 1 - source_norm_square
        diagonal_defect = sum(
            (1 - source_norm_square for _ in range(number_words)),
            Fraction(0),
        ) / number_words
        assert total_defect == diagonal_defect
        assert total_defect - diagonal_defect == 0

        marked_deleted = Fraction(number_words - 1, number_words)
        residual_deleted = -marked_deleted
        assert marked_deleted + residual_deleted == 0


def check_address_overlap_and_release_ranges() -> None:
    for arm_length in range(2, 8):
        for number_edges in (3, 6, 15, 28):
            overlap = Fraction(1, number_edges ** ((arm_length - 1) // 2))
            # Avoid square roots by checking the squared overlap directly.
            overlap_square = Fraction(1, number_edges ** (arm_length - 1))
            assert overlap_square == Fraction(
                number_edges,
                number_edges**arm_length,
            )
            assert overlap_square < 1
            assert overlap > 0

            # A_0,...,A_(t-1) give exactly t values and t-1 ratios.  There is
            # no ratio with index t-1 because that would require A_t.
            indices = tuple(range(arm_length))
            ratio_indices = tuple(range(arm_length - 1))
            assert len(indices) == arm_length
            assert len(ratio_indices) == arm_length - 1
            assert max(ratio_indices) == arm_length - 2

            # Synthetic positive release ledger independently verifies (3.3).
            values = [Fraction(number_edges ** k) for k in indices]
            lambdas = [values[k + 1] / values[k] for k in ratio_indices]
            assert all(value == number_edges for value in lambdas)
            product_ratio = Fraction(1)
            for value in lambdas:
                product_ratio *= value
                product_ratio /= number_edges
            assert product_ratio == 1


def edge_mask(role: int, edge: tuple[int, int], vertices: int) -> int:
    left, right = edge
    return (1 << (role * vertices + left)) ^ (1 << (role * vertices + right))


def tuple_mask(
    edge_tuple: tuple[tuple[int, int], ...],
    vertices: int,
) -> int:
    answer = 0
    for role, edge in enumerate(edge_tuple):
        answer ^= edge_mask(role, edge, vertices)
    return answer


def span(generators: tuple[int, ...]) -> frozenset[int]:
    answer = {0}
    for generator in generators:
        answer |= {word ^ generator for word in tuple(answer)}
    return frozenset(answer)


def check_fixed_selector(arm_length: int, vertices: int) -> None:
    assert arm_length >= 3 and vertices % 2 == 0
    all_edges = tuple(combinations(range(vertices), 2))
    matching = tuple((2 * j, 2 * j + 1) for j in range(vertices // 2))
    matching_set = set(matching)

    generators = tuple(
        tuple_mask((edge,) * arm_length, vertices)
        for edge in matching
    )
    code = span(generators)
    assert len(code) == 2 ** len(matching)

    survivors: list[tuple[tuple[int, int], ...]] = []
    for edge_tuple in product(all_edges, repeat=arm_length):
        survives = tuple_mask(edge_tuple, vertices) in code
        expected = len(set(edge_tuple)) == 1 and edge_tuple[0] in matching_set
        assert survives == expected
        if survives:
            survivors.append(edge_tuple)
    assert len(survivors) == len(matching)

    # Every nonzero source codeword uses every role.  Copying it into two
    # arms makes every nonzero relative-square relation use every role in
    # both arms, so no proper face retains a relation.
    role_width_mask = (1 << vertices) - 1
    for word in code:
        if word == 0:
            continue
        used_roles = {
            role
            for role in range(arm_length)
            if word & (role_width_mask << (role * vertices))
        }
        assert used_roles == set(range(arm_length))

        relative = word | (word << (arm_length * vertices))
        used_blocks = {
            (arm, role)
            for arm in (0, 1)
            for role in range(arm_length)
            if relative & (
                role_width_mask
                << ((arm * arm_length + role) * vertices)
            )
        }
        assert used_blocks == set(product((0, 1), range(arm_length)))

    # Every partial diagonal release has exactly one survivor per matching
    # edge; hence all lambdas equal one.
    release_counts = []
    for released in range(arm_length):
        count = 0
        for prefix in product(all_edges, repeat=released):
            for tail in all_edges:
                edge_tuple = (*prefix, *((tail,) * (arm_length - released)))
                if tuple_mask(edge_tuple, vertices) in code:
                    count += 1
        release_counts.append(count)
    assert release_counts == [len(matching)] * arm_length
    assert all(
        release_counts[k + 1] / release_counts[k] == 1
        for k in range(arm_length - 1)
    )

    number_edges = len(all_edges)
    selected = len(matching)
    unmarked_normalized_trace = selected / math.sqrt(number_edges)
    full_cartesian_norm_square = Fraction(
        selected,
        number_edges**arm_length,
    )
    fixed_mark_unit_response_square = Fraction(1, selected)
    fixed_mark_physical_response_square = Fraction(1, number_edges)

    assert unmarked_normalized_trace > 0
    assert 0 < full_cartesian_norm_square < 1
    assert fixed_mark_unit_response_square == Fraction(1, selected)
    assert fixed_mark_physical_response_square == Fraction(1, number_edges)

    # All survivors use only the two endpoints of one repeated edge and are
    # therefore outside the internally injective arm catalogue.
    for edge_tuple in survivors:
        used_vertices = set().union(*(set(edge) for edge in edge_tuple))
        assert len(used_vertices) == 2 < 2 * arm_length


def check_asymptotic_selector_separation() -> None:
    previous_full = Fraction(1)
    for selected in (1, 2, 4, 8, 32, 128):
        vertices = 2 * selected
        number_edges = vertices * (vertices - 1) // 2
        unmarked_trace = selected / math.sqrt(number_edges)
        marked_unit = 1 / math.sqrt(selected)
        marked_physical = 1 / math.sqrt(number_edges)
        full_norm_square = Fraction(selected, number_edges**3)

        assert unmarked_trace >= 1 / math.sqrt(2)
        assert marked_unit > 0 and marked_physical > 0
        assert full_norm_square <= previous_full
        previous_full = full_norm_square

    assert marked_unit < 0.1
    assert marked_physical < 0.01
    assert float(previous_full) < 1e-10

    # A fixed ell2 coefficient field has vanishing normalized partial sums.
    coefficients = [Fraction(1, 2**j) for j in range(1, 80)]
    energy = sum((value * value for value in coefficients), Fraction(0))
    assert energy < 1
    normalized = float(sum(coefficients, Fraction(0))) / math.sqrt(len(coefficients))
    assert normalized < 0.12


def check_scope_text() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    required_primary = (
        "Only for\n`0<=k<t-1`",
        "actual R-519 compiler + fixed finite-projective protected payload",
        "trace **upper bound**",
        "positive normalized marked all-common **scalar** + JOINT source adaptation",
        "positive unmarked all-common diagonal trace",
        "normalized marked all-common response ->0",
        "post-limit sources at different physical hierarchy depths are",
        "separated off-diagonal graph hierarchy",
        "does not prove the Rokhlin theorem",
    )
    for marker in required_primary:
        assert marker in primary, marker

    forbidden_primary = (
        "lambda_k=A_(k+1)/A_k.                              (4.2)",
        "origin-critical trace, and collision deletion",
        "positive normalized marked all-common trace\n -> diagonal spread",
        "the selector has a positive normalized marked all-common response",
        "JOINT_F proves ||Q_du_d||",
    )
    for marker in forbidden_primary:
        assert marker not in primary, marker

    required_audit = (
        "ACCEPT after three binding repairs",
        "normalized marked all-common scalar required",
        "R-758 supplies an origin-critical full-Cartesian trace **upper bound**",
        "There is no formal implication",
        "Phi_d(K_d^*K_d)",
        "lambda_k=A_(k+1)/A_k",
        "positive quantity in\n(4.4) is an unmarked trace",
        "conditional-source implication stress",
        "rooted-to-Cartesian spreading/reader assertion",
    )
    for marker in required_audit:
        assert marker in audit, marker


def main() -> None:
    check_frozen_primary_and_registered_dependencies()
    check_root_and_persistent_subtraction()
    check_address_overlap_and_release_ranges()
    check_fixed_selector(arm_length=3, vertices=4)
    check_fixed_selector(arm_length=3, vertices=6)
    check_asymptotic_selector_separation()
    check_scope_text()
    print("Independent R-760F hostile audit: PASS")
    print("fixed beta versus normalized marked entrance: SEPARATED")
    print("persistent zero-square and release indexing: PASS")
    print("fixed-mark/fixed-payload selector and proper faces: PASS")
    print("scope: rooted-to-Cartesian graph spreading remains OPEN")


if __name__ == "__main__":
    main()

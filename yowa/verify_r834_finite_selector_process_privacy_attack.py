#!/usr/bin/env python3
"""Finite exact checks for R-834.

The checker verifies the Latin relative-permutation ledger, the transitive
single-site orbit shadow, a finite Haar-coset shadow, and the exact
period-eight rank-two complete-process firewall with failure of vector-law
lifting.

It does not prove coarse-code mixing rigidity, obtain switch-richness from
mixing, close the rank-at-least-two attained branch, prove multiple mixing,
or construct a scalar-power graph counterexample.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r834_finite_selector_process_privacy_attack.md"

PINNED = {
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "attained_graph_decoder_reroot_r823.sha256":
        "03931f93423b223fca7018a0299f20aecd4d70c2d5c5660bb9231fb92c3f7a68",
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "verify_r830_finite_rank_section_law_rigidity_attack.py":
        "2fa9f784fcffeafce3ff2cec88d2d266f7cd199b54164182beba0161e869e8a5",
    "finite_rank_section_law_rigidity_r830.sha256":
        "5f65a9609603c5bc07fccc80377004cdedf05c80831772b47999825db884f33c",
    "audit_r830_finite_rank_section_law_hostile.md":
        "80083bd51b4269c4fd41d7e88b0f30499acab5159d3e935077f29e1f7116a081",
    "audit_finite_rank_section_law_r833.sha256":
        "f9ce8ee0e0c1fb3e7c1808b77bda6929c9adb7ec8b3957b6a32eeeeaf00718e8",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def matrix_rank(matrix) -> int:
    work = [[Fraction(value) for value in row] for row in matrix]
    rows = len(work)
    columns = len(work[0]) if work else 0
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][column]
        work[rank] = [entry / value for entry in work[rank]]
        for row in range(rows):
            if row == rank or not work[row][column]:
                continue
            scale = work[row][column]
            work[row] = [left - scale * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def check_latin_relative_permutation_ledger() -> None:
    # kappa(a,b)=a+b mod 3.  For two selector words, equality of their
    # output pushforwards is exactly invariance under the relative pathwise
    # translation.  Exhaust all uniform-support laws on a two-site window.
    alphabet = range(3)
    words = tuple(product(alphabet, repeat=2))
    left_selector = (0, 1)
    right_selector = (2, 0)

    def section(selector, word):
        return tuple((selector[index] + word[index]) % 3
                     for index in range(2))

    def relative(word):
        return tuple((word[index] + left_selector[index]
                      - right_selector[index]) % 3
                     for index in range(2))

    accepted = 0
    for mask in range(1, 1 << len(words)):
        support = tuple(word for index, word in enumerate(words)
                        if mask & (1 << index))
        left_law = Counter(section(left_selector, word) for word in support)
        right_law = Counter(section(right_selector, word) for word in support)
        invariant = Counter(relative(word) for word in support) == Counter(support)
        assert (left_law == right_law) == invariant
        accepted += left_law == right_law
    assert accepted > 0


def check_transitive_single_site_shadow() -> None:
    # Independent cyclic translations at each coordinate act transitively
    # on the complete finite word space.  An invariant probability is
    # therefore the uniform product law.
    alphabet = range(3)
    for width in range(1, 6):
        base = (0,) * width
        orbit = {
            tuple((base[index] + shifts[index]) % 3 for index in range(width))
            for shifts in product(alphabet, repeat=width)
        }
        assert orbit == set(product(alphabet, repeat=width))
        assert len(orbit) == 3 ** width


def translate_subset(subset, amount):
    return frozenset((left ^ amount[0], right ^ amount[1])
                     for left, right in subset)


def stabilizer(subset):
    group = tuple(product(range(2), repeat=2))
    return frozenset(amount for amount in group
                     if translate_subset(subset, amount) == subset)


def check_finite_haar_coset_shadow() -> None:
    # Uniform laws on subsets of the path-window group (Z/2)^2.  Exhaustive
    # pairwise independence of A,B,A+B forces common subgroup cosets.
    group = tuple(product(range(2), repeat=2))
    subsets = tuple(
        frozenset(value for index, value in enumerate(group)
                  if mask & (1 << index))
        for mask in range(1, 1 << len(group))
    )
    accepted = 0
    for left in subsets:
        for right in subsets:
            conditional_given_left = {
                translate_subset(right, value) for value in left
            }
            conditional_given_right = {
                translate_subset(left, value) for value in right
            }
            if len(conditional_given_left) != 1 \
                    or len(conditional_given_right) != 1:
                continue
            accepted += 1
            common = stabilizer(left)
            assert common == stabilizer(right)
            assert left == translate_subset(common, next(iter(left)))
            assert right == translate_subset(common, next(iter(right)))
    assert accepted > 0


def cyclic_shift(word, amount):
    return tuple(word[(index + amount) % len(word)]
                 for index in range(len(word)))


def check_rank_two_periodic_dynamic_firewall() -> None:
    b_matrix = (
        (1, 1, -1, -1),
        (-1, 1, 1, -1),
        (-1, -1, 1, 1),
        (1, -1, -1, 1),
    )
    assert matrix_rank(b_matrix) == 2
    assert all(sum(row) == 0 for row in b_matrix)
    assert all(sum(b_matrix[row][column] for row in range(4)) == 0
               for column in range(4))
    assert all(b_matrix[i][j] == (1 if (j - i) % 4 in (0, 1) else -1)
               for i in range(4) for j in range(4))

    u = (1, 1, 0, 2, 3, 3, 2, 0)
    w = (3, 0, 2, 1, 1, 2, 0, 3)
    u_paths = tuple(cyclic_shift(u, phase) for phase in range(8))
    w_paths = tuple(cyclic_shift(w, phase) for phase in range(8))
    assert len(set(u_paths)) == len(set(w_paths)) == 8
    assert Counter(u) == Counter(w) == Counter({0: 2, 1: 2, 2: 2, 3: 2})

    def output_path(left_phase, right_phase):
        return tuple(
            b_matrix[u[(index + left_phase) % 8]]
                    [w[(index + right_phase) % 8]]
            for index in range(8)
        )

    row_laws = tuple(Counter(output_path(left, right) for right in range(8))
                     for left in range(8))
    column_laws = tuple(Counter(output_path(left, right) for left in range(8))
                        for right in range(8))
    assert all(law == row_laws[0] for law in row_laws)
    assert all(law == column_laws[0] for law in column_laws)
    assert row_laws[0] == column_laws[0]

    expected = Counter({
        (-1,) * 8: 2,
        (1,) * 8: 2,
        (-1, 1, 1, -1, -1, 1, 1, -1): 1,
        (1, 1, -1, -1, 1, 1, -1, -1): 1,
        (1, -1, -1, 1, 1, -1, -1, 1): 1,
        (-1, -1, 1, 1, -1, -1, 1, 1): 1,
    })
    assert row_laws[0] == expected

    # Full pair independence on the finite path spaces.
    triples = [(u_paths[left], w_paths[right], output_path(left, right))
               for left in range(8) for right in range(8)]
    for selector_coordinate in (0, 1):
        pair = Counter((triple[selector_coordinate], triple[2])
                       for triple in triples)
        selector_law = Counter(triple[selector_coordinate] for triple in triples)
        output_law = Counter(triple[2] for triple in triples)
        for selector_path in selector_law:
            for output in output_law:
                assert pair[(selector_path, output)] * len(triples) \
                       == selector_law[selector_path] * output_law[output]

    # The relative row permutation between phases zero and one adds rho.
    rho = tuple((u[(index + 1) % 8] - u[index]) % 4 for index in range(8))
    assert rho == (0, 3, 2, 1, 0, 3, 2, 1)
    moved_paths = Counter(
        tuple((path[index] + rho[index]) % 4 for index in range(8))
        for path in w_paths
    )
    assert moved_paths != Counter(w_paths)
    witness = tuple((w_paths[1][index] + rho[index]) % 4
                    for index in range(8))
    assert witness == (0, 1, 3, 2, 2, 3, 1, 0)
    assert witness not in w_paths

    # The systems have only eight complete paths and shift^8 is identity:
    # entropy rate zero, but no mixing.
    assert all(cyclic_shift(path, 8) == path for path in u_paths + w_paths)


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "**TWO POSITIVE FINITE-ALPHABET SUBCASES / EXACT DYNAMIC FIREWALL / RESIDUAL OPEN.**",
        "G_finite-selector-coarse-mixing-rigidity",
        "Proposition 1.1 (selector-path section ledger)",
        "Lemma 2.1 (the Latin lift)",
        "Theorem 2.2 (transitive switch-rich Latin sections force iid entropy)",
        "Finite abelian affine sections give a Haar path factor",
        "Exact rank-two zero-entropy process firewall",
        "does not preserve `Law(J)`",
        "not a counterexample",
        "### Not proved here",
        "does not silently settle",
    )
    for needle in required:
        assert needle in text, needle


def main() -> None:
    check_pins()
    check_latin_relative_permutation_ledger()
    check_transitive_single_site_shadow()
    check_finite_haar_coset_shadow()
    check_rank_two_periodic_dynamic_firewall()
    check_report_scope()
    print("R-834 finite-selector process privacy checks: PASS")


if __name__ == "__main__":
    main()

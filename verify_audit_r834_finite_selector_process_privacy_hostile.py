#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-834 bundle.

The checker pins the primary, tests finite-window conditioning versus full
path independence, Latin cancellation and transitive coordinate actions,
the finite Haar-coset shadow, and both-sided complete privacy plus lift
failure in the period-eight rank-two firewall.

It does not prove coarse-code mixing rigidity, exclude the attained branch,
prove multiple mixing, or construct a graph-origin counterexample.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r834_finite_selector_process_privacy_hostile.md"

PINNED = {
    "r834_finite_selector_process_privacy_attack.md":
        "aebd6b8a4239914460136b12046cccf3bb3d633370d7e94b375fbce906b70052",
    "verify_r834_finite_selector_process_privacy_attack.py":
        "58243a35d3deb5c35720f39346125dd8657f49563e9bb35b6c6c57a95d427eda",
    "finite_selector_process_privacy_r834.sha256":
        "7dd07c18c0a2eaf805d7b62519304850032e98a6aa7fcff298a9feb9d23a44c1",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def push_section(selector, remote, table):
    return tuple(table[selector[index]][remote[index]]
                 for index in range(len(selector)))


def check_window_ledger_equals_full_finite_path_privacy() -> None:
    # Two correlated two-site path laws P,Q are independent of one another;
    # no within-path iid assumption is made.
    p_law = Counter({(0, 0): 2, (0, 1): 1, (1, 0): 1})
    q_law = Counter({(0, 0): 1, (1, 1): 2, (0, 1): 1})
    table = ((0, 1), (1, 0))
    total_p, total_q = sum(p_law.values()), sum(q_law.values())

    triples = Counter()
    for left, left_weight in p_law.items():
        for right, right_weight in q_law.items():
            output = push_section(left, right, table)
            triples[(left, right, output)] += left_weight * right_weight

    output_law = Counter()
    for (_, _, output), weight in triples.items():
        output_law[output] += weight

    row_pushes = {}
    for left in p_law:
        pushed = Counter()
        for right, weight in q_law.items():
            pushed[push_section(left, right, table)] += weight
        row_pushes[left] = pushed

    joint_left_output = Counter()
    for (left, _, output), weight in triples.items():
        joint_left_output[(left, output)] += weight

    ledger_constant = all(
        all(push[output] * total_p == output_law[output]
            for output in output_law)
        for push in row_pushes.values()
    )
    joint_independent = all(
        joint_left_output[(left, output)] * total_p
        == p_law[left] * output_law[output]
        for left in p_law for output in output_law
    )
    assert ledger_constant == joint_independent
    assert not ledger_constant

    # A positive example: uniform Q makes xor output conditionally uniform
    # for every complete left path.
    q_uniform = Counter(product(range(2), repeat=2))
    output_uniform = Counter(product(range(2), repeat=2))
    for left in p_law:
        pushed = Counter(push_section(left, right, table) for right in q_uniform)
        assert pushed == output_uniform


def compose_permutation(left, right):
    return tuple(left[right[index]] for index in range(len(right)))


def inverse_permutation(permutation):
    result = [0] * len(permutation)
    for index, value in enumerate(permutation):
        result[value] = index
    return tuple(result)


def check_latin_cancellation_and_transitive_actions() -> None:
    # A nonabelian-looking Latin family on three symbols: each row is a
    # permutation.  Equal pushed laws cancel to the relative permutation.
    rows = (
        (0, 1, 2),
        (1, 2, 0),
        (1, 0, 2),
    )
    base_inverse = inverse_permutation(rows[0])
    pi = tuple(compose_permutation(base_inverse, row) for row in rows)
    assert pi == rows

    words = tuple(product(range(3), repeat=2))
    selectors = ((1, 2), (2, 0))
    relative = tuple(
        compose_permutation(inverse_permutation(pi[selectors[1][site]]),
                            pi[selectors[0][site]])
        for site in range(2)
    )

    def section(selector, word):
        return tuple(rows[selector[site]][word[site]] for site in range(2))

    def relative_action(word):
        return tuple(relative[site][word[site]] for site in range(2))

    checked = 0
    for mask in range(1, 1 << len(words)):
        support = tuple(word for index, word in enumerate(words)
                        if mask & (1 << index))
        equal_outputs = Counter(section(selectors[0], word) for word in support) \
            == Counter(section(selectors[1], word) for word in support)
        invariant = Counter(relative_action(word) for word in support) == Counter(support)
        assert equal_outputs == invariant
        checked += int(equal_outputs)
    assert checked > 0

    # Independent transitive cyclic actions at each site fill every word.
    for width in range(1, 5):
        orbit = {
            tuple(shift[site] % 3 for site in range(width))
            for shift in product(range(3), repeat=width)
        }
        assert orbit == set(product(range(3), repeat=width))


def translate_mod3(subset, amount):
    return frozenset(tuple((value[i] + amount[i]) % 3 for i in range(2))
                     for value in subset)


def stabilizer_mod3(subset):
    group = tuple(product(range(3), repeat=2))
    return frozenset(amount for amount in group
                     if translate_mod3(subset, amount) == subset)


def check_finite_haar_coset_scope() -> None:
    # Exhaust uniform laws on nonempty subsets of Z/3 (one path-window
    # coordinate).  Pairwise independence of A,B,A+B gives common cosets.
    group = tuple((value,) for value in range(3))
    subsets = tuple(
        frozenset(value for index, value in enumerate(group) if mask & (1 << index))
        for mask in range(1, 1 << len(group))
    )
    accepted = 0
    for left in subsets:
        for right in subsets:
            left_translates = {translate_mod3_1(right, value) for value in left}
            right_translates = {translate_mod3_1(left, value) for value in right}
            if len(left_translates) != 1 or len(right_translates) != 1:
                continue
            accepted += 1
            common_left = stabilizer_mod3_1(left)
            common_right = stabilizer_mod3_1(right)
            assert common_left == common_right
            assert left == translate_mod3_1(common_left, next(iter(left)))
            assert right == translate_mod3_1(common_right, next(iter(right)))
    assert accepted > 0


def translate_mod3_1(subset, amount):
    return frozenset(((value[0] + amount[0]) % 3,) for value in subset)


def stabilizer_mod3_1(subset):
    return frozenset(amount for amount in ((0,), (1,), (2,))
                     if translate_mod3_1(subset, amount) == subset)


def cyclic_shift(word, amount):
    return tuple(word[(index + amount) % len(word)] for index in range(len(word)))


def matrix_rank(matrix) -> int:
    work = [[F(entry) for entry in row] for row in matrix]
    rank = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(rank, len(work)) if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][column]
        work[rank] = [entry / value for entry in work[rank]]
        for row in range(len(work)):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [left - factor * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def check_period_eight_complete_privacy_and_lift_failure() -> None:
    matrix = (
        (1, 1, -1, -1),
        (-1, 1, 1, -1),
        (-1, -1, 1, 1),
        (1, -1, -1, 1),
    )
    assert matrix_rank(matrix) == 2
    assert all(sum(row) == 0 for row in matrix)
    assert all(sum(matrix[row][column] for row in range(4)) == 0
               for column in range(4))

    u = (1, 1, 0, 2, 3, 3, 2, 0)
    w = (3, 0, 2, 1, 1, 2, 0, 3)
    u_paths = tuple(cyclic_shift(u, phase) for phase in range(8))
    w_paths = tuple(cyclic_shift(w, phase) for phase in range(8))
    assert len(set(u_paths)) == len(set(w_paths)) == 8

    def output(left, right):
        return tuple(matrix[u_paths[left][index]][w_paths[right][index]]
                     for index in range(8))

    row_laws = tuple(Counter(output(left, right) for right in range(8))
                     for left in range(8))
    column_laws = tuple(Counter(output(left, right) for left in range(8))
                        for right in range(8))
    assert all(law == row_laws[0] for law in row_laws)
    assert all(law == column_laws[0] for law in column_laws)
    assert row_laws[0] == column_laws[0]

    triples = tuple((u_paths[left], w_paths[right], output(left, right))
                    for left in range(8) for right in range(8))
    output_law = Counter(third for _, _, third in triples)
    for selector_index in (0, 1):
        selector_law = Counter(triple[selector_index] for triple in triples)
        joint = Counter((triple[selector_index], triple[2]) for triple in triples)
        for selector_path in selector_law:
            for output_path in output_law:
                assert joint[(selector_path, output_path)] * len(triples) \
                    == selector_law[selector_path] * output_law[output_path]

    rho = tuple((u_paths[1][index] - u_paths[0][index]) % 4 for index in range(8))
    assert rho == (0, 3, 2, 1, 0, 3, 2, 1)
    witness = tuple((w_paths[1][index] + rho[index]) % 4 for index in range(8))
    assert witness == (0, 1, 3, 2, 2, 3, 1, 0)
    assert witness not in w_paths

    # Primitive eight-cycles: entropy zero and shift^8 identity, hence not mixing.
    assert all(cyclic_shift(path, 8) == path for path in u_paths + w_paths)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(ROOT / "r834_finite_selector_process_privacy_attack.md")
    audit = normalized(REPORT)
    for phrase in (
        "conditional on the whole path",
        "mixing alone does not imply the single-site support property",
        "the common haar-coset lemma proved in r-823 applies verbatim",
        "their eighth powers are the identity, so they are not mixing",
        "not a scalar-power graph cluster",
        "a mixing zero-entropy or separated scalar-power graph counterexample",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "accepted unchanged",
        "full-path conditioning",
        "both-sided complete-path privacy",
        "r-487 is applied only to a compact abelian haar automorphism",
        "period-eight firewall is mixing; false",
        "general noninjective mixing zero-entropy rigidity; open",
        "graph-origin counterexample; none",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_window_ledger_equals_full_finite_path_privacy()
    check_latin_cancellation_and_transitive_actions()
    check_finite_haar_coset_scope()
    check_period_eight_complete_privacy_and_lift_failure()
    check_scope()
    print("R-841 frozen R-834 provenance/all-window ledger: PASS")
    print("R-841 Latin entropy and Haar scope: PASS")
    print("R-841 period-eight both-sided complete privacy/lift failure: PASS")
    print("R-841 scope: nonmixing non-graph firewall; coarse mixing gate OPEN")


if __name__ == "__main__":
    main()

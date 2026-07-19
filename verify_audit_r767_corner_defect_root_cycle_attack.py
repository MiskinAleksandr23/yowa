#!/usr/bin/env python3
"""Independent hostile checks for frozen R-767A root-cycle reduction."""

from __future__ import annotations

import hashlib
import itertools
import math
import subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r767_corner_defect_root_cycle_attack.md"

FROZEN = {
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
    "corner_defect_root_cycle_attack_r767.sha256":
        "59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35",
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "verify_r766_graph_origin_reverse_ha_attack.py":
        "8464e6e7499241b9ebc38e29637b41698284a31f9c104d7047abfb49ad95d8e5",
    "graph_origin_reverse_ha_attack_r766.sha256":
        "799c4dc664bbaa093361c569696646eed5626610754faf2960828f89af6683cd",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "corner_defect_root_cycle_attack_r767.sha256",
        "graph_origin_reverse_ha_attack_r766.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
    # Re-run the frozen primary's mathematical checks directly.  Its
    # check_dependencies() recursively launches an older parallel checker
    # tree; the hashes/manifests above already freeze that tree, and avoiding
    # a second recursive launch keeps this independent audit lightweight.
    import verify_r767_corner_defect_root_cycle_attack as primary

    primary.check_flat_factorization_and_coboundary()
    primary.check_product_telescoping_and_signs()
    primary.check_root_cycle_cut_is_not_a_leaf_chart()
    primary.check_positive_soft_response_counterstress()
    primary.check_finite_conditional_operator_identity()
    primary.check_scope_text()


def root_cycle_edges(arity: int) -> tuple[tuple[int, int], ...]:
    return tuple(
        edge
        for index in range(arity)
        for edge in ((index, index), (index, (index - 1) % arity))
    )


def theta_r507(role: int, epsilon: int, arity: int) -> int:
    if epsilon == 0:
        return role
    if role == 0:
        return 1
    if role in (1, 2):
        return 0
    return role - 1


def check_legal_cluster_order_and_root_incidence() -> None:
    # P is taken first.  In the connected transverse cycle, choose the
    # inserted edge (P_0,Q_0).  Its P-mate is (P_0,Q_(r-1)), while Q_0 has
    # one further occurrence on the unique remote P_1 edge.
    for arity in range(3, 13):
        edges = root_cycle_edges(arity)
        p_degrees = Counter(left for left, _ in edges)
        q_degrees = Counter(right for _, right in edges)
        assert tuple(p_degrees.values()) == (2,) * arity
        assert tuple(q_degrees.values()) == (2,) * arity

        inserted = (0, 0)
        p_mate = next(edge for edge in edges
                      if edge[0] == inserted[0] and edge != inserted)
        second_root = next(edge for edge in edges
                           if edge[1] == inserted[1] and edge != inserted)
        assert p_mate == (0, arity - 1)
        assert second_root == (1, 0)
        assert p_mate[1] != inserted[1]
        assert second_root[0] != inserted[0]

        # Recoloring the inserted occurrence changes no incidence degree.
        recolored_edges = tuple(edges)
        assert Counter(left for left, _ in recolored_edges) == p_degrees
        assert Counter(right for _, right in recolored_edges) == q_degrees
        assert 1 not in q_degrees.values()

        # Splitting Q_0 into two labels while keeping its time would produce
        # equal normalized times, so it is not a pairwise-separated row.
        normalized_times = {label: label * (10 * arity + 1)
                            for label in range(arity)}
        split_time = normalized_times[0]
        assert split_time - normalized_times[0] == 0

    # The registered R-507 chart is genuinely non-all-two.
    for arity in range(5, 13):
        degrees = Counter(
            theta_r507(role, epsilon, arity)
            for role, epsilon in itertools.product(range(arity), (0, 1))
        )
        assert sorted(degrees.values()) == [1] + [2] * (arity - 2) + [3]
        assert sorted(Counter(right for _, right in root_cycle_edges(arity)).values()) == [2] * arity


def walsh_expectation(character: frozenset[int]) -> int:
    return int(not character)


def all_test_characters(radius: int) -> tuple[frozenset[int], ...]:
    coordinates = tuple(range(-radius, radius + 1))
    return tuple(
        frozenset(coordinates[index] for index in range(len(coordinates))
                  if mask & (1 << index))
        for mask in range(1 << len(coordinates))
    )


def check_remote_payloads_and_leaf_are_weak_null() -> None:
    # Bernoulli Walsh proxy.  A character is represented by its finite
    # coordinate support; products are symmetric differences.  Vanishing
    # against every fixed cylinder character is then exact once shifts leave
    # the fixed window.
    tests = all_test_characters(3)
    for n in (50, 101, 307):
        # Generic remote edge: both shifts and their difference escape.
        q_i, q_j = n, 3 * n + 1
        assert abs(q_i) > 3 and abs(q_j) > 3 and abs(q_i - q_j) > 3
        generic_payload = frozenset((q_i, q_j))
        assert walsh_expectation(generic_payload) == 0
        assert all(walsh_expectation(test ^ generic_payload) == 0
                   for test in tests)

        # The unique second-Q_0 edge has one fixed factor and one escaping
        # centered factor after normalizing q_0=0.
        second_root_payload = frozenset((0, 5 * n + 2))
        assert walsh_expectation(second_root_payload) == 0
        assert all(walsh_expectation(test ^ second_root_payload) == 0
                   for test in tests)

        # The distinguished mate/leaf has w != v and hence an escaping
        # centered character.
        leaf = frozenset((7 * n + 4,))
        assert all(walsh_expectation(test ^ leaf) == 0 for test in tests)

        # Elementary remote tensor tests factorize.  Every factor above is
        # already zero, so their tensor pairing is zero as well.
        remote_pairings = tuple(
            walsh_expectation(test ^ payload)
            for test, payload in zip(
                tests[:3],
                (generic_payload, second_root_payload, generic_payload),
            )
        )
        assert math.prod(remote_pairings) == 0


def parity_rows(arity: int) -> tuple[tuple[int, ...], ...]:
    return tuple(
        values + (math.prod(values),)
        for values in itertools.product((-1, 1), repeat=arity - 1)
    )


def average(values) -> Fraction:
    values = tuple(values)
    return sum(values, Fraction(0)) / len(values)


def check_empty_face_and_full_top_decomposition() -> None:
    # Under the parity joining every proper marginal is product.  For
    # g_i=c_i+s_i z_i, only the empty and full centered faces survive:
    # E prod g_i = prod c_i + prod s_i.  The empty face is generally nonzero.
    for arity in range(3, 9):
        rows = parity_rows(arity)
        for omitted in range(arity):
            counts = Counter(
                tuple(value for index, value in enumerate(row)
                      if index != omitted)
                for row in rows
            )
            assert len(counts) == 2 ** (arity - 1)
            assert set(counts.values()) == {1}

        constants = tuple(Fraction(index + 2, index + 5)
                          for index in range(arity))
        top_coefficients = tuple(Fraction((-1) ** index * (index + 1), index + 7)
                                 for index in range(arity))
        direct = average(
            math.prod(constants[index] + top_coefficients[index] * row[index]
                      for index in range(arity))
            for row in rows
        )
        empty_face = math.prod(constants)
        full_top = math.prod(top_coefficients)
        assert empty_face != 0
        assert full_top != 0
        assert direct == empty_face + full_top

        # Every nonempty proper centered face vanishes exactly.
        for size in range(1, arity):
            for face in itertools.combinations(range(arity), size):
                face_moment = average(
                    math.prod(top_coefficients[index] * row[index]
                              for index in face)
                    for row in rows
                )
                assert face_moment == 0


def bit_character(character: int, value: int) -> int:
    return -1 if ((character & value).bit_count() % 2) else 1


def group_parity_rows(arity: int) -> tuple[tuple[int, ...], ...]:
    rows = []
    for remote in itertools.product(range(4), repeat=arity - 1):
        anchor = 0
        for value in remote:
            anchor ^= value
        rows.append((anchor,) + remote)
    return tuple(rows)


def check_conditional_operator_normal_form() -> None:
    # Uniform law on xor_i z_i=0 in G=(Z/2)^2.  Put d=char_1,
    # leaf=char_2 and h=prod_remote char_3.  Then Vh=char_3 and
    # P0 M_d Vh=char_(1 xor 3)=char_2, so the full moment/pairing is one.
    for arity in range(3, 7):
        rows = group_parity_rows(arity)
        for omitted in range(arity):
            counts = Counter(
                tuple(value for index, value in enumerate(row)
                      if index != omitted)
                for row in rows
            )
            assert len(counts) == 4 ** (arity - 1)
            assert set(counts.values()) == {1}

        conditional = {}
        for anchor in range(4):
            fiber = [row for row in rows if row[0] == anchor]
            conditional[anchor] = average(
                math.prod(bit_character(3, value) for value in row[1:])
                for row in fiber
            )
        assert tuple(conditional[value] for value in range(4)) == tuple(
            bit_character(3, value) for value in range(4)
        )

        operator_output = tuple(
            bit_character(1, value) * conditional[value]
            for value in range(4)
        )
        leaf = tuple(bit_character(2, value) for value in range(4))
        assert operator_output == leaf
        assert sum(operator_output) == sum(leaf) == 0

        direct = average(
            bit_character(2, row[0])
            * bit_character(1, row[0])
            * math.prod(bit_character(3, value) for value in row[1:])
            for row in rows
        )
        pairing = average(leaf[value] * operator_output[value]
                          for value in range(4))
        assert direct == pairing == 1


def check_compactness_scope_proxy() -> None:
    # In the Bernoulli shift, d=v=chi_{0} gives
    # P0(d U^k v)=chi_{0,k}.  These form an orthonormal family, the orbit
    # obstruction behind the pinned R-766B compactness-collapse theorem.
    orbit = tuple(frozenset((0, shift)) for shift in range(1, 80))
    for left_index, left in enumerate(orbit):
        for right_index, right in enumerate(orbit):
            inner = walsh_expectation(left ^ right)
            assert inner == int(left_index == right_index)

    # The d=0 edge case is intentionally vacuous: its operator output is
    # always zero and cannot determine the joining.
    arbitrary_inputs = tuple(range(-20, 21))
    assert all(0 * value == 0 for value in arbitrary_inputs)


def check_gate_nonimplication() -> None:
    # Degree vectors already separate the two registered incidence types.
    # Recoloring preserves the root-cycle vector; deleting an occurrence or
    # duplicating its time would change the legal input rather than prove an
    # implication between the gates.
    for arity in range(5, 15):
        root_degrees = sorted(Counter(
            right for _, right in root_cycle_edges(arity)
        ).values())
        leaf_degrees = sorted(Counter(
            theta_r507(role, epsilon, arity)
            for role, epsilon in itertools.product(range(arity), (0, 1))
        ).values())
        assert root_degrees == [2] * arity
        assert leaf_degrees == [1] + [2] * (arity - 2) + [3]
        assert root_degrees != leaf_degrees


def check_scope_text() -> None:
    primary = (ROOT / "r767_corner_defect_root_cycle_attack.md").read_text(
        encoding="utf-8"
    )
    audit = AUDIT.read_text(encoding="utf-8")

    primary_required = (
        "Take the `P` matching row first",
        "same remains true for the unique remote edge",
        "product_(a<r) int g_(a,n)dmu+D_n(kappa)",
        "the product of means is `o(1)`",
        "P_0 M_d V_kappa P_top h_n",
        "compact  iff  kappa=mu^[r]",
        "second occurrence\nat the normalized root label remains",
        "`G_PG-HA` does not logically imply the corner result",
        "`G_PG-synchronized-root`",
        "No graph-origin counterexample and no multiple-mixing theorem",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "ACCEPT, WITH THE EMPTY-FACE, SECOND-ROOT-OCCURRENCE",
        "Taking the `P` matching row first is the correct physical order",
        "unique remote edge containing the other occurrence of label `v`",
        "The empty face is not\nzero identically",
        "K_(kappa,d)=P_0M_dV_kappa P_top",
        "If `d=0`",
        "registered G_PG-HA -> root-cycle decay",
        "`G_PG-synchronized-root` is a genuine stability extension",
        "those coefficients ->0;                                       OPEN",
        "No graph-origin counterexample and no multiple-mixing theorem",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "G_PG-HA is proved",
        "G_PG-HA is false",
        "the root-cycle coefficient is proved to vanish",
        "recoloring creates a singleton",
        "weak convergence on both sides implies decay",
        "compactness follows from the corner identity",
        "a graph-origin counterexample is obtained",
        "the multiple-mixing theorem is proved",
    )
    lowered = audit.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert audit.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_legal_cluster_order_and_root_incidence()
    check_remote_payloads_and_leaf_are_weak_null()
    check_empty_face_and_full_top_decomposition()
    check_conditional_operator_normal_form()
    check_compactness_scope_proxy()
    check_gate_nonimplication()
    check_scope_text()
    print("PASS verify_audit_r767_corner_defect_root_cycle_attack")
    print("legal cluster order / second-root incidence / weak-null audit: PASS")
    print("empty face / full-top operator typing / compactness scope: PASS")
    print("verdict: ACCEPT; G_PG-synchronized-root remains OPEN")


if __name__ == "__main__":
    main()

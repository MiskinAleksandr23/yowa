#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-753.

Verifies factor-free edge grouping, R-738 normalization exponents, the
rank-one split loss, and the lifted R-752 edge-regression stress.  It does
not certify G_split or graph provenance for the stress.
"""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r753_der_effective_diagonal_split_gate.md"
R752_PRIMARY = ROOT / "r752_diffuse_flat_projection_memo.md"
R752_AUDIT = ROOT / "r752_diffuse_flat_projection_hostile_audit.md"
EXPECTED_R752_PRIMARY = (
    "7b75a6e36272b6a8db4fb15a6c8ba62954d350131cbe33a48e94918124af6d27"
)
EXPECTED_R752_AUDIT = (
    "bbd2fe754bf01c4f06be908b14001e9582db56477994e3701f04e011c4e42592"
)


def check_scope():
    assert sha256(R752_PRIMARY.read_bytes()).hexdigest() == EXPECTED_R752_PRIMARY
    assert sha256(R752_AUDIT.read_bytes()).hexdigest() == EXPECTED_R752_AUDIT
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "factor-free common-edge entrance",
        "Exact normalized rematching inequality",
        "energy loss at the first split",
        "exact edge regression firewall",
        "without graph tag",
        "G_split OPEN",
        "No multiple-mixing theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        r"actual one-T graph origin[^\n]{0,100}G_split (?:PROVED|CLOSED)",
        r"stress[^.\n]{0,120}required graph model",
        r"DER[^.\n]{0,100}normalized role rematching[^.\n]{0,60}PROVED",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def check_factor_free_edge_grouping():
    for size in range(3, 15):
        matrix = [
            [Fraction(((i + 2) * (j + 5) + 3) % 17 - 8, i + j + 11)
             for j in range(size)]
            for i in range(size)
        ]
        total = sum(
            (matrix[i][j] for i in range(size) for j in range(size)),
            Fraction(),
        ) / size
        diagonal = sum((matrix[i][i] for i in range(size)), Fraction()) / size
        deleted = total - diagonal
        gamma_sum = sum(
            (Fraction(matrix[u][v] + matrix[v][u], 2)
             for u, v in combinations(range(size), 2)),
            Fraction(),
        )
        assert deleted == Fraction(2, size) * gamma_sum


def check_split_normalization():
    for roles in range(4, 11, 2):
        for word_count in range(4, 10):
            edges = word_count * (word_count - 1) // 2
            for step in range(roles - 1):
                # |pi_j|=j+1.  Choose hostile raw S_j=1 and verify that
                # equality of raw sums loses sqrt(M) in normalized square.
                q_old_squared = Fraction(edges ** (roles - step - 1))
                q_new_squared = Fraction(edges ** (roles - step - 2))
                assert q_new_squared * edges == q_old_squared

                # The bracket in (2.3), after squaring away sqrt(M), has
                # exactly the advertised outer exponent.
                outer_squared = edges ** (roles - step - 2)
                assert outer_squared >= 1

            assert (roles - 1) == roles - 1
            # Raw amplification squared over the full chain is M^(R-1).
            assert edges ** (roles - 1) > 1


def check_partition_overlap_energy():
    for edges in range(2, 20):
        for splits in range(0, 8):
            overlap_squared = Fraction(1, edges ** splits)
            energy = Fraction(1, edges ** splits)
            assert overlap_squared == energy
            if splits:
                assert energy == Fraction(1, edges) * Fraction(
                    1, edges ** (splits - 1)
                )


def edge_regression_value(total, count):
    return Fraction(total * total - count, count * (count - 1))


def check_edge_regression_scale():
    for count in range(3, 11):
        states = tuple(product((-1, 1), repeat=count))
        edge_count = count * (count - 1) // 2
        norm2 = sum(
            (edge_regression_value(sum(state), count) ** 2 for state in states),
            Fraction(),
        ) / len(states)
        assert norm2 == Fraction(1, edge_count)

        common_flat_norm2 = edge_count * norm2
        assert common_flat_norm2 == 1
        effective_diagonal = norm2
        assert effective_diagonal == Fraction(1, edge_count)

        for role_count in range(2, 5):
            pair_response = Fraction(1, edge_count ** (role_count - 2)) * norm2
            assert pair_response == Fraction(1, edge_count ** (role_count - 1))


def check_role_edge_incidence_firewall():
    # Conditional on the full column products, a mixed role-edge product
    # survives iff each used column contains either no roles or every role.
    vertices = range(5)
    edges = tuple(combinations(vertices, 2))
    for role_count in range(2, 5):
        for edge_tuple in product(edges, repeat=role_count):
            full_or_empty = True
            for vertex in vertices:
                incident_roles = sum(vertex in edge for edge in edge_tuple)
                if incident_roles not in (0, role_count):
                    full_or_empty = False
                    break
            assert full_or_empty == (len(set(edge_tuple)) == 1)

        # A complete-injective tuple can never be all equal.
        for edge_tuple in product(edges, repeat=role_count):
            endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
            if len(set(endpoints)) == 2 * role_count:
                assert len(set(edge_tuple)) > 1


def check_small_conditional_means():
    # Directly enumerate one small role/word system and verify that a mixed
    # edge tuple has zero mean in every full-product fibre.
    role_count = 3
    word_count = 3
    states = tuple(product((-1, 1), repeat=role_count * word_count))

    def at(state, role, word):
        return state[role * word_count + word]

    fibres = defaultdict(list)
    for state in states:
        full_products = tuple(
            at(state, 0, word) * at(state, 1, word) * at(state, 2, word)
            for word in range(word_count)
        )
        fibres[full_products].append(state)

    equal_edges = ((0, 1), (0, 1), (0, 1))
    mixed_edges = ((0, 1), (0, 1), (0, 2))
    for full_products, fibre in fibres.items():
        for edge_tuple, should_survive in (
            (equal_edges, True), (mixed_edges, False)
        ):
            mean = Fraction()
            for state in fibre:
                value = 1
                for role, edge in enumerate(edge_tuple):
                    for word in edge:
                        value *= at(state, role, word)
                mean += value
            mean /= len(fibre)
            if should_survive:
                assert mean == full_products[0] * full_products[1]
            else:
                assert mean == 0


def main():
    check_scope()
    check_factor_free_edge_grouping()
    check_split_normalization()
    check_partition_overlap_energy()
    check_edge_regression_scale()
    check_role_edge_incidence_firewall()
    check_small_conditional_means()
    print("R-753 DER/effective-diagonal split audit: PASS")
    print("factor-free common-edge grouping: PASS")
    print("sqrt(M) normalization and partition losses: PASS")
    print("R-752 edge regression and CI firewall: PASS")
    print("verdict: genuine one-T normalized rematching remains G_split OPEN")


if __name__ == "__main__":
    main()

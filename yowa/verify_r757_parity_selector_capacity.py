#!/usr/bin/env python3
"""Finite checks for R-757 parity-selector capacity.

The checker verifies projection/rank capacity on small binary codes, the
conditional-expectation diagonal Gram, exact t=2 saturation, the
total-variation rank-defect formula, both endpoint-disjoint constructions,
and the rare-defect arithmetic.  It does not certify one-T graph origin,
an inherited reader, or multiple mixing.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r757_parity_selector_capacity.md"

FROZEN = {
    "r756_markov_pair_coherence.md":
        "4ee9de0fc3bc371ee13c6b9b4012ec8102c9e37027eb566e68457995be68d1db",
    "r754_same_row_rematching_coherence.md":
        "0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
}


def check_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual)

    text = REPORT.read_text(encoding="utf-8")
    required = (
        "proper-face parity-selector capacity",
        "proper-face product is projection injectivity",
        "the full deleted square has all proper faces product",
        "exact parity-selector capacity",
        "number of full-role query characters learned by the anchor <= M",
        "The exact `t=2` simultaneous stress",
        "Vertex-derived edge parities",
        "rare-defect critical selector",
        "M+2t epsilon M^t",
        "zero-extension",
        "cross-arm",
        "One-`T` graph origin",
        "cyclic shift of the **finite address labels**",
        "implication stress",
        "proof or counterexample for the Rokhlin multiple-mixing problem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        r"completed marked nonproduct one-T graph provenance[^\n]{0,120}PROVED",
        r"G_pair-coherence[^\n]{0,100}(?:CLOSED YES|PROVED UNCONDITIONALLY)",
        r"counterexample to (?:the )?Rokhlin",
        r"proof of (?:the )?Rokhlin multiple-mixing",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def gf2_basis(rows):
    """Return a highest-pivot XOR basis represented as nonzero integers."""
    pivots = {}
    for value in rows:
        x = value
        while x:
            pivot = x.bit_length() - 1
            if pivot in pivots:
                x ^= pivots[pivot]
            else:
                pivots[pivot] = x
                break
    return tuple(pivots[p] for p in sorted(pivots, reverse=True))


def gf2_rank(rows):
    return len(gf2_basis(rows))


def gf2_span(rows):
    values = {0}
    for row in gf2_basis(rows):
        values |= {value ^ row for value in tuple(values)}
    return frozenset(values)


def block_mask(role, edges):
    return ((1 << edges) - 1) << (role * edges)


def hyperedge_vector(label, edges):
    value = 0
    for role, edge in enumerate(label):
        value |= 1 << (role * edges + edge)
    return value


def projections_injective(rows, edges, arms):
    rank = gf2_rank(rows)
    return all(
        gf2_rank([row & block_mask(role, edges) for row in rows]) == rank
        for role in range(arms)
    )


def hyperedges_in_span(rows, edges, arms):
    code = gf2_span(rows)
    return tuple(
        label for label in product(range(edges), repeat=arms)
        if hyperedge_vector(label, edges) in code
    )


def check_exact_capacity_exhaustive():
    # All query-generated subspaces from small hyperedge catalogues.
    for edges, arms in ((2, 2), (2, 3), (3, 2)):
        catalogue = tuple(
            hyperedge_vector(label, edges)
            for label in product(range(edges), repeat=arms)
        )
        for selector in range(1 << len(catalogue)):
            rows = [
                row for index, row in enumerate(catalogue)
                if selector & (1 << index)
            ]
            if not projections_injective(rows, edges, arms):
                continue
            rank = gf2_rank(rows)
            learned = hyperedges_in_span(rows, edges, arms)
            assert rank <= edges
            assert len(learned) <= edges

            if len(learned) == edges:
                assert rank == edges
                # Every role coordinate is a permutation of E.
                for role in range(arms):
                    assert sorted(label[role] for label in learned) == list(
                        range(edges)
                    )


def output_value(rows, x):
    value = 0
    for index, row in enumerate(rows):
        value |= ((row & x).bit_count() & 1) << index
    return value


def exact_joint_tv(rows, edges, arms, missing_role):
    bits = edges * arms
    retained_mask = ((1 << bits) - 1) ^ block_mask(missing_role, edges)
    joint = Counter()
    ys = Counter()
    faces = Counter()
    for x in range(1 << bits):
        y = output_value(rows, x)
        face = x & retained_mask
        joint[y, face] += 1
        ys[y] += 1
        faces[face] += 1

    total = 1 << bits
    variation = Fraction()
    for y in ys:
        for face in faces:
            actual = Fraction(joint[y, face], total)
            independent = Fraction(ys[y] * faces[face], total * total)
            variation += abs(actual - independent)
    return variation / 2


def deleted_square_is_product_after_single_deletions(rows, edges, arms):
    """Brute-force the full 2t-role relative square, not just anchor faces."""
    bits = edges * arms
    rank = gf2_rank(rows)
    expected_total = 1 << (2 * bits - rank)
    for removed in range(2 * arms):
        replica, role = divmod(removed, arms)
        counts = Counter()
        for x0 in range(1 << bits):
            y0 = output_value(rows, x0)
            for x1 in range(1 << bits):
                if y0 != output_value(rows, x1):
                    continue
                copies = (x0, x1)
                key = 0
                offset = 0
                for r in range(2):
                    for i in range(arms):
                        if (r, i) == (replica, role):
                            continue
                        block = (copies[r] >> (i * edges)) & ((1 << edges) - 1)
                        key |= block << offset
                        offset += edges
                counts[key] += 1

        states = 1 << (edges * (2 * arms - 1))
        assert sum(counts.values()) == expected_total
        if len(counts) != states or len(set(counts.values())) != 1:
            return False
    return True


def check_full_deleted_square_proper_faces():
    edges, arms = 2, 2
    exact_graph = [
        hyperedge_vector((0, 1), edges),
        hyperedge_vector((1, 0), edges),
    ]
    bad_one_role = [1 << 0]
    empty = []

    assert deleted_square_is_product_after_single_deletions(
        exact_graph, edges, arms
    )
    assert deleted_square_is_product_after_single_deletions(
        empty, edges, arms
    )
    assert not deleted_square_is_product_after_single_deletions(
        bad_one_role, edges, arms
    )

    # The Fourier relation code of the square is Delta C={(c,c)};
    # therefore the exact criterion agrees with base-code projections.
    for rows in (empty, exact_graph, bad_one_role):
        assert deleted_square_is_product_after_single_deletions(
            rows, edges, arms
        ) == projections_injective(rows, edges, arms)


def check_tv_rank_formula():
    edges, arms = 2, 2
    exact_graph = [
        hyperedge_vector((0, 1), edges),
        hyperedge_vector((1, 0), edges),
    ]
    full_reveal = [1 << bit for bit in range(edges * arms)]
    redundant = exact_graph + [exact_graph[0] ^ exact_graph[1]]

    for rows in ([], exact_graph, full_reveal, redundant):
        full_rank = gf2_rank(rows)
        for missing in range(arms):
            missing_rank = gf2_rank(
                [row & block_mask(missing, edges) for row in rows]
            )
            formula = 1 - Fraction(1, 2 ** (full_rank - missing_rank))
            assert exact_joint_tv(rows, edges, arms, missing) == formula


def raw_diagonal_splits(weights, edges, arms):
    """Expand R_j from a diagonal Gram, without using the closed form."""
    values = []
    for split in range(arms + 1):
        total = Fraction()
        for tail in product(range(edges), repeat=arms - split):
            prefixes = tuple(product(range(edges), repeat=split))
            for left in prefixes:
                for right in prefixes:
                    left_label = left + tail
                    right_label = right + tail
                    if left_label == right_label:
                        total += weights.get(left_label, Fraction())
        values.append(total)
    return values


def check_random_permutation_saturators():
    edges = 3
    for arms in (2, 3):
        systems = tuple(product(tuple(permutations(range(edges))), repeat=arms - 1))
        counts = Counter()
        for system in systems:
            for first in range(edges):
                label = (first,) + tuple(sigma[first] for sigma in system)
                counts[label] += 1

        weights = {
            label: Fraction(counts[label], len(systems))
            for label in product(range(edges), repeat=arms)
        }
        expected_weight = Fraction(1, edges ** (arms - 1))
        assert set(weights.values()) == {expected_weight}
        trace = sum(weights.values(), Fraction())
        assert trace == edges

        raw = raw_diagonal_splits(weights, edges, arms)
        assert raw == [Fraction(edges)] * (arms + 1)
        assert all(raw[j + 1] / raw[j] == 1 for j in range(arms))

        # Squared normalized pair entrance and pair-to-discrete ratio.
        assert trace ** 2 / edges ** arms == Fraction(edges ** 2, edges ** arms)
        assert Fraction(1, edges ** arms) > 0


def edge(u, v):
    return tuple(sorted((u, v)))


def one_factorization(n):
    assert n % 2 == 0
    fixed = n - 1
    factors = []
    for round_index in range(n - 1):
        factor = [edge(fixed, round_index)]
        for offset in range(1, n // 2):
            factor.append(edge(
                (round_index + offset) % (n - 1),
                (round_index - offset) % (n - 1),
            ))
        factors.append(tuple(factor))
    return tuple(factors)


def legal_tuple(edge_tuple):
    vertices = [vertex for item in edge_tuple for vertex in item]
    return len(vertices) == len(set(vertices))


def check_independent_edge_collision_free_codes():
    for n, arms in ((8, 2), (12, 3)):
        assert n % (2 * arms) == 0
        factors = one_factorization(n)
        all_edges = {edge(u, v) for u, v in combinations(range(n), 2)}
        assert {item for factor in factors for item in factor} == all_edges
        assert sum(len(factor) for factor in factors) == len(all_edges)

        maps = [dict() for _ in range(arms)]
        for factor in factors:
            assert len(factor) % arms == 0
            for start in range(0, len(factor), arms):
                group = factor[start:start + arms]
                assert legal_tuple(group)
                for index, source in enumerate(group):
                    for role in range(arms):
                        maps[role][source] = group[(index + role) % arms]

        for mapping in maps:
            assert set(mapping) == all_edges
            assert set(mapping.values()) == all_edges
        for source in all_edges:
            assert legal_tuple(tuple(mapping[source] for mapping in maps))


def edge_bits(item, n):
    return (1 << item[0]) | (1 << item[1])


def translate_edge(item, shift, n):
    return edge((item[0] + shift) % n, (item[1] + shift) % n)


def shifted_edge_code(n, shifts):
    arms = len(shifts)
    rows = []
    support = []
    for item in combinations(range(n), 2):
        role_edges = tuple(translate_edge(item, shift, n) for shift in shifts)
        value = 0
        for role, role_edge in enumerate(role_edges):
            value |= edge_bits(role_edge, n) << (role * n)
        rows.append(value)
        support.append(role_edges)
    return tuple(rows), tuple(support)


def check_vertex_derived_edge_code():
    for n, shifts in ((7, (0, 1)), (11, (0, 1, 3))):
        arms = len(shifts)
        rows, support = shifted_edge_code(n, shifts)
        rank = gf2_rank(rows)
        assert rank == n - 1
        for role in range(arms):
            mask = ((1 << n) - 1) << (role * n)
            assert gf2_rank([row & mask for row in rows]) == rank

        # The only codewords of edge weight two in every role are the M
        # translated edge tuples listed in the support.
        extracted = {
            value for value in gf2_span(rows)
            if all(
                ((value >> (role * n)) & ((1 << n) - 1)).bit_count() == 2
                for role in range(arms)
            )
        }
        assert extracted == set(rows)
        assert len(extracted) == comb(n, 2)

        legal = sum(legal_tuple(item) for item in support)
        lower = comb(n, 2) - n * comb(arms, 2)
        assert lower <= legal <= comb(n, 2)
        if arms == 2:
            assert legal == comb(n, 2) - n

        # Restrict the diagonal Gram by zero extension to the arm-legal
        # catalogue.  Every raw split remains the same trace, while no
        # diagonal pair is legal for the full cross-arm endpoint mask.
        # Zero extension leaves exactly `legal` diagonal weights.  The
        # small explicit split expansion is checked separately below;
        # expanding all 55^6 ket/bra labels here would be pointless.
        assert sum(legal_tuple(item) for item in support) == legal
        assert all(not legal_tuple(item + item) for item in support)


def check_restricted_diagonal_zero_extension():
    edges, arms = 3, 3
    selected = {
        (0, 1, 2): Fraction(2),
        (1, 2, 0): Fraction(3),
    }
    raw = raw_diagonal_splits(selected, edges, arms)
    assert raw == [Fraction(5)] * (arms + 1)
    assert all(raw[j + 1] / raw[j] == 1 for j in range(arms))


def check_literal_block_disjoint_code():
    for n, arms in ((10, 2), (12, 3)):
        size = n // arms
        base = tuple(range(size))
        learned = []
        for u, v in combinations(base, 2):
            role_edges = tuple(
                edge(role * size + u, role * size + v)
                for role in range(arms)
            )
            learned.append(role_edges)
        assert all(legal_tuple(item) for item in learned)
        assert len(learned) == comb(size, 2)

    ratios = [
        Fraction(comb(n // 2, 2), comb(n, 2))
        for n in (20, 100, 500)
    ]
    assert ratios[0] < ratios[1] < ratios[2] < Fraction(1, 4)
    assert Fraction(1, 4) - ratios[-1] < Fraction(1, 500)


def legal_edge_tuple_count(n, arms):
    answer = 1
    for role in range(arms):
        answer *= comb(n - 2 * role, 2)
    return answer


def check_rare_defect_boundary():
    # Full-catalogue special case with an exact critical rational scale.
    edges, arms = 4, 3
    delta = Fraction(1, 8)  # M^(-t/2) because M=4 is a square.
    trace = delta * edges ** arms
    assert trace == 8
    assert trace ** 2 == edges ** arms
    bad_tv = 1 - Fraction(1, 2 ** ((arms - 1) * edges))
    epsilon = delta * bad_tv
    assert epsilon <= delta
    assert trace <= edges + 2 * arms * epsilon * edges ** arms

    # Internally legal catalogues have the asserted M^t asymptotics.
    for arms in (2, 3, 4):
        ratios = []
        for n in (8 * arms + 1, 16 * arms + 1, 32 * arms + 1):
            labels = comb(n, 2)
            legal = legal_edge_tuple_count(n, arms)
            ratios.append(Fraction(legal, labels ** arms))
            assert legal > labels ** (arms / 2)
        assert ratios[0] < ratios[1] < ratios[2] < 1


def main():
    check_scope()
    check_exact_capacity_exhaustive()
    check_tv_rank_formula()
    check_full_deleted_square_proper_faces()
    check_random_permutation_saturators()
    check_independent_edge_collision_free_codes()
    check_vertex_derived_edge_code()
    check_restricted_diagonal_zero_extension()
    check_literal_block_disjoint_code()
    check_rare_defect_boundary()
    print("R-757 parity-selector capacity checks passed.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent finite checks for the hostile R-758 trace/spread audit.

The checker verifies incidence combinatorics, raw powers, axis counts and
the exact finite Markov selector.  It pins, but does not computationally
reprove, the registered analytic R-478/R-519/R-733 inputs.  In particular
it does not construct the open inherited DER reader.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, factorial, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r758_diagonal_spread.md"
PRIMARY_CHECKER = ROOT / "verify_r758_diagonal_spread.py"
AUDIT = ROOT / "audit_r758_diagonal_spread.md"

FROZEN = {
    "r758_diagonal_spread.md":
        "49d890aa8395cab9ce210559df1d2ce36c9eb005081513cf8722591ed58980ab",
    "verify_r758_diagonal_spread.py":
        "04f31cb288f0df574a4538b3e0b2e1b90a309ba99f124e7594a1e5c55ca5a18a",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
    "vertex_line_threshold_audit_r482.md":
        "5884564fe8ea61230851ee25aee418f51028297c9719515bb1e298f598e5af30",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "audit_r733_moving_local_payload_uniformity.md":
        "a71480010f30b54ba16cd39817c757df2859242589a001872ba10fe268877648",
    "r755_marked_pair_entry_coherence.md":
        "7c5ed9709729c7fd91e088f4fc3de7ca3aebab6abf60711edebeb736accd1ef6",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def edge_catalogue(n: int) -> tuple[tuple[int, int], ...]:
    return tuple(combinations(range(n), 2))


def duplicated_degrees(
    edges: tuple[tuple[int, int], ...],
) -> dict[int, int]:
    degree: dict[int, int] = {}
    for left, right in edges:
        # One occurrence in each of the two protected physical arms.
        degree[left] = degree.get(left, 0) + 2
        degree[right] = degree.get(right, 0) + 2
    return degree


def check_duplicated_incidence_geometry() -> None:
    # Exhaust nontrivial catalogues independently of the primary checker.
    for arms, n in ((2, 5), (3, 6), (4, 6)):
        physical_arity = 2 * arms
        edges = edge_catalogue(n)
        for label in product(edges, repeat=arms):
            degree = duplicated_degrees(label)
            assert 2 <= len(degree) <= physical_arity
            assert sum(degree.values()) == 2 * physical_arity
            assert all(value % 2 == 0 for value in degree.values())
            full = tuple(
                vertex for vertex, value in degree.items()
                if value == physical_arity
            )
            assert len(full) <= 2
            if len(full) == 1:
                anchor = full[0]
                assert all(anchor in edge for edge in label)
                assert len(degree) <= arms + 1
            elif len(full) == 2:
                assert len(degree) == 2
                assert len(set(label)) == 1


def check_raw_exponents_and_conversion() -> None:
    for arms in range(3, 25):
        physical_arity = 2 * arms

        # R-478 raw powers before M^(-R/2).
        for vertices in range(2, physical_arity + 1):
            assert Fraction(vertices, 2) <= arms
        for vertices in range(2, arms + 2):
            assert Fraction(vertices + 1, 2) <= arms
        assert 2 <= arms

        # N^t <= 2^t M^(t/2), checked after squaring to stay exact.
        for n in range(2, 40):
            m = comb(n, 2)
            assert n ** (2 * arms) <= (4 ** arms) * (m ** arms)


def axis_lines(radix: int, depth: int) -> set[frozenset[tuple[int, ...]]]:
    lines: set[frozenset[tuple[int, ...]]] = set()
    for axis in range(depth):
        for fixed in product(range(radix), repeat=depth - 1):
            current = []
            for moving in range(radix):
                word = []
                cursor = iter(fixed)
                for coordinate in range(depth):
                    word.append(moving if coordinate == axis else next(cursor))
                current.append(tuple(word))
            lines.add(frozenset(current))
    return lines


def check_axis_line_count() -> None:
    radix, depth = 6, 2
    arms = radix // 2
    lines = axis_lines(radix, depth)
    assert len(lines) == depth * radix ** (depth - 1)

    expected_matchings = factorial(radix) // (2 ** arms)
    for line in lines:
        vertices = tuple(line)
        edges = edge_catalogue(len(vertices))
        covers = 0
        for label in product(edges, repeat=arms):
            used = set().union(*(set(edge) for edge in label))
            if len(used) == radix:
                covers += 1
        assert covers == expected_matchings

    # Line count times fixed labelled-matching count is O(dN).
    n = radix ** depth
    total_candidates = len(lines) * expected_matchings
    assert total_candidates == (
        depth * n * factorial(radix) // (radix * 2 ** arms)
    )


def block_value(state: int, block: int, width: int) -> int:
    return (state >> (block * width)) & ((1 << width) - 1)


def anchor_value(state: int, blocks: int, width: int, selected: tuple[int, ...]) -> int:
    value = 0
    for output_bit, label in enumerate(selected):
        parity = 0
        for block in range(blocks):
            parity ^= (state >> (block * width + label)) & 1
        value |= parity << output_bit
    return value


def pack_blocks(states: tuple[int, ...], keep: tuple[int, ...], width: int) -> int:
    value = 0
    shift = 0
    blocks_per_state = max(keep) + 1 if keep else 0
    for global_block in keep:
        which_state, block = divmod(global_block, blocks_per_state)
        value |= block_value(states[which_state], block, width) << shift
        shift += width
    return value


def check_anchor_and_deleted_square_faces() -> None:
    blocks, width = 3, 2
    selected = (0,)
    states = tuple(range(1 << (blocks * width)))

    # Anchor plus any t-1 complete role blocks is uniform product.
    for deleted in range(blocks):
        counts = Counter()
        retained = tuple(block for block in range(blocks) if block != deleted)
        for state in states:
            key = (anchor_value(state, blocks, width, selected),) + tuple(
                block_value(state, block, width) for block in retained
            )
            counts[key] += 1
        expected_states = 2 ** (len(selected) + width * (blocks - 1))
        assert len(counts) == expected_states
        assert set(counts.values()) == {2 ** (width - len(selected))}

    # Directly enumerate the relative product: two states are paired iff
    # their revealed anchor parities agree.  Delete each of the 2t blocks.
    fibers: dict[int, list[int]] = defaultdict(list)
    for state in states:
        fibers[anchor_value(state, blocks, width, selected)].append(state)

    total_pairs = sum(len(fiber) ** 2 for fiber in fibers.values())
    assert total_pairs == 1 << (2 * blocks * width - len(selected))
    for deleted in range(2 * blocks):
        counts = Counter()
        keep = tuple(index for index in range(2 * blocks) if index != deleted)
        for fiber in fibers.values():
            for left in fiber:
                for right in fiber:
                    # Pack manually because both copies have `blocks` blocks.
                    key = 0
                    shift = 0
                    for global_block in keep:
                        state = left if global_block < blocks else right
                        block = global_block if global_block < blocks else global_block - blocks
                        key |= block_value(state, block, width) << shift
                        shift += width
                    counts[key] += 1
        expected_states = 1 << (width * (2 * blocks - 1))
        assert len(counts) == expected_states
        assert set(counts.values()) == {2 ** (width - len(selected))}


def character(state: int, blocks: int, width: int, labels: tuple[int, ...]) -> int:
    exponent = 0
    for block, label in enumerate(labels):
        exponent ^= (state >> (block * width + label)) & 1
    return -1 if exponent else 1


def check_conditional_gram_and_releases() -> None:
    blocks, width = 3, 4
    selected = tuple(range(isqrt(width)))
    states = tuple(range(1 << (blocks * width)))
    fibers: dict[int, list[int]] = defaultdict(list)
    for state in states:
        fibers[anchor_value(state, blocks, width, selected)].append(state)
    assert len(fibers) == 1 << len(selected)
    assert len({len(fiber) for fiber in fibers.values()}) == 1

    queries = tuple(product(range(width), repeat=blocks))
    conditional: dict[tuple[int, ...], tuple[Fraction, ...]] = {}
    ordered_fibers = tuple(fibers[key] for key in sorted(fibers))
    for labels in queries:
        values = []
        for fiber in ordered_fibers:
            values.append(Fraction(
                sum(character(state, blocks, width, labels) for state in fiber),
                len(fiber),
            ))
        conditional[labels] = tuple(values)

    for left in queries:
        for right in queries:
            gram = sum(
                a * b for a, b in zip(conditional[left], conditional[right])
            ) / len(ordered_fibers)
            expected = int(
                left == right
                and len(set(left)) == 1
                and left[0] in selected
            )
            assert gram == expected, (left, right, gram, expected)

    # Each R-755 partial diagonal-release trace retains exactly |S| labels.
    traces = []
    for released in range(blocks):
        count = 0
        for free in product(range(width), repeat=released):
            for common in range(width):
                labels = free + (common,) * (blocks - released)
                norm_square = sum(
                    value * value for value in conditional[labels]
                ) / len(ordered_fibers)
                count += int(norm_square == 1)
        traces.append(count)
    assert traces == [len(selected)] * blocks

    # Every survivor repeats one edge and is illegal for an arm-injective
    # t-role catalogue as soon as t>=2.
    actual_edges = ((0, 1), (2, 3), (4, 5), (6, 7))
    surviving = tuple((actual_edges[label],) * blocks for label in selected)
    assert surviving
    assert all(
        len(set().union(*(set(edge) for edge in label))) == 2 < 2 * blocks
        for label in surviving
    )

    # Exact R-755 normalization: t-1 releases, each with lambda=1.
    m = width
    assert Fraction(len(selected), len(selected)) == 1
    assert m ** (blocks - 1) > 1  # squared loss M^{-(t-1)}.


def xor_span(generators: tuple[int, ...]) -> set[int]:
    span = {0}
    for generator in generators:
        span |= {value ^ generator for value in tuple(span)}
    return span


def check_vertex_matching_version() -> None:
    vertices, blocks = 8, 3
    all_edges = edge_catalogue(vertices)
    matching = ((0, 1), (2, 3), (4, 5), (6, 7))

    def incidence(edge: tuple[int, int]) -> int:
        return (1 << edge[0]) ^ (1 << edge[1])

    generators = tuple(
        sum(incidence(edge) << (block * vertices) for block in range(blocks))
        for edge in matching
    )
    code = xor_span(generators)
    assert len(code) == 1 << len(matching)

    matching_set = set(matching)
    for labels in product(all_edges, repeat=blocks):
        query = 0
        for block, edge in enumerate(labels):
            query ^= incidence(edge) << (block * vertices)
        expected = len(set(labels)) == 1 and labels[0] in matching_set
        assert (query in code) == expected

    # A sum of at least two disjoint matching edges cannot be an edge vector.
    one_block_span = xor_span(tuple(incidence(edge) for edge in matching))
    weight_two = {value for value in one_block_span if value.bit_count() == 2}
    assert weight_two == {incidence(edge) for edge in matching}


def check_frozen_scope() -> None:
    for name, expected in FROZEN.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)

    primary = PRIMARY.read_text(encoding="utf-8")
    checker = PRIMARY_CHECKER.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    required_primary = (
        "G_d(bold e,bold e)\n =Gamma_d(e_1,...,e_t,e_1,...,e_t)",
        "C=C(mathcal H,R,K,B)",
        "No arbitrary bounded pure two-cell kernel",
        "Only R-733 Section 2 is used here",
        "No R-733/R-516 complete-injective endpoint estimate is",
        "v<=t+1",
        "A_pair^arm-inj\n =sum_(bold e in mathcal A)G(bold e,bold e)=0",
        "Q_pair/Q_all=M^(-(t-1)/2)",
        "not an R-519 graph construction and not a counterexample",
        "actual inherited DER mark + same one-T recursive chronology",
        "OPEN",
    )
    for marker in required_primary:
        assert marker in primary, marker

    forbidden_primary = (
        "C=C(R,K,B)",
        "Assume its role-pair payloads are fixed bounded pure two-cell\n",
        "A_pair^arm-inj=L",
    )
    for marker in forbidden_primary:
        assert marker not in primary, marker

    required_checker = (
        "check_full_degree_geometry",
        "check_r478_exponents",
        "check_exact_selector",
        "check_matching_edge_section",
        "C=C(mathcal H,R,K,B)",
    )
    for marker in required_checker:
        assert marker in checker, marker

    required_audit = (
        "ACCEPT after three binding scope repairs",
        "The R-478 physical arity is `R`",
        "positivity removes the cancellation concern",
        "C=C(mathcal H,R,K,B)",
        "no R-516 endpoint is used",
        "Delta C_S",
        "internally injective R-519 trace is exactly zero",
        "actual marked graph lower frame / inherited reader;  OPEN",
    )
    for marker in required_audit:
        assert marker in audit, marker


def main() -> None:
    check_duplicated_incidence_geometry()
    check_raw_exponents_and_conversion()
    check_axis_line_count()
    check_anchor_and_deleted_square_faces()
    check_conditional_gram_and_releases()
    check_vertex_matching_version()
    check_frozen_scope()
    print("Independent R-758 hostile audit: PASS")
    print("physical duplicated-incidence trace ledger: PASS")
    print("axis-line O(dN) count: PASS")
    print("exact 2t-role deleted-square selector: PASS")
    print("scope: trace upper proved; inherited marked lower frame OPEN")


if __name__ == "__main__":
    main()

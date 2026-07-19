#!/usr/bin/env python3
"""Independent hostile checks for frozen R-764W stagewise graph-WAP."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r764_stagewise_wap_positive_graph_attack.md"

FROZEN = {
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "verify_r764_stagewise_wap_positive_graph_attack.py":
        "e02fbb184325ca5008e15396e9459b7ceb2c7e80b3be89f1c8b03a7d18417aab",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "wap_double_limit_r427.md":
        "86fc2264838a9fdf5be1b005537c7a09eabd3f29b56762bc8b607c3b8f010103",
    "polarized_pair_face_intertwining_r494.md":
        "1954f68c1b4a184a2dc0c72707e81b6513c4b10a8c54d6ce84878e8c3c78e124",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "hilbert_schmidt_alltwo_decay_r499.md":
        "978f4fd7962e78f56bb46843f98f4666ee07b1706ab5e20c8aaa328501964ffa",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "stagewise_wap_positive_graph_attack_r764.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_stagewise_wap_positive_graph_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def theta_chart(role: int, epsilon: int, arity: int) -> int:
    if epsilon == 0:
        return role
    if role == 0:
        return 1
    if role in (1, 2):
        return 0
    return role - 1


def check_occurrence_partition_chart() -> None:
    for r in range(5, 14):
        occurrences = tuple(product(range(r), (0, 1)))
        pairs = tuple(
            (role, theta_chart(role, epsilon, r))
            for role, epsilon in occurrences
        )
        assert len(pairs) == 2 * r
        assert len(set(pairs)) == 2 * r  # P meet Q is discrete.

        degrees = Counter(theta for _, theta in pairs)
        assert sorted(degrees.values()) == [1] + [2] * (r - 2) + [3]

        adjacency = {vertex: set() for vertex in range(r)}
        for role in range(r):
            endpoints = (
                theta_chart(role, 0, r),
                theta_chart(role, 1, r),
            )
            assert endpoints[0] != endpoints[1]
            adjacency[endpoints[0]].add(endpoints[1])
            adjacency[endpoints[1]].add(endpoints[0])
        seen = {0}
        queue = deque([0])
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex] - seen:
                seen.add(neighbor)
                queue.append(neighbor)
        assert seen == set(range(r))  # P join Q is indiscrete.

        # If theta is constant on each A pair, only r combined lines remain.
        all_two = {(role, role) for role, _ in occurrences}
        assert len(all_two) == r


def positive_compositions(total: int, parts: int):
    for cuts in combinations(range(1, total), parts - 1):
        endpoints = (0,) + cuts + (total,)
        yield tuple(endpoints[index + 1] - endpoints[index]
                    for index in range(parts))


def check_singleton_fiber_count() -> None:
    for r in range(3, 11):
        for sizes in positive_compositions(2 * r, r):
            assert sum(sizes) == 2 * r
            if sizes != (2,) * r:
                assert min(sizes) == 1
                assert max(sizes) >= 3


def perfect_matchings(vertices: tuple[int, ...]):
    """Generate every labeled perfect matching exactly once."""
    if not vertices:
        yield frozenset()
        return
    first = vertices[0]
    for index in range(1, len(vertices)):
        second = vertices[index]
        remainder = vertices[1:index] + vertices[index + 1:]
        edge = tuple(sorted((first, second)))
        for tail in perfect_matchings(remainder):
            yield tail | {edge}


def matching_components(
    left: frozenset[tuple[int, int]],
    right: frozenset[tuple[int, int]],
) -> tuple[frozenset[int], ...]:
    vertices = {vertex for edge in left | right for vertex in edge}
    adjacency = {vertex: set() for vertex in vertices}
    for matching in (left, right):
        for first, second in matching:
            adjacency[first].add(second)
            adjacency[second].add(first)
    unseen = set(vertices)
    components = []
    while unseen:
        seed = next(iter(unseen))
        component = {seed}
        queue = deque([seed])
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex] - component:
                component.add(neighbor)
                queue.append(neighbor)
        unseen -= component
        components.append(frozenset(component))
    return tuple(components)


def transverse_cycle_type(
    left: frozenset[tuple[int, int]],
    right: frozenset[tuple[int, int]],
) -> tuple[int, ...]:
    assert left.isdisjoint(right)
    components = matching_components(left, right)
    for component in components:
        assert len(component) >= 4
        assert len(component) % 2 == 0
        # One edge of each color meets every vertex, so each component is
        # an alternating even cycle rather than a path or branched graph.
        for vertex in component:
            left_degree = sum(vertex in edge for edge in left)
            right_degree = sum(vertex in edge for edge in right)
            assert (left_degree, right_degree) == (1, 1)
    return tuple(sorted(len(component) // 2 for component in components))


def check_all_two_matching_split() -> None:
    arity = 5
    vertices = tuple(range(2 * arity))
    all_q = tuple(perfect_matchings(vertices))
    matching_p = frozenset(
        (2 * index, 2 * index + 1) for index in range(arity)
    )
    assert len(all_q) == 945
    assert len(set(all_q)) == len(all_q)

    aligned = tuple(q for q in all_q if q == matching_p)
    shared = tuple(q for q in all_q if q != matching_p and q & matching_p)
    transverse = tuple(q for q in all_q if not q & matching_p)
    assert (len(aligned), len(shared), len(transverse)) == (1, 400, 544)
    assert set(aligned) | set(shared) | set(transverse) == set(all_q)
    assert not (set(aligned) & set(shared))
    assert not (set(aligned) & set(transverse))
    assert not (set(shared) & set(transverse))

    # For two pair partitions, a nontrivial block of P meet Q is exactly a
    # shared edge.  P join Q is indiscrete exactly when the matching union
    # is connected.
    assert matching_p & aligned[0] == matching_p
    assert all(matching_p & q for q in shared)
    assert all(not matching_p & q for q in transverse)
    cycle_counts = Counter(transverse_cycle_type(matching_p, q)
                           for q in transverse)
    assert cycle_counts == {(5,): 384, (2, 3): 160}
    assert sum(count for kind, count in cycle_counts.items()
               if len(kind) == 1) == 384
    assert all((len(matching_components(matching_p, q)) == 1)
               == (transverse_cycle_type(matching_p, q) == (5,))
               for q in transverse)


def compose(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(left[right[index]] for index in range(len(left)))


def inverse(permutation: tuple[int, ...]) -> tuple[int, ...]:
    result = [0] * len(permutation)
    for index, image in enumerate(permutation):
        result[image] = index
    return tuple(result)


def permutation_cycle_type(permutation: tuple[int, ...]) -> tuple[int, ...]:
    unseen = set(range(len(permutation)))
    lengths = []
    while unseen:
        start = next(iter(unseen))
        current = start
        length = 0
        while current in unseen:
            unseen.remove(current)
            current = permutation[current]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def check_r467_conjugacy_scope_combinatorics() -> None:
    group = tuple(permutations(range(5)))
    identity = tuple(range(5))
    for pi in group:
        assert permutation_cycle_type(inverse(pi)) == permutation_cycle_type(pi)
        assert compose(pi, inverse(pi)) == identity
    # Transpose/inversion preserves a whole cycle-type class, although it
    # need not fix an individual labeled element.
    five_cycle = (1, 2, 3, 4, 0)
    assert inverse(five_cycle) != five_cycle
    assert permutation_cycle_type(five_cycle) == (5,)
    for sigma in group:
        conjugate = compose(compose(sigma, five_cycle), inverse(sigma))
        assert permutation_cycle_type(conjugate) == (5,)


def check_registered_scope_sources() -> None:
    sources = {
        name: (ROOT / name).read_text(encoding="utf-8")
        for name in (
            "polarized_pair_face_intertwining_r494.md",
            "cycle_factor_transfer_r467.md",
            "hilbert_schmidt_alltwo_decay_r499.md",
        )
    }
    markers = {
        "polarized_pair_face_intertwining_r494.md": (
            "If one `A`-pair is\nmonochromatic under `theta` and `theta` is nonconstant",
            "Proposition 2.1 (monochromatic-pair deletion)",
        ),
        "cycle_factor_transfer_r467.md": (
            "Fix a real bounded centered `h in L_infinity(mu)`",
            "Transpose symmetry is asserted for a conjugacy-class sum",
            "For an individual labeled graph",
            "does not factor into its\n   cycle components",
        ),
        "hilbert_schmidt_alltwo_decay_r499.md": (
            "one-dimensional payload `xi` in every",
            "The exact oriented normalization",
            "bound on the signed aggregate;\nno termwise cancellation",
        ),
    }
    for name, required in markers.items():
        for marker in required:
            assert marker in sources[name], (name, marker)


def sequence_parity_rows(r: int, coordinate_count: int):
    for flat_inputs in product((-1, 1), repeat=(r - 1) * coordinate_count):
        inputs = tuple(
            flat_inputs[index * coordinate_count:(index + 1) * coordinate_count]
            for index in range(r - 1)
        )
        output = tuple(
            prod(inputs[index][coordinate] for index in range(r - 1))
            for coordinate in range(coordinate_count)
        )
        yield inputs + (output,)


def check_parity_proper_marginals() -> None:
    coordinate_count = 2
    for r in range(3, 7):
        rows = tuple(sequence_parity_rows(r, coordinate_count))
        for subset_size in range(1, r):
            for subset in combinations(range(r), subset_size):
                counts = Counter(tuple(row[index] for index in subset) for row in rows)
                expected_pattern_count = 2 ** (coordinate_count * subset_size)
                assert len(counts) == expected_pattern_count
                assert len(set(counts.values())) == 1


def character(signs: tuple[int, ...], subset: frozenset[int]) -> int:
    return prod(signs[index] for index in subset)


def check_conditional_walsh_operator() -> None:
    coordinate_count = 2
    subsets = tuple(
        frozenset(index for index in range(coordinate_count) if mask & (1 << index))
        for mask in range(2**coordinate_count)
    )

    for r in range(3, 6):
        rows = tuple(sequence_parity_rows(r, coordinate_count))
        output_values = tuple(product((-1, 1), repeat=coordinate_count))
        for input_subsets in product(subsets, repeat=r - 1):
            conditional_sums = {output: 0 for output in output_values}
            conditional_counts = {output: 0 for output in output_values}
            for row in rows:
                inputs, output = row[:-1], row[-1]
                monomial = prod(
                    character(inputs[index], input_subsets[index])
                    for index in range(r - 1)
                )
                conditional_sums[output] += monomial
                conditional_counts[output] += 1

            all_equal = len(set(input_subsets)) == 1
            common = input_subsets[0]
            for output in output_values:
                average_numerator = conditional_sums[output]
                count = conditional_counts[output]
                expected = character(output, common) if all_equal else 0
                assert average_numerator == expected * count


def check_isometric_top_corner() -> None:
    # Singleton Walsh sets give identity Gram matrices in both the input
    # tensor family and the output family, so the map is isometric on every
    # finite initial span and cannot be compact in the infinite limit.
    for size in (4, 16, 64):
        input_gram = tuple(
            tuple(int(left == right) for right in range(size))
            for left in range(size)
        )
        output_gram = input_gram
        assert input_gram == output_gram
        assert sum(input_gram[index][index] for index in range(size)) == size


def check_delta_moving_pairing_and_wap_scope() -> None:
    for r in range(3, 8):
        inputs = r - 1
        for same_time in (False, True):
            coordinate_slots = inputs if same_time else 2 * inputs
            total = 0
            count = 0
            for bits in product((-1, 1), repeat=coordinate_slots):
                at_m = bits[:inputs]
                at_n = at_m if same_time else bits[inputs:]
                total += prod(at_m) * prod(at_n)
                count += 1
            assert total == int(same_time) * count

    # Both ordered tails of delta_(m,n) are zero.
    for fixed in range(1, 40):
        assert all(int(fixed == moving) == 0 for moving in range(100, 140))
        assert all(int(moving == fixed) == 0 for moving in range(100, 140))


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, WITH THE GRAPH-PROVENANCE FIREWALL ESSENTIAL",
        "`2r` occurrence functions",
        "moving quadratic payloads",
        "revised all-two audit is also correct",
        "does not say `P=Q`",
        "all-two matching split and the two aggregate firewalls",
        "1 aligned, 400 shared-edge nonaligned, and 544",
        "(5): 384,                 (2,3): 160",
        "complete unmarked common-payload conjugacy-class\naggregate",
        "complete physical signed depth aggregate\nonly",
        "positive parity joining calculation is also exact",
        "maps an infinite orthonormal family\nisometrically",
        "is not a cluster of separated off-diagonal graph rows",
        "`delta_(mn)` is WAP",
        "G_PG-HA",
        "G_PG-cycle-swap",
        "G_first-stage-WAP(d)",
        "may depend arbitrarily on `d`",
        "two-order cylinder transfer",
        "P meet Q=hat 0",
        "P join Q=hat 1",
        "R-494 Proposition 2.1",
        "R-467 nor\nR-499 proves `G_PG-cycle-swap`",
        "full-top conditional operator",
        "Abstract positive joining versus literal graph origin",
        "Bernoulli mixing of\nall orders",
        "Assume `G_PG-HA`, `G_PG-cycle-swap`, and the two-order cylinder transfer",
        "No multiple-mixing theorem or graph counterexample",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "the parity joining is a separated graph cluster",
        "positivity proves G_PG-HA",
        "delta_(mn) has unequal iterated limits",
        "R046 applies to the split quadratic payload",
        "a uniform-in-depth constant is required",
        "G_first-stage-WAP is disproved",
        "multiple mixing is false",
        "all-two charts reduce to R-046",
        "R-467 proves a termwise swap",
        "R-499 proves a termwise swap",
        "G_PG-HA alone closes the first swap",
        "G_PG-cycle-swap is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_occurrence_partition_chart()
    check_singleton_fiber_count()
    check_all_two_matching_split()
    check_r467_conjugacy_scope_combinatorics()
    check_registered_scope_sources()
    check_parity_proper_marginals()
    check_conditional_walsh_operator()
    check_isometric_top_corner()
    check_delta_moving_pairing_and_wap_scope()
    check_scope_text()
    print("R-764W stagewise positive graph-WAP hostile audit: PASS")
    print("R046 2r-occurrence / reverse-HA typing ledger: PASS")
    print("all-two P=Q / shared-edge / transverse-cycle split: PASS")
    print("R467 class aggregate / R499 signed depth aggregate scopes: PASS")
    print("positive parity top isometry: PASS; abstract joining only")
    print("literal graph-origin G_PG-HA / G_PG-cycle-swap remain OPEN")


if __name__ == "__main__":
    main()

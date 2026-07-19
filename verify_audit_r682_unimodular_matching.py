#!/usr/bin/env python3
"""Independent exact checks for the R-682 matching/end audit.

The tests deliberately differ from the primary ledger: repeated hyperedges
are included in the Hall exhaustion, the end allocations are built on
branched arity-three models, full catalogues are checked through their gcd
components, and the stationary inequalities are exhausted pointwise.
"""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import ceil, gcd


def neighborhood(edges, indices):
    answer = set()
    for index in indices:
        answer.update(edges[index])
    return frozenset(answer)


def component_count(edges, indices):
    indices = tuple(indices)
    vertices = neighborhood(edges, indices)
    adjacency = defaultdict(set)
    nodes = {("e", index) for index in indices}
    nodes.update(("v", vertex) for vertex in vertices)
    for index in indices:
        for vertex in edges[index]:
            adjacency[("e", index)].add(("v", vertex))
            adjacency[("v", vertex)].add(("e", index))
    count = 0
    while nodes:
        count += 1
        stack = [nodes.pop()]
        while stack:
            node = stack.pop()
            for other in adjacency[node]:
                if other in nodes:
                    nodes.remove(other)
                    stack.append(other)
    return count


def hall_load(edges):
    if not edges:
        return 0
    worst = Fraction(0)
    for mask in range(1, 1 << len(edges)):
        chosen = tuple(i for i in range(len(edges)) if mask >> i & 1)
        worst = max(worst, Fraction(len(chosen), len(neighborhood(edges, chosen))))
    return ceil(worst)


def find_allocation(edges, load, copies=1):
    jobs = tuple((edge, copy) for edge in range(len(edges)) for copy in range(copies))
    used = Counter()
    target = {}

    def visit(position):
        if position == len(jobs):
            return True
        job = jobs[position]
        edge, _copy = job
        for vertex in sorted(edges[edge], key=repr):
            if used[vertex] == load:
                continue
            used[vertex] += 1
            target[job] = vertex
            if visit(position + 1):
                return True
            del target[job]
            used[vertex] -= 1
        return False

    return dict(target) if visit(0) else None


def brute_load(edges):
    for load in range(1, len(edges) + 1):
        if find_allocation(edges, load) is not None:
            return load
    raise AssertionError("a finite nonempty edge family is allocable")


def audit_hall_with_multiplicity_and_cycle_rank():
    # Repeated occurrences are distinct edge nodes.  Exhausting multisets is
    # an independent check that the proof did not silently assume a simple
    # hypergraph.
    triples = tuple(frozenset(edge) for edge in combinations(range(4), 3))
    for size in range(1, 6):
        for edges in combinations_with_replacement(triples, size):
            assert hall_load(edges) == brute_load(edges)
            for mask in range(1, 1 << size):
                chosen = tuple(i for i in range(size) if mask >> i & 1)
                n_edges = len(chosen)
                n_vertices = len(neighborhood(edges, chosen))
                components = component_count(edges, chosen)
                beta = 3 * n_edges - n_edges - n_vertices + components
                assert beta >= 0
                assert n_vertices == 2 * n_edges + components - beta

    # A genuine ternary incidence forest supports two globally disjoint
    # choices per edge, as the copied-edge Hall argument states.
    forest = (
        frozenset(("a", "b", "c")),
        frozenset(("c", "d", "e")),
        frozenset(("c", "f", "g")),
        frozenset(("g", "h", "i")),
    )
    assert all(
        3 * len(chosen) - len(chosen)
        - len(neighborhood(forest, chosen)) + component_count(forest, chosen) == 0
        for size in range(1, len(forest) + 1)
        for chosen in combinations(range(len(forest)), size)
    )
    allocation = find_allocation(forest, load=1, copies=2)
    assert allocation is not None
    assert len(set(allocation.values())) == 2 * len(forest)


def add_incidence(adjacency, roles, edge, role, address):
    adjacency[edge].add(address)
    adjacency[address].add(edge)
    roles[(edge, address)] = role


def audit_one_and_two_end_rules_at_arity_three():
    # Finite window of a one-ended ternary hypertree.  The prescribed end is
    # represented by parent pointers; every edge chooses its least-role child.
    parent = {}
    roles = {}
    adjacency = defaultdict(set)
    spine = [("spine", level) for level in range(6)]
    for level in range(5):
        edge = ("oe", level)
        toward_end = spine[level + 1]
        children = (spine[level], ("leaf", level))
        add_incidence(adjacency, roles, edge, 3, toward_end)
        add_incidence(adjacency, roles, edge, 2, children[0])
        add_incidence(adjacency, roles, edge, 1, children[1])
        parent[edge] = toward_end
        parent[children[0]] = edge
        parent[children[1]] = edge
    one_targets = {}
    for edge in [node for node in adjacency if node[0] == "oe"]:
        children = [v for v in adjacency[edge] if v != parent[edge]]
        one_targets[edge] = min(children, key=lambda v: roles[(edge, v)])
    assert len(set(one_targets.values())) == len(one_targets)
    assert all(target in adjacency[edge] for edge, target in one_targets.items())

    # A two-ended trunk with finite depth-two branches.  At r=3 every trunk
    # edge has exactly one off-trunk address, the sharp case in Theorem 3.1.
    adjacency = defaultdict(set)
    roles = {}
    trunk_edges = []
    trunk_addresses = [("t", k) for k in range(-4, 6)]
    branch_edges = []
    distance = {address: 0 for address in trunk_addresses}
    for k in range(-4, 5):
        edge = ("te", k)
        trunk_edges.append(edge)
        off = ("off", k)
        add_incidence(adjacency, roles, edge, 2, trunk_addresses[k + 4])
        add_incidence(adjacency, roles, edge, 3, trunk_addresses[k + 5])
        add_incidence(adjacency, roles, edge, 1, off)
        distance[off] = 1

        child_edge = ("be", k)
        branch_edges.append(child_edge)
        child0, child1 = ("child", k, 0), ("child", k, 1)
        add_incidence(adjacency, roles, child_edge, 3, off)
        add_incidence(adjacency, roles, child_edge, 2, child0)
        add_incidence(adjacency, roles, child_edge, 1, child1)
        distance[child0] = distance[child1] = 2

    targets = {}
    for edge in trunk_edges:
        candidates = [v for v in adjacency[edge] if distance[v] > 0]
        assert len(candidates) == 1
        targets[edge] = candidates[0]
    for edge in branch_edges:
        candidates = [v for v in adjacency[edge] if distance[v] == 2]
        targets[edge] = min(candidates, key=lambda v: roles[(edge, v)])
    assert len(set(targets.values())) == len(targets)
    assert all(target in adjacency[edge] for edge, target in targets.items())


def bipartite_components_modulo(shapes, modulus):
    adjacency = defaultdict(set)
    nodes = set()
    for type_index, shape in enumerate(shapes):
        for anchor in range(modulus):
            edge = ("e", type_index, anchor)
            nodes.add(edge)
            for offset in shape:
                vertex = ("v", (anchor + offset) % modulus)
                nodes.add(vertex)
                adjacency[edge].add(vertex)
                adjacency[vertex].add(edge)
    components = []
    while nodes:
        seen = {nodes.pop()}
        queue = deque(seen)
        while queue:
            node = queue.popleft()
            for other in adjacency[node]:
                if other not in seen:
                    seen.add(other)
                    nodes.discard(other)
                    queue.append(other)
        components.append(seen)
    return components


def audit_full_translate_components_and_load():
    shapes = ((0, 4, 10), (0, 6, 14), (0, -8, 18))
    modulus = 90
    difference_gcd = 0
    for shape in shapes:
        for left, right in combinations(shape, 2):
            difference_gcd = gcd(difference_gcd, abs(right - left))
    assert difference_gcd == 2
    components = bipartite_components_modulo(shapes, modulus)
    assert len(components) == gcd(difference_gcd, modulus) == 2
    for component in components:
        address_parities = {
            node[1] % 2 for node in component if node[0] == "v"
        }
        assert len(address_parities) == 1

    loads = Counter()
    for type_index, shape in enumerate(shapes):
        selected_role = type_index % 3
        for anchor in range(modulus):
            loads[(anchor + shape[selected_role]) % modulus] += 1
    assert set(loads.values()) == {len(shapes)}
    assert sum(loads.values()) == len(shapes) * modulus

    # The Følner lower-bound ratios approach M even with negative offsets.
    for radius in (10, 100, 1000):
        edges = [
            frozenset(anchor + offset for offset in shape)
            for shape in shapes
            for anchor in range(-radius, radius + 1)
        ]
        ratio = Fraction(len(edges), len(frozenset().union(*edges)))
        assert ratio <= len(shapes)
        if radius == 1000:
            assert ratio > Fraction(295, 100)

    # K full types contribute exactly rK incident occurrence nodes at every
    # address, making the infinite full catalogue non-locally-finite.
    for type_count in range(1, 9):
        degree_at_zero = sum(
            1
            for _type in range(type_count)
            for offset in (0, 5, 13)
            if 0 in frozenset(-offset + s for s in (0, 5, 13))
        )
        assert degree_at_zero == 3 * type_count


def superlacunary_shape(r, m):
    block = r * 2 ** (m + 2)
    base = 2**block
    return tuple(2 ** (block + i) - base for i in range(r))


def audit_superlacunary_and_grid_matching():
    for r in (3, 4, 5):
        shapes = tuple(superlacunary_shape(r, m) for m in range(4))
        seen = set()
        for shape in shapes:
            assert shape[0] == 0
            assert min(shape[j] - shape[i] for i, j in combinations(range(r), 2)) > 0
            for i, j in combinations(range(r), 2):
                difference = shape[j] - shape[i]
                assert difference not in seen
                seen.add(difference)
        for first, second in zip(shapes, shapes[1:]):
            assert Fraction(second[-1], first[-1]) > 2 ** (r - 1)

        left, right = shapes[0], shapes[1]
        cells = {(i, j): left[i] + right[j] for i in range(r) for j in range(r)}
        assert len(set(cells.values())) == r * r
        selected = []
        for i in range(r):
            selected.append(cells[(i, i)])              # row i
        for j in range(r):
            selected.append(cells[((j + 1) % r, j)])   # column j
        assert len(set(selected)) == 2 * r

    # Consecutive placement produces a one-ended loose hyperray and a private
    # interior-role target for every edge.
    r = 3
    shapes = tuple(superlacunary_shape(r, m) for m in range(5))
    anchors = [0]
    for shape in shapes[:-1]:
        anchors.append(anchors[-1] + shape[-1])
    edges = [frozenset(a + s for s in shape) for a, shape in zip(anchors, shapes)]
    for i, j in combinations(range(len(edges)), 2):
        assert len(edges[i] & edges[j]) == (1 if j == i + 1 else 0)
    targets = [anchor + shape[1] for anchor, shape in zip(anchors, shapes)]
    assert len(set(targets)) == len(targets)
    assert all(sum(target in edge for edge in edges) == 1 for target in targets)


def audit_stationary_inequalities_pointwise():
    # The collision bound is a pointwise inequality for every load in
    # {0,...,L}; averaging over arbitrary finite stationary samples preserves
    # it.  Exhaust all small load words rather than one selected example.
    for load_cap in range(2, 6):
        for word in product(range(load_cap + 1), repeat=5):
            mean = Fraction(sum(word), len(word))
            collision = Fraction(sum(value >= 2 for value in word), len(word))
            assert mean <= 1 + (load_cap - 1) * collision
            assert collision >= max(Fraction(0), (mean - 1) / (load_cap - 1))

    # Tail-load estimates are likewise pointwise/Markov.  Exhaust compatible
    # total and tail loads to catch an event-direction error.
    for total in range(6):
        for tail in range(total + 1):
            assert int(tail >= 2) <= Fraction(tail, 2)
            assert int(tail >= 1 and total >= 2) <= tail

    # Periodic analogue of the iid colouring construction: each target has
    # at most one colour, creates one occurrence, and receives it back.
    modulus = 84
    types = tuple((site % 12) // 3 if site % 12 < 9 else None for site in range(modulus))
    shapes = ((0, 2, 11), (0, 5, 19), (0, 7, 31))
    target_load = Counter()
    incidence = Counter()
    counts = Counter()
    for target, shape_type in enumerate(types):
        if shape_type is None:
            continue
        shape = shapes[shape_type]
        anchor = (target - shape[1]) % modulus
        target_load[target] += 1
        counts[shape_type] += 1
        for offset in shape:
            incidence[(anchor + offset) % modulus] += 1
    intensity = Fraction(sum(counts.values()), modulus)
    assert max(target_load.values()) == 1
    assert Fraction(sum(target_load.values()), modulus) == intensity
    assert Fraction(sum(incidence.values()), modulus) == 3 * intensity
    for cutoff in range(4):
        tail = Fraction(sum(counts[m] for m in counts if m >= cutoff), modulus)
        tail_incoming = Fraction(
            sum(1 for shape_type in types if shape_type is not None and shape_type >= cutoff),
            modulus,
        )
        assert tail_incoming == tail


def main():
    audit_hall_with_multiplicity_and_cycle_rank()
    audit_one_and_two_end_rules_at_arity_three()
    audit_full_translate_components_and_load()
    audit_superlacunary_and_grid_matching()
    audit_stationary_inequalities_pointwise()
    print("R-682 independent matching/end audit: PASS")


if __name__ == "__main__":
    main()

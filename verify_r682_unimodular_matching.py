#!/usr/bin/env python3
"""Exact finite audit for R-682 unimodular matching/end structure.

Only the Python standard library is used.  The program checks the finite
Hall/cycle identities, explicit collision-free end models, stationary
intensity ledgers, Laurent-parity stresses, and the one-shape primitive
compiler used in ``unimodular_matching_r682.md``.  Infinite compactness,
unimodularity, and ordinary-limit assertions are proved in the report.
"""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import ceil


SIGNS = (-1, 1)


def xor_sets(sets):
    answer = set()
    for values in sets:
        answer.symmetric_difference_update(values)
    return frozenset(answer)


def neighbors(edges, selected):
    return frozenset().union(*(edges[index] for index in selected))


def incidence_components(edges, selected):
    """Number of components of the finite edge/address incidence graph."""
    selected = tuple(selected)
    vertices = neighbors(edges, selected)
    todo = {("e", index) for index in selected}
    todo.update(("v", vertex) for vertex in vertices)
    adjacency = defaultdict(set)
    for index in selected:
        for vertex in edges[index]:
            adjacency[("e", index)].add(("v", vertex))
            adjacency[("v", vertex)].add(("e", index))
    components = 0
    while todo:
        components += 1
        queue = [todo.pop()]
        while queue:
            node = queue.pop()
            for other in adjacency[node]:
                if other in todo:
                    todo.remove(other)
                    queue.append(other)
    return components


def hall_min_load(edges):
    """The finite capacitated-Hall value ceil(max_F |F|/|N(F)|)."""
    if not edges:
        return 0
    worst = Fraction(0)
    for mask in range(1, 1 << len(edges)):
        selected = tuple(i for i in range(len(edges)) if mask >> i & 1)
        worst = max(worst, Fraction(len(selected), len(neighbors(edges, selected))))
    return ceil(worst)


def allocation_with_load(edges, load, copies=1):
    """Return a finite incident allocation, or None, by exact backtracking."""
    jobs = [(index, copy) for index in range(len(edges)) for copy in range(copies)]
    jobs.sort(key=lambda job: len(edges[job[0]]))
    counts = Counter()
    chosen = {}

    def search(position):
        if position == len(jobs):
            return True
        job = jobs[position]
        for vertex in sorted(edges[job[0]]):
            if counts[vertex] >= load:
                continue
            counts[vertex] += 1
            chosen[job] = vertex
            if search(position + 1):
                return True
            del chosen[job]
            counts[vertex] -= 1
        return False

    return dict(chosen) if search(0) else None


def brute_min_load(edges):
    for load in range(1, len(edges) + 1):
        if allocation_with_load(edges, load) is not None:
            return load
    raise AssertionError("every nonempty finite edge has an incident vertex")


def check_capacitated_hall_and_cycle_rank():
    # Exhaust all 3-uniform hypergraphs on five vertices having at most five
    # edges.  This compares the Hall formula with an independent allocator.
    triples = tuple(frozenset(edge) for edge in combinations(range(5), 3))
    for size in range(1, 6):
        for chosen_edges in combinations(triples, size):
            assert hall_min_load(chosen_edges) == brute_min_load(chosen_edges)

    examples = (
        (
            frozenset((0, 1, 2)),
            frozenset((2, 3, 4)),
            frozenset((2, 5, 6)),
        ),
        tuple(frozenset(edge) for edge in combinations(range(4), 3)),
        (
            frozenset((0, 1, 2, 3)),
            frozenset((3, 4, 5, 6)),
            frozenset((6, 7, 8, 9)),
        ),
    )
    for edges in examples:
        r = len(edges[0])
        for mask in range(1, 1 << len(edges)):
            selected = tuple(i for i in range(len(edges)) if mask >> i & 1)
            edge_count = len(selected)
            vertex_count = len(neighbors(edges, selected))
            component_count = incidence_components(edges, selected)
            cycle_rank = r * edge_count - edge_count - vertex_count + component_count
            assert vertex_count == (r - 1) * edge_count + component_count - cycle_rank
            assert cycle_rank >= 0

    # In an incidence forest, r-1 copies of every hyperedge can be assigned
    # to globally distinct address vertices.  This is stronger than load one.
    forest = examples[0]
    matching = allocation_with_load(forest, load=1, copies=2)
    assert matching is not None
    assert len(set(matching.values())) == 2 * len(forest)


def translated_edges(shape, shifts):
    return tuple(frozenset(a + s for s in shape) for a in shifts)


def check_full_translate_capacity_and_two_ends():
    # Arity three is the sharp trunk case: two incidences run along the
    # trunk and exactly one off-trunk address remains selectable.
    shape = (0, 11, 20)
    D = shape[-1]

    # Consecutive diameter translates form a loose two-ended chain: only
    # adjacent edges meet, and then only at the endpoint.  The interior-role
    # allocation is injective and selects private vertices.
    shifts = tuple(k * D for k in range(-4, 5))
    chain = translated_edges(shape, shifts)
    for i, edge in enumerate(chain):
        for j, other in enumerate(chain):
            if i == j:
                continue
            expected = 1 if abs(i - j) == 1 else 0
            assert len(edge & other) == expected
    targets = tuple(shifts[i] + shape[1] for i in range(len(chain)))
    assert len(set(targets)) == len(chain)
    for target, edge in zip(targets, chain):
        assert target in edge
        assert sum(target in other for other in chain) == 1

    # On a finite cyclic quotient, M complete translate types have exact
    # capacity M.  Fixed roles attain it; cardinality forces the lower bound.
    modulus = 101
    shapes = ((0, 3, 11), (0, 7, 19), (0, 13, 31))
    loads = Counter()
    edge_count = 0
    for type_index, current in enumerate(shapes):
        role = type_index % len(current)
        for anchor in range(modulus):
            target = (anchor + current[role]) % modulus
            loads[target] += 1
            edge_count += 1
    assert edge_count == len(shapes) * modulus
    assert set(loads.values()) == {len(shapes)}
    assert Fraction(edge_count, modulus) == len(shapes)

    # For a single complete translate type, every address has r incidences
    # but fixed-role rooting is a bijection: there are no private vertices
    # and nevertheless no allocation collision.
    incidence = Counter()
    allocation = Counter()
    current = shapes[0]
    for anchor in range(modulus):
        for offset in current:
            incidence[(anchor + offset) % modulus] += 1
        allocation[(anchor + current[1]) % modulus] += 1
    assert set(incidence.values()) == {len(current)}
    assert set(allocation.values()) == {1}


def globally_sidon_shape(r, m):
    # Exponent blocks are disjoint, and their gaps grow without bound.
    base = r * (2 ** (m + 2))
    raw = tuple(2 ** (base + i) for i in range(r))
    return tuple(value - raw[0] for value in raw)


def check_superlacunary_sidon_hyperray():
    r = 4
    shapes = tuple(globally_sidon_shape(r, m) for m in range(4))
    seen_differences = {}
    for m, shape in enumerate(shapes):
        assert shape[0] == 0
        for i, j in combinations(range(r), 2):
            difference = shape[j] - shape[i]
            assert difference not in seen_differences
            seen_differences[difference] = (m, i, j)
    diameters = tuple(shape[-1] for shape in shapes)
    assert all(
        diameters[m + 1] // diameters[m] > 2 ** (r * (2 ** (m + 1)))
        for m in range(len(diameters) - 1)
    )

    # Place every successive shape after the preceding one.  The resulting
    # literal scalar hypergraph is a one-ended loose hyperray with a private
    # interior-role matching, despite global Sidon/superlacunary geometry.
    anchors = [0]
    for shape in shapes[:-1]:
        anchors.append(anchors[-1] + shape[-1])
    edges = tuple(
        frozenset(anchor + offset for offset in shape)
        for anchor, shape in zip(anchors, shapes)
    )
    for i, edge in enumerate(edges):
        for j, other in enumerate(edges):
            if i >= j:
                continue
            expected = 1 if j == i + 1 else 0
            assert len(edge & other) == expected
    targets = tuple(anchor + shape[1] for anchor, shape in zip(anchors, shapes))
    assert len(set(targets)) == len(targets)
    assert all(sum(target in edge for edge in edges) == 1 for target in targets)


def check_cross_shape_laurent_cycle_without_hall_pressure():
    # Global difference-Sidon makes all pair sums unique.  Commutativity
    # P_m P_n=P_n P_m still gives a 2r-edge XOR cycle whose incidence graph
    # is the subdivision of K_(r,r), but its Hall ratio is only 2/r.
    r = 3
    left_shape = globally_sidon_shape(r, 0)
    right_shape = globally_sidon_shape(r, 1)
    row_edges = translated_edges(left_shape, right_shape)
    column_edges = translated_edges(right_shape, left_shape)
    edges = row_edges + column_edges
    assert len(set(edges)) == 2 * r
    assert not xor_sets(edges)
    union = frozenset().union(*edges)
    assert len(union) == r * r
    assert incidence_components(edges, range(len(edges))) == 1
    cycle_rank = r * len(edges) - len(edges) - len(union) + 1
    assert cycle_rank == (r - 1) ** 2
    assert Fraction(len(edges), len(union)) == Fraction(2, r)
    assert hall_min_load(edges) == 1
    assert allocation_with_load(edges, 1) is not None

    # Same-shape finite translates have no nonempty XOR cycle (finite sample
    # of the Laurent-domain theorem).
    shape = globally_sidon_shape(r, 0)
    shifts = (-9, -2, 0, 5, 14)
    same_shape_edges = translated_edges(shape, shifts)
    for mask in range(1, 1 << len(same_shape_edges)):
        selected = [
            same_shape_edges[i]
            for i in range(len(same_shape_edges))
            if mask >> i & 1
        ]
        assert xor_sets(selected)


def gf2_multiply(left, right):
    return xor_sets({a + b} for a in left for b in right)


def gf2_remainder_monomial(exponent, modulus_support):
    degree = max(modulus_support)
    polynomial = {exponent}
    while polynomial and max(polynomial) >= degree:
        shift = max(polynomial) - degree
        polynomial.symmetric_difference_update({shift + value for value in modulus_support})
    return frozenset(polynomial)


def gf2_quotient(dividend, divisor):
    remainder = set(dividend)
    degree = max(divisor)
    quotient = set()
    while remainder and max(remainder) >= degree:
        shift = max(remainder) - degree
        quotient.symmetric_difference_update((shift,))
        remainder.symmetric_difference_update({shift + value for value in divisor})
    return frozenset(quotient), frozenset(remainder)


def check_binomial_certificate_is_not_hall_overload():
    shape = frozenset((0, 2, 5))
    seen = {}
    order = None
    for exponent in range(1, 2 ** max(shape) + 1):
        remainder = gf2_remainder_monomial(exponent, shape)
        if remainder == frozenset((0,)):
            order = exponent
            break
        assert remainder not in seen
        seen[remainder] = exponent
    assert order is not None
    quotient, remainder = gf2_quotient(frozenset((0, order)), shape)
    assert not remainder
    assert gf2_multiply(shape, quotient) == frozenset((0, order))

    certificate_edges = translated_edges(shape, sorted(quotient))
    assert xor_sets(certificate_edges) == frozenset((0, order))
    # Boundary weight two can coexist with a load-one allocation.  The Hall
    # union is not the mod-two boundary, and certificate growth does not
    # itself create matching pressure.
    assert hall_min_load(certificate_edges) == 1
    assert allocation_with_load(certificate_edges, 1) is not None


def character(assignment, subset):
    answer = 1
    for vertex in subset:
        answer *= assignment[vertex]
    return answer


def forest_parity_law(edges, rhos):
    vertices = tuple(sorted(frozenset().union(*edges)))
    law = {}
    for word in product(SIGNS, repeat=len(vertices)):
        assignment = dict(zip(vertices, word))
        mass = Fraction(1, 2 ** len(vertices))
        for edge, rho in zip(edges, rhos):
            mass *= 1 + rho * character(assignment, edge)
        law[word] = mass
    return vertices, law


def moment(vertices, law, subset):
    indices = tuple(vertices.index(vertex) for vertex in subset)
    return sum(
        mass * character(dict(enumerate(word)), indices)
        for word, mass in law.items()
    )


def check_hyperforest_pure_parity_stress():
    edges = (
        frozenset((0, 1, 2)),
        frozenset((2, 3, 4)),
        frozenset((2, 5, 6)),
        frozenset((6, 7, 8)),
    )
    rhos = (Fraction(1, 3), Fraction(-2, 5), Fraction(3, 7), Fraction(1, 2))
    vertices, law = forest_parity_law(edges, rhos)
    assert all(mass >= 0 for mass in law.values())
    assert sum(law.values(), Fraction(0)) == 1
    for size in range(1, 3):
        for subset in combinations(vertices, size):
            assert moment(vertices, law, subset) == 0
    for edge, rho in zip(edges, rhos):
        assert moment(vertices, law, edge) == rho

    # The same forest admits two disjoint address choices per edge.
    assert allocation_with_load(edges, load=1, copies=2) is not None


def check_stationary_intensity_and_tail_dilution():
    # A periodic iid-colour analogue on a torus: every coloured target v of
    # type m creates the occurrence (m, v-s_(m,role)).  Target colours are
    # disjoint, so the equivariant fixed-role allocation has load at most one.
    modulus = 60
    shapes = ((0, 2, 9), (0, 5, 17), (0, 7, 23), (0, 11, 29))
    residue_types = {
        0: 0,
        1: 0,
        2: 0,
        3: 0,
        4: 1,
        5: 1,
        6: 2,
        7: 3,
    }
    occurrences = []
    target_load = Counter()
    incidence_degree = Counter()
    type_counts = Counter()
    for target in range(modulus):
        residue = target % 10
        if residue not in residue_types:
            continue
        shape_type = residue_types[residue]
        shape = shapes[shape_type]
        role = 1
        anchor = (target - shape[role]) % modulus
        occurrences.append((shape_type, anchor, target))
        type_counts[shape_type] += 1
        target_load[target] += 1
        for offset in shape:
            incidence_degree[(anchor + offset) % modulus] += 1
    assert max(target_load.values()) == 1
    intensity = Fraction(len(occurrences), modulus)
    assert intensity == Fraction(4 + 2 + 1 + 1, 10)
    assert Fraction(sum(target_load.values()), modulus) == intensity
    assert Fraction(sum(incidence_degree.values()), modulus) == len(shapes[0]) * intensity

    for cutoff in range(len(shapes) + 1):
        tail_intensity = Fraction(
            sum(count for shape_type, count in type_counts.items() if shape_type >= cutoff),
            modulus,
        )
        tail_load = Counter()
        for shape_type, _anchor, target in occurrences:
            if shape_type >= cutoff:
                tail_load[target] += 1
        assert Fraction(sum(tail_load.values()), modulus) == tail_intensity
        assert Fraction(sum(value >= 1 for value in tail_load.values()), modulus) <= tail_intensity
        assert Fraction(sum(value >= 2 for value in tail_load.values()), modulus) <= tail_intensity / 2

    # Exact collision lower bound for an L-bounded allocation:
    # E load <= 1+(L-1)P(load>=2).  Constant load three is sharp.
    constant_load = (3,) * modulus
    mean_load = Fraction(sum(constant_load), modulus)
    collision_density = Fraction(sum(value >= 2 for value in constant_load), modulus)
    L = max(constant_load)
    assert mean_load == 1 + (L - 1) * collision_density


def sign_words(n):
    return tuple(product(SIGNS, repeat=n))


def prod_int(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def compiler_transition(state, appended, shape, rho):
    word = state + (appended,)
    parity = prod_int(word[index] for index in shape)
    return Fraction(1, 2) * (1 + rho * parity)


def check_primitive_per_shape_compiler_and_signed_sorting():
    shape = (0, 3, 8)
    D = shape[-1]
    rho = Fraction(2, 5)
    states = sign_words(D)
    transitions = {}
    for state in states:
        row_sum = Fraction(0)
        for appended in SIGNS:
            probability = compiler_transition(state, appended, shape, rho)
            assert probability > 0
            target = state[1:] + (appended,)
            transitions[(state, target)] = probability
            row_sum += probability
        assert row_sum == 1
    for target in states:
        column_sum = Fraction(0)
        for first in SIGNS:
            source = (first,) + target[:-1]
            column_sum += transitions[(source, target)]
        assert column_sum == 1
    for source in states:
        for target in states:
            current = source
            path_probability = Fraction(1)
            for appended in target:
                following = current[1:] + (appended,)
                path_probability *= transitions[(current, following)]
                current = following
            assert current == target
            assert path_probability > 0
    plus = (1,) * D
    assert transitions[(plus, plus)] > 0

    # Uniform D-block stationarity gives the exact pure-top selected law.
    selected = defaultdict(Fraction)
    for word in sign_words(D + 1):
        mass = Fraction(1, 2**D) * compiler_transition(word[:-1], word[-1], shape, rho)
        selected[tuple(word[index] for index in shape)] += mass
    for word in sign_words(len(shape)):
        expected = Fraction(1 + rho * prod_int(word), 2 ** len(shape))
        assert selected[word] == expected

    # A negative/interlaced role presentation changes only the role
    # permutation and common origin.  No positivity assumption enters.
    raw_times = (19, 11, 14)
    order = tuple(sorted(range(len(raw_times)), key=raw_times.__getitem__))
    sorted_times = tuple(raw_times[index] for index in order)
    normalized = tuple(value - sorted_times[0] for value in sorted_times)
    assert normalized == shape
    signed = tuple(value - 17 for value in raw_times)
    signed_sorted = tuple(sorted(signed))
    assert tuple(value - signed_sorted[0] for value in signed_sorted) == shape


def main():
    check_capacitated_hall_and_cycle_rank()
    check_full_translate_capacity_and_two_ends()
    check_superlacunary_sidon_hyperray()
    check_cross_shape_laurent_cycle_without_hall_pressure()
    check_binomial_certificate_is_not_hall_overload()
    check_hyperforest_pure_parity_stress()
    check_stationary_intensity_and_tail_dilution()
    check_primitive_per_shape_compiler_and_signed_sorting()
    print("R-682 unimodular matching/end checks: PASS")


if __name__ == "__main__":
    main()

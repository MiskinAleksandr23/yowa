#!/usr/bin/env python3
"""Exact finite checks for independent_mechanism_r667.md.

The script checks only finite parity, incidence, recurrence, and Bernoulli
compiler identities.  The ordinary same-one-T compactness argument is proved
in the report.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


SIGNS = (-1, 1)


def xor_sets(sets):
    answer = set()
    for values in sets:
        answer.symmetric_difference_update(values)
    return frozenset(answer)


def character(assignment, vertices):
    answer = 1
    for vertex in vertices:
        answer *= assignment[vertex]
    return answer


def soft_parity_law(edges, rhos):
    vertices = tuple(sorted(set().union(*edges)))
    law = {}
    for signs in product(SIGNS, repeat=len(vertices)):
        assignment = dict(zip(vertices, signs))
        weight = Fraction(1, 2 ** len(vertices))
        for edge, rho in zip(edges, rhos):
            weight *= 1 + rho * character(assignment, edge)
        law[signs] = weight
    return vertices, law


def moment(vertices, law, subset):
    indices = [vertices.index(vertex) for vertex in subset]
    return sum(
        mass * character(dict(enumerate(signs)), indices)
        for signs, mass in law.items()
    )


def marginal(vertices, law, subset):
    indices = tuple(vertices.index(vertex) for vertex in subset)
    answer = {}
    for signs, mass in law.items():
        key = tuple(signs[index] for index in indices)
        answer[key] = answer.get(key, Fraction()) + mass
    return answer


def check_edge_laws(edges, rhos):
    vertices, law = soft_parity_law(edges, rhos)
    assert all(mass >= 0 for mass in law.values())
    assert sum(law.values(), Fraction()) == 1
    for edge, rho in zip(edges, rhos):
        ordered = tuple(sorted(edge))
        actual = marginal(vertices, law, ordered)
        expected = {
            signs: Fraction(1 + rho * character(dict(enumerate(signs)), range(len(ordered))), 2 ** len(ordered))
            for signs in product(SIGNS, repeat=len(ordered))
        }
        assert actual == expected


def assert_k_wise_fair(vertices, law, degree):
    for size in range(1, degree + 1):
        for subset in combinations(vertices, size):
            assert moment(vertices, law, subset) == 0


def check_join_tree_compilers():
    # A rooted 3-uniform star: every pair of edges meets only at the root.
    star = (
        frozenset((0, 1, 2)),
        frozenset((0, 3, 4)),
        frozenset((0, 5, 6)),
    )
    star_rhos = (Fraction(1, 3), Fraction(-2, 5), Fraction(3, 7))
    check_edge_laws(star, star_rhos)
    vertices, law = soft_parity_law(star, star_rhos)
    assert_k_wise_fair(vertices, law, 2)

    # A loose 4-uniform chain, again with one-vertex separators.
    chain = (
        frozenset((0, 1, 2, 3)),
        frozenset((3, 4, 5, 6)),
        frozenset((6, 7, 8, 9)),
    )
    chain_rhos = (Fraction(-1, 4), Fraction(2, 5), Fraction(1, 2))
    check_edge_laws(chain, chain_rhos)
    vertices, law = soft_parity_law(chain, chain_rhos)
    assert_k_wise_fair(vertices, law, 3)


def translated_edges(shape, shifts):
    return tuple(frozenset(s + a for s in shape) for a in shifts)


def check_translate_leaf_and_fourier_ledger():
    shape = frozenset((0, 2, 5))
    shifts = (-4, 0, 3, 9)
    edges = translated_edges(shape, shifts)

    remaining = list(range(len(shifts)))
    while remaining:
        largest = remaining[-1]
        private_max = max(shape) + shifts[largest]
        assert sum(private_max in edges[index] for index in remaining) == 1
        remaining.pop()

    remaining = list(range(len(shifts)))
    while remaining:
        smallest = remaining[0]
        private_min = min(shape) + shifts[smallest]
        assert sum(private_min in edges[index] for index in remaining) == 1
        remaining.pop(0)

    # Marginalization toward any prescribed target deletes higher shifts by
    # private maxima and lower shifts by private minima.
    for target in range(len(shifts)):
        remaining = list(range(len(shifts)))
        for index in range(len(shifts) - 1, target, -1):
            private_max = max(shape) + shifts[index]
            assert private_max not in edges[target]
            assert sum(private_max in edges[j] for j in remaining) == 1
            remaining.remove(index)
        for index in range(target):
            private_min = min(shape) + shifts[index]
            assert private_min not in edges[target]
            assert sum(private_min in edges[j] for j in remaining) == 1
            remaining.remove(index)
        assert remaining == [target]

    images = {}
    for mask in range(1 << len(edges)):
        selected = [edges[index] for index in range(len(edges)) if mask >> index & 1]
        boundary = xor_sets(selected)
        assert boundary not in images
        images[boundary] = mask
        if mask:
            assert boundary

    rhos = (Fraction(1, 5), Fraction(-1, 3), Fraction(2, 7), Fraction(1, 2))
    check_edge_laws(edges, rhos)
    vertices, law = soft_parity_law(edges, rhos)
    for boundary, mask in images.items():
        predicted = Fraction(1)
        for index, rho in enumerate(rhos):
            if mask >> index & 1:
                predicted *= rho
        assert moment(vertices, law, boundary) == predicted

    # The extreme-leaf property does not imply a large Fourier boundary.
    low_shape = frozenset((0, 1, 2))
    low_edges = translated_edges(low_shape, (0, 1))
    low_rhos = (Fraction(1, 3), Fraction(-2, 5))
    vertices, law = soft_parity_law(low_edges, low_rhos)
    boundary = xor_sets(low_edges)
    assert boundary == frozenset((0, 3))
    assert moment(vertices, law, boundary) == low_rhos[0] * low_rhos[1]

    # A zero edge parameter deletes that Fourier factor; boundary weight is
    # required only for subsets whose parameter product is nonzero.
    vertices, law = soft_parity_law(low_edges, (Fraction(0), Fraction(2, 5)))
    assert moment(vertices, law, boundary) == 0
    assert_k_wise_fair(vertices, law, 2)


def recurrence_next(shape, state):
    diameter = max(shape)
    assert min(shape) == 0 and len(state) == diameter
    # state[j] is q_(v-diameter+j); solve the equation at v for q_v.
    next_bit = 0
    for s in shape:
        if s:
            next_bit ^= state[diameter - s]
    return state[1:] + (next_bit,)


def find_nonzero_periodic_solution(shape):
    diameter = max(shape)
    states = tuple(product((0, 1), repeat=diameter))
    images = {state: recurrence_next(shape, state) for state in states}
    assert len(set(images.values())) == len(states)
    for initial in states:
        if not any(initial):
            continue
        seen = {}
        state = initial
        for step in range(2**diameter + 1):
            if state in seen:
                cycle_length = step - seen[state]
                if state == initial:
                    sequence = []
                    cursor = initial
                    for _ in range(cycle_length):
                        sequence.append(cursor[0])
                        cursor = images[cursor]
                    return tuple(sequence)
                break
            seen[state] = step
            state = images[state]
    raise AssertionError("invertible recurrence must have a nonzero cycle")


def check_periodic_boundary_cycles():
    for shape in (frozenset((0, 1, 2)), frozenset((0, 1, 3, 4))):
        sequence = find_nonzero_periodic_solution(shape)
        period = len(sequence)
        assert 1 <= period <= 2 ** max(shape) - 1
        assert any(sequence)
        for vertex in range(3 * period):
            assert sum(sequence[(vertex - s) % period] for s in shape) % 2 == 0
    even_shape = frozenset((0, 1, 3, 4))
    assert sum(1 for _ in even_shape) % 2 == 0
    assert all(sum(1 for _ in even_shape) % 2 == 0 for _ in range(5))


def four_context_cycle(r):
    multiplicities = {}
    cycle_pairs = ((0, 1), (1, 2), (2, 3), (0, 3))
    if r % 2 == 0:
        for pair in cycle_pairs:
            multiplicities[pair] = r // 2
    else:
        for pair in combinations(range(4), 2):
            multiplicities[pair] = 1
        for pair in cycle_pairs:
            multiplicities[tuple(sorted(pair))] += (r - 3) // 2

    contexts = [set() for _ in range(4)]
    vertex = 0
    for (left, right), count in sorted(multiplicities.items()):
        for _ in range(count):
            contexts[left].add(vertex)
            contexts[right].add(vertex)
            vertex += 1
    return tuple(frozenset(context) for context in contexts)


def check_minimal_four_context_cycles():
    for r in range(3, 10):
        contexts = four_context_cycle(r)
        assert all(len(context) == r for context in contexts)
        assert xor_sets(contexts) == frozenset()
        for size in range(1, 4):
            for selected in combinations(contexts, size):
                assert xor_sets(selected)

        # No labelling of these already assigned integer vertex labels happens
        # to turn all four contexts into translates of one of them.
        base = contexts[0]
        translate_flags = []
        for target in contexts[1:]:
            matches = False
            for left in base:
                for right in target:
                    shift = right - left
                    if frozenset(value + shift for value in base) == target:
                        matches = True
            translate_flags.append(matches)
        # If all four were distinct translates of one shape, their empty XOR
        # would contradict the Laurent-domain identity (5.5).
        assert not all(translate_flags)

        # Context parity vectors are exactly the hard-sign patterns obeying
        # sigma_0 sigma_1 sigma_2 sigma_3=1.  It is enough to enumerate the
        # abstract scalar vertices: there are 2r of them in this construction.
        vertices = tuple(sorted(set().union(*contexts)))
        observed = set()
        for scalar_signs in product(SIGNS, repeat=len(vertices)):
            assignment = dict(zip(vertices, scalar_signs))
            observed.add(tuple(character(assignment, context) for context in contexts))
        expected = {
            signs for signs in product(SIGNS, repeat=4) if character(dict(enumerate(signs)), range(4)) == 1
        }
        assert observed == expected

        if r == 4:
            # The even construction is the four-cycle with two distinct
            # scalar vertices on each graph edge: eight vertices total.
            assert len(vertices) == 8
            assert all(sum(vertex in context for context in contexts) == 2 for vertex in vertices)


def monomial_for_reader(catalogue, lane, role, time):
    last = len(catalogue[lane]) - 1
    if role < last:
        return frozenset(((lane, role, -catalogue[lane][role] + time),))
    return frozenset(
        (lane, inner_role, -catalogue[lane][last] + time)
        for inner_role in range(last)
    )


def reader_product_expectation(catalogue, roles, times):
    lane_count = len(catalogue)
    normalization = Fraction(1, 2)  # lane_count=4 below, so M^(-1/2)=1/2.
    assert lane_count == 4
    answer = Fraction()
    for lanes in product(range(lane_count), repeat=len(roles)):
        monomials = [
            monomial_for_reader(catalogue, lane, role, time)
            for lane, role, time in zip(lanes, roles, times)
        ]
        if not xor_sets(monomials):
            answer += normalization ** len(roles)
    return answer


def check_primitive_one_t_catalogue():
    # Signed, interlaced, translation-inequivalent rooted triples.
    catalogue = (
        (-5, 2, 9),
        (0, 7, -3),
        (4, -8, 1),
        (-6, 5, 0),
    )
    rooted = {
        tuple(shape[index] - shape[-1] for index in range(len(shape) - 1))
        for shape in catalogue
    }
    assert len(rooted) == len(catalogue)
    for left, right in combinations(catalogue, 2):
        left_rooted = tuple(value - left[-1] for value in left[:-1])
        right_rooted = tuple(value - right[-1] for value in right[:-1])
        assert left_rooted != right_rooted

    r = len(catalogue[0])
    expected = Fraction(1, 2**r)  # M^(-r/2) for M=4.
    for shape in catalogue:
        assert reader_product_expectation(catalogue, tuple(range(r)), shape) == expected
        for size in range(1, r):
            for roles in combinations(range(r), size):
                times = tuple(shape[role] for role in roles)
                assert reader_product_expectation(catalogue, roles, times) == 0


def main():
    report = Path(__file__).with_name("independent_mechanism_r667.md").read_text()
    assert "for every nonempty F subset A" in report
    check_join_tree_compilers()
    check_translate_leaf_and_fourier_ledger()
    check_periodic_boundary_cycles()
    check_minimal_four_context_cycles()
    check_primitive_one_t_catalogue()
    print("R-667 junction-tree/translate checks passed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Finite ledgers for R-578's all-residue record-forest stress."""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import permutations, product


def xor_sets(*sets):
    out = set()
    for values in sets:
        for value in values:
            if value in out:
                out.remove(value)
            else:
                out.add(value)
    return out


def shift_set(values, amount):
    return {value + amount for value in values}


def multiply_support(left, right):
    return xor_sets(*(shift_set(left, exponent) for exponent in right))


def first_lower_parents(order):
    """Finite first-lower parents; the last entry is a lower sentinel."""
    parents = {}
    for i in range(len(order) - 1):
        parents[i] = next(j for j in range(i + 1, len(order))
                          if order[j] < order[i])
    return parents


def boundary_of_graph_edges(edges):
    return xor_sets(*({left, right} for left, right in edges))


def connected_components(vertices, hyperedges):
    incidence = defaultdict(set)
    for index, edge in enumerate(hyperedges):
        for vertex in edge:
            if vertex in vertices:
                incidence[vertex].add(index)
    seen = set()
    components = []
    for start in vertices:
        if start in seen:
            continue
        queue = deque([start])
        seen.add(start)
        component = {start}
        while queue:
            vertex = queue.popleft()
            for index in incidence[vertex]:
                for neighbor in hyperedges[index]:
                    if neighbor in vertices and neighbor not in seen:
                        seen.add(neighbor)
                        component.add(neighbor)
                        queue.append(neighbor)
        components.append(component)
    return components


def check_record_tree_finite_ledger():
    # Exhaust finite label orders with a final global lower sentinel.  Check
    # the parent rule, acyclicity, and the last-lower child interception.
    for n in range(2, 8):
        for prefix in permutations(range(1, n)):
            order = prefix + (0,)
            parents = first_lower_parents(order)
            assert all(parent > child for child, parent in parents.items())
            for child, parent in parents.items():
                assert order[parent] < order[child]
                assert all(order[k] > order[child]
                           for k in range(child + 1, parent))

            children = defaultdict(list)
            for child, parent in parents.items():
                children[parent].append(child)
            for parent, child_list in children.items():
                lower_left = [k for k in range(parent)
                              if order[k] < order[parent]]
                if lower_left:
                    last_lower = max(lower_left)
                    assert all(last_lower < child < parent for child in child_list)


def check_row_shapes_and_paths():
    g = {0, 1, 2}
    for d in range(1, 40):
        quotient = {0, 4 * d}
        row = multiply_support(g, quotient)
        assert row == {0, 1, 2, 4 * d, 4 * d + 1, 4 * d + 2}
        assert len(row) == 6

        # A quotient path in one residue telescopes, and multiplying by g
        # gives the exact finite P_d certificate.
        path_edges = [(4 * j, 4 * (j + 1)) for j in range(d)]
        assert boundary_of_graph_edges(path_edges) == quotient
        lifted = multiply_support(g, boundary_of_graph_edges(path_edges))
        assert lifted == row


def check_one_explicit_wiring_sequence():
    g = {0, 1, 2}
    for radius in range(1, 25):
        k = radius + 1
        q_support = {3 * j + offset
                     for j in range(k) for offset in (0, 1)}
        assert multiply_support(g, q_support) == {0, 3 * k}

        cutoff = 3 * k + radius + 3
        # Use the valid finite first-lower chain t -> t+4 -> ... in each
        # residue until the endpoint is past the common cutoff.
        current_edges = []
        endpoints = set()
        for start in sorted(q_support):
            vertex = start
            while vertex <= cutoff:
                current_edges.append((vertex, vertex + 4))
                vertex += 4
            if vertex in endpoints:
                endpoints.remove(vertex)
            else:
                endpoints.add(vertex)

        quotient_boundary = boundary_of_graph_edges(current_edges)
        assert quotient_boundary == xor_sets(q_support, endpoints)
        original_boundary = multiply_support(g, quotient_boundary)
        local_boundary = {site for site in original_boundary
                          if -radius <= site <= radius}
        assert local_boundary == {0}
        assert all(endpoint > cutoff for endpoint in endpoints)


def check_cross_residue_block_joining():
    # Finite shadow of the end proof: once each residue's surviving infinite
    # component contains every sufficiently large base, consecutive block
    # cliques join all four residue components outside the deleted window.
    start = 100
    blocks = [{t, t + 1, t + 2} for t in range(start, start + 12)]
    vertices = set().union(*blocks)
    components = connected_components(vertices, blocks)
    assert len(components) == 1
    assert {t % 4 for t in range(start, start + 12)} == {0, 1, 2, 3}


def check_private_sprinkle_full_conditioning():
    # Correlated latent backbone states, independently ORed with private
    # Bernoulli sprinkles.  Enumerate the observed law and every conditional.
    latent_states = ((0, 0, 0), (1, 1, 0), (0, 1, 1))
    latent_probability = Fraction(1, len(latent_states))
    kappa = Fraction(1, 4)
    observed = defaultdict(Fraction)
    for latent in latent_states:
        for sprinkle in product((0, 1), repeat=3):
            sprinkle_probability = Fraction(1)
            for bit in sprinkle:
                sprinkle_probability *= kappa if bit else (1 - kappa)
            eta = tuple(int(latent[i] or sprinkle[i]) for i in range(3))
            observed[eta] += latent_probability * sprinkle_probability
    assert sum(observed.values(), Fraction(0)) == 1

    for edge in range(3):
        atoms = defaultdict(lambda: [Fraction(0), Fraction(0)])
        for eta, probability in observed.items():
            other = eta[:edge] + eta[edge + 1:]
            atoms[other][eta[edge]] += probability
        for closed_mass, open_mass in atoms.values():
            total = closed_mass + open_mass
            if total:
                assert open_mass / total >= kappa


def main():
    check_record_tree_finite_ledger()
    check_row_shapes_and_paths()
    check_one_explicit_wiring_sequence()
    check_cross_residue_block_joining()
    check_private_sprinkle_full_conditioning()
    print("R-578 mixing record-forest/full-charge ledgers: PASS")


if __name__ == "__main__":
    main()

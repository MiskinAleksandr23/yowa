#!/usr/bin/env python3
"""Finite incidence check for the sharp r=6 K5 support theorem in R-537.

The script constructs the allowed Gram support graph directly from its four
certified geometric types.  Exhaustive depth two has 376,992 vertices but
only a modest generated edge set.  No probability model or floating point
calculation is used.
"""

from collections import defaultdict
from itertools import combinations, product
import argparse


R = 6


def words(depth):
    return tuple(product(range(R), repeat=depth))


def axis_lines(depth):
    ans = []
    for direction in range(depth):
        other = tuple(index for index in range(depth) if index != direction)
        for fixed in product(range(R), repeat=depth - 1):
            base = dict(zip(other, fixed))
            line = []
            for value in range(R):
                word = tuple(value if index == direction else base[index]
                             for index in range(depth))
                line.append(word)
            ans.append((direction, frozenset(line)))
    return tuple(ans)


def add_edge(graph, left, right, label):
    left = frozenset(left)
    right = frozenset(right)
    assert len(left) == len(right) == 5
    assert left != right
    graph[left][right].add(label)
    graph[right][left].add(label)


def build_graph(depth):
    universe = frozenset(words(depth))
    lines = axis_lines(depth)
    graph = defaultdict(lambda: defaultdict(set))

    # j=4,e=4: two five-subsets whose six-point union is one line.
    for _, line in lines:
        five_sets = [line - {point} for point in line]
        for left, right in combinations(five_sets, 2):
            add_edge(graph, left, right, "j4")

    # j=3,e=2: one common external point and two four-subsets whose union
    # is the line and whose intersection has size two.
    for _, line in lines:
        outside = universe - line
        four_sets = tuple(frozenset(part) for part in combinations(line, 4))
        for z in outside:
            for left, right in combinations(four_sets, 2):
                if left | right == line and len(left & right) == 2:
                    add_edge(graph, left | {z}, right | {z}, "j3")

    # j=2,e=0: two common external points and complementary triples.
    for _, line in lines:
        outside = universe - line
        for z_pair in combinations(outside, 2):
            z_pair = frozenset(z_pair)
            for half in combinations(line, 3):
                half = frozenset(half)
                complement = line - half
                # Avoid generating the complementary split twice.
                if tuple(sorted(half)) < tuple(sorted(complement)):
                    add_edge(graph, z_pair | half, z_pair | complement, "j2")

    # j=0 endpoint: complementary five-subsets of a two-axis cross.
    for (direction_a, line_a), (direction_b, line_b) in combinations(lines, 2):
        if direction_a == direction_b or len(line_a & line_b) != 1:
            continue
        cross = line_a ^ line_b
        assert len(cross) == 10
        for half in combinations(cross, 5):
            half = frozenset(half)
            complement = cross - half
            if tuple(sorted(half)) < tuple(sorted(complement)):
                add_edge(graph, half, complement, "cross")

    return graph


def audit(depth):
    graph = build_graph(depth)
    maximum = max((len(neighbors) for neighbors in graph.values()), default=0)
    predicted = 5 if depth == 1 else max(depth + 4, 7)
    assert maximum == predicted, (depth, maximum, predicted)

    witnesses = [
        (vertex, neighbors)
        for vertex, neighbors in graph.items()
        if len(neighbors) == maximum
    ]
    type_counts = defaultdict(int)
    for neighbors in graph.values():
        signature = tuple(sorted(
            (label, sum(label in labels for labels in neighbors.values()))
            for label in ("j2", "j3", "j4", "cross")
        ))
        type_counts[signature] += 1

    print("depth", depth)
    print("nonisolated vertices", len(graph))
    print("undirected edges", sum(map(len, graph.values())) // 2)
    print("maximum degree", maximum)
    print("maximizers", len(witnesses))
    print("degree signatures", len(type_counts))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-depth", type=int, default=2)
    args = parser.parse_args()
    assert 1 <= args.max_depth <= 2, "depth two is the exhaustive default"
    for depth in range(1, args.max_depth + 1):
        audit(depth)
    print("R-537 finite incidence checks passed")


if __name__ == "__main__":
    main()

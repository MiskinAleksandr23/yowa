#!/usr/bin/env python3
"""Exact finite checks for R-528.

The analytic input in R-528 is not computational: it is the low-cardinality
rerooting lemma.  This script checks the finite incidence degrees of the two
remaining axis-line Gram graphs and repeats the integer Perron certificate
used at the r=6, degree-14 address endpoint.
"""

from itertools import combinations


def line_graph_degree(r: int, intersection: int) -> tuple[int, int]:
    line = frozenset(range(r))
    vertices = [frozenset(x) for x in combinations(line, 4)]
    degrees = []
    for f in vertices:
        neighbours = [
            g
            for g in vertices
            if g != f and len(f & g) == intersection and f | g == line
        ]
        degrees.append(len(neighbours))
    assert len(set(degrees)) == 1
    return len(vertices), degrees[0]


def matching_degree_r6() -> tuple[int, int]:
    line = frozenset(range(6))
    outside = 6
    vertices = [frozenset((outside, *triple)) for triple in combinations(line, 3)]
    degrees = []
    for f in vertices:
        neighbours = [
            g
            for g in vertices
            if len(f & g) == 1 and f ^ g == line
        ]
        degrees.append(len(neighbours))
    assert len(set(degrees)) == 1
    return len(vertices), degrees[0]


M14 = [
    [90726, 907200, 907200, 2721600, 453600, 3628800, 2721600, 0, 0, 2790, 1080],
    [40320, 302406, 201600, 604800, 50400, 403200, 302400, 0, 0, 870, 240],
    [15120, 75600, 25206, 75600, 0, 0, 0, 0, 0, 210, 30],
    [15120, 75600, 25200, 75606, 0, 0, 0, 0, 0, 210, 30],
    [4320, 10800, 0, 0, 6, 0, 0, 0, 0, 30, 0],
    [4320, 10800, 0, 0, 0, 6, 0, 0, 0, 30, 0],
    [4320, 10800, 0, 0, 0, 0, 6, 0, 0, 30, 0],
    [0, 1382400, 11750400, 36403200, 34905600, 311500800, 245721600,
     354700806, 1282147200, 3840, 2880],
    [0, 1555200, 13478400, 41472000, 40936320, 358594560, 280350720,
     394994880, 1419871686, 4320, 4320],
    [40320, 302400, 201600, 604800, 50400, 403200, 302400, 0, 0, 876, 240],
    [1441440, 32432400, 86486400, 259459200, 151351200, 1210809600,
     908107200, 681080400, 2270268000, 90090, 51486],
]
W = [1006, 1001, 1001, 1001, 1001, 1000, 1001, 11252, 12378, 1001, 20208]
PF_BOUND = 1_902_000_000


def main() -> None:
    r6_line = line_graph_degree(6, 2)
    r6_matching = matching_degree_r6()
    r7_line = line_graph_degree(7, 1)
    assert r6_line == (15, 6)
    assert r6_matching == (20, 1)
    assert r7_line == (35, 4)

    slacks = []
    for row, weight in zip(M14, W):
        slack = PF_BOUND * weight - sum(x * y for x, y in zip(row, W))
        assert slack >= 0
        slacks.append(slack)
    assert PF_BOUND < 6**12
    assert min(slacks) == 18_057_500_982

    print("r=6 axis-line 4-set block (vertices, degree):", r6_line)
    print("r=6 external-point complement matching:", r6_matching)
    print("r=7 axis-line 4-set block (vertices, degree):", r7_line)
    print("Gram Schur bounds: r=6 -> 1+6=7; r=7 -> 1+4=5")
    print("M14 PF certificate:", PF_BOUND, "<", 6**12)
    print("minimum componentwise slack:", min(slacks))


if __name__ == "__main__":
    main()

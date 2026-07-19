#!/usr/bin/env python3
"""Exact/small finite checks for R-548.

The script deliberately separates three tensors:

* the diagonal pair tensor from the global-line-twist hierarchy;
* a rank-one dense tensor, whose adjacency image tensorizes;
* the raw active alphabet at n=3r-2.

Only the displayed floating-point spectral checks use NumPy.  All counting
and all hierarchy character expectations are exact integers.
"""

from itertools import combinations, product
from math import comb, factorial, perm

import numpy as np


def edges(n):
    return list(combinations(range(n), 2))


def edge_flip(n, e):
    a = np.zeros((n, n), dtype=float)
    i, j = e
    a[i, j] = a[j, i] = 1.0
    return a


def gamma_diagonal(n, r):
    """Gamma(sum_e e^{tensor r}) as a literal finite matrix."""
    out = np.zeros((n**r, n**r), dtype=float)
    for e in edges(n):
        term = edge_flip(n, e)
        for _ in range(r - 1):
            term = np.kron(term, edge_flip(n, e))
        out += term
    return out


def diagonal_vertex_indices(n, r):
    ans = []
    for i in range(n):
        idx = 0
        for _ in range(r):
            idx = idx * n + i
        ans.append(idx)
    return ans


def check_gamma_diagonal():
    for n, r in ((3, 4), (4, 4), (3, 5)):
        g = gamma_diagonal(n, r)
        ii = diagonal_vertex_indices(n, r)
        compression = g[np.ix_(ii, ii)]
        assert np.array_equal(compression, np.ones((n, n)) - np.eye(n))
        assert abs(np.linalg.eigvalsh(compression)[-1] - (n - 1)) < 1e-12


def parity(x):
    return sum(x) & 1


def check_global_twist_top_level(r=4, n=4):
    """Enumerate x_last=c*1+sum_{a<last}x_a over F_2."""
    vectors = list(product((0, 1), repeat=n))
    samples = []
    for sources in product(vectors, repeat=r - 1):
        for c in (0, 1):
            last = tuple(c ^ parity([sources[a][v] for a in range(r - 1)])
                         for v in range(n))
            samples.append(sources + (last,))

    # Every outer line product is the same centered character (-1)^c.
    line_columns = []
    for v in range(n):
        line_columns.append(np.array([
            (-1) ** parity([sample[a][v] for a in range(r)])
            for sample in samples
        ], dtype=int))
    for col in line_columns[1:]:
        assert np.array_equal(col, line_columns[0])
    assert int(line_columns[0].sum()) == 0
    gram = np.array([[int(np.dot(x, y)) // len(samples)
                      for y in line_columns] for x in line_columns])
    assert np.array_equal(gram, np.ones((n, n), dtype=int))

    # The two-cell characters p_e have the diagonal r-fold coefficient.
    es = edges(n)
    for edge_tuple in product(es, repeat=r):
        total = 0
        for sample in samples:
            exponent = 0
            for a, (u, v) in enumerate(edge_tuple):
                exponent ^= sample[a][u] ^ sample[a][v]
            total += (-1) ** exponent
        value = total // len(samples)
        assert value == int(all(e == edge_tuple[0] for e in edge_tuple))


def check_rank_one_dense(n=6, r=4):
    # A symmetric zero-diagonal matrix with ||A||<1/2.
    a = np.zeros((n, n), dtype=float)
    for i, j in edges(n):
        a[i, j] = a[j, i] = 2.0 ** (-(i + j + 5))
    op_a = np.linalg.norm(a, 2)
    assert op_a < 0.5
    tensor = a
    for _ in range(r - 1):
        tensor = np.kron(tensor, a)
    assert abs(np.linalg.norm(tensor, 2) - op_a**r) < 1e-12


def onto(k, m):
    return sum((-1) ** j * comb(k, j) * (k - j) ** m
               for j in range(k + 1))


def all_fibres_at_least_two(r, n):
    return sum(
        (-1) ** j * comb(r, j)
        * sum(comb(j, t) * perm(n, t) * (r - j) ** (n - t)
              for t in range(j + 1))
        for j in range(r + 1)
    )


def active_alphabet_3r_minus_2(r):
    """Union A or H or P or C at n=3r-2, with both overlaps removed."""
    n = 3 * r - 2
    a = all_fibres_at_least_two(r, n)
    heavy_marked = r * sum(
        comb(n, h) * onto(r - 1, n - h)
        for h in range(r, n - r + 2)
    )
    proper_two = comb(r, 2) * sum(comb(n, h) for h in range(r, n - r + 1))
    constant = r
    # A intersect H: the profile (r,2,...,2).
    a_heavy = r * factorial(n) // (factorial(r) * 2 ** (r - 1))
    # Two heavy labels: (r,r,1,...,1), counted twice by heavy_marked.
    two_heavy = comb(r, 2) * factorial(n) // factorial(r) ** 2
    return a + heavy_marked + proper_two + constant - a_heavy - two_heavy


def check_active_threshold():
    # This is an exact finite bridge.  The report gives a separate analytic
    # tail bound from r=50 onward; the larger range here is only a check.
    failures = []
    passes = []
    for r in range(6, 201):
        n = 3 * r - 2
        ok = active_alphabet_3r_minus_2(r) < r ** (n - 3)
        (passes if ok else failures).append(r)
    assert failures == list(range(6, 34))
    assert passes == list(range(34, 201))


if __name__ == "__main__":
    check_gamma_diagonal()
    check_global_twist_top_level()
    check_rank_one_dense()
    check_active_threshold()
    print("R-548 exact hierarchy, operator, dense-rank-one, and alphabet checks pass")

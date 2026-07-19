#!/usr/bin/env python3
"""Finite sanity checks for the exact stress models in R-550.

The proof in joining_extremal_dynamics_r550.md is symbolic.  This script
only checks the finite F_2 rank assertion for XOR and the lacunary-window
assertion for the multidimensional sparse orbit.
"""

from itertools import combinations


def rank_f2(rows):
    rows = [sum((bit & 1) << j for j, bit in enumerate(row)) for row in rows]
    rank = 0
    while rows:
        pivot = max(rows)
        if pivot == 0:
            break
        rank += 1
        bit = 1 << (pivot.bit_length() - 1)
        rows = [x ^ pivot if x & bit else x for x in rows if x != pivot]
    return rank


def check_xor(max_r=10):
    for r in range(3, max_r + 1):
        forms = []
        for i in range(r - 1):
            forms.append(tuple(int(i == j) for j in range(r - 1)))
        forms.append(tuple(1 for _ in range(r - 1)))
        for chosen in combinations(forms, r - 1):
            assert rank_f2(chosen) == r - 1, (r, chosen)


def vec_scale(n, v):
    return tuple(n * x for x in v)


def vec_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def linf(a):
    return max(abs(x) for x in a)


def check_sparse(r=7, stages=9, radius=1000):
    v = tuple(range(1, r))
    ns = [2 ** (2**m) for m in range(1, stages + 1)]
    gs = [vec_scale(n, v) for n in ns]
    for m in range(2, stages - 1):
        nearest = min(linf(vec_sub(gs[k], gs[m])) for k in range(stages) if k != m)
        assert nearest > radius, (m, nearest)
        times = (0,) + gs[m]
        sep = min(abs(times[i] - times[j]) for i in range(r) for j in range(i))
        assert sep == ns[m]


if __name__ == "__main__":
    check_xor()
    check_sparse()
    print("R-550 finite XOR-rank and sparse-window checks passed")


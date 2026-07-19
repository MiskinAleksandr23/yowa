#!/usr/bin/env python3
"""Independent finite checks accompanying the symbolic audit R-553.

These computations verify finite instances of the XOR rank/projection
claims, the exact translated-strip counting bound, and the lacunary-window
identity.  They are sanity checks only; the infinite theorems are proved
in audit_joining_extremal_r553.md.
"""

from itertools import combinations, product
from math import comb


def rank_f2(rows):
    rows = [sum((b & 1) << j for j, b in enumerate(row)) for row in rows]
    rank = 0
    while True:
        pivot = max(rows, default=0)
        if pivot == 0:
            return rank
        rank += 1
        bit = 1 << (pivot.bit_length() - 1)
        new_rows = []
        removed = False
        for row in rows:
            if row == pivot and not removed:
                removed = True
                continue
            new_rows.append(row ^ pivot if row & bit else row)
        rows = new_rows


def audit_xor(max_r=10):
    for r in range(2, max_r + 1):
        forms = [tuple(int(i == j) for j in range(r - 1)) for i in range(r - 1)]
        forms.append(tuple(1 for _ in range(r - 1)))
        # Every proper coordinate family is independent.
        for size in range(1, r):
            for chosen in combinations(forms, size):
                assert rank_f2(chosen) == size, (r, size, chosen)

        # Exhaust one-time projection counts for every proper coordinate set.
        outputs = []
        for z in product((0, 1), repeat=r - 1):
            outputs.append(z + (sum(z) & 1,))
        for size in range(1, r):
            for coords in combinations(range(r), size):
                counts = {}
                for out in outputs:
                    key = tuple(out[i] for i in coords)
                    counts[key] = counts.get(key, 0) + 1
                assert len(counts) == 2**size
                assert set(counts.values()) == {2 ** (r - 1 - size)}


def sep(point):
    times = (0,) + tuple(point)
    return min(abs(times[i] - times[j]) for i in range(len(times)) for j in range(i))


def audit_strip_bound():
    # The proof gives a union bound.  Check it for small dimensions and
    # deliberately off-center translated cubes.
    for r in range(2, 6):
        d = r - 1
        for n in range(1, 4):
            for radius in range(0, 3):
                for h in product(range(-2, 3, 2), repeat=d):
                    points = product(*[range(hj - n, hj + n + 1) for hj in h])
                    bad = sum(sep(p) <= radius for p in points)
                    bound = comb(r, 2) * (2 * radius + 1) * (2 * n + 1) ** (d - 1)
                    assert bad <= bound, (r, n, radius, h, bad, bound)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def linf(a):
    return max(abs(x) for x in a)


def audit_sparse(max_r=8, stages=8, window_radius=100):
    for r in range(2, max_r + 1):
        v = tuple(range(1, r))
        ns = [2 ** (2**m) for m in range(1, stages + 1)]
        gs = [tuple(n * x for x in v) for n in ns]
        for m in range(3, stages - 1):
            # The support of tau_(g_m) 1_S is S-g_m.  In the fixed window
            # it consists only of zero.
            local = [sub(g, gs[m]) for g in gs if linf(sub(g, gs[m])) <= window_radius]
            assert local == [tuple(0 for _ in v)], (r, m, local)
            assert sep(gs[m]) == ns[m]


if __name__ == "__main__":
    audit_xor()
    audit_strip_bound()
    audit_sparse()
    print("R-553 independent XOR, translated-strip, and sparse-window checks passed")


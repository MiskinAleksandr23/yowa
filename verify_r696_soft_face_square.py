#!/usr/bin/env python3
"""Exact finite ledgers for R-696's soft face-square audit.

The only numerical-looking comparisons below use rational intervals for
square roots.  Integer Gram spectra are certified from their characteristic
polynomials by the exact Faddeev--LeVerrier recursion.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations, product
from math import isqrt
import gc

import numpy as np


def matchings(xs):
    xs = tuple(xs)
    if not xs:
        yield ()
        return
    a = xs[0]
    for k in range(1, len(xs)):
        b = xs[k]
        rest = xs[1:k] + xs[k + 1 :]
        for tail in matchings(rest):
            yield ((a, b),) + tail


def history_count(r: int) -> int:
    """Count transverse, nonbalanced maps for the standard matching."""
    M = tuple((2 * i, 2 * i + 1) for i in range(r))
    ans = 0
    for vals in product(permutations(range(r), 2), repeat=r):
        theta = [None] * (2 * r)
        for e, v in zip(M, vals):
            theta[e[0]], theta[e[1]] = v
        counts = [theta.count(a) for a in range(r)]
        ans += counts != [2] * r
    return ans


def overlay_signature(M, R, f=(0, 2)):
    """Alternating half-cycle partition, with f-component distinguished."""
    pm, pr = {}, {}
    for a, b in M:
        pm[a] = b
        pm[b] = a
    for a, b in R:
        pr[a] = b
        pr[b] = a
    seen = set()
    half_lengths = []
    f_half = None
    for x in range(len(pm)):
        if x in seen:
            continue
        component = set()
        stack = [x]
        while stack:
            y = stack.pop()
            if y in component:
                continue
            component.add(y)
            stack.extend((pm[y], pr[y]))
        seen.update(component)
        k = len(component) // 2
        half_lengths.append(k)
        if f[0] in component:
            f_half = k
    return (f_half, tuple(sorted(half_lengths)))


def mask_gram(r: int, M, R, f=(0, 2)):
    """Integer Gram for H_(M,R), grouped by R with target edge f."""
    assert tuple(R[0]) == tuple(f)
    D = np.array(list(permutations(range(r), 2)), dtype=np.int8)
    nD = len(D)
    shape = (nD,) * (r - 1)
    indices = np.indices(shape, dtype=np.int16).reshape(r - 1, -1).T
    values = D[indices]
    ncols = len(indices)
    A = np.empty((nD, ncols), dtype=np.bool_)
    O = range(2 * r)

    for row, x in enumerate(D):
        theta = np.empty((ncols, 2 * r), dtype=np.int8)
        theta[:, f[0]] = x[0]
        theta[:, f[1]] = x[1]
        for j, e in enumerate(R[1:]):
            theta[:, e[0]] = values[:, j, 0]
            theta[:, e[1]] = values[:, j, 1]
        good = np.ones(ncols, dtype=np.bool_)
        for u, v in M:
            good &= theta[:, u] != theta[:, v]
        counts = np.stack([(theta == a).sum(axis=1) for a in range(r)], axis=1)
        good &= np.any(counts != 2, axis=1)
        A[row] = good

    # Avoid a large persistent int64 copy of the full mask.
    G = np.zeros((nD, nD), dtype=np.int64)
    block = 8192
    for j in range(0, ncols, block):
        B = A[:, j : j + block].astype(np.int64)
        G += B @ B.T
    ones = int(A.sum())
    return G, ones


def matmul_int(A, B):
    n = len(A)
    return [
        [sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def charpoly_coefficients(G_np):
    """Exact coefficients of det(tI-G), highest degree first."""
    A = [[int(x) for x in row] for row in G_np.tolist()]
    n = len(A)
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    coeffs = [1]
    for k in range(1, n + 1):
        AB = matmul_int(A, B)
        tr = sum(AB[i][i] for i in range(n))
        assert tr % k == 0
        c = -tr // k
        coeffs.append(c)
        for i in range(n):
            AB[i][i] += c
        B = AB
    assert all(x == 0 for row in B for x in row)
    return coeffs


def polynomial_from_roots(roots):
    coeffs = [1]
    for root in roots:
        out = [0] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            out[i] += c
            out[i + 1] -= c * root
        coeffs = out
    return coeffs


def certify_spectrum(G, roots):
    roots = tuple(int(x) for x in roots)
    assert len(roots) == G.shape[0]
    assert charpoly_coefficients(G) == polynomial_from_roots(roots)
    assert min(roots) >= 0


ROOT_DEN = 10**9


def sqrt_interval(n: int):
    q = ROOT_DEN
    a = isqrt(n * q * q)
    return Fraction(a, q), Fraction(a + 1, q)


def tau_interval(roots):
    lo = Fraction(0)
    hi = Fraction(0)
    for n in roots:
        a, b = sqrt_interval(int(n))
        lo += a
        hi += b
    return lo, hi


def standard_data(r):
    P = tuple((2 * i, 2 * i + 1) for i in range(r))
    Q = tuple(((2 * i + 1) % (2 * r), (2 * i + 2) % (2 * r)) for i in range(r))
    f = (0, 2)
    rest = tuple(x for x in range(2 * r) if x not in f)
    Rs = tuple((f,) + tail for tail in matchings(rest))
    return P, Q, f, Rs


def exact_small_arity_ledger(r):
    P, Q, f, Rs = standard_data(r)
    products_hi = []
    products_lo = []
    records = []
    for R in Rs:
        Gp, op = mask_gram(r, P, R, f)
        Gq, oq = mask_gram(r, Q, R, f)
        # In these association-scheme matrices all eigenvalues are integers.
        rp = tuple(int(round(x)) for x in np.linalg.eigvalsh(Gp.astype(float)))
        rq = tuple(int(round(x)) for x in np.linalg.eigvalsh(Gq.astype(float)))
        certify_spectrum(Gp, rp)
        certify_spectrum(Gq, rq)
        lp, hp = tau_interval(rp)
        lq, hq = tau_interval(rq)
        products_lo.append(lp * lq)
        products_hi.append(hp * hq)
        records.append((R, rp, rq, op, oq, lp * lq, hp * hq))
    assert max(products_hi) < r ** (2 * r)
    return records


R5_SPECTRA = {
    (2, (1, 1, 1, 2)): (8384,) * 6
    + (11456,) * 5
    + (32288,) * 4
    + (125504,) * 4
    + (1291328,),
    (2, (1, 2, 2)): (5440,) * 6
    + (7936,) * 5
    + (20800,) * 4
    + (81520,) * 4
    + (831040,),
    (2, (2, 3)): (4316,) * 6
    + (6524,) * 5
    + (16376,) * 4
    + (64136,) * 4
    + (650396,),
    (3, (1, 1, 3)): (5544,) * 6
    + (8472,) * 5
    + (49320,) * 4
    + (81064,) * 4
    + (998680,),
    (3, (2, 3)): (3600,) * 6
    + (5976,) * 5
    + (31908,) * 4
    + (52580,) * 4
    + (641528,),
    (4, (1, 4)): (4376,) * 6
    + (7008,) * 5
    + (40548,) * 4
    + (63836,) * 4
    + (792608,),
    (5, (5,)): (3511,) * 6
    + (5863,) * 5
    + (32434,) * 4
    + (50926,) * 4
    + (629599,),
}


def exact_r5_type_ledger():
    r = 5
    P, Q, f, Rs = standard_data(r)
    representatives = {}
    for R in Rs:
        representatives.setdefault(overlay_signature(P, R, f), R)
    assert set(representatives) == set(R5_SPECTRA)

    for sig, R in representatives.items():
        G, _ = mask_gram(r, P, R, f)
        certify_spectrum(G, R5_SPECTRA[sig])
        del G
        gc.collect()

    intervals = {sig: tau_interval(roots) for sig, roots in R5_SPECTRA.items()}
    products = []
    for R in Rs:
        sp = overlay_signature(P, R, f)
        sq = overlay_signature(Q, R, f)
        lp, hp = intervals[sp]
        lq, hq = intervals[sq]
        products.append((lp * lq, hp * hq, sp, sq, R))
    assert len(products) == 105
    assert min(x[0] for x in products) > 5**10
    minimizing = min(products, key=lambda x: x[0])
    assert {minimizing[2], minimizing[3]} == {(2, (2, 3)), (5, (5,))}
    return products


def histories_r3(M):
    ans = []
    for theta in product(range(3), repeat=6):
        if not all(theta[u] != theta[v] for u, v in M):
            continue
        if [theta.count(a) for a in range(3)] == [2, 2, 2]:
            continue
        ans.append(theta)
    return ans


def relaxed_oa_stress():
    P = ((0, 1), (2, 3), (4, 5))
    Q = ((1, 2), (3, 4), (5, 0))
    HP, HQ = histories_r3(P), histories_r3(Q)
    assert len(HP) == len(HQ) == 168

    z = [
        [-1, -1, 1, -1, 1, 1, 1, 1, -1],
        [-1, 1, -1, 1, 1, -1, 1, 1, -1],
        [-1, 1, -1, -1, -1, -1, 1, -1, 1],
        [-1, -1, 1, 1, -1, 1, -1, -1, 1],
        [1, -1, 1, -1, -1, 1, -1, 1, 1],
        [-1, 1, 1, 1, 1, -1, 1, -1, 1],
    ]
    W = [[0] * 9 for _ in range(9)]
    for theta in HP:
        for eta in HQ:
            w = [3 * theta[x] + eta[x] for x in range(6)]
            W[w[0]][w[2]] += z[1][w[1]] * z[4][w[4]] * z[3][w[3]] * z[5][w[5]]

    a = (-1,) * 9
    b = (-1, -1, 1, -1, -1, 1, -1, -1, 1)
    value = sum(a[i] * W[i][j] * b[j] for i in range(9) for j in range(9))
    assert value == 1552 > 3**6
    t = Fraction(3**6, value)
    assert t * Fraction(value, 3**6) == 1
    assert 0 < t < 1
    return W, value, t


def main():
    # R-664's fixed P,Q suffix addresses are injective.
    P, Q, _, _ = standard_data(5)
    p_label = {}
    q_label = {}
    for j, e in enumerate(P):
        for x in e:
            p_label[x] = j
    for j, e in enumerate(Q):
        for x in e:
            q_label[x] = j
    addresses = [(p_label[x], q_label[x]) for x in range(10)]
    assert len(set(addresses)) == 10

    assert history_count(3) == 168
    assert history_count(5) == 3_134_720
    assert Fraction(5**4, 5**10) == Fraction(1, 15_625)
    assert Fraction(3**4, 3**6) == Fraction(1, 9)

    small3 = exact_small_arity_ledger(3)
    small4 = exact_small_arity_ledger(4)
    r5 = exact_r5_type_ledger()
    _, oa_value, mix = relaxed_oa_stress()

    max3 = max(x[-1] for x in small3) / (3**6)
    max4 = max(x[-1] for x in small4) / (4**8)
    min5 = min(x[0] for x in r5) / (5**10)
    print("R-696 soft face-square ledgers: PASS")
    print(f"history counts: r=3 -> 168, r=5 -> {history_count(5)}")
    print(f"strengthened cut intervals: max r=3 < {float(max3):.12f}")
    print(f"strengthened cut intervals: max r=4 < {float(max4):.12f}")
    print(f"strengthened cut intervals: min r=5 > {float(min5):.12f}")
    print(f"relaxed OA endpoint={oa_value}/729, soft mixing weight={mix}")


if __name__ == "__main__":
    main()

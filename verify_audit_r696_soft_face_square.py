#!/usr/bin/env python3
"""Independent exact certificates for the hostile audit of R-696.

This checker does not import the primary checker.  In particular, spectra
are certified by an exact square-free annihilating polynomial plus exact
trace moments, rather than by floating eigenvalues or a characteristic-
polynomial recursion.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from math import isqrt
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
PRIMARY_HASHES = {
    "soft_face_square_r696.md":
        "15370dd1f10b64217febe0271660430958cde7059d3ea9ac7618b46a550a7da7",
    "verify_r696_soft_face_square.py":
        "5a029a3ea14320f1660ce5997a7ca4183e2880ebd9138f0861cd720b43c2a8d9",
}


def frozen_primary() -> None:
    for name, expected in PRIMARY_HASHES.items():
        got = sha256((ROOT / name).read_bytes()).hexdigest()
        assert got == expected, (name, got, expected)


def matchings(xs):
    xs = tuple(xs)
    if not xs:
        yield ()
        return
    x = xs[0]
    for j in range(1, len(xs)):
        y = xs[j]
        rem = xs[1:j] + xs[j + 1 :]
        for tail in matchings(rem):
            yield ((x, y),) + tail


def data(r):
    P = tuple((2 * j, 2 * j + 1) for j in range(r))
    Q = tuple(((2 * j + 1) % (2 * r), (2 * j + 2) % (2 * r))
              for j in range(r))
    f = (0, 2)
    rest = tuple(x for x in range(2 * r) if x not in f)
    Rs = tuple((f,) + tail for tail in matchings(rest))
    return P, Q, f, Rs


def histories(r, M):
    out = []
    for theta in product(range(r), repeat=2 * r):
        if any(theta[x] == theta[y] for x, y in M):
            continue
        if all(theta.count(a) == 2 for a in range(r)):
            continue
        out.append(theta)
    return out


def mask_gram(r, M, R):
    """Build the strengthened mask by direct R-edge address enumeration."""
    D = np.asarray(tuple(permutations(range(r), 2)), dtype=np.int8)
    target = R[0]
    n = len(D)
    ix = np.indices((n,) * (r - 1), dtype=np.int16).reshape(r - 1, -1).T
    remote = D[ix]
    cols = len(ix)
    A = np.zeros((n, cols), dtype=np.bool_)
    fixed = np.empty((cols, 2 * r), dtype=np.int8)
    for j, e in enumerate(R[1:]):
        fixed[:, e[0]] = remote[:, j, 0]
        fixed[:, e[1]] = remote[:, j, 1]
    for i, uv in enumerate(D):
        theta = fixed.copy()
        theta[:, target[0]], theta[:, target[1]] = uv
        ok = np.ones(cols, dtype=np.bool_)
        for x, y in M:
            ok &= theta[:, x] != theta[:, y]
        counts = np.stack([(theta == a).sum(axis=1) for a in range(r)], axis=1)
        ok &= np.any(counts != 2, axis=1)
        A[i] = ok
    B = A.astype(np.int64)
    return B @ B.T


def matmul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n))
             for j in range(n)] for i in range(n)]


def add_scalar_identity(A, c):
    return [[A[i][j] + (c if i == j else 0) for j in range(len(A))]
            for i in range(len(A))]


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def spectrum_certificate(G_np, roots) -> bool:
    """Certify a real symmetric spectrum without an eigensolver.

    The product over the distinct claimed roots annihilates G.  Its roots
    are simple, so G is diagonalizable with spectrum in that list.  Trace
    moments through degree (#distinct-1) then fix all multiplicities by the
    Vandermonde determinant.
    """
    G = [[int(x) for x in row] for row in G_np.tolist()]
    n = len(G)
    roots = tuple(int(x) for x in roots)
    if len(roots) != n or min(roots) < 0:
        return False
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    annihilator = I
    distinct = tuple(sorted(set(roots)))
    for lam in distinct:
        annihilator = matmul(annihilator, add_scalar_identity(G, -lam))
    if any(x != 0 for row in annihilator for x in row):
        return False
    power = I
    for k in range(len(distinct)):
        if trace(power) != sum(lam**k for lam in roots):
            return False
        power = matmul(power, G)
    return True


SMALL_SPECTRA = {
    3: (
        (2, 4, 4, 20, 20, 34),
        (1, 2, 2, 10, 10, 17),
    ),
    4: (
        (156,) * 3 + (188,) * 3 + (204,) * 2 + (1212,) * 3 + (6012,),
        (90,) * 3 + (106,) * 3 + (114,) * 2 + (714,) * 3 + (3306,),
        (67,) * 3 + (123,) * 2 + (303,) * 3 + (499,) * 3 + (2967,),
        (96,) * 3 + (160,) * 2 + (376,) * 3 + (688,) * 3 + (4120,),
    ),
}


R5_SPECTRA = {
    (2, (1, 1, 1, 2)): (8384,) * 6 + (11456,) * 5 + (32288,) * 4
        + (125504,) * 4 + (1291328,),
    (2, (1, 2, 2)): (5440,) * 6 + (7936,) * 5 + (20800,) * 4
        + (81520,) * 4 + (831040,),
    (2, (2, 3)): (4316,) * 6 + (6524,) * 5 + (16376,) * 4
        + (64136,) * 4 + (650396,),
    (3, (1, 1, 3)): (5544,) * 6 + (8472,) * 5 + (49320,) * 4
        + (81064,) * 4 + (998680,),
    (3, (2, 3)): (3600,) * 6 + (5976,) * 5 + (31908,) * 4
        + (52580,) * 4 + (641528,),
    (4, (1, 4)): (4376,) * 6 + (7008,) * 5 + (40548,) * 4
        + (63836,) * 4 + (792608,),
    (5, (5,)): (3511,) * 6 + (5863,) * 5 + (32434,) * 4
        + (50926,) * 4 + (629599,),
}


def signature(M, R):
    pm, pr = {}, {}
    for x, y in M:
        pm[x], pm[y] = y, x
    for x, y in R:
        pr[x], pr[y] = y, x
    seen, sizes, marked = set(), [], None
    for start in range(len(pm)):
        if start in seen:
            continue
        comp, todo = set(), [start]
        while todo:
            x = todo.pop()
            if x in comp:
                continue
            comp.add(x)
            todo.extend((pm[x], pr[x]))
        seen |= comp
        half = len(comp) // 2
        sizes.append(half)
        if 0 in comp:
            marked = half
    return marked, tuple(sorted(sizes))


DEN = 10**10


def tau_interval(roots):
    lo = hi = Fraction(0)
    for n in roots:
        a = isqrt(n * DEN * DEN)
        assert a * a <= n * DEN * DEN < (a + 1) * (a + 1)
        lo += Fraction(a, DEN)
        hi += Fraction(a + 1, DEN)
    return lo, hi


def spectral_ledgers():
    extrema = {}
    for r in (3, 4):
        P, Q, _, Rs = data(r)
        products_hi = []
        for R in Rs:
            roots = []
            for M in (P, Q):
                G = mask_gram(r, M, R)
                matches = [s for s in SMALL_SPECTRA[r]
                           if spectrum_certificate(G, s)]
                assert len(matches) == 1
                roots.append(matches[0])
            products_hi.append(tau_interval(roots[0])[1]
                               * tau_interval(roots[1])[1])
        assert max(products_hi) < r ** (2 * r)
        extrema[r] = max(products_hi) / r ** (2 * r)

    r = 5
    P, Q, _, Rs = data(r)
    reps = {}
    for R in Rs:
        reps.setdefault(signature(P, R), R)
    assert set(reps) == set(R5_SPECTRA)
    for sig, R in reps.items():
        assert spectrum_certificate(mask_gram(r, P, R), R5_SPECTRA[sig])
    intervals = {s: tau_interval(v) for s, v in R5_SPECTRA.items()}
    products_lo = []
    pairs = []
    for R in Rs:
        sp, sq = signature(P, R), signature(Q, R)
        val = intervals[sp][0] * intervals[sq][0]
        products_lo.append(val)
        pairs.append((val, sp, sq))
    assert len(products_lo) == 105
    assert min(products_lo) > 5**10
    best = min(pairs)
    assert {best[1], best[2]} == {(2, (2, 3)), (5, (5,))}
    extrema[5] = min(products_lo) / 5**10
    return extrema


def relaxed_oa():
    P, Q, _, _ = data(3)
    HP, HQ = histories(3, P), histories(3, Q)
    assert len(HP) == len(HQ) == 168
    a = (-1,) * 9
    b = (-1, -1, 1, -1, -1, 1, -1, -1, 1)
    remote = {
        1: (-1, 1, -1, 1, 1, -1, 1, 1, -1),
        3: (-1, -1, 1, 1, -1, 1, -1, -1, 1),
        4: (1, -1, 1, -1, -1, 1, -1, 1, 1),
        5: (-1, 1, 1, 1, 1, -1, 1, -1, 1),
    }
    z = {0: a, 2: b, **remote}
    total = 0
    for theta in HP:
        for eta in HQ:
            term = 1
            for x in range(6):
                term *= z[x][3 * theta[x] + eta[x]]
            total += term
    assert total == 1552
    t = Fraction(729, 1552)
    assert t * Fraction(total, 729) == 1 and 0 < t < 1

    # In the collapsed three-bit algebra, every atom has positive mass,
    # every pair marginal is uniform, and C(g0)=t*g1*g2.
    for g in product((-1, 1), repeat=3):
        parity = int(g[0] * g[1] * g[2] == 1)
        mass = t * Fraction(parity, 4) + (1 - t) * Fraction(1, 8)
        assert mass > 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        for u, v in product((-1, 1), repeat=2):
            mass = Fraction(0)
            for g in product((-1, 1), repeat=3):
                if g[i] == u and g[j] == v:
                    parity = int(g[0] * g[1] * g[2] == 1)
                    mass += t * Fraction(parity, 4) + (1 - t) * Fraction(1, 8)
            assert mass == Fraction(1, 4)
    assert t < 1  # the sole centered singular value
    return total, t


def elementary_ledgers():
    # P,Q suffix addresses at r=5 are pairwise distinct.
    P, Q, _, _ = data(5)
    pl = {x: j for j, e in enumerate(P) for x in e}
    ql = {x: j for j, e in enumerate(Q) for x in e}
    assert len({(pl[x], ql[x]) for x in range(10)}) == 10

    # The history/code restriction has exactly r^4 possible two-occurrence
    # patterns, giving the stated normalized constants once injectivity is
    # proved.  Per-address full-column parity cannot contain a transverse
    # history: its unique nonempty weight-2r possibility is one full column.
    for r in (3, 5):
        assert Fraction(r**4, r ** (2 * r)) == Fraction(1, r ** (2 * r - 4))
        P, Q, _, _ = data(r)
        for w in product(range(r), repeat=2):
            theta = (w[0],) * (2 * r)
            eta = (w[1],) * (2 * r)
            assert any(theta[x] == theta[y] for x, y in P)
            assert any(eta[x] == eta[y] for x, y in Q)


def main():
    frozen_primary()
    elementary_ledgers()
    ext = spectral_ledgers()
    oa, t = relaxed_oa()
    print("R-696 independent hostile arithmetic: PASS")
    print(f"max r=3 upper interval / 3^6 = {float(ext[3]):.12f}")
    print(f"max r=4 upper interval / 4^8 = {float(ext[4]):.12f}")
    print(f"min r=5 lower interval / 5^10 = {float(ext[5]):.12f}")
    print(f"collapsed OA: {oa}/729, t={t}; scope caveats remain textual")


if __name__ == "__main__":
    main()

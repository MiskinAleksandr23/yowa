#!/usr/bin/env python3
"""Independent deterministic checks for the hostile R-922 audit of R-919.

The script checks finite algebraic shadows only.  It does not prove the
moving-cycle replica closure, G_2, or triple mixing.
"""

from __future__ import annotations

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r919_distinct_reader_cycle_r922.md"

PINNED = {
    "distinct_reader_cycle_collapse_r919.sha256":
        "59c575d690d2ecb638ff6b9d5c74f86c7820301f92a0bcb52cdb451f90478c2a",
    "r919_distinct_reader_cycle_collapse.md":
        "11c6880a83af7717bcaa00937ae18f74a1cc0a249c2793bded7b2c0f51be53fc",
    "verify_r919_distinct_reader_cycle_collapse.py":
        "a1595848be9c7aaf8aac26abc03c1b8d654ce3b3a819283c6a5a9280a9beade0",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_rectangle_exhaustively() -> None:
    # Independent eight-sign enumeration of the two-reader defect.
    for f0, fp, fq, fpq, g0, gp, gq, gpq in product((-1, 1), repeat=8):
        lhs = (f0 * gp) * (fq * gpq) * (f0 * gq) * (fp * gpq)
        rhs = (fp * gp) * (fq * gq)
        assert lhs == rhs


def check_signed_reindexing() -> None:
    rows = ((-47, -13), (91, 52), (1003, 1080), (-809, -888))
    times = (-101, -3, 0, 44)
    needed: set[int] = set()
    for ai, bi in rows:
        di = bi - ai
        for aj, bj in rows:
            dj = bj - aj
            for u in times:
                v = u + ai - aj
                needed.update((ai + u, bi + u, ai + u + dj,
                               bi + u + dj, aj + v, bj + v,
                               aj + v + di, bj + v + di))

    def field(t: int, seed: int, mul: int, modulus: int) -> int:
        return 1 if ((mul * t + seed * seed + 7 * seed) % modulus) % 3 else -1

    for seed in range(29):
        ff = {t: field(t, seed + 5, 37, 101) for t in needed}
        gg = {t: field(t, seed + 11, 53, 103) for t in needed}
        for ai, bi in rows:
            di = bi - ai
            for aj, bj in rows:
                dj = bj - aj
                for u in times:
                    v = u + ai - aj

                    def h(a: int, d: int, t: int) -> int:
                        return ff[a + t] * gg[a + t + d]

                    lhs = (h(ai, di, u) * h(ai, di, u + dj)
                           * h(aj, dj, v) * h(aj, dj, v + di))
                    rhs = ((ff[bi + u] * gg[bi + u])
                           * (ff[ai + u + dj] * gg[ai + u + dj]))
                    assert lhs == rhs


def check_independent_sign_product_collapse() -> None:
    # On each root fibre A,C are independent signs with plus probabilities
    # p,q.  A deterministic product forces both marginals to endpoints.
    grid = tuple(Q(k, 20) for k in range(21))
    for p in grid:
        for q in grid:
            law = {
                (1, 1): p * q,
                (1, -1): p * (1 - q),
                (-1, 1): (1 - p) * q,
                (-1, -1): (1 - p) * (1 - q),
            }
            for d in (-1, 1):
                violation = sum(m for (a, c), m in law.items() if a * c != d)
                if violation == 0:
                    assert p in (0, 1) and q in (0, 1)
                    assert abs(2 * p - 1) == abs(2 * q - 1) == 1


def check_root_enlargement_collider() -> None:
    joint = {(u, v, u * v): Q(1, 4)
             for u, v in product((-1, 1), repeat=2)}
    for j in (-1, 1):
        mass = sum(w for (u, v, jj), w in joint.items() if jj == j)
        fibre = {(u, v): w / mass
                 for (u, v, jj), w in joint.items() if jj == j}
        mu = {u: sum(w for (uu, _), w in fibre.items() if uu == u)
              for u in (-1, 1)}
        mv = {v: sum(w for (_, vv), w in fibre.items() if vv == v)
              for v in (-1, 1)}
        assert mu == {-1: Q(1, 2), 1: Q(1, 2)}
        assert mv == {-1: Q(1, 2), 1: Q(1, 2)}
        prod = {(u, v): mu[u] * mv[v]
                for u, v in product((-1, 1), repeat=2)}
        tv = sum(abs(fibre.get(z, Q(0)) - prod[z]) for z in prod) / 2
        assert tv == Q(1, 2)
        assert all(u * v == j for u, v in fibre)


def check_sharp_fibrewise_tv() -> None:
    # Every law supported on AC=d has one free mass x.  Its TV distance
    # from the product of its marginals equals the product-law violation.
    for d in (-1, 1):
        support = ((1, d), (-1, -d))
        for k in range(25):
            x = Q(k, 24)
            qlaw = {support[0]: x, support[1]: 1 - x}
            ma = {a: sum(w for (aa, _), w in qlaw.items() if aa == a)
                  for a in (-1, 1)}
            mc = {c: sum(w for (_, cc), w in qlaw.items() if cc == c)
                  for c in (-1, 1)}
            plaw = {(a, c): ma[a] * mc[c]
                    for a, c in product((-1, 1), repeat=2)}
            universe = tuple(product((-1, 1), repeat=2))
            tv = sum(abs(qlaw.get(z, Q(0)) - plaw[z]) for z in universe) / 2
            bad = sum(w for (a, c), w in plaw.items() if a * c != d)
            assert tv == bad == 2 * x * (1 - x)
            ea = sum(Q(a) * w for (a, _), w in plaw.items())
            ec = sum(Q(c) * w for (_, c), w in plaw.items())
            assert Q(d) * ea * ec == 1 - 2 * bad
            assert abs(ea) >= 1 - 2 * tv
            iid_disagreement = (1 - ea * ea) / 2
            assert iid_disagreement <= 2 * tv - 2 * tv * tv


def check_signed_periods() -> None:
    cases = ((-14,), (-18, 30), (24, -36, 54), (-35, 55, 85))
    circumference = 27720
    for periods in cases:
        g = 0
        for d in periods:
            g = gcd(g, abs(d))
        assert circumference % g == 0
        # A nonconstant g-periodic finite shadow obeys every signed period.
        signs = tuple(1 if (7 * r + 3) % 5 else -1 for r in range(g))
        sequence = tuple(signs[t % g] for t in range(circumference))
        for d in periods:
            assert all(sequence[t] == sequence[(t + d) % circumference]
                       for t in range(circumference))


def rank(matrix: list[list[Q]]) -> int:
    if not matrix:
        return 0
    a = [row[:] for row in matrix]
    nrow, ncol = len(a), len(a[0])
    r = 0
    for c in range(ncol):
        pivot = next((i for i in range(r, nrow) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        scale = a[r][c]
        a[r] = [z / scale for z in a[r]]
        for i in range(nrow):
            if i != r and a[i][c]:
                scale = a[i][c]
                a[i] = [x - scale * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == nrow:
            break
    return r


def balanced_signs(n: int) -> list[tuple[int, ...]]:
    assert n % 2 == 0
    ans = []
    for plus in combinations(range(n), n // 2):
        p = set(plus)
        ans.append(tuple(1 if i in p else -1 for i in range(n)))
    return ans


def check_fair_sign_and_tensor_spans() -> None:
    # Different sizes from the primary tensor test.  Rank n-1 is exactly
    # the centered subspace dimension.
    for n in (6, 10):
        signs = balanced_signs(n)
        assert rank([[Q(x) for x in f] for f in signs]) == n - 1

    n = 6
    signs = balanced_signs(n)
    tensors = [[Q(f[i] * g[j]) for i in range(n) for j in range(n)]
               for f in signs for g in signs]
    assert rank(tensors) == (n - 1) ** 2

    # Swap differences explicitly recover every elementary contrast.
    base_plus = set(range(n // 2))
    for i in range(n // 2):
        for j in range(n // 2, n):
            left = tuple(1 if k in base_plus else -1 for k in range(n))
            swapped = (base_plus - {i}) | {j}
            right = tuple(1 if k in swapped else -1 for k in range(n))
            diff = tuple((left[k] - right[k]) // 2 for k in range(n))
            expected = tuple(1 if k == i else -1 if k == j else 0
                             for k in range(n))
            assert diff == expected


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "PASS / THE TWO-READER RECTANGLE",
        "J_(b_i+u)J_(a_i+u+d_j)",
        "original system",
        "Conditional independence therefore cannot be promoted",
        "fibrewise",
        "complex linear span of `mathcal F`",
        "No post-selection sign approximation",
        "audited zero-entropy norm-one theorem",
        "abstract relative-product coordinates",
        "G_R919-distinct-reader-moving-cycle-replica-closure",
        "strict graph gate G_2",
        "same-one-T graph counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_rectangle_exhaustively()
    check_signed_reindexing()
    check_independent_sign_product_collapse()
    check_root_enlargement_collider()
    check_sharp_fibrewise_tv()
    check_signed_periods()
    check_fair_sign_and_tensor_spans()
    check_report_scope()
    print("R-922 hostile audit of R-919: PASS")
    print("Fair-sign re-exposure and strictness: PASS")
    print("Moving-cycle replica closure / G_2 / triple mixing: OPEN")


if __name__ == "__main__":
    main()

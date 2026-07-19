#!/usr/bin/env python3
"""Exact checks for R-705's r=3 syndrome and affine-energy ledgers."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb, isqrt


def standard_matchings(r: int):
    P = tuple((2 * j, 2 * j + 1) for j in range(r))
    Q = tuple(((2 * j + 1) % (2 * r), (2 * j + 2) % (2 * r)) for j in range(r))
    return P, Q


def histories(r: int, matching):
    out = []
    for theta in product(range(r), repeat=2 * r):
        if any(theta[x] == theta[y] for x, y in matching):
            continue
        if tuple(theta.count(a) for a in range(r)) == (2,) * r:
            continue
        out.append(theta)
    return tuple(out)


def history_count(r: int) -> tuple[int, int, int]:
    zero = (0,) * r
    dp = {zero: 1}
    for _ in range(r):
        nxt = defaultdict(int)
        for state, multiplicity in dp.items():
            for a in range(r):
                for b in range(r):
                    if a == b:
                        continue
                    state2 = list(state)
                    state2[a] += 1
                    state2[b] += 1
                    if state2[a] <= 2 and state2[b] <= 2:
                        nxt[tuple(state2)] += multiplicity
        dp = dict(nxt)
    balanced = dp.get((2,) * r, 0)
    transverse = (r * (r - 1)) ** r
    return transverse, balanced, transverse - balanced


def address(theta, eta, x: int, r: int = 3) -> int:
    return r * theta[x] + eta[x]


def address_bit(w: int) -> int:
    return 0 if w == 0 else 1 << (w - 1)


def r3_orbit_ledger(HP, HQ):
    classes = Counter()
    words = []
    for theta in HP:
        for eta in HQ:
            a = tuple(address(theta, eta, x) for x in range(6))
            words.append(a)
            z = tuple(address_bit(w) for w in a)
            key = (
                z[2] ^ z[0],
                z[4] ^ z[0],
                z[3] ^ z[1],
                z[5] ^ z[1],
            )
            classes[key] += 1
    return tuple(words), classes


def F(history_list, q) -> int:
    return sum(
        product_int(q[x][theta[x]] for x in range(6))
        for theta in history_list
    )


def product_int(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def conditional_matrix(history_list, q, edge):
    p, r = edge
    A = [[0 for _ in range(3)] for _ in range(3)]
    for theta in history_list:
        value = product_int(q[x][theta[x]] for x in range(6) if x not in edge)
        A[theta[p]][theta[r]] += value
    return tuple(tuple(row) for row in A)


def frobenius_square(A) -> int:
    return sum(x * x for row in A for x in row)


def rank_one_ledger(HP, HQ, s, t, P, Q):
    fp = F(HP, s)
    fq = F(HQ, t)
    energies = []
    factors = []
    for edge in P + Q:
        AP = conditional_matrix(HP, s, edge)
        AQ = conditional_matrix(HQ, t, edge)
        pnorm = frobenius_square(AP)
        qnorm = frobenius_square(AQ)
        factors.append((pnorm, qnorm))
        energies.append(pnorm * qnorm)
    return fp, fq, tuple(factors), tuple(energies)


def syndrome_upper_bound(r: int, h: int) -> int:
    n = r * r
    S = n + comb(n, 2) * (2**r - 2)
    return h * h + 2 * (n - 1) * S * n**r + (n - 1) ** 2 * S * S


def main() -> None:
    P, Q = standard_matchings(3)
    HP = histories(3, P)
    HQ = histories(3, Q)
    assert len(HP) == len(HQ) == 168

    words, classes = r3_orbit_ledger(HP, HQ)
    assert len(words) == 28224
    assert len(set(words)) == 28224
    assert len(classes) == 26299
    assert sum(classes.values()) == 28224
    assert max(classes.values()) == 36
    assert classes[(0, 0, 0, 0)] == 36
    assert sum(n * n for n in classes.values()) == 34884
    assert 34884 < 729 * 729

    # Each adjacent edge deletes one even and one odd coordinate, so the
    # two syndrome equations uniquely recover the deleted shapes.
    for x, y in P + Q:
        assert x % 2 != y % 2

    m = (1, -1, -1)
    p = (1, 1, -1)
    q = (1, -1, 1)

    # First rank-one obstruction point (4.7).
    s1 = (m, m, p, p, q, q)
    t1 = (q, q, q, q, q, q)
    fp1, fq1, factors1, energies1 = rank_one_ledger(HP, HQ, s1, t1, P, Q)
    assert (fp1, fq1) == (-24, -56)
    assert factors1[:3] == ((96, 392),) * 3
    assert factors1[3:] == ((104, 608),) * 3
    assert energies1 == (37632,) * 3 + (63232,) * 3
    assert sum(energies1) == 302592
    assert fp1 * fq1 == 1344
    assert 448 * (abs(fp1 * fq1) - 64) - sum(energies1) == 270848

    # Second rank-one obstruction point (4.11).
    s2 = (p, p, m, m, q, q)
    t2 = (q, p, p, m, m, q)
    fp2, fq2, factors2, energies2 = rank_one_ledger(HP, HQ, s2, t2, P, Q)
    assert (fp2, fq2) == (-24, -24)
    assert all(a * b == 9984 for a, b in factors2)
    assert energies2 == (9984,) * 6
    assert sum(energies2) == 59904
    assert fp2 * fq2 == 576

    # Exact lower envelope for c+lambda sum R.  The fair expected sum of
    # the six conditional energies is 6*||V||_2^2.
    expected_energy = 6 * 28224
    assert expected_energy == 169344
    lam = Fraction(1, 316)
    lower1 = Fraction(1344) + (expected_energy - 302592) * lam
    lower2 = Fraction(576) + (expected_energy - 59904) * lam
    assert lower1 == lower2 == Fraction(72864, 79)
    assert lower1 > 729

    expected_counts = {
        3: (216, 48, 168),
        4: (20736, 1440, 19296),
        5: (3200000, 65280, 3134720),
    }
    for r, row in expected_counts.items():
        assert history_count(r) == row

    M5 = syndrome_upper_bound(5, expected_counts[5][2])
    assert M5 == 14103853788400
    assert M5 < 5**20

    # Integer verification of the all-r crude strict inequality.  The
    # report proves it symbolically for every r>=5; these finite values are
    # an independent regression ledger over a broad range.
    for r in range(5, 51):
        n = r * r
        h_upper = (r * (r - 1)) ** r
        M_upper = syndrome_upper_bound(r, h_upper)
        assert M_upper < n ** (2 * r)
        S = n + comb(n, 2) * (2**r - 2)
        assert S < n * n * 2 ** (r - 1)

    # At r=4 this particular coarse all-r ledger is just above one, so no
    # claim is silently made there.
    M4 = syndrome_upper_bound(4, expected_counts[4][2])
    assert M4 == 4354000896
    assert M4 > 4**16

    print("R705 exact r=3 syndrome, rank-one, energy-wall, and all-r checks: PASS")
    print(f"r=3: classes={len(classes)}, max_class={max(classes.values())}, M2={sum(n*n for n in classes.values())}")
    print(f"affine_energy_cost_floor={lower1}, r=5_syndrome_M={M5}")


if __name__ == "__main__":
    main()

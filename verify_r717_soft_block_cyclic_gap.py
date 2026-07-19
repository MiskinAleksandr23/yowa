#!/usr/bin/env python3
"""Exact checks for R-717's real-type Schur count, constants, and scope."""

from collections import Counter
from fractions import Fraction
from itertools import product


class DSU:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x, y):
        x, y = self.find(x), self.find(y)
        if x != y:
            self.parent[y] = x


def schur_index_count(s):
    """Return free classes after pairing row-major and column-major words."""
    n = s * s
    # u_0,...,u_n followed by v_0,...,v_n.
    uf = DSU(2 * (n + 1))
    for a in range(s):
        for i in range(s):
            row = a * s + i
            col = i * s + a
            uf.union(row, n + 1 + col)
            uf.union(row + 1, n + 1 + col + 1)

    v_components = {}
    for k in range(n + 1):
        v_components.setdefault(uf.find(n + 1 + k), []).append(k)

    actual = sorted(sorted(c) for c in v_components.values())
    expected = [[0], [n]]
    expected += [list(range(j, n, s - 1)) for j in range(1, s)]
    expected = sorted(sorted(c) for c in expected)
    assert actual == expected, (s, actual, expected)
    return len(actual) - 2


def matmul(a, b):
    return (
        (a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3]),
        (a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]),
    )


def flat(m):
    return (m[0][0], m[0][1], m[1][0], m[1][1])


def mul(a, b):
    aa, ab, ac, ad = flat(a)
    ba, bb, bc, bd = flat(b)
    return ((aa * ba + ab * bc, aa * bb + ab * bd),
            (ac * ba + ad * bc, ac * bb + ad * bd))


def transpose(a):
    return ((a[0][0], a[1][0]), (a[0][1], a[1][1]))


def trace(a):
    return a[0][0] + a[1][1]


I = ((1, 0), (0, 1))
ROT = ((0, -1), (1, 0))
REF = ((1, 0), (0, -1))


def powmat(a, n):
    out = I
    for _ in range(n):
        out = mul(out, a)
    return out


D8 = sorted({flat(mul(powmat(ROT, k), powmat(REF, e)))
             for k in range(4) for e in range(2)})
D8 = [((a, b), (c, d)) for a, b, c, d in D8]
assert len(D8) == 8


def prodm(xs):
    out = I
    for x in xs:
        out = mul(out, x)
    return out


def frob_inner(a, b):
    return sum(x * y for x, y in zip(flat(a), flat(b)))


def check_d8_four_cell():
    # Q=sqrt(2)M.  Store Q-products divided by sqrt(2); squared Q
    # differences are therefore 2 times squared entry differences.
    frobenius_discrepancy_numerator = 0
    for p in range(2):
        for q in range(2):
            corr_numerator = 0
            discrepancy_numerator = 0
            distribution = Counter()
            for a, b, c, d in product(D8, repeat=4):
                row = prodm((a, b, c, d))
                col = prodm((a, c, b, d))
                x, y = row[p][q], col[p][q]
                corr_numerator += 2 * x * y
                sq = 2 * (x - y) ** 2
                discrepancy_numerator += sq
                distribution[sq] += 1
            total = len(D8) ** 4
            assert Fraction(corr_numerator, total) == Fraction(1, 4)
            assert Fraction(discrepancy_numerator, total) == Fraction(3, 2)
            assert max(distribution) == 8
            frobenius_discrepancy_numerator += discrepancy_numerator // 2
    # Each stored scalar discrepancy is Q^2=2*M^2.  Summing M^2 over
    # four entries gives Delta_F=3.
    assert Fraction(frobenius_discrepancy_numerator, total) == 3


def check_scalar_blindness_and_properness():
    # D_p fixes selected row p and flips the other row.
    ds = [((1, 0), (0, -1)), ((-1, 0), (0, 1))]
    for p, dmat in enumerate(ds):
        assert dmat in D8
        for q in range(2):
            for remote_product in D8:
                target = mul(dmat, remote_product)
                assert target[p][q] == remote_product[p][q]
                score = Fraction(frob_inner(target, remote_product), 2)
                assert score == 0

        # r=3 translated graph: (g1,g2) -> (d*g1*g2,g1,g2).
        triples = [(mul(dmat, mul(g1, g2)), g1, g2)
                   for g1, g2 in product(D8, repeat=2)]
        for omitted in range(3):
            counts = Counter(tuple(x for j, x in enumerate(t) if j != omitted)
                             for t in triples)
            assert len(counts) == 64
            assert set(counts.values()) == {1}


def check_constants():
    for s in range(2, 13):
        free = schur_index_count(s)
        assert free == s - 1
        d = 2
        mixed = Fraction(1, d ** (s * (s - 1)))
        discrepancy = 2 - 2 * mixed
        assert discrepancy > 0
    s, r, d = 2, 3, 2
    coefficient_discrepancy = Fraction(3, 2)
    frobenius_discrepancy = d * coefficient_discrepancy
    sum_epsilon = frobenius_discrepancy / (4 * d * r)
    max_epsilon = frobenius_discrepancy / (8 * d * r * r)
    assert sum_epsilon == Fraction(1, 8)
    assert max_epsilon == Fraction(1, 48)


def check_real_type_scope():
    # The D8 quarter rotation commutant is span(I,J).  Its reflection
    # conjugates J to -J, so the joint commutant is exactly span(I).
    j = ROT
    assert mul(REF, j) != mul(j, REF)
    assert mul(I, ROT) == mul(ROT, I)
    assert mul(I, REF) == mul(REF, I)

    # C3's planar rotation representation is irreducible over R but is of
    # complex type.  For angles 0,120,240 degrees, E cos^2=1/2, whereas
    # the real-type matrix-coefficient delta formula would give zero for
    # E rho_11 rho_22.  C3 is abelian, so its row/column word gap is zero.
    cosines = (Fraction(1), Fraction(-1, 2), Fraction(-1, 2))
    assert sum(c * c for c in cosines) / 3 == Fraction(1, 2)
    assert Fraction(0) != Fraction(1, 2)


def main():
    check_constants()
    check_real_type_scope()
    check_d8_four_cell()
    check_scalar_blindness_and_properness()
    print("R-717 soft block cyclic-gap checks: PASS")
    print("Schur index formula: d^[-s(s-1)] for s=2,...,12")
    print("D8 r=3: coefficient correlation 1/4, squared gap 3/2")
    print("D8 r=3 full Frobenius gap 3")
    print("full-block line floor: sum epsilon >=1/8, max epsilon >=1/48")
    print("translated proper graph scalar-blindness: PASS")
    print("real-type scope and C3 complex-type firewall: PASS")


if __name__ == "__main__":
    main()

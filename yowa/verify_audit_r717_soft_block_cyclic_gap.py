#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-717 soft block endpoint."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


Mat2 = tuple[int, int, int, int]


class DSU:
    def __init__(self, size: int) -> None:
        self.parent = list(range(size))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, x: int, y: int) -> None:
        x, y = self.find(x), self.find(y)
        if x != y:
            self.parent[y] = x


def mm2(x: Mat2, y: Mat2) -> Mat2:
    a, b, c, d = x
    e, f, g, h = y
    return (a * e + b * g, a * f + b * h,
            c * e + d * g, c * f + d * h)


I2: Mat2 = (1, 0, 0, 1)
J2: Mat2 = (0, -1, 1, 0)
F2: Mat2 = (1, 0, 0, -1)


def mpow2(x: Mat2, n: int) -> Mat2:
    out = I2
    for _ in range(n):
        out = mm2(out, x)
    return out


def mprod2(xs) -> Mat2:
    out = I2
    for x in xs:
        out = mm2(out, x)
    return out


def frob_sq2(x: Mat2, y: Mat2) -> int:
    return sum((a - b) ** 2 for a, b in zip(x, y))


D8 = tuple(sorted({mm2(mpow2(J2, k), mpow2(F2, e))
                   for k in range(4) for e in range(2)}))
assert len(D8) == 8


def test_frozen_primary() -> None:
    root = Path(__file__).parent
    # Updated when the strengthened primary was frozen.
    expected = {
        "soft_block_cyclic_gap_r717.md":
            "e489b26af098cfe01426eb3d6493337ede6233e916db1d90cb59db96960ed6fa",
        "verify_r717_soft_block_cyclic_gap.py":
            "e5a1438299efca3aadb58a87ade2ed98a61249608889d8796854bc3673174700",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def schur_components(s: int) -> tuple[tuple[int, ...], ...]:
    """Contract the two index words without assuming the desired answer."""
    n = s * s
    # u_0,...,u_n, then v_0,...,v_n.
    uf = DSU(2 * (n + 1))
    vbase = n + 1
    for a in range(s):
        for i in range(s):
            row_position = a * s + i
            column_position = i * s + a
            uf.union(row_position, vbase + column_position)
            uf.union(row_position + 1, vbase + column_position + 1)

    components: dict[int, dict[str, list[int]]] = {}
    for word, base in (("u", 0), ("v", vbase)):
        for k in range(n + 1):
            root = uf.find(base + k)
            components.setdefault(root, {"u": [], "v": []})[word].append(k)

    # Every component has a v representative, so its v projection gives a
    # canonical, implementation-independent certificate.
    vparts = tuple(sorted(tuple(part["v"]) for part in components.values()))
    expected = ([0], [n])
    expected += tuple(list(range(j, n, s - 1)) for j in range(1, s))
    assert vparts == tuple(sorted(tuple(x) for x in expected))

    root_v0 = uf.find(vbase)
    root_vn = uf.find(vbase + n)
    assert root_v0 != root_vn
    assert components[root_v0] == {"u": [0], "v": [0]}
    assert components[root_vn] == {"u": [n], "v": [n]}
    for k in range(1, n):
        assert uf.find(vbase + k) not in (root_v0, root_vn)
    return vparts


def test_all_arity_schur_count() -> None:
    for s in range(2, 65):
        parts = schur_components(s)
        free_parts = tuple(x for x in parts if x not in ((0,), (s * s,)))
        assert len(free_parts) == s - 1
        assert {x[0] % (s - 1) for x in free_parts} == set(range(s - 1))

        # N integrations, s-1 free internal sums, and one Q*Q factor d.
        exponent = 1 + len(free_parts) - s * s
        assert exponent == -s * (s - 1)

    for d, s in ((2, 2), (2, 7), (3, 4), (5, 3)):
        mixed = Fraction(1, d ** (s * (s - 1)))
        discrepancy = 2 - 2 * mixed
        assert discrepancy == 2 * (1 - mixed)


def test_real_type_d8_and_four_cell_gap() -> None:
    # The full coefficient covariance is (1/d) times the identity.
    for j, k in product(range(4), repeat=2):
        covariance = Fraction(sum(g[j] * g[k] for g in D8), len(D8))
        assert covariance == (Fraction(1, 2) if j == k else 0)

    # A 2x2 matrix commuting with J is [[a,b],[-b,a]] up to the sign
    # convention; commuting also with F forces b=0.  Check the four basis
    # matrices directly, so the joint commutant has dimension one.
    basis = ((1, 0, 0, 0), (0, 1, 0, 0),
             (0, 0, 1, 0), (0, 0, 0, 1))
    commuting = []
    for coefficients in product(range(-1, 2), repeat=4):
        a = tuple(sum(c * e[i] for c, e in zip(coefficients, basis))
                  for i in range(4))
        if mm2(a, J2) == mm2(J2, a) and mm2(a, F2) == mm2(F2, a):
            commuting.append(a)
            assert a[1] == a[2] == 0 and a[0] == a[3]
    assert commuting == [(-1, 0, 0, -1), (0, 0, 0, 0), (1, 0, 0, 1)]

    mixed = [[0] * 2 for _ in range(2)]
    gap = [[0] * 2 for _ in range(2)]
    frobenius_gap = 0
    total = len(D8) ** 4
    for a, b, c, d in product(D8, repeat=4):
        row = mprod2((a, b, c, d))
        column = mprod2((a, c, b, d))
        frobenius_gap += frob_sq2(row, column)
        for p, q in product(range(2), repeat=2):
            index = 2 * p + q
            mixed[p][q] += 2 * row[index] * column[index]
            gap[p][q] += 2 * (row[index] - column[index]) ** 2
    for p, q in product(range(2), repeat=2):
        assert Fraction(mixed[p][q], total) == Fraction(1, 4)
        assert Fraction(gap[p][q], total) == Fraction(3, 2)
    assert Fraction(frobenius_gap, total) == 3


def test_tv_and_constant_ledgers() -> None:
    # For d_TV=sup_A, a nonnegative function with range [0,M] costs M*TV,
    # not 2M*TV.  This two-point example attains equality.
    for d in (1, 2, 7):
        m = 4 * d
        mu = (Fraction(1, 2), Fraction(1, 2))
        nu = (Fraction(1), Fraction(0))
        tv = Fraction(1, 2)
        f = (m, 0)
        gap = abs(sum(x * y for x, y in zip(nu, f))
                  - sum(x * y for x, y in zip(mu, f)))
        assert gap == m * tv

    d, r = 2, 3
    coefficient_gap = Fraction(3, 2)
    frobenius_gap = d * coefficient_gap

    # The original one-coefficient projection is valid but loses d^2.
    assert coefficient_gap / (4 * d * d * r) == Fraction(1, 32)
    assert coefficient_gap / (8 * d * d * r * r) == Fraction(1, 192)

    # Keeping the full Frobenius gap gives the strengthened frozen floors.
    assert frobenius_gap / (4 * d * r) == Fraction(1, 8)
    assert frobenius_gap / (8 * d * r * r) == Fraction(1, 48)

    # Cauchy over exactly 2r lines and the subsequent averaging factor are
    # both attained by a constant defect vector.
    line_count = 2 * r
    eps = (Fraction(1),) * line_count
    sum_roots_squared = line_count ** 2
    assert sum_roots_squared == line_count * sum(eps)
    assert max(eps) == sum(eps) / line_count


def test_synchronized_array_and_orientation() -> None:
    for s in range(2, 8):
        # Unique objects make accidental independent resampling detectable.
        cells = {(a, i): object() for a in range(s + 1)
                 for i in range(s + 1)}
        rows = tuple((cells[a, 0], tuple(cells[a, i] for i in range(1, s + 1)))
                     for a in range(s + 1))
        columns = tuple((cells[0, i], tuple(cells[a, i] for a in range(1, s + 1)))
                        for i in range(s + 1))
        assert len(rows) + len(columns) == 2 * (s + 1)
        for a in range(s + 1):
            assert rows[a][0] is cells[a, 0]
            assert all(rows[a][1][i - 1] is cells[a, i]
                       for i in range(1, s + 1))
        for i in range(s + 1):
            assert columns[i][0] is cells[0, i]
            assert all(columns[i][1][a - 1] is cells[a, i]
                       for a in range(1, s + 1))

        row_major = tuple(cells[a, i] for a in range(1, s + 1)
                          for i in range(1, s + 1))
        column_major = tuple(cells[a, i] for i in range(1, s + 1)
                             for a in range(1, s + 1))
        assert Counter(map(id, row_major)) == Counter(map(id, column_major))
        assert row_major != column_major


def test_translated_graph_scalar_blindness_and_properness() -> None:
    diagonal_fixers = (F2, (-1, 0, 0, 1))
    for p, fixer in enumerate(diagonal_fixers):
        assert fixer in D8
        for remote in D8:
            target = mm2(fixer, remote)
            for q in range(2):
                index = 2 * p + q
                assert target[index] == remote[index]
            inner = sum(x * y for x, y in zip(target, remote))
            assert Fraction(inner, 2) == 0

        for s in range(2, 5):
            graph = tuple((mm2(fixer, mprod2(xs)),) + xs
                          for xs in product(D8, repeat=s))
            assert len(graph) == 8 ** s
            for omitted in range(s + 1):
                counts = Counter(tuple(x for j, x in enumerate(row)
                                       if j != omitted)
                                 for row in graph)
                assert len(counts) == 8 ** s
                assert set(counts.values()) == {1}


# Quaternion elements are signed basis units: 0=1, 1=i, 2=j, 3=k.
QTable = {
    (0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
    (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
    (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
    (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0),
}
Quat = tuple[int, int]
Q8 = tuple((sign, basis) for sign in (-1, 1) for basis in range(4))


def qmul(x: Quat, y: Quat) -> Quat:
    sign, basis = QTable[x[1], y[1]]
    return x[0] * y[0] * sign, basis


def qprod(xs) -> Quat:
    out = (1, 0)
    for x in xs:
        out = qmul(out, x)
    return out


def left_matrix(x: Quat) -> tuple[int, ...]:
    out = [[0] * 4 for _ in range(4)]
    for column in range(4):
        sign, row = qmul(x, (1, column))
        out[row][column] = sign
    return tuple(y for row in out for y in row)


def right_matrix(x: Quat) -> tuple[int, ...]:
    out = [[0] * 4 for _ in range(4)]
    for column in range(4):
        sign, row = qmul((1, column), x)
        out[row][column] = sign
    return tuple(y for row in out for y in row)


def mm4(x: tuple[int, ...], y: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(x[4 * i + k] * y[4 * k + j] for k in range(4))
                 for i in range(4) for j in range(4))


def test_forbidden_representation_types() -> None:
    # Reducible 1+sign representation of C2: the normalized (0,0)
    # coefficient has squared norm 2, not 1, and all products commute.
    reducible = (I2, F2)
    assert Fraction(2 * sum(g[0] ** 2 for g in reducible), 2) == 2
    assert all(mm2(x, y) == mm2(y, x) for x, y in product(reducible, repeat=2))

    # C4's planar rotation is irreducible over R but of complex type.
    c4 = tuple(mpow2(J2, k) for k in range(4))
    assert Fraction(sum(g[0] * g[3] for g in c4), 4) == Fraction(1, 2)
    assert all(mm2(x, y) == mm2(y, x) for x, y in product(c4, repeat=2))

    # Its non-real one-dimensional character needs conjugation: E chi^2=0
    # while E |chi|^2=1.
    chi = ((1, 0), (0, 1), (-1, 0), (0, -1))
    squares = tuple((a * a - b * b, 2 * a * b) for a, b in chi)
    assert tuple(sum(z[i] for z in squares) for i in range(2)) == (0, 0)
    assert Fraction(sum(a * a + b * b for a, b in chi), 4) == 1

    # Left multiplication of Q8 on H is real irreducible of quaternionic
    # type.  Non-scalar right-i commutes with every left multiplication.
    left = {x: left_matrix(x) for x in Q8}
    right_i = right_matrix((1, 1))
    identity4 = left[(1, 0)]
    assert right_i != identity4
    assert all(mm4(left[x], right_i) == mm4(right_i, left[x]) for x in Q8)

    total = len(Q8) ** 4
    mixed = [0] * 16
    gaps = [0] * 16
    frobenius_gap = 0
    for a, b, c, d in product(Q8, repeat=4):
        row = left[qprod((a, b, c, d))]
        column = left[qprod((a, c, b, d))]
        frobenius_gap += sum((x - y) ** 2 for x, y in zip(row, column))
        for entry in range(16):
            mixed[entry] += 4 * row[entry] * column[entry]
            gaps[entry] += 4 * (row[entry] - column[entry]) ** 2
    assert {Fraction(x, total) for x in mixed} == {Fraction(1, 4)}
    assert {Fraction(x, total) for x in gaps} == {Fraction(3, 2)}
    assert Fraction(frobenius_gap, total) == 6
    assert Fraction(1, 4) != Fraction(1, 4 ** 2)
    assert Fraction(3, 2) != 2 - Fraction(2, 4 ** 2)


def test_nonabelian_image_characterization() -> None:
    # At any s>=2, two off-diagonal cells can carry x,y and every other
    # cell the identity.  Row-major then reads xy and column-major yx.
    x, y = J2, F2
    assert mm2(x, y) != mm2(y, x)
    for s in range(2, 10):
        array = {(a, i): I2 for a in range(s) for i in range(s)}
        array[0, 1] = x
        array[1, 0] = y
        row = mprod2(array[a, i] for a in range(s) for i in range(s))
        column = mprod2(array[a, i] for i in range(s) for a in range(s))
        assert row == mm2(x, y)
        assert column == mm2(y, x)
        assert row != column


def main() -> None:
    test_frozen_primary()
    test_all_arity_schur_count()
    test_real_type_d8_and_four_cell_gap()
    test_tv_and_constant_ledgers()
    test_synchronized_array_and_orientation()
    test_translated_graph_scalar_blindness_and_properness()
    test_forbidden_representation_types()
    test_nonabelian_image_characterization()
    print("R-717 independent hostile audit: PASS")
    print("all-arity Schur components and boundary classes: PASS")
    print("Frobenius/TV/Cauchy constants and D8 floors 1/8, 1/48: PASS")
    print("legacy scalar floors 1/32, 1/192 (weaker): PASS")
    print("common-array provenance, orientation, and proper graph: PASS")
    print("reducible, complex, and quaternionic scope firewalls: PASS")


if __name__ == "__main__":
    main()

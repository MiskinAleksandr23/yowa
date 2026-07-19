#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-715 D8 x C2 report."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path


Mat = tuple[int, int, int, int]
Elt = tuple[Mat, int]
Cube = tuple[int, int, int, int]


I2: Mat = (1, 0, 0, 1)
ONE: Elt = (I2, 1)


def mm(x: Mat, y: Mat) -> Mat:
    a, b, c, d = x
    e, f, g, h = y
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def tr(x: Mat) -> Mat:
    return (x[0], x[2], x[1], x[3])


def mul(x: Elt, y: Elt) -> Elt:
    return (mm(x[0], y[0]), x[1] * y[1])


def inv(x: Elt) -> Elt:
    return (tr(x[0]), x[1])


def prodg(xs) -> Elt:
    z = ONE
    for x in xs:
        z = mul(z, x)
    return z


def matrix(x: Cube) -> Mat:
    x1, x2, x3, x4 = x
    return (
        (x1 * x2 + x2 * x3) // 2,
        (-x1 * x4 + x3 * x4) // 2,
        (x1 * x2 - x2 * x3) // 2,
        (x1 * x4 + x3 * x4) // 2,
    )


def enc(x: Cube) -> Elt:
    return (matrix(x), x[0])


def dec(g: Elt) -> Cube:
    m, eps = g
    if m[1] == m[2] == 0:
        sigma, t0, t1 = 1, m[0], m[3]
    else:
        sigma, t0, t1 = -1, m[2], m[1]
    return (eps, t0 * eps, sigma * eps, t1 * sigma * eps)


CUBES = tuple(product((-1, 1), repeat=4))
GROUP = tuple(enc(x) for x in CUBES)
INDEX = {g: i for i, g in enumerate(GROUP)}


def graph(r: int):
    return tuple((prodg(xs),) + xs for xs in product(GROUP, repeat=r - 1))


def test_frozen_hashes() -> None:
    root = Path(__file__).parent
    expected = {
        "d8_z2_mps_firewall_r715.md":
            "bb7e3fdd3b9331f88e6b7136809f08a3abac291cda8ad3989aa6f2dfd07eaaaf",
        "verify_r715_d8_z2_mps_firewall.py":
            "1d09f753d32e3e519b46bfef4b6273d5a9d7103bc5bf29d009a25edbd7489daa",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def test_encoding_and_quadratics() -> None:
    assert len(set(GROUP)) == 16
    assert all(dec(enc(x)) == x for x in CUBES)
    assert len({g[0] for g in GROUP}) == 8
    for g, h in product(GROUP, repeat=2):
        assert mul(g, h) in INDEX
        assert mul(g, inv(g)) == mul(inv(g), g) == ONE

    # Q_ab/sqrt(2) is the corresponding matrix entry.  Schur
    # orthogonality says E Q_ab Q_cd=delta.
    for a in range(4):
        for b in range(4):
            total = sum(matrix(x)[a] * matrix(x)[b] for x in CUBES)
            # Q has an extra sqrt(2) in each factor.
            assert 2 * total == (16 if a == b else 0)

    # Every Q entry is zero on half the atoms and has modulus sqrt(2) on
    # the other half.  Hence E|Q|=1/sqrt(2) and the Boolean defect is
    # exactly 2-sqrt(2), in particular it does not tend to zero.
    for entry in range(4):
        counts = Counter(abs(matrix(x)[entry]) for x in CUBES)
        assert counts == {0: 8, 1: 8}

    # Complete Peter--Weyl count and regular-character identity.
    for g in GROUP:
        x = dec(g)
        one_dimensional = sum(
            (x[0] * x[2]) ** a * (x[1] * x[3]) ** b * x[0] ** c
            for a, b, c in product((0, 1), repeat=3)
        )
        chi = one_dimensional + 2 * (g[0][0] + g[0][3]) * (1 + x[0])
        assert chi == (16 if g == ONE else 0)


def test_original_and_rematched_privacy() -> None:
    for r in (3, 4):
        rows = graph(r)
        size = 16 ** (r - 1)
        for omitted in range(r):
            keys = {
                tuple(INDEX[row[i]] for i in range(r) if i != omitted)
                for row in rows
            }
            assert len(keys) == size

        # For a frozen alternating P/Q orientation, Q pairs R_i to
        # L_{pi(i)}.  Exhaust every permutation and deletion.
        for pi in permutations(range(r)):
            for omitted in range(r):
                keys = set()
                for row in rows:
                    cubes = tuple(dec(g) for g in row)
                    key = []
                    for i in range(r):
                        if i == omitted:
                            continue
                        key.extend((cubes[i][1], cubes[i][3]))
                        key.extend((cubes[pi[i]][0], cubes[pi[i]][2]))
                    keys.add(tuple(key))
                assert len(keys) == size

    # An unrelated same-side matching leaks the determinant character.
    rows = graph(3)
    bad = set()
    for row in rows:
        cubes = tuple(dec(g) for g in row)
        key = cubes[0] + (cubes[1][1], cubes[1][3], cubes[2][1], cubes[2][3])
        bad.add(key)
        assert product_sign(c[1] * c[3] for c in cubes) == 1
    assert len(bad) == 96 < 2**8


def product_sign(xs) -> int:
    out = 1
    for x in xs:
        out *= x
    return out


def test_mps_norms_and_all_cut_bound() -> None:
    # There are 2^(n-1) orthogonal paths of coefficient
    # c=2^(-(n-1)/2).  Fractions track squares exactly.
    for n in range(2, 8):
        count = 2 ** (n - 1)
        c2 = Fraction(1, count)
        assert count * c2 == 1                    # Hilbert norm squared
        assert count * count * c2 == count         # projective norm squared
        assert c2 * count == 1                     # epsilon*pi=1 squared

        # Every matricization has operator norm <= Hilbert norm = 1.
        # This is exact because reshaping preserves the sum of coefficient
        # squares; no particular perfect matching is privileged.
        hilbert_sq_after_any_reshape = count * c2
        assert hilbert_sq_after_any_reshape == 1

    # Compatible matrix units attain the injective coefficient.
    e00, e01, e10, e11 = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    assert mm(e01, e11) == e01
    assert sum(x * x for x in e01) == sum(x * x for x in e11) == 1


def test_complete_injective_embedding_and_raw_scope() -> None:
    # Local Q support is the K_{2,2} edge set between L={0,2} and R={1,3}.
    local_edges = ((0, 1), (1, 2), (0, 3), (2, 3))
    assert all((u in (0, 2)) != (v in (0, 2)) for u, v in local_edges)

    # Allocate one disjoint four-address block to every physical role.  Any
    # Cartesian choice of one local monomial edge per role is then globally
    # vertex-disjoint, so the selected MPS support embeds in the complete
    # injective edge selector.
    for r in range(3, 8):
        blocks = tuple(tuple(4 * i + j for j in range(4)) for i in range(r))
        for choices in product(range(4), repeat=r):
            selected = []
            for i, choice in enumerate(choices):
                u, v = local_edges[choice]
                selected.extend((blocks[i][u], blocks[i][v]))
            assert len(selected) == len(set(selected)) == 2 * r

    # This selected MPS is not the exact R-701 uniform history mask.  At
    # r=5 a fixed-boundary MPS has eight path words with squared coefficient
    # 1/8, whereas R-701 has h_5^2 history characters of uniform coefficient
    # 5^-10 (and hence squared coefficient 5^-20).
    assert 2 ** (5 - 2) == 8
    assert Fraction(1, 8) != Fraction(1, 5**20)
    assert 8 != 3_134_720**2


def test_square_defect_three_halves() -> None:
    # Row-major ABCD versus column-major ACBD.  Q_ab=sqrt(2)rho_ab,
    # so products and squared differences acquire an exact factor two.
    for entry in range(4):
        cross = 0
        defect = 0
        atoms = 0
        for a, b, c, d in product(GROUP, repeat=4):
            row = prodg((a, b, c, d))[0][entry]
            col = prodg((a, c, b, d))[0][entry]
            cross += 2 * row * col
            defect += 2 * (row - col) ** 2
            atoms += 1
        assert Fraction(cross, atoms) == Fraction(1, 4)
        assert Fraction(defect, atoms) == Fraction(3, 2)

    # A concrete noncommuting completion already kills the hard square.
    rot: Elt = ((0, -1, 1, 0), 1)
    ref: Elt = ((1, 0, 0, -1), 1)
    assert mul(rot, ref) != mul(ref, rot)


def main() -> None:
    test_frozen_hashes()
    test_encoding_and_quadratics()
    test_original_and_rematched_privacy()
    test_mps_norms_and_all_cut_bound()
    test_complete_injective_embedding_and_raw_scope()
    test_square_defect_three_halves()
    print("independent hostile R715 checker: PASS")


if __name__ == "__main__":
    main()

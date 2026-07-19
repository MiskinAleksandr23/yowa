#!/usr/bin/env python3
"""Independent exact hostile checks for the frozen R-713 group square."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


# D8 is constructed from the presentation r^4=s^2=e, srs=r^{-1}.
# An element (k,f) denotes r^k s^f.
D8Elt = tuple[int, int]
D8C2Elt = tuple[int, int, int]


def dmul(a: D8Elt, b: D8Elt) -> D8Elt:
    k, f = a
    ell, g = b
    return ((k + (ell if f == 0 else -ell)) % 4, (f + g) % 2)


def dprod(values) -> D8Elt:
    out = (0, 0)
    for value in values:
        out = dmul(out, value)
    return out


D8: tuple[D8Elt, ...] = tuple(product(range(4), range(2)))


def xmul(a: D8C2Elt, b: D8C2Elt) -> D8C2Elt:
    d = dmul(a[:2], b[:2])
    return d[0], d[1], (a[2] + b[2]) % 2


def xprod(values) -> D8C2Elt:
    out = (0, 0, 0)
    for value in values:
        out = xmul(out, value)
    return out


D8C2: tuple[D8C2Elt, ...] = tuple(product(range(4), range(2), range(2)))


def inverse(group, multiply, identity):
    return {
        a: next(b for b in group if multiply(a, b) == identity and multiply(b, a) == identity)
        for a in group
    }


def frozen_integrity() -> None:
    root = Path(__file__).parent
    expected = {
        "cyclic_group_square_r713.md":
            "bb94187aaf18437fbd12998d0cd1a4a1518fd38987aeca704fc914fbe7e964c8",
        "verify_r713_cyclic_group_square.py":
            "9d6e58c5ad6cbe418fc859b62576692f51062c7272c9b41dd9754e332cedca12",
    }
    manifest = (root / "cyclic_group_square_r713.sha256").read_text()
    for name, digest in expected.items():
        assert f"{digest}  {name}" in manifest
        actual = sha256((root / name).read_bytes()).hexdigest()
        assert actual == digest, (name, actual)


def group_checks() -> None:
    identity = (0, 0)
    assert len(D8) == 8 and len(set(D8)) == 8
    assert all(dmul(a, b) in D8 for a, b in product(D8, repeat=2))
    inv = inverse(D8, dmul, identity)
    assert len(inv) == 8

    rotation = (1, 0)
    reflection = (0, 1)
    assert dmul(rotation, reflection) != dmul(reflection, rotation)
    assert dprod((rotation,) * 4) == identity
    assert dmul(reflection, reflection) == identity
    assert dmul(dmul(reflection, rotation), reflection) == inv[rotation]

    # Conjugacy classes from the presentation, independent of the primary's
    # signed-matrix enumeration.
    classes = {
        frozenset(dmul(dmul(g, a), inv[g]) for g in D8)
        for a in D8
    }
    assert sorted(map(len, classes)) == [1, 1, 2, 2, 2]


def hard_graph_and_iid_interior() -> None:
    # r=3 graph law: g0=g1g2.  Every deleted-role projection is bijective.
    graph = tuple((dmul(g1, g2), g1, g2) for g1, g2 in product(D8, repeat=2))
    assert len(graph) == 8**2
    for deleted in range(3):
        counts = Counter(
            tuple(row[i] for i in range(3) if i != deleted) for row in graph
        )
        assert len(counts) == 8**2
        assert set(counts.values()) == {1}

    # Two independent remote columns, each with graph law, make the four
    # non-target entries literally iid: every D8^4 atom occurs once.
    interiors = Counter()
    for col1, col2 in product(graph, repeat=2):
        interior = (col1[1], col2[1], col1[2], col2[2])
        interiors[interior] += 1
    assert len(interiors) == 8**4
    assert set(interiors.values()) == {1}


def square_count(group, multiply, multiply_many, identity) -> tuple[int, int]:
    equal = unequal = 0
    for a, b, c, d in product(group, repeat=4):
        row_major = multiply_many((a, b, c, d))
        column_major = multiply_many((a, c, b, d))
        # This cancellation equivalence is the exact r=3 orientation check.
        assert (row_major == column_major) == (multiply(b, c) == multiply(c, b))
        if row_major == column_major:
            equal += 1
        else:
            unequal += 1
    assert equal + unequal == len(group) ** 4
    return equal, unequal


def d8_counts_and_orientation() -> None:
    commuting = sum(dmul(a, b) == dmul(b, a) for a, b in product(D8, repeat=2))
    assert commuting == 40
    assert Fraction(commuting, 8**2) == Fraction(5, 8)

    equal, unequal = square_count(D8, dmul, dprod, (0, 0))
    assert Fraction(equal, 8**4) == Fraction(5, 8)
    assert Fraction(unequal, 8**4) == Fraction(3, 8)

    # Sparse corner: y12=u and y21=v.  The target column is row-major uv;
    # the target row is column-major vu.
    e = (0, 0)
    u, v = (1, 0), (0, 1)
    row_major = dprod((e, u, v, e))
    column_major = dprod((e, v, u, e))
    assert row_major == dmul(u, v)
    assert column_major == dmul(v, u)
    assert row_major != column_major

    commuting_x = sum(
        xmul(a, b) == xmul(b, a) for a, b in product(D8C2, repeat=2)
    )
    assert Fraction(commuting_x, 16**2) == Fraction(5, 8)
    equal_x, unequal_x = square_count(D8C2, xmul, xprod, (0, 0, 0))
    assert Fraction(equal_x, 16**4) == Fraction(5, 8)
    assert Fraction(unequal_x, 16**4) == Fraction(3, 8)


def robust_arithmetic() -> None:
    q = Fraction(3, 8)
    r = 3
    assert q / (2 * r) == Fraction(1, 16)

    # If delta=1/8, some line must still fail with probability >=1/24.
    delta = Fraction(1, 8)
    forced_max_line_error = (q - delta) / (2 * r)
    assert forced_max_line_error == Fraction(1, 24)
    assert delta + 2 * r * forced_max_line_error == q

    # Exact TV coefficient-one and union-bound ledger on rational symbols.
    eps = (
        Fraction(1, 100),
        Fraction(1, 80),
        Fraction(1, 120),
        Fraction(1, 90),
        Fraction(1, 75),
        Fraction(1, 60),
    )
    rhs = Fraction(1, 40) + sum(eps)
    assert rhs < q


def r099_crosscheck_and_scope() -> None:
    root = Path(__file__).parent
    r099 = (root / "quasigroup_associativity_notes.md").read_text()
    for marker in (
        "# R-099: sum grids, medial quasigroup skeletons",
        "Theorem 2.1 (row--column sum grid)",
        "upper-left `s by s` block has law",
        "Corollary 3.1 (off-diagonal entropic law)",
        "F(F(x_00",
    ):
        assert marker in r099, marker

    # R-099 target-last relabeled target-zero gives the same r=3 words.
    for a, b, c, d in product(D8, repeat=4):
        r099_rows_then_outer = dmul(dmul(a, b), dmul(c, d))
        r099_cols_then_outer = dmul(dmul(a, c), dmul(b, d))
        assert r099_rows_then_outer == dprod((a, b, c, d))
        assert r099_cols_then_outer == dprod((a, c, b, d))

    audit = (root / "audit_r713_cyclic_group_square.md").read_text()
    for marker in (
        "ordered-group specialization of the registered",
        "same canonically ordered graph operation",
        "soft quadratic exposure theorem",
        "q_(D8 x C2,3)=3/8",
        "not a new general hard-endpoint",
    ):
        assert marker in audit, marker


def main() -> None:
    frozen_integrity()
    group_checks()
    hard_graph_and_iid_interior()
    d8_counts_and_orientation()
    robust_arithmetic()
    r099_crosscheck_and_scope()
    print("Independent R-713 cyclic group-square audit: PASS")
    print("D8 and D8 x C2: exact r=3 disagreement probability 3/8")
    print("R-099 crosswalk and hard-group-only scope: PASS")


if __name__ == "__main__":
    main()

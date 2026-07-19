#!/usr/bin/env python3
"""Independent hostile checks for frozen R-821.

The checker tests the common-functional product telescope, four-vertex and
square-face signs, original-versus-release ledger with vector-valued maps,
all ten oriented R-796 buckets, the same-chart cutoff WAP gap, and the extra
protected term caused by chart transport.

It does not prove post-reader WAP, matching-row rho/path release, protected
chart transport, a locked critical release, matching-row closure, multiple
mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product as cartesian_product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r821_original_vs_release_chronology_hostile.md"

PINNED = {
    "r821_original_vs_release_chronology_transport_audit.md":
        "d6d151a00c20eeb3615e2003343eec045ef552304fd53134ea2dd80dd322f317",
    "verify_r821_original_vs_release_chronology_transport_audit.py":
        "adcd8346e870a30126ab4af0be4cde717b1ceed3e495af44af0b3acd09b717c6",
    "original_vs_release_chronology_r821.sha256":
        "e17ec8d99c43a08ac1c0a27067a8d626fcc164bda058c2748620591c12fba8f1",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vec = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def add(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))


def sub(a: Vec, b: Vec) -> Vec:
    return tuple(x - y for x, y in zip(a, b))


def mul(a: Vec, b: Vec) -> Vec:
    return tuple(x * y for x, y in zip(a, b))


def scale(c: F, a: Vec) -> Vec:
    return tuple(c * x for x in a)


def ones(size: int) -> Vec:
    return tuple(F(1) for _ in range(size))


def zero(size: int) -> Vec:
    return tuple(F(0) for _ in range(size))


def pointwise_product(items: tuple[Vec, ...], size: int) -> Vec:
    answer = ones(size)
    for item in items:
        answer = mul(answer, item)
    return answer


def functional(value: Vec, weight: Vec) -> F:
    return sum((x * w for x, w in zip(value, weight)), F(0))


def check_four_factor_common_functional() -> None:
    size = 5
    g = (
        tuple(map(F, (2, -1, 3, 0, 4))),
        tuple(map(F, (1, 5, -2, 3, -1))),
        tuple(map(F, (4, 2, 0, -3, 1))),
        tuple(map(F, (-2, 1, 6, 2, 5))),
    )
    h = (
        tuple(map(F, (-1, 3, 2, 4, 0))),
        tuple(map(F, (2, -2, 1, 5, 3))),
        tuple(map(F, (5, 0, -1, 2, 4))),
        tuple(map(F, (1, 4, 3, -2, 2))),
    )
    weight = tuple(map(F, (3, -1, 2, 5, -4)))

    left = sub(pointwise_product(g, size), pointwise_product(h, size))
    terms = []
    for index in range(4):
        prefix = pointwise_product(g[:index], size)
        suffix = pointwise_product(h[index + 1:], size)
        terms.append(mul(mul(prefix, sub(g[index], h[index])), suffix))
    right = zero(size)
    for term in terms:
        right = add(right, term)
    assert left == right
    assert functional(left, weight) == sum(
        (functional(term, weight) for term in terms), F(0)
    )


def vertices(t0: Vec, t1: Vec, n0: Vec, n1: Vec):
    d0 = sub(n0, t0)
    d1 = sub(n1, t1)
    return d0, d1, mul(d0, t1), mul(n0, d1), mul(t0, d1), mul(d0, n1)


def check_square_faces_and_midpoint() -> None:
    t0 = tuple(map(F, (2, -1, 4, 0, 3)))
    t1 = tuple(map(F, (5, 3, -2, 1, 6)))
    n0 = tuple(map(F, (-3, 2, 7, 4, 1)))
    n1 = tuple(map(F, (1, -4, 0, 5, 2)))
    d0, d1, v1, v2, v3, v4 = vertices(t0, t1, n0, n1)
    face = mul(d0, d1)
    assert add(v1, v2) == add(v3, v4)
    assert sub(v3, v2) == scale(F(-1), face)
    assert sub(v4, v1) == face

    d = tuple(map(F, (3, -2, 1, 5, -4)))
    hq = tuple(map(F, (1, 6, -3, 2, 0)))
    hp = tuple(map(F, (-2, 4, 5, -1, 3)))
    d0, d1, v1, v2, v3, v4 = vertices(
        add(hq, d), hp, hq, add(hp, d)
    )
    d2 = mul(d, d)
    assert d0 == scale(F(-1), d)
    assert d1 == d
    assert sub(v3, v2) == d2
    assert sub(v4, v1) == scale(F(-1), d2)


def matvec(matrix: Matrix, vector: Vec) -> Vec:
    return tuple(sum((row[index] * vector[index]
                      for index in range(len(vector))), F(0))
                 for row in matrix)


def msub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x - y for x, y in zip(arow, brow))
                 for arow, brow in zip(a, b))


def check_vector_original_release_ledger() -> None:
    # Vertices in a common source H=C^3 with v1+v2=v3+v4.
    v1 = (F(2), F(-1), F(4))
    v2 = (F(3), F(5), F(-2))
    v3 = (F(-1), F(2), F(1))
    v4 = sub(add(v1, v2), v3)
    phi: Matrix = ((F(2), F(-1), F(3)),
                   (F(0), F(4), F(1)))
    psi3: Matrix = ((F(-2), F(5), F(0)),
                    (F(3), F(1), F(-1)))
    psi4: Matrix = ((F(1), F(0), F(2)),
                    (F(-4), F(2), F(3)))

    path_a = add(matvec(phi, v1), matvec(phi, v2))
    path_b = add(matvec(phi, v3), matvec(phi, v4))
    release_b = add(matvec(psi3, v3), matvec(psi4, v4))
    chronology = add(matvec(msub(phi, psi3), v3),
                     matvec(msub(phi, psi4), v4))
    assert path_a == path_b
    assert path_a == add(release_b, chronology)

    # Keeping Phi has zero transport and no smallness gain.
    assert add(matvec(msub(phi, phi), v3),
               matvec(msub(phi, phi), v4)) == zero(2)


def bucket(orientation: str, name: str) -> tuple[str, str]:
    return orientation, name


def check_exact_ten_bucket_table() -> None:
    orientations = ("00/P", "11/Q")
    names = ("pre-reader", "matching-row", "protected",
             "post-reader", "locked")
    buckets = tuple(bucket(orientation, name)
                    for name in names for orientation in orientations)
    assert len(buckets) == 10
    assert len(set(buckets)) == 10

    route = {
        "pre-reader": "R773/R774",
        "matching-row": "R816/R820",
        "protected": "chart-transport",
        "post-reader": "G_post-reader-raw-WAP",
        "locked": "R772-handoff",
    }
    assert set(route) == set(names)
    wap_buckets = tuple(item for item in buckets
                        if route[item[1]] == "G_post-reader-raw-WAP")
    assert wap_buckets == (("00/P", "post-reader"),
                           ("11/Q", "post-reader"))

    # Priority really selects the first applicable type.
    def classify(flags):
        for present, name in zip(flags, names[:-1]):
            if present:
                return name
        return "locked"

    for flags in cartesian_product((False, True), repeat=4):
        assert classify(flags) in names
    assert classify((True, True, True, True)) == "pre-reader"
    assert classify((False, True, True, True)) == "matching-row"
    assert classify((False, False, True, True)) == "protected"
    assert classify((False, False, False, True)) == "post-reader"
    assert classify((False, False, False, False)) == "locked"


def cutoff(m: int, t: int) -> int:
    return int(m < t)


def check_same_chart_wap_and_protected_extra() -> None:
    # Physical post-reader order: fixed m, then t->infinity gives 1.
    for m in range(1, 25):
        assert all(cutoff(m, t) == 1 for t in range(m + 1, m + 15))
    l_post = 1
    # Reader-last order: fixed t, then m->infinity gives 0.
    for t in range(1, 25):
        assert all(cutoff(m, t) == 0 for m in range(t, t + 15))
    l_pre = 0
    assert l_post - l_pre == 1

    # A chart change contributes a second exact bracket in addition to WAP.
    post_q = F(7)
    pre_q = F(2)
    pre_piq = F(-3)
    total = post_q - pre_piq
    wap = post_q - pre_q
    protected = pre_q - pre_piq
    assert total == wap + protected
    assert protected != 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    required = (
        "pass; no mathematical correction is required",
        "the following data are unchanged through the finite sum",
        "d_transport^original=0",
        "there is no missing minus sign",
        "v_3-v_2=+d^2",
        "v_4-v_1=-d^2",
        "ten disjoint raw sectors",
        "there are no additional `01/10` insertion-reader buckets",
        "two **same-term, same-chart post-reader** buckets",
        "the first bracket is wap; the second is protected chart/mark transport",
        "global ten-bucket wap reduction; false",
        "g_bucketed-four-vertex-release",
        "all bucket-specific analytic releases; open",
        "matching-row compiler / universal theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "global ten-bucket wap reduction; proved",
        "all bucket-specific analytic releases; proved",
        "matching-row compiler / universal theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_four_factor_common_functional()
    check_square_faces_and_midpoint()
    check_vector_original_release_ledger()
    check_exact_ten_bucket_table()
    check_same_chart_wap_and_protected_extra()
    check_audit_scope()
    print("R821 hostile audit: PASS")
    print("Common original functional exact; only two same-chart post-reader WAP buckets")


if __name__ == "__main__":
    main()


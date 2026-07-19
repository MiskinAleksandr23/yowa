#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-820 four-vertex ledger.

The checker rederives the separate anchor/covariance loops, checks nonzero
two-point paths, tests selected/omitted signs for every subset with
vector-valued response maps, verifies multiplier boundaries and a 3x3
noncommutative telescope, and reproduces the chronology-tag defect.

It does not prove an actual omitted-vertex release, target-order transport,
R-816 covariance/rho decay, matching-row closure, multiple mixing, or a
graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r820_four_vertex_chronology_transport_hostile.md"

PINNED = {
    "r820_four_vertex_chronology_transport_attack.md":
        "5ab13fcef3365c01d2d923508ad40f169bc0fc8fd5d84a38e32772f93ac30e2d",
    "verify_r820_four_vertex_chronology_transport_attack.py":
        "4ccc00d7133d7994df738f0481ca51f775f879f98eb5ad9c8bc2f7c5c9971afc",
    "four_vertex_chronology_transport_r820.sha256":
        "11dbc2726c84e08da8d1d3891a1342d07affd7dc864c6236a4fb82db1bc9a175",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vec = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def vadd(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))


def vsub(a: Vec, b: Vec) -> Vec:
    return tuple(x - y for x, y in zip(a, b))


def vmul(a: Vec, b: Vec) -> Vec:
    return tuple(x * y for x, y in zip(a, b))


def vscale(c: F, a: Vec) -> Vec:
    return tuple(c * x for x in a)


def zero(size: int) -> Vec:
    return tuple(F(0) for _ in range(size))


def expectation(a: Vec) -> F:
    return sum(a, F(0)) / len(a)


def conditional_mean(a: Vec, labels: tuple[int, ...]) -> Vec:
    sums: dict[int, F] = {}
    counts: dict[int, int] = {}
    for value, label in zip(a, labels):
        sums[label] = sums.get(label, F(0)) + value
        counts[label] = counts.get(label, 0) + 1
    means = {label: sums[label] / counts[label] for label in sums}
    return tuple(means[label] for label in labels)


def gamma(a: Vec, b: Vec, labels: tuple[int, ...]) -> Vec:
    pa = conditional_mean(a, labels)
    pb = conditional_mean(b, labels)
    return vsub(conditional_mean(vmul(a, b), labels), vmul(pa, pb))


def four_vertices(t0: Vec, t1: Vec, n0: Vec, n1: Vec):
    d0 = vsub(n0, t0)
    d1 = vsub(n1, t1)
    return d0, d1, vmul(d0, t1), vmul(n0, d1), vmul(t0, d1), vmul(d0, n1)


def check_separate_projected_loops() -> None:
    cases = (
        (
            (1, 2, -1, 3, 0, 4),
            (5, -2, 4, 1, 3, -1),
            (3, 1, 2, -2, 5, 2),
            (3, 4, 0, 2, -1, 6),
            (0, 0, 1, 1, 2, 2),
        ),
        (
            (-2, 7, 1, 0, 5, -4, 3, 8),
            (4, 1, -3, 6, 2, 0, -5, 7),
            (0, -1, 5, 2, 4, 9, 1, -2),
            (3, 6, 2, -1, 8, 1, 0, 4),
            (0, 0, 0, 1, 1, 2, 2, 2),
        ),
    )
    for raw_t0, raw_t1, raw_n0, raw_n1, labels in cases:
        t0 = tuple(map(F, raw_t0))
        t1 = tuple(map(F, raw_t1))
        n0 = tuple(map(F, raw_n0))
        n1 = tuple(map(F, raw_n1))
        d0, d1, v1, v2, v3, v4 = four_vertices(t0, t1, n0, n1)
        size = len(t0)
        assert vsub(vadd(v1, v2), vadd(v3, v4)) == zero(size)

        p = lambda value: conditional_mean(value, labels)
        anchor = vsub(
            vadd(vmul(p(d0), p(t1)), vmul(p(n0), p(d1))),
            vadd(vmul(p(t0), p(d1)), vmul(p(d0), p(n1))),
        )
        covariance = vsub(
            vadd(gamma(d0, t1, labels), gamma(n0, d1, labels)),
            vadd(gamma(t0, d1, labels), gamma(d0, n1, labels)),
        )
        projected = vsub(vadd(p(v1), p(v2)), vadd(p(v3), p(v4)))
        assert anchor == zero(size)
        assert covariance == zero(size)
        assert projected == vadd(anchor, covariance)


def check_two_point_nonzero_paths() -> None:
    labels = (0, 0)
    one = (F(1), F(1))
    x = (F(-1), F(1))
    t0, t1, d0, d1 = one, x, x, one
    n0 = vadd(t0, d0)
    n1 = vadd(t1, d1)
    _, _, v1, v2, v3, v4 = four_vertices(t0, t1, n0, n1)
    p = lambda value: conditional_mean(value, labels)

    anchor_a = vadd(vmul(p(d0), p(t1)), vmul(p(n0), p(d1)))
    cov_a = vadd(gamma(d0, t1, labels), gamma(n0, d1, labels))
    anchor_b = vadd(vmul(p(t0), p(d1)), vmul(p(d0), p(n1)))
    cov_b = vadd(gamma(t0, d1, labels), gamma(d0, n1, labels))
    assert anchor_a == anchor_b == one
    assert cov_a == cov_b == one
    assert p(vadd(v1, v2)) == p(vadd(v3, v4)) == (F(2), F(2))


def matvec(matrix: Matrix, vector: Vec) -> Vec:
    return tuple(sum((row[j] * vector[j] for j in range(len(vector))), F(0))
                 for row in matrix)


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
              for j in range(len(b[0])))
        for i in range(len(a))
    )


def madd(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x + y for x, y in zip(arow, brow))
                 for arow, brow in zip(a, b))


def msub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x - y for x, y in zip(arow, brow))
                 for arow, brow in zip(a, b))


def check_vector_transport_all_selected_sets() -> None:
    signs = (F(1), F(1), F(-1), F(-1))
    v1 = (F(2), F(-1), F(3))
    v2 = (F(0), F(4), F(-2))
    v3 = (F(5), F(1), F(0))
    # v1+v2-v3-v4=0.
    v4 = vsub(vadd(v1, v2), v3)
    vectors = (v1, v2, v3, v4)
    maps: tuple[Matrix, ...] = (
        ((F(1), F(2), F(0)), (F(-1), F(0), F(3))),
        ((F(2), F(-1), F(1)), (F(0), F(4), F(-2))),
        ((F(-3), F(0), F(2)), (F(5), F(1), F(0))),
        ((F(0), F(3), F(-1)), (F(2), F(-2), F(4))),
    )
    reference: Matrix = ((F(7), F(-1), F(2)),
                         (F(1), F(3), F(5)))

    decorated = zero(2)
    transport = zero(2)
    for sign, matrix, vector in zip(signs, maps, vectors):
        decorated = vadd(decorated, vscale(sign, matvec(matrix, vector)))
        transport = vadd(
            transport,
            vscale(sign, matvec(msub(matrix, reference), vector)),
        )
    assert decorated == transport

    indices = range(4)
    for size in range(5):
        for chosen_tuple in combinations(indices, size):
            chosen = set(chosen_tuple)
            selected = zero(2)
            omitted = zero(2)
            for index in indices:
                term = vscale(
                    signs[index], matvec(maps[index], vectors[index])
                )
                if index in chosen:
                    selected = vadd(selected, term)
                else:
                    omitted = vadd(omitted, term)
            assert selected == vadd(vscale(F(-1), omitted), transport)


def check_multiplier_boundary() -> None:
    labels = (0, 0, 0, 1, 1, 2, 2, 2)
    a = tuple(map(F, (1, -3, 5, 2, 0, 7, -1, 4)))
    f = tuple(map(F, (2, 6, -2, -4, 3, 1, 5, -3)))
    pa = conditional_mean(a, labels)
    pf = conditional_mean(f, labels)
    paf = conditional_mean(vmul(a, f), labels)
    covariance = gamma(a, f, labels)

    assert vsub(paf, vmul(pa, pf)) == covariance
    centered = conditional_mean(vmul(vsub(a, pa), vsub(f, pf)), labels)
    assert covariance == centered
    commutator = vsub(paf, vmul(a, pf))
    boundary = vadd(covariance, vmul(vsub(pa, a), pf))
    assert commutator == boundary


def check_noncommutative_telescope_3x3() -> None:
    b1: Matrix = ((F(1), F(2), F(0)),
                  (F(0), F(1), F(3)),
                  (F(2), F(-1), F(1)))
    b2: Matrix = ((F(3), F(0), F(1)),
                  (F(-2), F(1), F(0)),
                  (F(1), F(4), F(2)))
    b3: Matrix = ((F(0), F(1), F(2)),
                  (F(3), F(-1), F(0)),
                  (F(1), F(2), F(1)))
    c1: Matrix = ((F(2), F(-1), F(1)),
                  (F(1), F(0), F(2)),
                  (F(3), F(1), F(-2)))
    c2: Matrix = ((F(1), F(3), F(0)),
                  (F(0), F(2), F(-1)),
                  (F(4), F(0), F(1)))
    c3: Matrix = ((F(-1), F(2), F(1)),
                  (F(1), F(1), F(3)),
                  (F(0), F(-2), F(2)))

    left = msub(matmul(b3, matmul(b2, b1)),
                matmul(c3, matmul(c2, c1)))
    term1 = matmul(b3, matmul(b2, msub(b1, c1)))
    term2 = matmul(b3, matmul(msub(b2, c2), c1))
    term3 = matmul(msub(b3, c3), matmul(c2, c1))
    assert left == madd(madd(term1, term2), term3)


def check_chronology_tag() -> None:
    epsilon = (F(-1), F(1))
    one = (F(1), F(1))
    vertices = tuple((F(value), F(value)) for value in (10, -6, -2, 6))
    multipliers = (one, one, epsilon, epsilon)
    signs = (F(1), F(1), F(-1), F(-1))
    responses = tuple(expectation(vmul(m, v))
                      for m, v in zip(multipliers, vertices))
    selected = signs[0] * responses[0] + signs[1] * responses[1]
    omitted = signs[2] * responses[2] + signs[3] * responses[3]
    transport = sum(
        (signs[index]
         * expectation(vmul(vsub(multipliers[index], one), vertices[index])))
        for index in range(4)
    )
    assert selected == 4
    assert omitted == 0
    assert transport == 4
    assert selected == -omitted + transport


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    required = (
        "pass with scope clarification; no algebraic repair is required",
        "anchor-product loop and conditional-covariance loop vanish separately",
        "anchor value `1`, covariance value `1`, and total path value `2`",
        "r_selected=-r_omitted+d_transport",
        "the minus sign in (3.5) is correct",
        "the sign of the previsibility term in (4.3) is `pa-a`",
        "noncommuting `3 by 3` rational matrices",
        "r_omitted=o(1), d_transport=o(1)",
        "r-816 covariance/rho release; open",
        "closes only the anchor-visible scalar",
        "not a counterexample to multiple mixing",
        "matching-row compiler / universal theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "r-816 covariance/rho release; proved",
        "matching-row compiler / universal theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_separate_projected_loops()
    check_two_point_nonzero_paths()
    check_vector_transport_all_selected_sets()
    check_multiplier_boundary()
    check_noncommutative_telescope_3x3()
    check_chronology_tag()
    check_audit_scope()
    print("R820 hostile audit: PASS WITH SCOPE CLARIFICATION")
    print("Four-vertex signs/telescopes exact; all physical releases remain OPEN")


if __name__ == "__main__":
    main()


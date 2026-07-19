#!/usr/bin/env python3
"""Independent hostile checks for frozen R-760H legal moment transport."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r760_legal_rect_moment_transport.md"
AUDIT = ROOT / "audit_r760_legal_rect_moment_transport.md"
FROZEN = {
    "r760_legal_rect_moment_transport.md":
        "09aa39031ca748c102c0de70c819a86d79e4ae294bf0974a76fd9c2c95280233",
    "verify_r760_legal_rect_moment_transport.py":
        "b6c2ed2ea7707925284e9f71092df31112282ffafd8249d98b96ad91566d05f9",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dot(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    assert len(left) == len(right)
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def barycentre(
    points: tuple[tuple[Fraction, ...], ...],
    weights: tuple[Fraction, ...],
) -> tuple[Fraction, ...]:
    assert len(points) == len(weights) > 0
    assert sum(weights, Fraction(0)) == 1
    assert all(weight >= 0 for weight in weights)
    return tuple(
        sum((weight * point[j] for weight, point in zip(weights, points)),
            Fraction(0))
        for j in range(len(points[0]))
    )


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    subprocess.run(
        ["sha256sum", "-c", "legal_rect_moment_transport_r760.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r760_legal_rect_moment_transport.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_finite_box_and_farkas_signs() -> None:
    points = (
        (Fraction(0), Fraction(0)),
        (Fraction(2), Fraction(0)),
        (Fraction(0), Fraction(2)),
    )
    weights = (Fraction(1, 4), Fraction(1, 4), Fraction(1, 2))
    mean = barycentre(points, weights)
    assert mean == (Fraction(1, 2), Fraction(1))

    epsilon = (Fraction(1, 3), Fraction(1, 4))
    target = (mean[0] + Fraction(1, 3), mean[1] - Fraction(1, 5))
    assert all(abs(target[j] - mean[j]) <= epsilon[j] for j in range(2))

    # A concrete barycentre plus a symmetric error box obeys the support
    # inequality with the correction added on the right, for both signs.
    for first, second in product(range(-20, 21), repeat=2):
        c = (Fraction(first), Fraction(second))
        box_support = sum((epsilon[j] * abs(c[j]) for j in range(2)),
                          Fraction(0))
        hull_support = max(dot(c, point) for point in points)
        assert dot(c, target) <= hull_support + box_support

    # The sharp negative certificate has positive target-minus-support gap.
    legal = ((Fraction(0), Fraction(0)),
             (Fraction(1), Fraction(1)))
    bad_target = (Fraction(1, 2), Fraction(1))
    separator = (Fraction(-1, 2), Fraction(1, 2))
    assert sum(abs(value) for value in separator) == 1
    gap = dot(separator, bad_target) - max(
        dot(separator, point) for point in legal
    )
    assert gap == Fraction(1, 4)
    assert gap > Fraction(1, 5) * sum(abs(value) for value in separator)
    assert gap == Fraction(1, 4) * sum(abs(value) for value in separator)


def check_caratheodory_n_plus_one_and_complex_dimension() -> None:
    zero = (Fraction(0), Fraction(0), Fraction(0))
    basis = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    simplex = (zero,) + basis
    weights = tuple(Fraction(1, 4) for _ in simplex)
    target = barycentre(simplex, weights)
    assert target == tuple(Fraction(1, 4) for _ in range(3))

    # This interior point needs all n+1=4 vertices.  Omitting zero forces the
    # coordinate sum to one; omitting a basis vector forces one coordinate 0.
    for subset in combinations(simplex, 3):
        if zero not in subset:
            assert sum(target, Fraction(0)) != 1
        else:
            omitted_basis = tuple(vector for vector in basis if vector not in subset)
            assert len(omitted_basis) == 1
            omitted_coordinate = omitted_basis[0].index(Fraction(1))
            assert target[omitted_coordinate] != 0

    real_dimension = 7
    complex_dimension = 2 * real_dimension
    assert real_dimension + 1 == 8
    assert complex_dimension + 1 == 15


def check_closed_hull_distance_and_nonattainment() -> None:
    target = (Fraction(1, 2), Fraction(1))

    # Primal distance to the diagonal segment is exactly 1/4.
    primal = min(
        max(abs(target[0] - Fraction(k, 400)),
            abs(target[1] - Fraction(k, 400)))
        for k in range(401)
    )
    assert primal == Fraction(1, 4)

    # Exhaust the rational l1 unit diamond on a fine exact grid.  The sharp
    # dual value is attained at (-1/2,1/2).
    dual_values = []
    for first, second in product(range(-200, 201), repeat=2):
        c = (Fraction(first, 200), Fraction(second, 200))
        if sum(abs(value) for value in c) <= 1:
            hull_support = max(Fraction(0), c[0] + c[1])
            dual_values.append(dot(c, target) - hull_support)
    assert max(dual_values) == primal

    # L={1/k} has 0 in its closed convex hull, but no finite probability
    # barycentre equals 0.  Only arbitrary eta-approximation is automatic.
    for cutoff in (2, 10, 100, 1000):
        finite_points = tuple(Fraction(1, k) for k in range(1, cutoff + 1))
        assert min(finite_points) == Fraction(1, cutoff) > 0
        equal_weights = tuple(Fraction(1, cutoff) for _ in finite_points)
        assert barycentre(tuple((point,) for point in finite_points),
                          equal_weights)[0] > 0
    for power in range(1, 12):
        eta = Fraction(1, 2**power)
        point = Fraction(1, 2**power + 1)
        assert 0 < point < eta


def check_tail_quantifiers() -> None:
    # Uniform control over every possible imposed tail is sufficient but can
    # be stronger than a compiler which selects one cofinal admissible tail.
    def defect(_depth: int, tail: int) -> Fraction:
        return Fraction(0) if tail % 2 == 0 else Fraction(1, 2)

    for depth in range(1, 40):
        uniform = max(defect(depth, tail) for tail in range(2 * depth, 2 * depth + 2))
        selected_tail = 2 * depth
        assert uniform == Fraction(1, 2)
        assert defect(depth, selected_tail) == 0
    assert all(2 * (depth + 1) > 2 * depth for depth in range(1, 40))

    # Closure slack can be absorbed into one vanishing summable budget.
    closure_slack = tuple(Fraction(1, 4**n) for n in range(1, 30))
    transport_error = tuple(Fraction(1, 4**n) for n in range(1, 30))
    total = tuple(a + b for a, b in zip(closure_slack, transport_error))
    assert all(total[n + 1] <= total[n] for n in range(len(total) - 1))
    assert sum(total, Fraction(0)) < 1


def check_full_vector_triangularity_and_tightness_firewall() -> None:
    stages = 20
    grouped = {j: Fraction(2, 3) + Fraction(j, 10000)
               for j in range(1, stages + 1)}
    error = {n: Fraction(1, 4**n) for n in range(1, stages + 1)}
    means: dict[tuple[int, int], Fraction] = {}

    for n in range(1, stages + 1):
        for j in range(1, n + 1):
            sign = -1 if (n + j) % 2 else 1
            means[n, j] = grouped[j] + sign * error[n]
            assert abs(means[n, j] - grouped[j]) <= error[n]
        assert means[n, n] >= Fraction(2, 3) - error[n]

    for j in range(1, stages + 1):
        loss = max(max(Fraction(0), means[j, j] - means[n, j])
                   for n in range(j, stages + 1))
        assert loss <= 2 * error[j]

    increments = []
    for n in range(1, stages):
        increment = max(abs(means[n + 1, j] - means[n, j])
                        for j in range(1, n + 1))
        assert increment <= error[n + 1] + error[n]
        increments.append(increment)
    assert sum(increments, Fraction(0)) < 1

    # Perfect full response vectors do not prevent all first-prefix mass from
    # escaping finite sets.
    laws = {n: (n, tuple(Fraction(1) for _ in range(n)))
            for n in range(1, 100)}
    for cutoff in (2, 10, 50):
        fixed_finite_prefix = set(range(cutoff))
        assert all(laws[n][0] not in fixed_finite_prefix
                   for n in range(cutoff, 100))
        assert all(all(value == 1 for value in laws[n][1])
                   for n in range(cutoff, 100))


def check_two_bit_scope_certificate() -> None:
    configurations = tuple(product((0, 1), repeat=2))
    legal = ((0, 0), (1, 1))
    grouped_support = ((0, 1), (1, 0))

    def response(point: tuple[int, int]) -> tuple[Fraction, Fraction]:
        return (Fraction(point[0]),
                Fraction(int(bool(point[0] or point[1]))))

    for point in configurations:
        swapped = point[::-1]
        assert response(point)[1] == response(swapped)[1]
        assert (point in legal) == (swapped in legal)
        assert (point in grouped_support) == (swapped in grouped_support)

    target = barycentre(tuple(response(point) for point in grouped_support),
                        (Fraction(1, 2), Fraction(1, 2)))
    legal_vectors = tuple(response(point) for point in legal)
    assert target == (Fraction(1, 2), Fraction(1))
    assert legal_vectors == ((Fraction(0), Fraction(0)),
                             (Fraction(1), Fraction(1)))

    # Every q(u)q(v) Gram form is a square and hence PSD.
    for depth in (0, 1):
        q = tuple(response(point)[depth] for point in configurations)
        for coefficients in product(range(-2, 3), repeat=len(configurations)):
            quadratic = sum(
                Fraction(coefficients[i] * coefficients[j]) * q[i] * q[j]
                for i in range(len(q)) for j in range(len(q))
            )
            expected = sum((Fraction(coefficients[i]) * q[i]
                            for i in range(len(q))), Fraction(0)) ** 2
            assert quadratic == expected >= 0

    # Separate attainability does not give one common law.
    assert barycentre(legal_vectors,
                      (Fraction(1, 2), Fraction(1, 2)))[0] == target[0]
    assert legal_vectors[1][1] == target[1]
    for numerator in range(101):
        t = Fraction(numerator, 100)
        assert (t, t) != target


def check_scope_text() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    for marker in (
        "conv R_n(S)+product_j[-epsilon_j,epsilon_j]",
        "sum_j epsilon_j|c_j|",
        "support at most `n+1`",
        "The dimension becomes `2n`",
        "dist_infinity(g_n,closed_conv R_n(L_n(H)))",
        "up to an\narbitrarily small closure error",
        "A weaker compiler may only require",
        "the Farkas target must contain every old\nresponse",
        "uniform natural-prefix tightness / compatible branch;       OPEN",
        "not represented\nas an actual R-730 polynomial hierarchy",
        "No Rokhlin theorem and no graph counterexample is claimed",
    ):
        assert marker in primary, marker

    for marker in (
        "ACCEPT unchanged",
        "There is no missing\nminus sign",
        "The bound `n+1` is generally sharp",
        "Closed-hull membership need not be attained",
        "uniform/sequential quantifier",
        "no R-730 signed-gap catalogue",
        "not\nan obstruction for the actual arrays",
        "Uniform natural-prefix tightness",
    ):
        assert marker in audit, marker

    forbidden = (
        "actual R-749/R-730 origin\n+ -> vanishing defect along those tails;                           PROVED",
        "levelwise legal laws\n+ -> uniform natural-prefix tightness / compatible branch.        PROVED",
        "two-bit example is an actual R-730",
        "R-760H proves multiple mixing",
        "R-760H constructs a graph counterexample",
    )
    combined = primary + audit
    for marker in forbidden:
        assert marker not in combined, marker


def main() -> None:
    check_frozen_primary()
    check_finite_box_and_farkas_signs()
    check_caratheodory_n_plus_one_and_complex_dimension()
    check_closed_hull_distance_and_nonattainment()
    check_tail_quantifiers()
    check_full_vector_triangularity_and_tightness_firewall()
    check_two_bit_scope_certificate()
    check_scope_text()
    print("Independent frozen R-760H hostile audit: PASS")


if __name__ == "__main__":
    main()

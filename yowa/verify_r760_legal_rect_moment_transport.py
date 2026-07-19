#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-760H.

The checker verifies the full-vector barycentre algebra, the sharp PSD and
level-symmetric separator, sparse positive transport, response triangularity,
and the logical separation from prefix tightness.  It edits no files.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r760_legal_rect_moment_transport.md"


def dot(c, x):
    return sum((a * b for a, b in zip(c, x)), Fraction(0))


def barycentre(points, weights):
    assert len(points) == len(weights)
    assert sum(weights, Fraction(0)) == 1
    assert all(w >= 0 for w in weights)
    dimension = len(points[0])
    return tuple(sum((w * p[j] for w, p in zip(weights, points)),
                     Fraction(0))
                 for j in range(dimension))


def check_sparse_positive_transport():
    # A two-dimensional target in a triangle is represented using n+1=3
    # response vectors, exactly as in Caratheodory's support bound.
    points = ((Fraction(0), Fraction(0)),
              (Fraction(1), Fraction(0)),
              (Fraction(0), Fraction(1)))
    weights = (Fraction(1, 4), Fraction(1, 4), Fraction(1, 2))
    target = (Fraction(1, 4), Fraction(1, 2))
    assert barycentre(points, weights) == target

    # Any linear functional at a barycentre is bounded by its maximum on
    # the support, which is the easy direction of the Farkas equivalence.
    for c1, c2 in product(range(-5, 6), repeat=2):
        c = (Fraction(c1), Fraction(c2))
        assert dot(c, target) <= max(dot(c, p) for p in points)


def check_sharp_symmetric_separator():
    bits = tuple(product((0, 1), repeat=2))
    legal = ((0, 0), (1, 1))
    grouped_support = ((0, 1), (1, 0))

    def k1(pair):
        return Fraction(pair[0])

    def k2(pair):
        return Fraction(int(bool(pair[0] or pair[1])))

    def response(pair):
        return (k1(pair), k2(pair))

    # K_2, the legal set, and the grouped target law are level-exchange
    # invariant.  K_1 is a one-level prefix scalar.
    for pair in bits:
        swapped = pair[::-1]
        assert k2(pair) == k2(swapped)
        assert (pair in legal) == (swapped in legal)
        assert (pair in grouped_support) == (swapped in grouped_support)

    target = barycentre(tuple(response(p) for p in grouped_support),
                        (Fraction(1, 2), Fraction(1, 2)))
    assert target == (Fraction(1, 2), Fraction(1))
    legal_responses = tuple(response(p) for p in legal)
    assert legal_responses == ((Fraction(0), Fraction(0)),
                               (Fraction(1), Fraction(1)))

    # Each coordinate is separately attainable, but the joint vector is not.
    assert barycentre(legal_responses,
                      (Fraction(1, 2), Fraction(1, 2)))[0] == target[0]
    assert legal_responses[1][1] == target[1]
    for numerator in range(101):
        t = Fraction(numerator, 100)
        legal_mean = (t, t)
        assert legal_mean != target

    # The exact l-infinity distance is 1/4 at t=3/4.
    candidates = []
    for numerator in range(401):
        t = Fraction(numerator, 400)
        error = max(abs(target[0] - t), abs(target[1] - t))
        candidates.append((error, t))
    assert min(candidates) == (Fraction(1, 4), Fraction(3, 4))

    # Normalized Farkas separator, with equality to the dual distance.
    c = (Fraction(-1, 2), Fraction(1, 2))
    assert sum(abs(x) for x in c) == 1
    target_value = dot(c, target)
    legal_support = max(dot(c, p) for p in legal_responses)
    assert target_value == Fraction(1, 4)
    assert legal_support == 0
    assert target_value - legal_support == Fraction(1, 4)

    # With a coordinate error box of radius eps, the support correction is
    # eps*||c||_1.  eps<1/4 is still separated, eps=1/4 is sharp.
    assert target_value > legal_support + Fraction(1, 5)
    assert target_value == legal_support + Fraction(1, 4)


def check_rank_one_psd_realization():
    configurations = {
        1: ((0,), (1,)),
        2: tuple(product((0, 1), repeat=2)),
    }

    def q(depth, point):
        if depth == 1:
            return point[0]
        return int(bool(point[0] or point[1]))

    # Q(u,v)=q(u)q(v) is PSD: every integer quadratic form is a square.
    for depth, points in configurations.items():
        for coefficients in product(range(-2, 3), repeat=len(points)):
            quadratic = sum(
                coefficients[i] * coefficients[j]
                * q(depth, points[i]) * q(depth, points[j])
                for i in range(len(points))
                for j in range(len(points))
            )
            expected = sum(coefficients[i] * q(depth, points[i])
                           for i in range(len(points))) ** 2
            assert quadratic == expected
            assert quadratic >= 0
        for point in points:
            diagonal = q(depth, point) ** 2
            assert diagonal in (0, 1)


def check_full_vector_triangularity():
    stages = 14
    grouped = {j: Fraction(3, 4) + Fraction(j, 1000)
               for j in range(1, stages + 1)}
    epsilon = {n: Fraction(1, 2 ** (n + 4))
               for n in range(1, stages + 1)}
    values = {}
    for n in range(1, stages + 1):
        for j in range(1, n + 1):
            sign = -1 if (n + 2 * j) % 2 else 1
            values[n, j] = grouped[j] + sign * epsilon[n]
            assert abs(values[n, j] - grouped[j]) <= epsilon[n]

    for j in range(1, stages + 1):
        loss = max(max(Fraction(0), values[j, j] - values[n, j])
                   for n in range(j, stages + 1))
        assert loss <= 2 * epsilon[j]

    for n in range(1, stages):
        for j in range(1, n + 1):
            assert abs(values[n + 1, j] - values[n, j]) \
                <= epsilon[n + 1] + epsilon[n]


def check_current_only_failure():
    # In the separator example the current target is exactly attained at one
    # legal point and the old target is exactly attained by another legal
    # mixture, but no single law attains both.
    target = (Fraction(1, 2), Fraction(1))
    legal_responses = ((Fraction(0), Fraction(0)),
                       (Fraction(1), Fraction(1)))
    assert legal_responses[1][1] == target[1]
    assert barycentre(legal_responses,
                      (Fraction(1, 2), Fraction(1, 2)))[0] == target[0]
    assert all(barycentre(legal_responses, (1 - t, t)) != target
               for t in (Fraction(k, 100) for k in range(101)))


def check_tightness_is_separate():
    # Perfect response vectors on point laws can coexist with total escape
    # of the first coordinate from every fixed finite set.
    laws = {n: (n, tuple(Fraction(1) for _ in range(n)))
            for n in range(1, 80)}
    for n, (_, response_vector) in laws.items():
        assert len(response_vector) == n
        assert all(value == 1 for value in response_vector)

    for cutoff in range(1, 40):
        finite_prefix_set = set(range(cutoff))
        assert all(laws[n][0] not in finite_prefix_set
                   for n in range(cutoff, 80))


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "g_n=(Re G_1,...,Re G_n)",
        "R_n(p)=(Re K_1(pi_1 p),...,Re K_n(pi_n p))",
        "conv R_n(S)+product_j[-epsilon_j,epsilon_j]",
        "delta_(n,H)",
        "dist_infinity(g_n,closed_conv R_n(L_n(H)))",
        "support at most `n+1`",
        "the Farkas target must contain every old",
        "LM-R749/R730",
        "full old-response triangular laws;                    PROVED",
        "uniform natural-prefix tightness / compatible branch;       OPEN",
        "dist_infinity((1/2,1),{(t,t)})=1/4",
        "c=(-1/2,1/2)",
        "not represented\nas an actual R-730 polynomial hierarchy",
        "No Rokhlin theorem and no graph counterexample is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "vanishing full-vector legal moment defect delta_(n,H);       PROVED",
        "uniform natural-prefix tightness / compatible branch;       PROVED",
        "This finite certificate is an actual R-730",
        "R-760H proves the Rokhlin theorem",
        "R-760H constructs a graph counterexample",
        "PSD and symmetry imply (0.6)",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_sparse_positive_transport()
    check_sharp_symmetric_separator()
    check_rank_one_psd_realization()
    check_full_vector_triangularity()
    check_current_only_failure()
    check_tightness_is_separate()
    check_report_scope()
    print("R-760H legal-rectangle moment-transport checks: PASS")


if __name__ == "__main__":
    main()

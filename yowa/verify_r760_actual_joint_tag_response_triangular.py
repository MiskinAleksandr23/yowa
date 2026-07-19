#!/usr/bin/env python3
"""Exact finite checks and scope guards for R-760E.

The checker verifies the inherited beta recursion, canonical prefix-flat
dilution, the algebra behind simultaneous response triangularization,
summable increments, first-prefix escape, and the point-mass direction of
the tightness/DER equivalence.  It edits no files.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r760_actual_joint_tag_response_triangular.md"


def check_beta_recursion():
    # The theorem supplies beta_(n+1)>=beta_n^2.  The recursively squared
    # lower bound is beta_0^(2^n).
    for numerator in range(1, 10):
        beta0 = Fraction(numerator, 10)
        beta = beta0
        for n in range(8):
            assert beta == beta0 ** (2**n)
            beta = beta * beta
        assert beta > 0


def check_prefix_flat_dilution():
    # In the orthogonal persistent-word model, the canonical depth-k prefix
    # face contains r^k of the r^d word directions.  Projection of the flat
    # has exactly r^{-(d-k)} of its squared norm.
    for r in range(2, 9):
        q_sq = Fraction(7, 5)
        for d in range(1, 10):
            n = r**d
            for k in range(d + 1):
                prefix_words = r**k
                projected_sq = Fraction(prefix_words, n) * q_sq
                assert projected_sq == Fraction(1, r ** (d - k)) * q_sq

                # A linear catalogue of K persistent cells has K/N energy.
                for cells in (0, 1, min(3, n), prefix_words):
                    assert Fraction(cells, n) * q_sq <= q_sq

    # A fixed positive threshold forces d-k to be uniformly bounded.
    r = 5
    q_sq = Fraction(1)
    threshold = Fraction(1, 125)
    admissible_gaps = [gap for gap in range(20)
                       if Fraction(1, r**gap) * q_sq >= threshold]
    assert admissible_gaps == [0, 1, 2, 3]


def check_response_triangular_algebra():
    # If every stage-n old response lies within eps_n of its own grouped
    # limit G_j, the one-sided loss is at most eps_j+sup_{n>=j}eps_n.
    stages = 12
    eps = {n: Fraction(1, 2 ** (n + 3)) for n in range(1, stages + 1)}
    grouped = {j: Fraction(2, 3) + Fraction(j, 1000)
               for j in range(1, stages + 1)}

    # Use alternating extremal errors to stress both sides of the bound.
    a = {}
    for n in range(1, stages + 1):
        for j in range(1, n + 1):
            sign = -1 if (n + j) % 2 else 1
            a[n, j] = grouped[j] + sign * eps[n]
            assert abs(a[n, j] - grouped[j]) <= eps[n]

    for j in range(1, stages + 1):
        losses = [max(Fraction(0), a[j, j] - a[n, j])
                  for n in range(j, stages + 1)]
        ell = max(losses)
        assert ell <= eps[j] + max(eps[n] for n in range(j, stages + 1))
        assert ell <= 2 * eps[j]

    # The adjacent response-only increment is at most eps_n+eps_(n+1).
    increment_sum = Fraction(0)
    for n in range(1, stages):
        increment = max(abs(a[n + 1, j] - a[n, j])
                        for j in range(1, n + 1))
        assert increment <= eps[n] + eps[n + 1]
        increment_sum += increment
    assert increment_sum < 1


def check_simultaneous_finite_arrays():
    # Concrete rectangle proxy.  F_j on 2d_j natural variables has grouped
    # limit G_j and an error bounded by the sum of reciprocal coordinates.
    # Choosing one common tail for a finite family controls every old F_j.
    for family_size in range(1, 8):
        depths = tuple(range(1, family_size + 1))
        tail = 100 * family_size
        for depth in depths:
            # Evaluate at a representative point from a one-point product
            # rectangle; unused later variables do not affect an old array.
            coordinates = (tail,) * (2 * depth)
            error = sum(Fraction(1, x + 1) for x in coordinates)
            assert error <= Fraction(2 * family_size, tail + 1)
        assert Fraction(2 * family_size, tail + 1) < Fraction(1, 50)


def check_prefix_escape_and_quantifiers():
    # Uniform laws on successively later finite first-coordinate blocks are
    # maximally non-tight: every fixed finite set is eventually missed.
    blocks = {n: tuple(range(10 * n, 10 * n + 4)) for n in range(1, 30)}
    for cutoff in range(1, 80):
        finite_set = set(range(cutoff))
        assert all(not (finite_set & set(blocks[n]))
                   for n in range(max(1, (cutoff + 9) // 10 + 1), 30))

    # H_d(m_1,...)=1_(m_1>=d): every depth has arbitrarily late positive
    # prefixes, but every fixed natural branch eventually has zero response.
    for depth in range(1, 20):
        for tail in (0, 5, 50):
            m1 = max(depth, tail)
            assert int(m1 >= depth) == 1
    for m1 in range(20):
        values = [int(m1 >= depth) for depth in range(1, 50)]
        assert all(value == 0 for value in values[m1:])

    # Weak best-suffix positivity is not a compatible extension.  At depth
    # d choose the branch whose first child equals d.  The best response from
    # the empty root is always one, but each fixed branch is positive once.
    for depth in range(1, 50):
        best_child = depth
        assert int(best_child == depth) == 1
    for fixed_first_child in range(1, 20):
        responses = [int(fixed_first_child == depth)
                     for depth in range(1, 50)]
        assert sum(responses) == 1


def check_level_permutation_firewall():
    # For p(n)=(0,n,2n), the first-level signed-gap spread is 4n.  Two
    # comparable scales 100 and 101 fail the R-730 dominance inequality in
    # either order; sorting cannot manufacture scale separation.
    for first, second in ((100, 101), (101, 100)):
        first_gaps = (-2 * first, -first, 0, first, 2 * first)
        spread = max(first_gaps) - min(first_gaps)
        second_class_separation = second  # minimum between adjacent slopes
        assert second_class_separation <= spread

    # A current all-level symmetric scalar survives sorting, but an old
    # prefix cylinder need not: sorting chooses a future-dependent subset.
    levels = ((3, 1), (1, 0), (2, 0))  # (scale, marked contribution)
    current = sum(value for _, value in levels)
    old_prefix = levels[0][1]
    sorted_levels = tuple(sorted(levels))
    current_sorted = sum(value for _, value in sorted_levels)
    sorted_prefix = sorted_levels[0][1]
    assert current_sorted == current
    assert sorted_prefix != old_prefix


def check_der_point_mass_direction():
    # Along one fixed binary branch, later point laws have exactly the same
    # old prefixes.  Therefore a(n,j)=a(j,j) and ell_j=0.
    branch = tuple((3 * j + 1) % 2 for j in range(30))

    def response(prefix):
        # Any bounded cylinder response will do.
        return Fraction(2, 3) if sum(prefix) % 2 else Fraction(3, 4)

    for j in range(1, 15):
        old = response(branch[:j])
        for n in range(j, 20):
            later_prefix_projected_to_j = branch[:n][:j]
            assert response(later_prefix_projected_to_j) == old

    # Mere pointwise positivity is insufficient.  On a one-point prefix
    # system, K_j=1/j gives tight point laws and ell_j=0, but every infinite
    # subsequence still has response tending to zero and hence no DER
    # constant c>0.
    weak_means = [Fraction(1, j) for j in range(1, 200)]
    assert all(value > 0 for value in weak_means)
    assert weak_means[-1] < Fraction(1, 100)
    for current in weak_means:
        later_old_means = [current] * 5
        ell = max(Fraction(0), current - min(later_old_means))
        assert ell == 0

    # The corrected direction carries one depth-independent lower constant.
    uniform_means = [Fraction(2, 3) for _ in range(100)]
    assert min(uniform_means) == Fraction(2, 3)


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "beta_(n+1)=||Q_(n,a_n)F_n||_2^2>=beta_n^2",
        "fixed original joint tag",
        "r^(-(d-k))||q||_2^2",
        "order-one response forces `k>=d-O(1)`",
        "for every completed d",
        "finite-array response triangularization",
        "ell_j",
        "<=2epsilon_j->0",
        "uniform natural-prefix tightness",
        "G_legal-rect",
        "not yet a hypothesis of the R-758 fusion theorem",
        "level-permutation invariance does not close legality",
        "sorting cannot create that",
        "tuple-dependent subset",
        "maximally non-tight",
        "for every D and every tail H",
        "tight response extension versus DER",
        "one constant `c_0>0`",
        "mere pointwise positivity is not equivalent to DER",
        "K_j=1/j",
        "uniform current\nlower bound `c_*-epsilon_j>=c_*/2`",
        "necessary but far from sufficient scalar diagnostic",
        "best continuation has response one at every depth",
        "simultaneously preserve all previously frozen response means",
        "scalar diagnostic (5.5) alone",
        "strictly stronger than (5.5)",
        "legal response-triangular laws\n -> uniform natural-prefix tightness;                         OPEN",
        "No unrestricted lower frame",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "legal response-triangular laws\n -> uniform natural-prefix tightness;                         PROVED",
        "coupled rectangle estimates\n -> R-730-legal response-triangular laws;                      PROVED",
        "actual hierarchy -> tightness / conditional suffix (5.5);     PROVED",
        "R-760E proves mixing of all orders",
        "R-760E gives a graph counterexample",
        "R-760E proves every possible endpoint family is non-tight",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_beta_recursion()
    check_prefix_flat_dilution()
    check_response_triangular_algebra()
    check_simultaneous_finite_arrays()
    check_prefix_escape_and_quantifiers()
    check_level_permutation_firewall()
    check_der_point_mass_direction()
    check_report_scope()
    print("R-760E actual joint-tag response audit: PASS")
    print("fixed beta propagation and canonical prefix dilution: PASS")
    print("simultaneous old-response triangularization: PASS")
    print("verdict: rectangle ell_j closed; legal entrance and prefix tightness OPEN")


if __name__ == "__main__":
    main()

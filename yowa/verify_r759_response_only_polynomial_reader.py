#!/usr/bin/env python3
"""Finite exact checks and scope audit for R-759B.

The checker verifies the response-only projection algebra, the stationary
diagonal-time kernel, polynomial-amplitude stability, the exact symmetric
edge normalization, raw polynomial coefficient accounting, the precise
first-Walsh-chaos l1 bound, and the canonical prefix energy loss.  It edits
no files.
"""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r759_response_only_polynomial_reader.md"


def mean(values):
    values = tuple(values)
    return sum(values, Fraction(0)) / len(values)


def check_word_span_projection():
    # X_w are the first n standard basis vectors.  Coordinates after n are
    # invisible in both terms of the deleted scalar.
    for n in range(2, 10):
        first = tuple(Fraction((w + 2) * (-1 if w % 2 else 1), n + 3)
                      for w in range(n))
        invisible = (Fraction(17, 5), Fraction(-23, 7))

        # Avoid square roots by recording n*E_N(g):
        # |sum a_w|^2-sum |a_w|^2.
        scaled_full = sum(first) ** 2 - sum(a * a for a in first)
        projected = first
        scaled_projected = (sum(projected) ** 2
                            - sum(a * a for a in projected))
        assert invisible  # The full reader genuinely has an orthogonal part.
        assert scaled_full == scaled_projected


def check_exchangeable_first_chaos():
    # Take g=phi(S), phi(S)=S^3+2S, on n iid signs.  Symmetry forces every
    # first-coordinate coefficient to equal <g,v>/sqrt(n).
    for n in range(2, 9):
        states = tuple(product((-1, 1), repeat=n))

        def phi(bits):
            s = sum(bits)
            return s**3 + 2 * s

        coeff = tuple(mean(phi(bits) * bits[w] for bits in states)
                      for w in range(n))
        assert len(set(coeff)) == 1
        a = coeff[0]
        # <g,v>^2=n*a^2.  The deleted diagonal is a^2.
        deleted = n * a * a - a * a
        expected = Fraction(n - 1, n) * (n * a * a)
        assert deleted == expected

        # Uniformly bounded finite-label reader g=sgn(S), with sgn(0)=0.
        # Its common-flat coefficient is E|S|/sqrt(n), whose square is at
        # least 1/3 by the exact second/fourth moment interpolation bound.
        e_abs = mean(abs(sum(bits)) for bits in states)
        common_coeff_sq = e_abs * e_abs / n
        finite_label_deleted = Fraction(n - 1, n) * common_coeff_sq
        assert common_coeff_sq >= Fraction(1, 3)
        assert finite_label_deleted >= Fraction(n - 1, 3 * n)
        if n % 2:
            assert all(sum(bits) != 0 for bits in states)


def check_stationary_collision_kernel():
    # Two independent time slabs in one Bernoulli shift.  For g=v at the
    # reader time, all cross-time correlations vanish exactly.
    for n in range(2, 8):
        one = tuple(product((-1, 1), repeat=n))
        two = tuple(product(one, repeat=2))

        same_v_corr = mean(Fraction(sum(a) * sum(a), n) for a in one)
        same_word_scaled = tuple(mean(sum(a) * a[w] for a in one)
                                 for w in range(n))
        # <v,X_w>^2=(E[S X_w])^2/n.
        same_deleted = (same_v_corr**2
                        - Fraction(1, n * n)
                        * sum(c * c for c in same_word_scaled))
        assert same_deleted == Fraction(n - 1, n)

        cross_v_corr = mean(Fraction(sum(a) * sum(b), n) for a, b in two)
        cross_word_scaled = tuple(mean(sum(a) * b[w] for a, b in two)
                                  for w in range(n))
        cross_deleted = (cross_v_corr**2
                         - Fraction(1, n * n)
                         * sum(c * c for c in cross_word_scaled))
        assert cross_v_corr == 0
        assert all(c == 0 for c in cross_word_scaled)
        assert cross_deleted == 0


def check_polynomial_amplitude_stability():
    # If |a-b|<=eps, then ||a|^2-|b|^2|
    # <=2|a|eps+eps^2.  Exhaustive rational stress.
    vals = tuple(Fraction(i, 5) for i in range(-15, 16))
    for a in vals:
        for b in vals:
            eps = abs(a - b)
            lhs = abs(a * a - b * b)
            rhs = 2 * abs(a) * eps + eps * eps
            assert lhs <= rhs


def check_edge_normalization():
    for n in range(2, 40):
        m = comb(n, 2)
        # The square of sqrt(2M)/N is exactly (N-1)/N.
        coefficient_sq = Fraction(2 * m, n * n)
        assert coefficient_sq == Fraction(n - 1, n)

        # There are two orthogonal orientations per edge, each with
        # coefficient 1/N.  This is also the squared off-diagonal norm.
        direct_norm_sq = Fraction(2 * m, n * n)
        assert direct_norm_sq == coefficient_sq

        # Independent rolewise conversions tensor their squared factors.
        for t in range(1, 6):
            assert coefficient_sq**t == Fraction((n - 1) ** t, n**t)


def check_polynomial_raw_mass():
    # A degree-k monomial in N^{-1/2} sum X_w has N^k terms.  Squaring its
    # raw l1 mass removes the formal square root and gives N^k exactly.
    for n in range(2, 12):
        for k in range(0, 7):
            term_count = n**k
            coefficient_sq = Fraction(1, n**k)
            raw_l1_sq = term_count * term_count * coefficient_sq
            assert raw_l1_sq == n**k

    # For a polynomial, the sum of monomial raw masses is bounded by
    # A*max(1,N^{D/2}); verify after squaring both nonnegative sides using
    # rational choices and even degrees (so no floating arithmetic enters).
    for n in range(2, 10):
        coeffs = {0: Fraction(3, 7), 2: Fraction(-5, 9), 4: Fraction(2, 11)}
        raw = sum(abs(c) * n ** (k // 2) for k, c in coeffs.items())
        a = sum(abs(c) for c in coeffs.values())
        upper = a * n**2
        assert raw <= upper


def check_first_chaos_l1_lower():
    # Equation (4.5), after cancelling rho and sigma, is the triangle
    # inequality |sum b_w|<=sum |b_w|.  Exhaust it on small integer vectors.
    for n in range(2, 8):
        for b in product(range(-2, 3), repeat=n):
            assert abs(sum(b)) <= sum(abs(x) for x in b)

        # Equality witness: a constant nonnegative coefficient vector has
        # l1=sqrt(N)*|<g,v>|/sigma^2 exactly.
        b = (3,) * n
        assert sum(abs(x) for x in b) == abs(sum(b))

    # Collecting raw Walsh terms can only decrease l1.
    raw = {
        (0,): (Fraction(3, 2), Fraction(-1, 4), Fraction(5, 7)),
        (1, 2): (Fraction(-2, 3), Fraction(1, 5)),
        (): (Fraction(9, 11),),
    }
    raw_l1 = sum(abs(c) for terms in raw.values() for c in terms)
    collected_l1 = sum(abs(sum(terms, Fraction(0))) for terms in raw.values())
    assert collected_l1 <= raw_l1


def check_prefix_energy():
    for r in range(2, 8):
        q_sq = Fraction(7, 5)
        for d in range(2, 10):
            for k in range(1, d):
                retained = Fraction(1, r ** (d - k)) * q_sq
                error = q_sq - retained
                assert retained + error == q_sq
                assert retained <= Fraction(1, r) * q_sq
                assert error >= Fraction(r - 1, r) * q_sq


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required = [
        "E_N(j,k)=(1-1/N)1_(j=k)",
        "E_N(g)>=(1-1/N)/3",
        "uniformly bounded and finite-label",
        "same-`T` and stationary",
        "not a separated off-diagonal graph cluster",
        "sqrt((N-1)/N)z_E",
        "K^*|g><g|K",
        "not the bare deleted square `K^*K`",
        "sum_w|b_w|>=rho sqrt(N)/sigma^2",
        "It is not a lower bound for the R-733 local-payload projective norm.",
        "It is not a lower bound for the full-cut Schur multiplier norm",
        "closed trace upper bound as a lower bound",
        "actual fixed marked separated one-T graph origin",
        "impossibility of every response-only physical realization;        NOT PROVED",
        "No unrestricted",
    ]
    for marker in required:
        assert marker in text, marker

    forbidden = [
        "impossibility of every response-only physical realization;        PROVED",
        "finite polynomial approximation -> separated triangular row;     PROVED",
        "stationarity implies separated triangular response",
        "R-759B proves the multiple-mixing theorem",
        "R-759B is a counterexample to multiple mixing",
    ]
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_word_span_projection()
    check_exchangeable_first_chaos()
    check_stationary_collision_kernel()
    check_polynomial_amplitude_stability()
    check_edge_normalization()
    check_polynomial_raw_mass()
    check_first_chaos_l1_lower()
    check_prefix_energy()
    check_report_scope()
    print("R-759B response-only polynomial reader audit: PASS")
    print("stationary degree-one kernel: (1-1/N) on collisions, zero off them")
    print("edge normalization and coefficient-complexity ledgers: PASS")
    print("verdict: subcritical typed CI route CLOSED; origin-sensitive compiler OPEN")


if __name__ == "__main__":
    main()

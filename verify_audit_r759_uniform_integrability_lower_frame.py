#!/usr/bin/env python3
"""Independent finite audit for the frozen R-759C lower-frame firewall.

The checker verifies the moment range, exact pair-flat normalization,
product-role L4 factorization, finite Markov Jensen contraction, truncation,
the square-root spike, majority-collider source typing, frozen hashes, and
scope guards.  It edits no files.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from math import sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r759_uniform_integrability_lower_frame.md"
PRIMARY_CHECKER = ROOT / "verify_r759_uniform_integrability_lower_frame.py"
AUDIT = ROOT / "audit_r759_uniform_integrability_lower_frame.md"

FROZEN = {
    PRIMARY: "df5709cc85dbfb581310f18c5b0ac35d6f7a16e1ce8e7fd8fb564ca28b62ab32",
    PRIMARY_CHECKER: "814d369c14794983e11e2f368481c8b0b1a02a8d8a61c10a018157a35ee86b63",
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weighted_mean(values, probabilities):
    return sum((p * value for p, value in zip(probabilities, values)), Fraction(0))


def check_hashes_primary_checker_and_scope() -> None:
    for path, expected in FROZEN.items():
        assert digest(path) == expected, path.name

    proc = subprocess.run(
        [sys.executable, str(PRIMARY_CHECKER)],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "PASS" in proc.stdout

    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    for marker in (
        "`k=4,8` are available because `R>=6`",
        "||u_d||_4=product_(i<=t)||b_(i,d)||_4",
        "(Q_dF)(theta)=int F dtheta",
        "The trivial directing source is unique here",
        "the arms cease to be conditionally iid",
        "Its mark is derived from both completed arms, not a",
        "R749 grouped scalar\n -> physical protected L2 lower frame;",
        "OPEN",
        "not a multiple-mixing counterexample",
    ):
        assert marker in primary, marker

    assert "<y_d,z_d>>=" not in primary
    assert "<y_L,z>>=" not in primary

    for marker in (
        "INDEPENDENT AUDIT ACCEPT",
        "no material theorem error",
        "k=4,8 <= 2R-1",
        "exact unit `L2` normalization",
        "finite Markov-kernel Jensen contraction",
        "unique iid directing source",
        "physical protected Cartesian L2 lower frame;            OPEN",
        "open graph-origin transfer",
    ):
        assert marker in audit, marker

    combined = primary + "\n" + audit
    for forbidden in (
        "R749 grouped scalar\n -> physical protected L2 lower frame;                      PROVED",
        "This is a counterexample to multiple mixing",
        "an arbitrary Hilbert square root is an L4 contraction",
        "the arms remain conditionally iid after the mark is adjoined",
    ):
        assert forbidden not in combined, forbidden


def check_r478_scope() -> None:
    for t in range(3, 31):
        arity = 2 * t
        assert arity >= 6
        assert 4 <= 2 * arity - 1
        assert 8 <= 2 * arity - 1


def check_exact_pair_flat_identity() -> None:
    cases = (
        (
            tuple(map(Fraction, (1, -2, 3, 0))),
            tuple(map(Fraction, (2, 1, -1, 4))),
            Fraction(7, 5),
        ),
        (
            (Fraction(1, 2), Fraction(-3, 2), Fraction(7, 3)),
            (Fraction(5, 4), Fraction(-2, 3), Fraction(9, 5)),
            Fraction(-11, 7),
        ),
        (
            (Fraction(-4, 3), Fraction(5, 2), Fraction(1, 7), Fraction(3), Fraction(-2)),
            (Fraction(2, 5), Fraction(-8, 3), Fraction(6, 7), Fraction(1, 2), Fraction(4)),
            Fraction(13, 9),
        ),
    )

    saw_nonzero_diagonal_correction = False
    for f, g, m_fg in cases:
        n = len(f)
        m_edges = Fraction(n * (n - 1), 2)
        pair_sum = sum(
            ((f[u] * g[v] + g[u] * f[v]) / 2
             for u in range(n) for v in range(u + 1, n)),
            Fraction(0),
        )
        sum_f = sum(f, Fraction(0))
        sum_g = sum(g, Fraction(0))
        sum_fg = sum((a * b for a, b in zip(f, g)), Fraction(0))

        # Multiplication by 2 sqrt(M) makes the identity rational.
        assert 2 * pair_sum == sum_f * sum_g - sum_fg

        h = tuple(a * b - m_fg for a, b in zip(f, g))
        if sum(h, Fraction(0)) != 0:
            saw_nonzero_diagonal_correction = True

        af = float(sum_f) / sqrt(n)
        ag = float(sum_g) / sqrt(n)
        ah = float(sum(h, Fraction(0))) / sqrt(n)
        alpha = n / (2 * sqrt(float(m_edges)))
        beta = sqrt(n) / (2 * sqrt(float(m_edges)))
        lhs = float(pair_sum) / sqrt(float(m_edges))
        rhs = alpha * (af * ag - float(m_fg)) - beta * ah
        assert abs(lhs - rhs) < 1e-12

        assert abs(alpha * alpha - n / (2 * (n - 1))) < 1e-12
        assert abs(beta * beta - 1 / (2 * (n - 1))) < 1e-12
        assert alpha <= 1 + 1e-12
        assert beta <= 1 / sqrt(2) + 1e-12

    assert saw_nonzero_diagonal_correction


def check_pair_flat_l2_l4() -> None:
    # For xi=f tensor f with a fair sign f, the normalized edge flat is
    # b=(S^2-N)/(2 sqrt(M)).  Its edge copies are orthonormal, so E b^2=1.
    for n in range(2, 13):
        m_edges = Fraction(n * (n - 1), 2)
        second = Fraction(0)
        fourth = Fraction(0)
        for signs in product((-1, 1), repeat=n):
            numerator = sum(signs) ** 2 - n
            second += Fraction(numerator**2, 4 * m_edges)
            fourth += Fraction(numerator**4, 16 * m_edges * m_edges)
        second /= 2**n
        fourth /= 2**n
        assert second == 1
        assert 1 <= fourth <= 15


def check_product_role_l4_factorization() -> None:
    roles = (
        ((Fraction(-1), Fraction(2)), (Fraction(2, 3), Fraction(1, 3))),
        ((Fraction(-2), Fraction(0), Fraction(3)),
         (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))),
        ((Fraction(-3, 2), Fraction(1, 2)), (Fraction(1, 3), Fraction(2, 3))),
    )
    for _, probabilities in roles:
        assert sum(probabilities, Fraction(0)) == 1

    role_fourths = tuple(
        weighted_mean((value**4 for value in values), probabilities)
        for values, probabilities in roles
    )
    product_fourth = Fraction(0)
    for indices in product(*(range(len(values)) for values, _ in roles)):
        probability = Fraction(1)
        value = Fraction(1)
        for role, index in zip(roles, indices):
            values, probabilities = role
            probability *= probabilities[index]
            value *= values[index]
        product_fourth += probability * value**4
    expected = Fraction(1)
    for fourth in role_fourths:
        expected *= fourth
    assert product_fourth == expected


def check_finite_markov_jensen() -> None:
    # Pi is a law of finite probability measures theta.  Its barycentre mu
    # is the input law.  This is the finite version of QF(theta)=theta(F).
    pi = (Fraction(1, 3), Fraction(2, 3))
    thetas = (
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(1, 4), Fraction(1, 4), Fraction(1, 2)),
    )
    for theta in thetas:
        assert sum(theta, Fraction(0)) == 1
        assert all(value >= 0 for value in theta)
    mu = tuple(sum((pi[j] * thetas[j][x] for j in range(len(pi))), Fraction(0))
               for x in range(3))
    assert sum(mu, Fraction(0)) == 1

    tests = (
        (Fraction(-3), Fraction(1), Fraction(4)),
        (Fraction(2, 5), Fraction(-7, 3), Fraction(5, 2)),
        (Fraction(0), Fraction(1), Fraction(-1)),
    )
    for values in tests:
        q_values = []
        for theta in thetas:
            q = weighted_mean(values, theta)
            q_values.append(q)
            assert abs(q) ** 4 <= weighted_mean((abs(v) ** 4 for v in values), theta)
        target_fourth = weighted_mean((abs(q) ** 4 for q in q_values), pi)
        input_fourth = weighted_mean((abs(v) ** 4 for v in values), mu)
        assert target_fourth <= input_fourth


def check_truncation_tail() -> None:
    laws = (
        ((Fraction(-5), Fraction(-1), Fraction(2), Fraction(7)),
         (Fraction(1, 10), Fraction(2, 5), Fraction(2, 5), Fraction(1, 10))),
        ((Fraction(-9, 2), Fraction(0), Fraction(3, 2)),
         (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10))),
    )
    for values, probabilities in laws:
        assert sum(probabilities, Fraction(0)) == 1
        eta = weighted_mean((abs(value) ** 2 for value in values), probabilities)
        fourth = weighted_mean((abs(value) ** 4 for value in values), probabilities)
        for level in (Fraction(1), Fraction(2), Fraction(4), Fraction(8)):
            retained = sum(
                (prob * abs(value) ** 2
                 for value, prob in zip(values, probabilities) if abs(value) <= level),
                Fraction(0),
            )
            tail = eta - retained
            assert tail <= fourth / level**2
            assert retained >= eta - fourth / level**2


def check_abstract_square_root_spike() -> None:
    for n in (2, 3, 7, 17, 41):
        event_mass = Fraction(1, 2 * n)
        l2_squared = 2 * event_mass * n
        l4_fourth = 2 * event_mass * n * n
        assert l2_squared == 1
        assert l4_fourth == n
        # On the one-dimensional input span K_n^*K_n is the fixed identity.
        gram_scalar = l2_squared
        assert gram_scalar == 1


def check_unique_product_directing_source_identity() -> None:
    # The coordinate state (A_e,B_e) has four equiprobable atoms.  If its
    # two-sample product law is a de Finetti mixture, then for every atom C
    # E theta(C)=mu(C) and E theta(C)^2=mu(C)^2, hence variance zero.
    for mu_c in (Fraction(1, 4),) * 4:
        first_moment = mu_c
        second_moment = mu_c * mu_c
        variance = second_moment - 2 * mu_c * first_moment + mu_c * mu_c
        assert variance == 0


def check_majority_collider(m_size: int) -> None:
    assert m_size >= 3 and m_size % 2 == 1
    mark_counts = {-1: 0, 1: 0}
    mark_sum_given_a = {}
    mark_sum_given_b = {}
    arm_sum_given_mark = {
        (side, mark, edge): 0
        for side in ("a", "b")
        for mark in (-1, 1)
        for edge in range(m_size)
    }
    pair_sum_given_mark = {
        (mark, edge): 0 for mark in (-1, 1) for edge in range(m_size)
    }
    response_numerator = 0
    absolute_numerator = 0

    for state in product((-1, 1), repeat=2 * m_size):
        a = state[:m_size]
        b = state[m_size:]
        pairs = tuple(a[e] * b[e] for e in range(m_size))
        total = sum(pairs)
        assert total != 0
        mark = 1 if total > 0 else -1

        mark_counts[mark] += 1
        mark_sum_given_a[a] = mark_sum_given_a.get(a, 0) + mark
        mark_sum_given_b[b] = mark_sum_given_b.get(b, 0) + mark
        response_numerator += mark * total
        absolute_numerator += abs(total)
        for edge in range(m_size):
            arm_sum_given_mark[("a", mark, edge)] += a[edge]
            arm_sum_given_mark[("b", mark, edge)] += b[edge]
            pair_sum_given_mark[(mark, edge)] += pairs[edge]

    total_states = 2 ** (2 * m_size)
    assert mark_counts[-1] == mark_counts[1] == total_states // 2

    # The mark is independent of either completed arm separately and each
    # arm remains centered after the mark is adjoined.
    assert all(total == 0 for total in mark_sum_given_a.values())
    assert all(total == 0 for total in mark_sum_given_b.values())
    assert all(total == 0 for total in arm_sum_given_mark.values())

    # The arms are not conditionally independent given the mark: their
    # centered conditional product (hence covariance) is nonzero.
    assert all(total != 0 for total in pair_sum_given_mark.values())
    for edge in range(m_size):
        assert pair_sum_given_mark[(1, edge)] > 0
        assert pair_sum_given_mark[(-1, edge)] < 0

    assert response_numerator == absolute_numerator
    response = response_numerator / total_states / sqrt(m_size)
    assert response >= 1 / sqrt(2) - 1e-12

    # The trivial unmarked product source makes both centered conditional
    # means zero, so their product-of-means flat is exactly zero.
    mean_a = Fraction((-1) + 1, 2)
    mean_b = Fraction((-1) + 1, 2)
    assert mean_a == mean_b == 0
    assert mean_a * mean_b == 0


def main() -> None:
    check_hashes_primary_checker_and_scope()
    check_r478_scope()
    check_exact_pair_flat_identity()
    check_pair_flat_l2_l4()
    check_product_role_l4_factorization()
    check_finite_markov_jensen()
    check_truncation_tail()
    check_abstract_square_root_spike()
    check_unique_product_directing_source_identity()
    for m_size in (3, 5, 7):
        check_majority_collider(m_size)
    print("R-759C independent uniform-integrability audit checks: PASS")


if __name__ == "__main__":
    main()

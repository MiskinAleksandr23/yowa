#!/usr/bin/env python3
"""Finite checks for R-558's triangular Hoeffding audit.

Only the standard library is used.  The finite asymmetric incidence
checks are exact Fractions; floating point is used only for the displayed
large-R asymptotic convergence.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, exp, factorial, lgamma, log, log1p


def falling(n: int, k: int) -> int:
    out = 1
    for j in range(k):
        out *= n - j
    return out


def check_ordered_normalization() -> None:
    for n in range(3, 11):
        for k in range(1, n + 1):
            m = comb(n, k)
            nk = falling(n, k)
            # Squared coefficient in M^{-1/2} e_k after ordered lifting.
            subset_coeff_sq = Fraction(1, m * factorial(k) ** 2)
            injection_coeff_sq = Fraction(1, factorial(k) * nk)
            assert subset_coeff_sq == injection_coeff_sq

            # alpha^2=(N)_k/N^k gives the normalized Hermite squarefree
            # coefficient: alpha C has e_k-coefficient sqrt(k!)/N^(k/2).
            alpha_sq = Fraction(nk, n**k)
            assert alpha_sq / m == Fraction(factorial(k), n**k)


def two_point_moment_to_even_power(
    theta: Fraction, degree: int, payload_power: int
) -> Fraction:
    """Return (E xi_theta^degree)^payload_power exactly.

    The centered variance-one two-point variable is
    (I-theta)/sqrt(theta(1-theta)).  We use an even payload_power, so all
    square roots disappear.
    """

    assert payload_power % 2 == 0
    one = Fraction(1)
    numerator = theta * (one - theta) ** degree
    numerator += (one - theta) * (-theta) ** degree
    denominator_base = theta * (one - theta)
    exponent = degree * payload_power // 2
    return numerator**payload_power / denominator_base**exponent


def exact_incidence_moment(
    n_addresses: int, k: int, p: int, s: int, theta: Fraction
) -> tuple[Fraction, Fraction]:
    assert p % 2 == 0 and s % 2 == 0
    subsets = tuple(combinations(range(n_addresses), k))
    m = len(subsets)
    total = Fraction(0)
    for chosen in product(subsets, repeat=p):
        degrees = [0] * n_addresses
        for subset in chosen:
            for w in subset:
                degrees[w] += 1
        term = Fraction(1)
        for degree in degrees:
            term *= two_point_moment_to_even_power(theta, degree, s)
        total += term
    moment = total / (m ** (p // 2))
    mu_p_to_s = two_point_moment_to_even_power(theta, p, s)
    repeated = Fraction(m, m ** (p // 2)) * mu_p_to_s**k
    return moment, repeated


def check_asymmetric_incidence() -> None:
    theta = Fraction(1, 5)
    # All moments of degree >=2 are nonnegative; degree one is zero.
    for degree in range(0, 9):
        value = two_point_moment_to_even_power(theta, degree, 2)
        if degree == 1:
            assert value == 0
        else:
            assert value > 0

    for p in (4, 6):
        moment, repeated = exact_incidence_moment(4, 2, p, 2, theta)
        assert moment >= repeated > 0
        print(
            "exact incidence",
            "p=", p,
            "moment=", moment,
            "repeated=", repeated,
        )


def check_late_base() -> None:
    ell0 = 31
    assert (ell0 - 1) % 6 == 0
    power = (ell0 - 1) // 6
    for r in (16, 31, 100, 1000):
        n = 3 * r - 3
        base = Fraction(n * n, r**power)
        assert base <= Fraction(9, r**3)
        assert base < 1


def check_singleton_typing() -> None:
    p, k = 4, 2
    groups = [tuple(range(j * k, (j + 1) * k)) for j in range(p)]
    assert all(len(set(group)) == k for group in groups)
    degrees = {}
    for group in groups:
        for w in group:
            degrees[w] = degrees.get(w, 0) + 1
    n = p * k
    q_full = n - len(degrees)
    assert q_full == 0 and set(degrees.values()) == {1}

    # Distinct full words can have a suffix partition of deficit one.
    full_words = [(j, 0 if j < 2 else j - 1) for j in range(n)]
    assert len(set(full_words)) == n
    suffix_blocks = len({word[1] for word in full_words})
    q_suffix = n - suffix_blocks
    assert q_suffix == 1

    # A bilateral time list remains injective after sign reversal.
    times = (-11, -4, 0, 3, 9, 17, 28, 41)
    assert len(set(times)) == n
    assert len(set(-t for t in times)) == n


def gaussian_even_norm(p: int) -> float:
    moment = 1
    for j in range(1, p, 2):
        moment *= j
    return moment ** (1.0 / p)


def asymmetric_norm(theta: float, p: int) -> float:
    moment = theta * ((1.0 - theta) / theta) ** (p / 2)
    moment += (1.0 - theta) * (theta / (1.0 - theta)) ** (p / 2)
    return moment ** (1.0 / p)


def log_binomial_on_diagonal(log_n: float, k: int) -> float:
    # Here log_n is at least about 100, so this correction is tiny, but
    # retain it to audit the exact (N)_k rather than silently use N^k.
    n_float = exp(log_n)
    correction = sum(log1p(-j / n_float) for j in range(k))
    return k * log_n + correction - lgamma(k + 1)


def check_asymptotic_obstruction() -> None:
    theta = 0.01
    for p in (4, 6):
        m_p = gaussian_even_norm(p)
        b_p = asymmetric_norm(theta, p)
        assert b_p > m_p
        c_gaussian = 2.0 * p / (p - 2.0) * log(m_p)
        target = 3.0 / p * log(b_p / m_p)
        assert target > 0

        values = []
        for r in (100, 200, 300):
            k = (3 * r - 3) // p
            s = r - 1
            log_n = c_gaussian * r
            log_m = log_binomial_on_diagonal(log_n, k)
            # repeated-subset lower bound minus the hypercontractive
            # upper bound log A <= (k/2)log(p-1)
            lower = (1.0 / p - 0.5) * log_m
            lower += k * s * log(b_p)
            lower -= 0.5 * k * log(p - 1.0)
            values.append(lower / (r * r))
        assert values[-1] > 0
        assert abs(values[-1] - target) < 0.03
        print(
            "asymptotic obstruction",
            "p=", p,
            "finite=", f"{values[-1]:.12f}",
            "limit=", f"{target:.12f}",
        )


def main() -> None:
    check_ordered_normalization()
    check_asymmetric_incidence()
    check_late_base()
    check_singleton_typing()
    check_asymptotic_obstruction()
    print("R-558 triangular Hoeffding checks: PASS")


if __name__ == "__main__":
    main()

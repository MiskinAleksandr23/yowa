#!/usr/bin/env python3
"""Exact finite ledgers for R-608's tower-painted pressure cusp.

The finite cyclic word below checks stationarity and the Fourier-square
identity only.  It is deliberately periodic and is not used to claim
mixing.  Mixing, zero entropy, and invertibility in R-608 come from the
explicit staircase host and factor argument.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import factorial, log


def check_staircase_parameters(stages: int = 14) -> None:
    """Check the exact cut/spacer/finite-measure ledger."""

    height = 1
    width_ratio = Fraction(1)  # w_n / w_0
    column_mass_ratio = Fraction(1)
    added_mass_ratio = Fraction(0)

    for n in range(stages):
        cuts = n + 2
        assert width_ratio == Fraction(1, factorial(n + 1))
        assert height >= factorial(n + 1)

        # Restricted growth for the chosen staircase is bounded above by
        # (n+2)^2/(n+1)!, which tends to zero.
        restricted_growth = Fraction(cuts * cuts, height)
        factorial_bound = Fraction(cuts * cuts, factorial(n + 1))
        assert restricted_growth <= factorial_bound

        spacer_count = cuts * (cuts - 1) // 2
        next_height = cuts * height + spacer_count
        next_width_ratio = width_ratio / cuts
        next_column_mass_ratio = next_height * next_width_ratio

        increment = next_column_mass_ratio - column_mass_ratio
        expected_increment = Fraction(1, 2 * factorial(n))
        assert increment == expected_increment

        added_mass_ratio += increment
        assert added_mass_ratio == sum(
            (Fraction(1, 2 * factorial(j)) for j in range(n + 1)),
            Fraction(0),
        )

        height = next_height
        width_ratio = next_width_ratio
        column_mass_ratio = next_column_mass_ratio

    # A numerical check of the explicit restricted-growth convergence.
    bounds = [
        (n + 2) ** 2 / factorial(n + 1)
        for n in range(4, stages + 10)
    ]
    assert bounds[-1] < bounds[0]
    assert bounds[-1] < 1e-8
    print("staircase cut/spacer, finite-mass, and restricted-growth ledger: PASS")


def tower_parameters(n: int) -> tuple[Fraction, Fraction, Fraction]:
    """Return support mass, base mass, and N-run event mass."""

    delta = Fraction(1, 4 * n * (n + 1))
    beta = delta / (2 * n)
    q = n * beta
    return delta, beta, q


def check_all_scale_painting(max_n: int = 200) -> None:
    """Check exact tower masses and every starting-window inclusion."""

    total = Fraction(0)
    for n in range(1, max_n + 1):
        delta, beta, q = tower_parameters(n)
        assert beta == Fraction(1, 8 * n * n * (n + 1))
        assert q == Fraction(1, 8 * n * (n + 1))
        assert 2 * n * beta == delta

        # Abstract height-2N tower.  Starting in levels 0,...,N-1 keeps
        # the full length-N future inside painted levels 0,...,2N-1.
        painted_levels = set(range(2 * n))
        for starting_level in range(n):
            window = set(range(starting_level, starting_level + n))
            assert window <= painted_levels

        total += delta

    # Sum_{n<=M} 1/[n(n+1)] = M/(M+1).
    assert total == Fraction(max_n, 4 * (max_n + 1))
    assert Fraction(1, 4) - total == Fraction(1, 4 * (max_n + 1))
    print("all-scale tower painting and summable union budget: PASS")


def check_pressure_sandwich() -> None:
    """Check the one-sign, Fourier-square, and r-product error terms."""

    theta = 0.37
    for role_count in (1, 2, 3, 7):
        previous_gap = None
        for n in (10, 100, 1_000, 10_000, 100_000, 1_000_000):
            _, _, q_exact = tower_parameters(n)
            q = float(q_exact)

            # A Fourier-square K-run costs q^2.  Requiring r independent
            # K-runs costs q^(2r).  Since V<=1, these are the exact lower
            # and upper pressure bounds used in the proof.
            lower = theta + 2 * role_count * log(q) / n
            upper = theta
            assert lower <= upper
            gap = upper - lower
            if previous_gap is not None:
                assert gap < previous_gap
            previous_gap = gap
        assert previous_gap < 0.001

    # The one-copy unsquared fair sign has event mass q rather than q^2.
    n = 100_000
    q = float(tower_parameters(n)[2])
    assert 0 <= -log(q) / n < 0.001
    print("one-sign, Fourier-square, and independent-product pressure bounds: PASS")


def cyclic_shift(word: tuple[int, ...], amount: int) -> tuple[int, ...]:
    amount %= len(word)
    return word[amount:] + word[:amount]


def walsh_moment(
    law: dict[tuple[int, ...], Fraction], mask: int
) -> Fraction:
    out = Fraction(0)
    for word, mass in law.items():
        value = 1
        for coordinate, sign in enumerate(word):
            if mask >> coordinate & 1:
                value *= sign
        out += mass * value
    return out


def independent_pointwise_product_law(
    law: dict[tuple[int, ...], Fraction]
) -> dict[tuple[int, ...], Fraction]:
    out: dict[tuple[int, ...], Fraction] = {}
    for left, left_mass in law.items():
        for right, right_mass in law.items():
            word = tuple(a * b for a, b in zip(left, right))
            out[word] = out.get(word, Fraction(0)) + left_mass * right_mass
    return out


def check_finite_fourier_square() -> None:
    """Exhaust every Walsh coefficient on a stationary finite model."""

    # Uniform phase on this cyclic word is stationary and fair and contains
    # coherent runs.  It is periodic: this is only a finite identity check.
    seed = (1, 1, 1, 1, -1, -1, -1, -1)
    law: dict[tuple[int, ...], Fraction] = {}
    for phase in range(len(seed)):
        word = cyclic_shift(seed, phase)
        law[word] = law.get(word, Fraction(0)) + Fraction(1, len(seed))
    assert sum(law.values()) == 1
    assert walsh_moment(law, 1) == 0

    squared = independent_pointwise_product_law(law)
    assert sum(squared.values()) == 1
    assert walsh_moment(squared, 1) == 0

    for mask in range(1 << len(seed)):
        original_moment = walsh_moment(law, mask)
        squared_moment = walsh_moment(squared, mask)
        assert squared_moment == original_moment * original_moment
        assert squared_moment >= 0

    # Directly check stationarity of both finite laws.
    for current_law in (law, squared):
        shifted: dict[tuple[int, ...], Fraction] = {}
        for word, mass in current_law.items():
            image = cyclic_shift(word, 1)
            shifted[image] = shifted.get(image, Fraction(0)) + mass
        assert shifted == current_law
    print("finite stationary Walsh/Fourier-square identity (periodic audit only): PASS")


def check_large_deviation_and_variance_ledger() -> None:
    """Check that the coherent event is polynomial but tends to zero."""

    for n in (10, 100, 1_000, 10_000):
        q = tower_parameters(n)[2]
        k_event = q * q
        assert 0 < k_event < q
        # On the K-run event A_N=1.  Since E A_N=0, E A_N^2 is at least
        # this event probability.  The lower bound still vanishes.
        variance_lower_bound = k_event
        assert variance_lower_bound > 0
        assert float(variance_lower_bound) < 1 / n**3
        # Yet its exponential rate tends to zero.
        assert -log(float(k_event)) / n > 0

    rates = [
        -log(float(tower_parameters(n)[2] ** 2)) / n
        for n in (100, 1_000, 10_000, 100_000)
    ]
    assert all(right < left for left, right in zip(rates, rates[1:]))
    assert rates[-1] < 0.001
    print("subexponential large-deviation and spectral-variance ledger: PASS")


def check_centered_independent_product() -> None:
    """Finite one-site audit of centering for every fixed arity."""

    fair_sign_law = ((-1, Fraction(1, 2)), (1, Fraction(1, 2)))
    for role_count in range(1, 9):
        mean = Fraction(0)
        for atoms in product(fair_sign_law, repeat=role_count):
            value = 1
            mass = Fraction(1)
            for sign, probability in atoms:
                value *= sign
                mass *= probability
            mean += mass * value
        assert mean == 0
    print("centered independent-product potential for arities 1 through 8: PASS")


def main() -> None:
    check_staircase_parameters()
    check_all_scale_painting()
    check_pressure_sandwich()
    check_finite_fourier_square()
    check_large_deviation_and_variance_ledger()
    check_centered_independent_product()
    print("R-608 pressure-cusp finite audit: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()

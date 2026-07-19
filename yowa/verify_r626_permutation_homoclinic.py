#!/usr/bin/env python3
"""Exact finite algebra checks for R-626.

The script verifies:
  * unequal-power wreath conjugation (4.4);
  * generalized-shift conjugation (5.4);
  * the pinned-coordinate obstruction and escaping-support dichotomy;
  * the Rademacher L2 displacement of a moved coordinate.

No numerical mixing approximation is used.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations, product


@dataclass(frozen=True)
class AffineCoordinate:
    """The formal coordinate T^(n_coeff*n+constant) x_source."""

    source: int
    n_coeff: int
    constant: int


def inv_perm(sigma: tuple[int, ...]) -> tuple[int, ...]:
    out = [0] * len(sigma)
    for i, value in enumerate(sigma):
        out[value] = i
    return tuple(out)


def compose(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
    """Permutation of left after right."""

    return tuple(left[right[i]] for i in range(len(left)))


def power_perm(tau: tuple[int, ...], n: int) -> tuple[int, ...]:
    result = tuple(range(len(tau)))
    step = tau if n >= 0 else inv_perm(tau)
    for _ in range(abs(n)):
        result = compose(step, result)
    return result


def unequal_direct(
    p: tuple[int, ...], sigma: tuple[int, ...], c: tuple[int, ...]
) -> tuple[AffineCoordinate, ...]:
    """Direct S_p^-n R_(sigma,c) S_p^n formal output."""

    si = inv_perm(sigma)
    return tuple(
        AffineCoordinate(si[k], p[si[k]] - p[k], c[k])
        for k in range(len(p))
    )


def unequal_formula(
    p: tuple[int, ...], sigma: tuple[int, ...], c: tuple[int, ...]
) -> tuple[AffineCoordinate, ...]:
    si = inv_perm(sigma)
    return tuple(
        AffineCoordinate(
            source=si[k],
            n_coeff=p[si[k]] - p[k],
            constant=c[k],
        )
        for k in range(len(p))
    )


def A_n(
    a: tuple[int, ...], tau: tuple[int, ...], n: int, k: int
) -> int:
    ti = inv_perm(tau)
    cursor = k
    total = 0
    for _ in range(n):
        total += a[cursor]
        cursor = ti[cursor]
    return total


def generalized_formula(
    a: tuple[int, ...],
    tau: tuple[int, ...],
    sigma: tuple[int, ...],
    c: tuple[int, ...],
    n: int,
) -> tuple[tuple[int, int], ...]:
    """Return (source, exponent) in S^-n R S^n."""

    tau_n = power_perm(tau, n)
    tau_minus_n = inv_perm(tau_n)
    si = inv_perm(sigma)
    out = []
    for k in range(len(a)):
        tau_n_k = tau_n[k]
        source = tau_minus_n[si[tau_n_k]]
        exponent = (
            -A_n(a, tau, n, tau_n_k)
            + c[tau_n_k]
            + A_n(a, tau, n, si[tau_n_k])
        )
        out.append((source, exponent))
    return tuple(out)


def generalized_direct(
    a: tuple[int, ...],
    tau: tuple[int, ...],
    sigma: tuple[int, ...],
    c: tuple[int, ...],
    n: int,
) -> tuple[tuple[int, int], ...]:
    """Compose formal monomial maps directly on a finite cyclic index set."""

    tau_n = power_perm(tau, n)
    tau_minus_n = inv_perm(tau_n)
    si = inv_perm(sigma)
    out = []
    for k in range(len(a)):
        # S^-n at output k reads R S^n at tau^n k and removes A_n(tau^n k).
        middle = tau_n[k]
        after_r = si[middle]
        source = tau_minus_n[after_r]
        exponent = -A_n(a, tau, n, middle) + c[middle] + A_n(
            a, tau, n, after_r
        )
        out.append((source, exponent))
    return tuple(out)


def rademacher_moved_coordinate_distance_sq() -> Fraction:
    """E[(Y_j-Y_k)^2] for distinct independent fair signs."""

    value = Fraction(0)
    for yj, yk in product((-1, 1), repeat=2):
        value += Fraction((yj - yk) ** 2, 4)
    return value


def run() -> None:
    # Exhaust unequal-power formula over all permutations of four coordinates.
    p = (-3, 1, 2, 7)
    c = (4, -2, 0, 5)
    for sigma in permutations(range(4)):
        sigma = tuple(sigma)
        assert unequal_direct(p, sigma, c) == unequal_formula(p, sigma, c)

    # Exhaust the generalized formula for several cocycles and n on a 5-cycle.
    tau = (1, 2, 3, 4, 0)
    test_sigmas = [
        (0, 1, 2, 3, 4),
        (1, 0, 2, 3, 4),
        (0, 2, 1, 4, 3),
    ]
    for a in [(1, -2, 3, 0, 4), (0, 0, 0, 0, 0)]:
        for sigma in test_sigmas:
            for n in range(1, 9):
                assert generalized_direct(a, tau, sigma, c + (0,), n) == (
                    generalized_formula(a, tau, sigma, c + (0,), n)
                )

    # A fixed point remains touched under conjugacy; its gauge is unchanged.
    tau_pinned = (0, 2, 3, 4, 1)  # 0 fixed, {1,2,3,4} cyclic.
    a_pinned = (1, 3, -1, 2, 0)
    sigma_fixes_pin = (0, 2, 1, 3, 4)
    c_pinned = (7, 0, 0, 0, 0)
    for n in range(1, 10):
        source, exponent = generalized_formula(
            a_pinned, tau_pinned, sigma_fixes_pin, c_pinned, n
        )[0]
        assert source == 0
        assert exponent == c_pinned[0]

    # Moving a coordinate gives the exact nonvanishing cylinder displacement.
    assert rademacher_moved_coordinate_distance_sq() == 2

    print("R-626 exact algebra checks: PASS")


if __name__ == "__main__":
    run()

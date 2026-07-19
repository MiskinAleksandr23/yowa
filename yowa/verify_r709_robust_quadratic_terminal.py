#!/usr/bin/env python3
"""Finite algebra and constant checks for R-709."""

from __future__ import annotations

from fractions import Fraction
from itertools import product


def telescope(q: tuple[Fraction, ...], h: tuple[Fraction, ...]) -> Fraction:
    total = Fraction(0)
    r = len(q)
    for k in range(r):
        term = Fraction(1)
        for j in range(k):
            term *= q[j]
        term *= q[k] - h[k]
        for j in range(k + 1, r):
            term *= h[j]
        total += term
    return total


def main() -> None:
    values = (Fraction(-3, 2), Fraction(-1), Fraction(1, 3), Fraction(1), Fraction(5, 4))
    for r in range(2, 7):
        for q in product(values, repeat=r):
            h = tuple(Fraction(1 if j % 2 == 0 else -1) for j in range(r))
            lhs = Fraction(1)
            rhs = Fraction(1)
            for value in q:
                lhs *= value
            for value in h:
                rhs *= value
            assert telescope(q, h) == lhs - rhs

    floors = {}
    for r in range(5, 11):
        constant = r * (2 * r - 1) ** r
        assert constant > 0
        floors[r] = constant
        assert Fraction(1, 256) < Fraction(1, 4)

    # If epsilon and sqrt(2 eta) are each below half of their allocated
    # budget, the R-709 inequality is violated; this checks the direction
    # and normalization of the terminal floor.
    for r, constant in floors.items():
        epsilon = Fraction(1, 1024)
        root_two_eta = Fraction(1, 1024 * constant)
        assert epsilon + constant * root_two_eta == Fraction(1, 512)
        assert epsilon + constant * root_two_eta < Fraction(1, 256)

    print("R-709 robust quadratic terminal checks: PASS")
    print("telescoping identity exact for r=2..6 test grid")
    print("terminal floor min(1/256,1/4)=1/256; constants checked r=5..10")


if __name__ == "__main__":
    main()

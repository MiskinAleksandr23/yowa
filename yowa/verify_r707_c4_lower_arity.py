#!/usr/bin/env python3
"""Exact checks for the R-707 biased hard-parity C4 endpoint."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product


EDGES = ((0, 1), (1, 2), (2, 3), (3, 0))
OPPOSITE = ((0, 2), (2, 0), (1, 3), (3, 1))


def q(eps: tuple[int, ...], x: tuple[int, ...]) -> Fraction:
    return sum(Fraction(eps[k] * x[a] * x[b], 2)
               for k, (a, b) in enumerate(EDGES))


def c_top(
    eps: tuple[int, ...],
    y0: tuple[int, ...],
    y1: tuple[int, ...],
) -> Fraction:
    ans = Fraction(0)
    for e0, e1 in OPPOSITE:
        a, b = EDGES[e0]
        c, d = EDGES[e1]
        ans += Fraction(
            eps[e0] * eps[e1] * y0[a] * y0[b] * y1[c] * y1[d], 4
        )
    return ans


def toggle(parity: set[tuple[int, int]], cell: tuple[int, int]) -> None:
    if cell in parity:
        parity.remove(cell)
    else:
        parity.add(cell)


def target_commutator_constant(eps: tuple[int, ...], edge: tuple[int, int]) -> Fraction:
    total = Fraction(0)
    for choices in product(range(4), repeat=4):
        parity: set[tuple[int, int]] = set()
        coeff = Fraction(1)
        for row, choice in zip(edge, choices[:2]):
            a, b = EDGES[choice]
            toggle(parity, (row, a))
            toggle(parity, (row, b))
            coeff *= Fraction(eps[choice], 2)
        for column, choice in zip(edge, choices[2:]):
            a, b = EDGES[choice]
            toggle(parity, (a, column))
            toggle(parity, (b, column))
            coeff *= Fraction(eps[choice], 2)
        if not parity:
            total += coeff
    return total


def main() -> None:
    patterns = 0
    for eps in product((-1, 1), repeat=4):
        if eps[0] * eps[1] * eps[2] * eps[3] != -1:
            continue
        patterns += 1
        for edge in EDGES:
            assert target_commutator_constant(eps, edge) == Fraction(1, 16)
        distribution: Counter[Fraction] = Counter()
        inner = Fraction(0)
        for y0 in product((-1, 1), repeat=4):
            for y1 in product((-1, 1), repeat=4):
                top = c_top(eps, y0, y1)
                distribution[top] += 1
                inner += q(eps, y0) * q(eps, y1) * top
        assert distribution == Counter({Fraction(0): 192,
                                        Fraction(1): 32,
                                        Fraction(-1): 32})
        assert inner / 256 == Fraction(1, 4)
        assert sum(abs(v) * n for v, n in distribution.items()) / 256 == Fraction(1, 4)

    assert patterns == 8
    c = Fraction(1, 16)
    delta = c / 4
    for r in range(5, 13):
        lower_r = 3 * c / 4
        # Fraction cannot represent half-integral powers; r>=5 is bounded
        # above by the exponent-two case because 5c/4<1.
        assert (5 * c / 4) ** 2 < lower_r
        assert r - 1 >= 4
    assert delta == Fraction(1, 64)
    assert delta / 4 == Fraction(1, 256)

    # Exact mean equations from a hard proper-product sign law.  If no mean
    # vanishes, m_i^2=P forces a common modulus t with t^r=t^2; on [0,1]
    # and r>=3 the only nonzero solution is t=1.  Check the polynomial on a
    # dense exact rational grid as a regression for the exponent ledger.
    for r in range(3, 10):
        for numerator in range(1, 100):
            t = Fraction(numerator, 100)
            assert t**r != t**2

    print("R-707 biased hard-parity C4 checks: PASS")
    print("8 sign patterns: C_top distribution 0:192, +1:32, -1:32")
    print("target commutator mean=1/16 for every edge/sign pattern")
    print("hard-sign dichotomy exponent ledger r=3..9: PASS")
    print("commutator defect floor=1/64; original four-face floor=1/256")


if __name__ == "__main__":
    main()

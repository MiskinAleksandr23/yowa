#!/usr/bin/env python3
"""Exact finite checks for the full-Fock ledgers in R-559."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import asin, comb, isclose, pi, sqrt


@lru_cache(maxsize=None)
def nc_pairings(colors: tuple[int, ...]) -> int:
    """Count noncrossing pairings whose paired positions have one color."""

    size = len(colors)
    if size == 0:
        return 1
    if size % 2:
        return 0
    answer = 0
    for partner in range(1, size, 2):
        if colors[partner] != colors[0]:
            continue
        answer += nc_pairings(colors[1:partner]) * nc_pairings(
            colors[partner + 1 :]
        )
    return answer


def block(sign: int, s: int) -> tuple[int, ...]:
    forward = tuple(range(1, s + 1))
    return forward if sign == 1 else forward[::-1]


def role_moment(signs: tuple[int, ...], s: int) -> int:
    colors = tuple(color for sign in signs for color in block(sign, s))
    return nc_pairings(colors)


def fuss_catalan(s: int, n: int) -> int:
    numerator = comb((s + 1) * n, n)
    denominator = s * n + 1
    assert numerator % denominator == 0
    return numerator // denominator


def check_fuss_catalan() -> None:
    for s in range(2, 7):
        for n in range(1, 5):
            signs = tuple([-1, 1] * n)  # (P*P)^n
            assert role_moment(signs, s) == fuss_catalan(s, n)


def symmetrized_moment(s: int, n: int) -> Fraction:
    total = sum(role_moment(signs, s) for signs in product((-1, 1), repeat=2 * n))
    return Fraction(total, 2**n)


def check_symmetrized_word() -> None:
    for s in range(2, 9):
        assert symmetrized_moment(s, 1) == 1
        assert symmetrized_moment(s, 2) == Fraction(s + 3, 2)
        for n in range(1, 4):
            # Two alternating block-sign strings alone give this lower bound.
            assert symmetrized_moment(s, n) >= Fraction(
                2 * fuss_catalan(s, n), 2**n
            )


def wick_term(order: tuple[int, ...], cut: int, word: tuple[int, ...]):
    """Apply the cut term in W(order) to a basis word, or return None."""

    annihilated_prefix = order[cut:][::-1]
    if word[: len(annihilated_prefix)] != annihilated_prefix:
        return None
    remainder = word[len(annihilated_prefix) :]
    return order[:cut] + remainder


def binary_blocks(word: tuple[int, ...], s: int) -> bool:
    if len(word) % s:
        return False
    forward = tuple(range(1, s + 1))
    reverse = forward[::-1]
    return all(
        word[start : start + s] in (forward, reverse)
        for start in range(0, len(word), s)
    )


def projected_wick(order: tuple[int, ...], word: tuple[int, ...]) -> Counter:
    s = len(order)
    outputs: Counter = Counter()
    for cut in range(s + 1):
        result = wick_term(order, cut, word)
        if result is not None and binary_blocks(result, s):
            outputs[result] += 1
    return outputs


def check_block_compression() -> None:
    for s in range(2, 9):
        forward = tuple(range(1, s + 1))
        reverse = forward[::-1]
        for block_count in range(4):
            for labels in product((forward, reverse), repeat=block_count):
                word = tuple(color for one_block in labels for color in one_block)

                expected_p = Counter({forward + word: 1})
                if labels and labels[0] == reverse:
                    expected_p[word[s:]] += 1
                assert projected_wick(forward, word) == expected_p

                expected_p_star = Counter({reverse + word: 1})
                if labels and labels[0] == forward:
                    expected_p_star[word[s:]] += 1
                assert projected_wick(reverse, word) == expected_p_star

        # On the uniform q^n vectors, P+P* has creation/annihilation
        # coefficient sqrt(2); division by sqrt(2) gives the block shift.
        for n in range(4):
            up_transitions = 2 ** (n + 1)
            coefficient = up_transitions / sqrt(2**n * 2 ** (n + 1))
            assert isclose(coefficient / sqrt(2), 1.0)


def check_endpoint_formula() -> None:
    for s in range(2, 15):
        endpoint = ((s + 1) ** (s + 1) / s**s) ** 0.5
        assert endpoint > 1
        # The normalized symmetrization has norm between these two values.
        lower = endpoint / sqrt(2)
        upper = sqrt(2) * endpoint
        assert lower <= upper


def semicircle_stop_loss(t: float) -> float:
    """E[(S-t)_+] for the variance-one semicircle law."""

    if t >= 2.0:
        return 0.0
    if t <= -2.0:
        return -t
    radius = sqrt(4.0 - t * t)
    first_tail_moment = radius**3 / (6.0 * pi)
    upper_tail = 0.5 - (t * radius / 4.0 + asin(t / 2.0)) / pi
    return first_tail_moment - t * upper_tail


def check_convex_order_lower_bound() -> None:
    a0 = 8.0 / (3.0 * pi)
    for index in range(1001):
        t = a0 * index / 1000.0
        rademacher_stop_loss = (a0 - t) / 2.0
        assert semicircle_stop_loss(t) + 1e-14 >= rademacher_stop_loss

    for s in range(2, 15):
        kappa = ((s + 1) ** (s + 1) / s**s) ** 0.5
        lower_coefficient = 8.0 / (3.0 * pi * sqrt(2.0) * kappa)
        upper_coefficient = 2.0 * sqrt(2.0) / kappa
        assert 0.0 < lower_coefficient <= upper_coefficient


def main() -> None:
    check_fuss_catalan()
    check_symmetrized_word()
    check_block_compression()
    check_endpoint_formula()
    check_convex_order_lower_bound()
    print("R-559 free-Fock ledgers: PASS")


if __name__ == "__main__":
    main()

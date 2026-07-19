#!/usr/bin/env python3
"""Exact finite checks for R-794.

This certifies the binary one-step recursion, its norm identity, a finite
permutation shadow of the relative-square Cesaro invariant formula, and the
algebra/character ledger of the positive PI stress.  It does not certify
vanishing of the invariant term, literal graph origin, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r794_direct_adaptive_physical_diagonal_attack.md"

PINNED = {
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "adaptive_superincreasing_riesz_diagonal_attack_r790.sha256":
        "070eb0cfff951b5c49e23359573ce244033daa745e6a6e20b21376344dbde25b",
    "r787_cantor_common_secret_spectral_attack.md":
        "12762c7e96c982f06a7e2a754ac391dc946a9f96183fe8e91dbd7b2ea27517de",
    "cantor_common_secret_spectral_attack_r787.sha256":
        "a563cf5712bfcb6ea4a6e1fd9ddbf0184f30c8e9fc0ebd7b1d34ae6a1b089e89",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def shift(vector: tuple[Fraction, ...], amount: int) -> tuple[Fraction, ...]:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def add(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(a + b for a, b in zip(left, right))


def scale(value: Fraction, vector: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(value * entry for entry in vector)


def subset_sums(spacers: list[int]) -> tuple[int, ...]:
    values = {0}
    for spacer in spacers:
        values |= {value + spacer for value in tuple(values)}
    return tuple(sorted(values))


def check_one_step_recursion() -> None:
    size = 17
    gaps = {}
    for gap in range(size):
        raw = tuple(Fraction((3 * index + 5 * gap + 2) % 11 - 5) for index in range(size))
        mean = sum(raw, Fraction(0)) / size
        gaps[gap] = tuple(value - mean for value in raw)

    def y(start: int, end: int) -> tuple[Fraction, ...]:
        return shift(gaps[(end - start) % size], start)

    for start, end, amount in product(range(4), range(4), range(1, 5)):
        assert y(start + amount, end + amount) == shift(y(start, end), amount)

    spacers = [1, 5, 25]
    starts = subset_sums(spacers)
    terminal = sum(spacers)
    old = scale(Fraction(1, len(starts)), tuple(sum(y(x, terminal - x)[i] for x in starts) for i in range(size)))
    assert inner(old, old) >= 0

    for amount in (2, 7, 11):
        direct_starts = starts + tuple(x + amount for x in starts)
        direct_terminal = terminal + amount
        direct = scale(
            Fraction(1, len(direct_starts)),
            tuple(sum(y(x, direct_terminal - x)[i] for x in direct_starts) for i in range(size)),
        )
        h_plus = scale(
            Fraction(1, len(starts)),
            tuple(sum(y(x, terminal - x + amount)[i] for x in starts) for i in range(size)),
        )
        h_minus = scale(
            Fraction(1, len(starts)),
            tuple(sum(y(x, terminal - x - amount)[i] for x in starts) for i in range(size)),
        )
        recursion = scale(Fraction(1, 2), add(h_plus, shift(h_minus, amount)))
        assert direct == recursion
        norm_formula = (
            inner(h_plus, h_plus)
            + inner(h_minus, h_minus)
            + 2 * inner(h_plus, shift(h_minus, amount))
        ) / 4
        assert inner(direct, direct) == norm_formula


def integral_on_pairs(
    function,
    size: int,
    diagonal: bool,
) -> Fraction:
    if diagonal:
        return sum((function(x, x) for x in range(size)), Fraction(0)) / size
    return sum((function(x, y) for x in range(size) for y in range(size)), Fraction(0)) / size**2


def check_cesaro_invariant_formula() -> None:
    # eta is the diagonal self-joining and m the independent product of the
    # cyclic permutation.  A full period is the exact invariant projection.
    size = 5
    first = tuple(Fraction((2 * x + 1) % 7 - 3) for x in range(size))
    second = tuple(Fraction((3 * x + 2) % 11 - 5) for x in range(size))
    third = tuple(Fraction((5 * x + 4) % 13 - 6) for x in range(size))
    fourth = tuple(Fraction((7 * x + 1) % 17 - 8) for x in range(size))
    fixed = (first, second)
    moving = (third, fourth)

    def h(amount: int) -> tuple[Fraction, ...]:
        return tuple(
            sum(fixed[i][x] * shift(moving[i], amount)[x] for i in range(2)) / 2
            for x in range(size)
        )

    lhs = sum((inner(h(a), h(a)) - (sum(h(a), Fraction(0)) / size) ** 2 for a in range(size)), Fraction(0)) / size

    rhs = Fraction(0)
    for i, j in product(range(2), repeat=2):
        def d(x, y, i=i, j=j):
            return fixed[i][x] * fixed[j][y]

        def invariant_e(x, y, i=i, j=j):
            return sum(
                shift(moving[i], a)[x] * shift(moving[j], a)[y]
                for a in range(size)
            ) / size

        rhs += (
            integral_on_pairs(lambda x, y: d(x, y) * invariant_e(x, y), size, True)
            - integral_on_pairs(lambda x, y: d(x, y) * invariant_e(x, y), size, False)
        ) / 4
    assert lhs == rhs
    assert rhs >= 0


def check_positive_pi_stress() -> None:
    delta = Fraction(1, 2)
    alpha = Fraction(1, 2)
    assert alpha * alpha * (1 + delta) < 1  # |r_t|<1, exactly.

    values = []
    for h0, ha in product((-1, 1), repeat=2):
        value = alpha**4 * (delta * (h0 + ha) + delta**2 * h0 * ha)
        values.append(value)
    assert sum(values, Fraction(0)) / 4 == 0
    norm_squared = sum((value * value for value in values), Fraction(0)) / 4
    assert norm_squared == alpha**8 * (2 * delta**2 + delta**4) > 0

    # If the A- and C-character index sets coincide in nonempty K, the
    # conditional character contains prod epsilon_t.  Its exact average over
    # all source epsilon signs is zero; unequal sets vanish by an unmatched
    # conditionally fair remote sign.
    for length in range(1, 6):
        epsilon_average = sum(
            (prod(signs) for signs in product((-1, 1), repeat=length)),
            0,
        ) / 2**length
        assert epsilon_average == 0


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "b_(d+1)(a)=1/2[h_d(a)+v^ah_d(-a)]",
        "e_d^inv",
        "p_eta",
        "p_m",
        "automatic endpoint ergodic-component reduction",
        "positive pi full-top stress",
        "not claimed to be a cluster",
        "g_direct-adaptive-relative-square-invariant-release",
        "no universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in text, phrase
    assert "actual theorem -> g_direct-adaptive-relative-square-invariant-release; proved" not in text
    assert "it is a graph-origin counterexample" not in text


def main() -> None:
    check_pins()
    check_one_step_recursion()
    check_cesaro_invariant_formula()
    check_positive_pi_stress()
    check_report_scope()
    print("R794 direct adaptive physical-diagonal checks: PASS")
    print("Scope: exact invariant formula and PI firewall; graph-origin invariant release remains OPEN")


if __name__ == "__main__":
    main()

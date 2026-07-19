#!/usr/bin/env python3
"""Independent finite checks for the hostile audit of R-758 direct DER."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r758_direct_der.md"
AUDIT = ROOT / "audit_r758_direct_der.md"


def guard_scope() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    for phrase in (
        "No unconditional direct triangular `DER` lemma is obtained.",
        "actual one-T ordered endpoint provenance -> (6.1);           OPEN",
        "not a multiple-mixing\ncounterexample",
    ):
        assert phrase in primary
    for phrase in (
        "within each fixed binary branch",
        "actual one-T endpoint provenance -> tightness + ell_j=o(1);    OPEN",
        "No proof or counterexample",
    ):
        assert phrase in audit


def branch_word_time(word: tuple[int, ...], branch: tuple[int, ...], base: int) -> int:
    return sum(digit * base ** (2 * j + branch[j]) for j, digit in enumerate(word))


def independent_base_b_audit() -> None:
    for r in (2, 3, 5):
        base = 2 * r
        assert base - 1 > 2 * (r - 1)
        for depth in range(1, 5):
            target = (0,) * (depth - 1) + (1,)
            q = sum(base ** (2 * j + target[j]) for j in range(depth))
            words = tuple(product(range(r), repeat=depth))
            collisions: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
            for branch in product((0, 1), repeat=depth):
                times = {word: branch_word_time(word, branch, base) for word in words}
                assert len(set(times.values())) == r**depth
                collisions.extend((branch, word) for word, time in times.items() if time == q)

                observed = Counter(v - u for u in times.values() for v in times.values())
                predicted = Counter()
                for delta in product(range(1 - r, r), repeat=depth):
                    gap = sum(delta[j] * base ** (2 * j + branch[j]) for j in range(depth))
                    mult = 1
                    for value in delta:
                        mult *= r - abs(value)
                    predicted[gap] += mult
                assert observed == predicted
                assert max(observed.values()) == r**depth
            assert collisions == [(target, (1,) * depth)]


def response_and_tv_audit() -> None:
    words = {1: (0,)}
    for n in range(2, 20):
        words[n] = (0,) + (n % 2,) * (n - 1)
    for j in range(1, 18):
        assert all(words[n][:j][0] == 0 for n in range(j, 20))
    for n in range(2, 19):
        assert words[n + 1][:n] != words[n]

    spikes = {(0,) * (j - 1) + (1,) for j in range(1, 10)}
    assert len(spikes) == 9
    for branch in product((0, 1), repeat=9):
        hits = sum(branch[:j] == (0,) * (j - 1) + (1,) for j in range(1, 10))
        assert hits <= 1


def triangular_telescope_audit() -> None:
    horizon = 18
    a: dict[tuple[int, int], Fraction] = {}
    for j in range(1, horizon + 1):
        for n in range(j, horizon + 1):
            decrement = sum((Fraction(1, 3**k) for k in range(j, n)), Fraction())
            a[n, j] = Fraction(3, 4) - decrement
    eps = {
        n: max(abs(a[n + 1, j] - a[n, j]) for j in range(1, n + 1))
        for n in range(1, horizon)
    }
    for j in range(1, horizon):
        loss = max(a[j, j] - a[n, j] for n in range(j, horizon + 1))
        tail = sum((eps[n] for n in range(j, horizon)), Fraction())
        assert loss == tail


def majority_audit() -> None:
    for n in (3, 5, 7, 9):
        eabs = Fraction(
            sum(abs(sum(signs)) for signs in product((-1, 1), repeat=n)),
            2**n,
        )
        c_sq = eabs**2 / n
        gamma = c_sq - eabs**2 / n**2
        assert gamma == c_sq * Fraction(n - 1, n)
        assert gamma > 0


def diagonal_average_audit() -> None:
    for size in range(2, 25):
        weights = [Fraction(1, size)] * size
        assert sum(weights) == 1
        assert sum(weight**2 for weight in weights) == Fraction(1, size)


def main() -> None:
    guard_scope()
    independent_base_b_audit()
    response_and_tv_audit()
    triangular_telescope_audit()
    majority_audit()
    diagonal_average_audit()
    print("Independent R-758 direct-DER hostile audit: PASS")


if __name__ == "__main__":
    main()

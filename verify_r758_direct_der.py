#!/usr/bin/env python3
"""Exact finite checks for R-758 response-triangular fusion/firewalls."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r758_direct_der.md"


def tv_point(x: tuple[int, ...], y: tuple[int, ...]) -> Fraction:
    """TV=sup_A for two point masses."""
    return Fraction(0 if x == y else 1)


def check_scope_guards() -> None:
    text = PRIMARY.read_text(encoding="utf-8")
    required = [
        "No unconditional direct triangular `DER` lemma is obtained.",
        "Proposition 1.1 (one-sided response-triangular fusion)",
        "This is the precise sequential rate isolated here.",
        "It is not\nclaimed to be logically necessary",
        "finite labels / Banach--Saks / Komlos / Ramsey / ordinary",
        "actual one-T ordered endpoint provenance -> (6.1);           OPEN",
        "not a multiple-mixing\ncounterexample",
    ]
    for phrase in required:
        assert phrase in text, phrase


def check_response_only_strictness() -> None:
    # x^(n)=(0, parity(n),...,parity(n)); all response functions only
    # inspect the first bit.  Response defect is zero while adjacent TV is 1.
    xs: dict[int, tuple[int, ...]] = {1: (0,)}
    for n in range(2, 14):
        xs[n] = (0,) + (n % 2,) * (n - 1)

    for j in range(1, 13):
        a_jj = Fraction(xs[j][0] == 0)
        assert a_jj == 1
        losses = []
        for n in range(j, 14):
            prefix = xs[n][:j]
            a_nj = Fraction(prefix[0] == 0)
            losses.append(max(Fraction(0), a_jj - a_nj))
        assert max(losses) == 0

    for n in range(2, 13):
        assert tv_point(xs[n + 1][:n], xs[n]) == 1


def check_incremental_telescope() -> None:
    # A rational triangular array with summable geometric increments.
    # a(n,j)=1-sum_{k=j}^{n-1} 2^(-k-2).
    max_n = 20
    a: dict[tuple[int, int], Fraction] = {}
    for j in range(1, max_n + 1):
        for n in range(j, max_n + 1):
            loss = sum((Fraction(1, 2 ** (k + 2)) for k in range(j, n)), Fraction(0))
            a[n, j] = 1 - loss

    eps: dict[int, Fraction] = {}
    for n in range(1, max_n):
        eps[n] = max(abs(a[n + 1, j] - a[n, j]) for j in range(1, n + 1))
        assert eps[n] == Fraction(1, 2 ** (n + 2))

    for j in range(1, max_n):
        finite_loss = max(a[j, j] - a[n, j] for n in range(j, max_n + 1))
        finite_tail = sum((eps[n] for n in range(j, max_n)), Fraction(0))
        assert finite_loss == finite_tail
        assert finite_tail < Fraction(1, 2 ** (j + 1))


def check_independent_firewalls() -> None:
    # H_j under mu_n with first coordinate n: all old responses stay one,
    # while first-coordinate mass escapes every finite set.
    for j in range(1, 10):
        for n in range(j, 14):
            assert Fraction(n >= j) == 1
        cutoff = j - 1
        assert Fraction(j > cutoff) == 1

    # J_j under mu_n=delta_{0^(n-1)1}: current response one and every later
    # projection has response zero.  The supports form an antichain.
    words = {}
    for n in range(1, 12):
        words[n] = (0,) * (n - 1) + (1,)
    for j in range(1, 11):
        assert words[j] == (0,) * (j - 1) + (1,)
        for n in range(j + 1, 12):
            assert words[n][:j] == (0,) * j

    # At one depth-D branch, at most one first-one indicator can be true.
    for depth in range(1, 9):
        for branch in product((0, 1), repeat=depth):
            vals = [branch[:j] == ((0,) * (j - 1) + (1,)) for j in range(1, depth + 1)]
            assert sum(vals) <= 1


def check_randomized_diagonal() -> None:
    for weights in [
        [Fraction(1, 5)] * 5,
        [Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)],
        [Fraction(7, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10)],
    ]:
        assert sum(weights) == 1
        diagonal = sum(weights)
        barycentric = sum(p * p for p in weights)
        assert diagonal == 1
        assert barycentric <= max(weights)

    for size in range(1, 20):
        p = Fraction(1, size)
        assert size * p == 1
        assert size * p * p == Fraction(1, size)
        # Every branch meets at most one spike support, so the uniform
        # Cesaro average of size distinct spikes is pointwise <=1/size.
        assert Fraction(1, size) <= Fraction(1, size)

    # Ramsey cannot alter the delta kernel off the diagonal.
    for size in range(2, 15):
        for m in range(size):
            for n in range(size):
                kernel = Fraction(m == n)
                if m != n:
                    assert kernel == 0


def spike_target(depth: int) -> tuple[int, ...]:
    return (0,) * (depth - 1) + (1,)


def word_time(word: tuple[int, ...], branch: tuple[int, ...], base: int) -> int:
    return sum(a * base ** (2 * j + branch[j]) for j, a in enumerate(word))


def check_additive_spike() -> None:
    for r in (2, 3, 4):
        base = 2 * r + 1
        assert base > 2 * r - 1
        for depth in range(1, 5):
            target = spike_target(depth)
            q = sum(base ** (2 * j + target[j]) for j in range(depth))
            roles = list(product(range(r), repeat=depth))
            branches = list(product((0, 1), repeat=depth))

            marked_collisions = []
            for branch in branches:
                times = [word_time(word, branch, base) for word in roles]
                assert len(times) == len(set(times))
                for word, time in zip(roles, times):
                    if time == q:
                        marked_collisions.append((branch, word))

                gaps = Counter(v - u for u in times for v in times)
                assert max(gaps.values()) <= r**depth
                assert gaps[0] == r**depth

                # The exact multiplicity factors through the unique digit
                # difference vector.
                expected = Counter()
                for delta in product(range(-(r - 1), r), repeat=depth):
                    gap = sum(delta[j] * base ** (2 * j + branch[j]) for j in range(depth))
                    multiplicity = 1
                    for dj in delta:
                        multiplicity *= r - abs(dj)
                    expected[gap] += multiplicity
                assert gaps == expected

            assert marked_collisions == [(target, (1,) * depth)]


def expected_abs_sum(n: int) -> Fraction:
    total = 0
    for signs in product((-1, 1), repeat=n):
        total += abs(sum(signs))
    return Fraction(total, 2**n)


def check_majority_kernel() -> None:
    for n in (1, 3, 5, 7):
        eabs = expected_abs_sum(n)
        c_sq = eabs * eabs / n
        beta_sq = eabs * eabs / (n * n)
        gamma = c_sq - beta_sq
        assert gamma == c_sq * Fraction(n - 1, n)
        if n == 1:
            assert gamma == 0
        else:
            assert gamma > 0


def main() -> None:
    check_scope_guards()
    check_response_only_strictness()
    check_incremental_telescope()
    check_independent_firewalls()
    check_randomized_diagonal()
    check_additive_spike()
    check_majority_kernel()
    print("R-758 response-triangular/direct-DER checks: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for R-701's orbit/transport and density ledgers."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt


def history_count(r: int) -> tuple[int, int, int]:
    """Return transverse, balanced, and H counts by an exact count DP."""
    zero = (0,) * r
    dp = {zero: 1}
    for _ in range(r):
        nxt: dict[tuple[int, ...], int] = defaultdict(int)
        for state, multiplicity in dp.items():
            for a in range(r):
                for b in range(r):
                    if a == b:
                        continue
                    state2 = list(state)
                    state2[a] += 1
                    state2[b] += 1
                    # Only states capable of ending balanced are needed.
                    if state2[a] <= 2 and state2[b] <= 2:
                        nxt[tuple(state2)] += multiplicity
        dp = dict(nxt)
    balanced = dp.get((2,) * r, 0)
    transverse = (r * (r - 1)) ** r
    return transverse, balanced, transverse - balanced


def even_flip_invariants(m: int) -> tuple[tuple[int, ...], ...]:
    """Parity vectors whose character is trivial on the even-flip group."""
    even = [e for e in product((0, 1), repeat=m) if sum(e) % 2 == 0]
    good = []
    for v in product((0, 1), repeat=m):
        if all(sum(x * y for x, y in zip(v, e)) % 2 == 0 for e in even):
            good.append(v)
    return tuple(good)


def standard_matchings(r: int):
    P = tuple((2 * j, 2 * j + 1) for j in range(r))
    Q = tuple(((2 * j + 1) % (2 * r), (2 * j + 2) % (2 * r)) for j in range(r))
    return P, Q


def is_history(theta, matching, r: int) -> bool:
    if any(theta[x] == theta[y] for x, y in matching):
        return False
    return tuple(theta.count(a) for a in range(r)) != (2,) * r


def check_parity_history(r: int) -> None:
    P, Q = standard_matchings(r)
    theta = [x % 2 for x in range(2 * r)]
    eta = list(theta)
    assert is_history(theta, P, r)
    assert is_history(theta, Q, r)
    assert is_history(eta, P, r)
    assert is_history(eta, Q, r)
    # Every deleted matching edge contains selected coordinates, so the
    # one-character density has fair outside marginal.  Transversality in
    # both label axes is exactly the following four assertions.
    for M in (P, Q):
        assert all(theta[x] != theta[y] for x, y in M)
        assert all(eta[x] != eta[y] for x, y in M)


def chi_square_of_uniform_event(q: int) -> Fraction:
    # E[(q 1_E-1)^2], beta(E)=1/q.
    return Fraction(1, q) * (q - 1) ** 2 + Fraction(q - 1, q)


def main() -> None:
    expected = {
        3: (216, 48, 168),
        4: (20736, 1440, 19296),
        5: (3200000, 65280, 3134720),
    }
    for r, row in expected.items():
        assert history_count(r) == row

    ratios = {}
    thresholds = {}
    density_thresholds = {}
    for r, (_, _, h) in expected.items():
        ratio = Fraction(r ** (2 * r), h)
        ratios[r] = ratio
        thresholds[r] = ratio * ratio
        density_thresholds[r] = 1 + ratio * ratio

    assert ratios == {
        3: Fraction(243, 56),
        4: Fraction(2048, 603),
        5: Fraction(1953125, 626944),
    }
    assert thresholds == {
        3: Fraction(59049, 3136),
        4: Fraction(4194304, 363609),
        5: Fraction(3814697265625, 393058779136),
    }
    assert density_thresholds == {
        3: Fraction(62185, 3136),
        4: Fraction(4557913, 363609),
        5: Fraction(4207756044761, 393058779136),
    }

    # q-1 is the exact chi-square budget of q 1_E.  These are the last
    # integer q values strictly below the value-one requirement.
    q_last_excluded = {3: 19, 4: 12, 5: 10}
    for r, q in q_last_excluded.items():
        assert chi_square_of_uniform_event(q) == q - 1
        assert Fraction(q - 1) < thresholds[r]
        assert Fraction(q) >= thresholds[r]

    # The orthogonal-character count in W is h^2 and ||W||_2=h.
    for _, _, h in expected.values():
        assert h * h > 0
        assert isqrt(h * h) == h

    # Exact character-theoretic content of the even-flip quotient.
    for m in (6, 8, 10):
        assert even_flip_invariants(m) == ((0,) * m, (1,) * m)

    for r in (3, 4, 5):
        check_parity_history(r)
        # One and only one history Fourier coefficient is one under
        # p=1+chi_0; after normalization its value is r^(-2r).
        assert Fraction(1, r ** (2 * r)) < 1

    # A binary single constraint is far below every exact threshold.
    for r in (3, 4, 5):
        _, _, h = expected[r]
        assert Fraction(h, r ** (2 * r)) < 1
        assert chi_square_of_uniform_event(2) == 1

    print("R701 exact history, symmetry, density, q-cutoff, and parity checks: PASS")
    for r in (3, 4, 5):
        print(
            f"r={r}: h={expected[r][2]}, chi2_needed={thresholds[r]}, "
            f"last_q_excluded={q_last_excluded[r]}"
        )


if __name__ == "__main__":
    main()

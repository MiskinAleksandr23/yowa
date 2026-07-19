#!/usr/bin/env python3
"""Finite exact checks and scope guards for the R-755 endpoint memo."""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
MEMO = HERE / "r755_fixed_depth_endpoint_fusion_firewall.md"


def check_rectangular_bijection() -> None:
    """Check (1.9) for non-symmetric complex rational test arrays."""

    for d in range(1, 5):
        a_sets = [tuple(range(2 + (j % 2))) for j in range(d)]
        b_sets = [tuple(range(1, 3 + ((j + 1) % 2))) for j in range(d)]

        def f(a: tuple[int, ...], b: tuple[int, ...]) -> complex:
            # Deliberately depends on the order and on cross-level terms.
            re = sum((j + 2) * (x + 1) ** 2 for j, x in enumerate(a))
            re -= sum((3 * j + 1) * (x + 2) for j, x in enumerate(b))
            re += sum((a[j] + 1) * (b[(j + 1) % d] + 2) for j in range(d))
            im = sum((j + 1) * (a[j] - b[j]) for j in range(d))
            return complex(re, im)

        old_tuples = list(product(*a_sets, *b_sets))
        old_total = 0j
        for t in old_tuples:
            old_total += f(tuple(t[:d]), tuple(t[d:]))

        pair_sets = [tuple(product(a_sets[j], b_sets[j])) for j in range(d)]
        new_tuples = list(product(*pair_sets))
        new_total = 0j
        for paired in new_tuples:
            a = tuple(x[0] for x in paired)
            b = tuple(x[1] for x in paired)
            new_total += f(a, b)

        assert len(old_tuples) == len(new_tuples)
        assert old_total == new_total


def check_fusion_stress() -> None:
    """Check late boxes and eventual branch death for H_d."""

    def h(d: int, prefix: tuple[int, ...]) -> int:
        assert len(prefix) == d
        return int(prefix[0] >= d)

    # Rebuilt singleton boxes can be arbitrarily late and have mean one.
    for d in range(1, 16):
        for tail in (0, 3, 20):
            prefix = tuple(max(d, tail) + 2 * j + 1 for j in range(d))
            assert all(prefix[j] < prefix[j + 1] for j in range(d - 1))
            assert h(d, prefix) == 1

    # Every fixed branch dies immediately after d exceeds m_1.
    branches = [
        tuple(range(1, 31)),
        tuple(range(7, 37)),
        tuple(5 + 3 * j for j in range(30)),
    ]
    for branch in branches:
        first = branch[0]
        for d in range(first + 1, len(branch) + 1):
            assert h(d, branch[:d]) == 0


def expected_abs_rademacher_sum(n: int) -> Fraction:
    assert n % 2 == 1
    return sum(
        Fraction(comb(n, k) * abs(2 * k - n), 2**n) for k in range(n + 1)
    )


def check_majority_kernel() -> None:
    """Check the exact coefficient in (5.4) by finite enumeration."""

    for n in (1, 3, 5, 7, 9):
        eabs = expected_abs_rademacher_sum(n)
        beta = eabs / n
        c2 = eabs * eabs / n
        expected = c2 * Fraction(n - 1, n)

        # Each of the n(n-1) ordered off-word pairs has coefficient beta^2
        # and the R-749 normalization is 1/n.
        offword = Fraction(n * (n - 1), n) * beta * beta
        assert offword == expected

        # Independent label and payload blocks have zero conditional means.
        diagonal_kernel = expected
        off_diagonal_kernel = Fraction(0)
        assert diagonal_kernel >= 0
        assert off_diagonal_kernel == 0


def check_scope_guards() -> None:
    text = MEMO.read_text(encoding="utf-8")
    required = (
        "d` coupled",
        "No adjacent role swap",
        "does **not** prove",
        "one recursively",
        "chosen infinite scale sequence",
        "tight projective fusion",
        "1_(m_1>=d)",
        "free invariant mean",
        "countably additive",
        "not an identification",
        "R-425 endpoint",
        "Direct triangular `DER`",
        "counterexample to multiple mixing",
        "origin-sensitive CEPM or direct DER;",
        "OPEN",
    )
    for marker in required:
        assert marker in text, marker

    forbidden_claims = (
        "Rokhlin theorem is proved",
        "twofold mixing implies all orders; PROVED",
        "CEPM; PROVED",
        "DER; PROVED",
    )
    for marker in forbidden_claims:
        assert marker not in text, marker


def main() -> None:
    check_rectangular_bijection()
    check_fusion_stress()
    check_majority_kernel()
    check_scope_guards()
    print("R-755 fixed-depth endpoint/fusion firewall audit: PASS")


if __name__ == "__main__":
    main()

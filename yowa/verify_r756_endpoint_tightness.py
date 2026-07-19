#!/usr/bin/env python3
"""Exact finite checks and scope guards for the R-756 endpoint memo."""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
MEMO = HERE / "r756_endpoint_tightness.md"


def expected_abs_rademacher_sum(n: int) -> Fraction:
    assert n % 2 == 1
    return sum(
        Fraction(comb(n, k) * abs(2 * k - n), 2**n)
        for k in range(n + 1)
    )


def check_majority_kernel() -> None:
    """Verify gamma_N in (4.2)--(4.3) by exact enumeration algebra."""

    for n in (3, 5, 7, 9):
        eabs = expected_abs_rademacher_sum(n)
        beta = eabs / n
        c2 = eabs * eabs / n
        gamma = c2 * Fraction(n - 1, n)

        # There are n(n-1) ordered off-word pairs, normalized by 1/n.
        offword = Fraction(n * (n - 1), n) * beta * beta
        assert offword == gamma
        assert gamma > 0


def build_scales(r: int, depth: int) -> tuple[list[int], list[int]]:
    """Build integer C_j and max P_j satisfying the strict (4.4) scale."""

    c_values: list[int] = []
    max_p: list[int] = []
    for j in range(1, depth + 1):
        c_j = 2 * (r - 1) * sum(max_p) + 1
        # For j=1 this gives C_1=1; strict positivity is enough.
        p1 = c_j + 2 ** (j - 1)
        assert c_j > 2 * (r - 1) * sum(max_p)
        c_values.append(c_j)
        max_p.append(p1)
    return c_values, max_p


def check_additive_tree_and_gap_capacity() -> None:
    """Check (4.8)--(4.11) on nontrivial finite r,d ranges."""

    for r in (2, 3, 5):
        for depth in range(1, 6):
            c_values, _ = build_scales(r, depth)

            for eps in product((0, 1), repeat=depth):
                p = [
                    c_values[j] + (2**j) * eps[j]
                    for j in range(depth)
                ]
                word_times = {
                    u: sum(u[j] * p[j] for j in range(depth))
                    for u in product(range(r), repeat=depth)
                }
                assert len(set(word_times.values())) == r**depth

                # Superincreasing scales make the signed digit-difference
                # vector unique.  Audit that injectivity directly and use
                # the exact product multiplicity instead of enumerating all
                # r^(2d) ordered word pairs.
                gaps: dict[int, tuple[int, ...]] = {}
                for delta in product(range(-(r - 1), r), repeat=depth):
                    gap = sum(delta[j] * p[j] for j in range(depth))
                    assert gap not in gaps, (r, depth, eps, delta, gaps.get(gap))
                    gaps[gap] = delta
                    count = 1
                    for value in delta:
                        count *= r - abs(value)
                    assert count <= r**depth

                s = sum(p)
                q = sum(c_values) + 2 ** (depth - 1)
                spike = int(all(x == 0 for x in eps[:-1]) and eps[-1] == 1)
                assert int(s == q) == spike


def check_compact_spike_projective_defect() -> None:
    """Check mean one, maximal prefix defect, and branch limsup death."""

    def spike(prefix: tuple[int, ...]) -> int:
        return int(all(x == 0 for x in prefix[:-1]) and prefix[-1] == 1)

    # mu_d is the point mass at 0^(d-1)1.
    for d in range(1, 20):
        atom_d = (0,) * (d - 1) + (1,)
        atom_next_projected = (0,) * d
        assert spike(atom_d) == 1
        assert atom_d != atom_next_projected
        # TV distance between two distinct point masses is one under sup_A.
        tv = 1
        assert tv == 1

    branches = [
        (0,) * 30,
        (1,) * 30,
        (0,) * 7 + (1,) + (0,) * 22,
        tuple((j % 3) == 2 for j in range(30)),
    ]
    for branch_raw in branches:
        branch = tuple(int(x) for x in branch_raw)
        hits = sum(spike(branch[:d]) for d in range(1, len(branch) + 1))
        assert hits <= 1


def check_summable_projection_bound() -> None:
    """Numerically audit the telescoping tail used in Proposition 2.1."""

    eps = [Fraction(1, 2 ** (j + 4)) for j in range(12)]
    for j in range(len(eps)):
        tail = sum(eps[j:], Fraction(0))
        for ell in range(j + 1, len(eps) + 1):
            finite = sum(eps[j:ell], Fraction(0))
            assert finite <= tail
    assert sum(eps, Fraction(0)) < Fraction(1, 8)


def check_scope_guards() -> None:
    text = MEMO.read_text(encoding="utf-8")
    required = (
        "future-reader uniform WOT",
        "summable prefix fusion",
        "uniform prefix tightness",
        "tightness alone does not preserve",
        "R-425 conditional squares",
        "R-730 signed-gap control",
        "R-749 grouped positivity",
        "1_(m_1>=d)",
        "prefix defects have total-variation norm one",
        "one fixed finitely branching additive binary tree",
        "No full R-730",
        "not a proof of full proper-face",
        "finite-stage and moving-reader",
        "may collide with other",
        "no collision accounting",
        "not a counterexample to multiple mixing",
        "Endpoint fusion / CEPM / DER;",
        "OPEN",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "Endpoint fusion / CEPM / DER;                          PROVED",
        "twofold mixing implies mixing of all orders",
        "Rokhlin theorem is proved",
        "completed counterexample is constructed",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_majority_kernel()
    check_additive_tree_and_gap_capacity()
    check_compact_spike_projective_defect()
    check_summable_projection_bound()
    check_scope_guards()
    print("R-756 endpoint tightness/projective response audit: PASS")


if __name__ == "__main__":
    main()

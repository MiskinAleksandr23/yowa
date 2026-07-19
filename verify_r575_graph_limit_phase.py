#!/usr/bin/env python3
"""Finite ledgers for R-575's graph-limit invariant-phase audit."""

from fractions import Fraction
from itertools import combinations, product
from math import comb


def majority(signs):
    total = sum(signs)
    assert total != 0
    return 1 if total > 0 else -1


def majority_correlation(radius, shift):
    """Exact E[M_[−r,r] M_[shift−r,shift+r]] for fair iid signs."""
    width = 2 * radius + 1
    if shift >= width:
        return Fraction(0)
    overlap = width - shift
    unique = shift
    answer = Fraction(0)
    denominator = 2 ** (overlap + 2 * unique)
    for common_plus in range(overlap + 1):
        pc = comb(overlap, common_plus)
        common_sum = 2 * common_plus - overlap
        for left_plus in range(unique + 1):
            pl = comb(unique, left_plus)
            left_sum = common_sum + 2 * left_plus - unique
            left_sign = 1 if left_sum > 0 else -1
            for right_plus in range(unique + 1):
                pr = comb(unique, right_plus)
                right_sum = common_sum + 2 * right_plus - unique
                right_sign = 1 if right_sum > 0 else -1
                answer += Fraction(pc * pl * pr * left_sign * right_sign,
                                   denominator)
    return answer


def check_majority_limit_orders():
    # Positive correlations, finite correlation range, and fixed-shift
    # convergence to one give the exact noncommuting Cesaro ledger.
    for radius in range(1, 13):
        width = 2 * radius + 1
        values = [majority_correlation(radius, k) for k in range(width + 3)]
        assert all(value >= 0 for value in values)
        assert all(values[k] == 0 for k in range(width, len(values)))
        disagreement = (1 - values[1]) / 2
        assert disagreement > 0
    for fixed_shift in (1, 2, 3):
        values = [majority_correlation(r, fixed_shift)
                  for r in (5, 10, 20, 40)]
        assert values[-1] > Fraction(4, 5)
        assert values[-1] > values[0]


def xor(p, q):
    return frozenset(set(p) ^ set(q))


def multiply(p, q):
    out = set()
    for a in p:
        for b in q:
            e = a + b
            if e in out:
                out.remove(e)
            else:
                out.add(e)
    return frozenset(out)


def check_root_doubling_geometry():
    one = frozenset({0})
    for s in range(2, 8):
        # Superseparated fixed-weight complement support.
        q = frozenset(10_000**j for j in range(1, s + 1))
        row = xor(one, q)
        k = 101
        doubled = multiply(frozenset({0, k}), row)
        assert len(row) == s + 1
        assert len(doubled) == 2 * (s + 1)
        sites = sorted(doubled)
        assert min(b - a for a, b in zip(sites, sites[1:])) >= k


def graph_limit_fourier(p, r):
    """Fourier table of (Delta_Id + product)/2 for fair Bernoulli."""
    if not p and not r:
        return Fraction(1)
    if p == r:
        return Fraction(1, 2)
    return Fraction(0)


def check_soft_graph_limit():
    supports = [frozenset(c) for degree in range(4)
                for c in combinations(range(4), degree)]
    for p in supports:
        for r in supports:
            value = graph_limit_fourier(p, r)
            assert value >= 0
            if p == r and p:
                assert value == Fraction(1, 2)

    # Component variable Theta: diagonal with probability 1/2, product with
    # probability 1/2.  Conditional root means are 1 and 0.
    rho = Fraction(1, 2)
    beta = Fraction(1, 2) * (1 - rho) ** 2 + Fraction(1, 2) * (0 - rho) ** 2
    assert beta == Fraction(1, 4)
    assert graph_limit_fourier({0}, {0}) == rho
    assert Fraction(1, 2) * 1**2 + Fraction(1, 2) * 0**2 < 1


def check_one_site_multiplexer_root():
    # In the limiting construction: M is a fair common selector, X and E
    # are independent fair signs, Y=X for M=1 and Y=XE for M=-1.
    root = Fraction(0)
    means = {1: Fraction(0), -1: Fraction(0)}
    for M, X, E in product((-1, 1), repeat=3):
        prob = Fraction(1, 8)
        Y = X if M == 1 else X * E
        root += prob * X * Y
        means[M] += Fraction(1, 4) * X * Y
    assert root == Fraction(1, 2)
    assert means[1] == 1 and means[-1] == 0


def check_hidden_bsc_synergy():
    # Static full-support stress: Theta chooses two positive BSC correlations.
    theta_values = (Fraction(1, 4), Fraction(3, 4))
    rho = sum(theta_values, Fraction(0)) / 2
    beta = sum((theta - rho) ** 2 for theta in theta_values) / 2
    assert rho == Fraction(1, 2) and beta == Fraction(1, 16)
    for degree in range(1, 7):
        coefficient = sum(theta**degree for theta in theta_values) / 2
        assert coefficient > 0

    # Theta is independent of either fair marginal at one site, but XY has
    # conditional mean theta_Theta.
    for theta in theta_values:
        joint = {}
        for x, y in product((-1, 1), repeat=2):
            joint[(x, y)] = Fraction(1 + theta * x * y, 4)
        assert sum(joint[(1, y)] for y in (-1, 1)) == Fraction(1, 2)
        assert sum(joint[(x, 1)] for x in (-1, 1)) == Fraction(1, 2)
        assert sum(prob * x * y for (x, y), prob in joint.items()) == theta


def check_hard_root_scalar_equation():
    # c=c^s on [-1,1]: the finite rational grid has only the expected hard
    # candidates; the fair c=0 sector needs the R-099 origin theorem.
    grid = [Fraction(j, 20) for j in range(-20, 21)]
    for s in range(2, 8):
        solutions = [c for c in grid if c == c**s]
        expected = {Fraction(0), Fraction(1)}
        if s % 2 == 1:
            expected.add(Fraction(-1))
        assert set(solutions) == expected


def check_nonnegative_triangular_array():
    # Nonnegativity does not exchange the two limits.
    for m in range(1, 20):
        row = [1 if k <= m else 0 for k in range(1, 10_000)]
        assert sum(row) / len(row) < Fraction(1, 100) * (m + 1)
    for k in range(1, 20):
        assert all((1 if k <= m else 0) == 1 for m in range(k, k + 20))


def main():
    check_majority_limit_orders()
    check_root_doubling_geometry()
    check_soft_graph_limit()
    check_one_site_multiplexer_root()
    check_hidden_bsc_synergy()
    check_hard_root_scalar_equation()
    check_nonnegative_triangular_array()
    print("R-575 graph-limit invariant-phase ledgers: PASS")


if __name__ == "__main__":
    main()

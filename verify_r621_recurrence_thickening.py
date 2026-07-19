#!/usr/bin/env python3
"""Exact finite audits for recurrence_thickening_gram_r621.md."""

from fractions import Fraction
from itertools import combinations, product


SIGNS = (-1, 1)


def determinant_fraction(matrix):
    a = [list(row) for row in matrix]
    n = len(a)
    det = Fraction(1)
    for col in range(n):
        pivot = next((row for row in range(col, n) if a[row][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det = -det
        p = a[col][col]
        det *= p
        for j in range(col, n):
            a[col][j] /= p
        for row in range(col + 1, n):
            q = a[row][col]
            for j in range(col, n):
                a[row][j] -= q * a[col][j]
    return det


def check_pd_difference_clique_and_determinant():
    # Gram of x_m=a e_0+sqrt(1-a^2)e_m.
    a = Fraction(1, 2)
    off = a * a
    for n in range(2, 9):
        gram = [[Fraction(1) if i == j else off for j in range(n)] for i in range(n)]
        # Exact finite Gram thickening sum and anchor Cauchy lower bound.
        total = sum(sum(row) for row in gram)
        assert total == n + n * (n - 1) * off
        assert total >= n * n * a * a
        assert all(gram[i][j] == off for i in range(n) for j in range(n) if i != j)

        expected_det = (1 - off) ** (n - 1) * (1 + (n - 1) * off)
        assert determinant_fraction(gram) == expected_det


def walsh_mean(mask):
    return 1 if not mask else 0


def bernoulli_triple(n, m):
    mask = {0, 1}
    for site in (n, m):
        if site in mask:
            mask.remove(site)
        else:
            mask.add(site)
    return walsh_mean(mask)


def check_raw_correlation_not_pd():
    assert bernoulli_triple(0, 0) == 0
    assert bernoulli_triple(0, 1) == 1
    # Both c and |c|^2 violate |phi(g)|<=phi(0).
    assert abs(bernoulli_triple(0, 1)) > bernoulli_triple(0, 0)
    assert abs(bernoulli_triple(0, 1)) ** 2 > abs(bernoulli_triple(0, 0)) ** 2
    # Pointwise M(g)=[[1,c],[c,1]] is PSD, but its norm grows from 1 to 2.
    assert 1 + abs(bernoulli_triple(0, 0)) == 1
    assert 1 + abs(bernoulli_triple(0, 1)) == 2


def check_moment_curve_sidon_and_energy():
    ms = (3, 11, 101, 1009, 10007, 100003)
    points = [(m, m * m) for m in ms]
    point_set = set(points)

    difference_counts = {}
    for a in points:
        for b in points:
            diff = (a[0] - b[0], a[1] - b[1])
            difference_counts[diff] = difference_counts.get(diff, 0) + 1

    n = len(points)
    assert len(difference_counts) == n * (n - 1) + 1
    assert difference_counts[(0, 0)] == n
    assert all(count == 1 for diff, count in difference_counts.items() if diff != (0, 0))
    energy = sum(count * count for count in difference_counts.values())
    assert energy == 2 * n * n - n

    # No two-term IP sum and no nonzero pair difference returns to S.
    for i, a in enumerate(points):
        for j, b in enumerate(points):
            assert (a[0] + b[0], a[1] + b[1]) not in point_set
            if i != j:
                assert (a[0] - b[0], a[1] - b[1]) not in point_set


def marginal(law, inds, assignment):
    return sum(
        p
        for state, p in law.items()
        if all(state[i] == value for i, value in zip(inds, assignment))
    )


def check_pure_and_noisy_parity_marker():
    r = 4
    for rho in (Fraction(1), Fraction(1, 3)):
        law = {}
        for state in product(SIGNS, repeat=r):
            top = 1
            for value in state:
                top *= value
            law[state] = (1 + rho * top) / (2 ** r)
        assert sum(law.values()) == 1
        assert min(law.values()) >= 0
        for size in range(r):
            for inds in combinations(range(r), size):
                for assignment in product(SIGNS, repeat=size):
                    assert marginal(law, inds, assignment) == Fraction(1, 2 ** size)
        top_moment = sum(p * (state[0] * state[1] * state[2] * state[3]) for state, p in law.items())
        assert top_moment == rho


def check_signed_full_separation():
    # A signed/interlaced representative: (0,-M,M^2).  No positivity or
    # ordering normalization is used, and distinct selected rows are fully
    # cross-separated in their remote sites.
    ms = (10, 10_000, 10_000_000)
    rows = [(0, -m, m * m) for m in ms]
    internal = [min(abs(row[i] - row[j]) for i in range(3) for j in range(i)) for row in rows]
    assert internal[0] < internal[1] < internal[2]
    cross_minima = []
    for later in range(1, len(rows)):
        current = rows[later][1:]
        previous = [x for row in rows[:later] for x in row[1:]]
        cross_minima.append(min(abs(x - y) for x in current for y in previous))
    assert cross_minima[0] < cross_minima[1]
    assert all(value > 100 for value in cross_minima)


def check_bernoulli_summable_spikes():
    pairs = ((10, 31), (100, 307), (1000, 3001), (10000, 30011))
    alphas = tuple(Fraction(1, 2 ** (k + 1)) for k in range(len(pairs)))
    coefficient = {frozenset(pair): alpha for pair, alpha in zip(pairs, alphas)}
    assert sum(alphas) < 1

    for pair, alpha in zip(pairs, alphas):
        assert coefficient[frozenset(pair)] == alpha
        assert coefficient[frozenset(reversed(pair))] == alpha
    assert coefficient.get(frozenset((7, 19)), Fraction(0)) == 0
    assert alphas[-1] < alphas[0]


def main():
    checks = [
        check_pd_difference_clique_and_determinant,
        check_raw_correlation_not_pd,
        check_moment_curve_sidon_and_energy,
        check_pure_and_noisy_parity_marker,
        check_signed_full_separation,
        check_bernoulli_summable_spikes,
    ]
    for check in checks:
        check()
        print(f"PASS {check.__name__}")
    print("PASS all R-621 finite audits")


if __name__ == "__main__":
    main()

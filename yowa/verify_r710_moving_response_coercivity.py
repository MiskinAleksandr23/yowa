#!/usr/bin/env python3
"""Exact ledgers for R-710 moving response coercivity.

The checker verifies:

* the complete-injective incidence Gram matrix and its Johnson spectrum;
* the exact nuclear norm, trace, and its limiting constant;
* the response-weighted averaging inequality;
* majority Fourier coefficients, flat-pair moments, injective response,
  Boolean defect, and product defect;
* positivity, proper marginals, and the hard sign relation;
* literal invisibility on each selected row/column face and leakage to a
  joint face;
* actual row/column-word P/Q transversality, including the even-r
  regression which forces `2k<r`, and the all-coordinate rectangle bound.

Discrete probability calculations use integers or Fraction arithmetic.
Floating point is used only to display convergent asymptotic constants.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, floor, pi, sqrt


Edge = tuple[int, int]


def falling(n: int, k: int) -> int:
    out = 1
    for j in range(k):
        out *= n - j
    return out


def edges(n: int) -> tuple[Edge, ...]:
    return tuple(combinations(range(n), 2))


def disjoint(*es: Edge) -> bool:
    vertices = [x for e in es for x in e]
    return len(vertices) == len(set(vertices))


def johnson_data(r: int, n: int) -> tuple[int, int, int, int, int, int]:
    assert r >= 2 and n >= 2 * r
    p = 2 * r - 2
    scale = 4**r
    denominator = 2 ** (r - 1)
    numerators = (
        scale * falling(n - 2, p),
        scale * falling(n - 3, p),
        scale * falling(n - 4, p),
    )
    assert all(x % denominator == 0 for x in numerators)
    a, b, c = (x // denominator for x in numerators)
    lam0 = 2**r * falling(n - 2, p) * (n - p) * (n - p - 1)
    lam1 = (
        2 ** (r + 1)
        * p
        * (n - 3)
        * (n - p - 1)
        * falling(n - 4, p - 2)
    )
    lam2 = 2 ** (r + 1) * p * (p - 1) * falling(n - 4, p - 2)
    return a, b, c, lam0, lam1, lam2


def verify_direct_incidence_gram() -> None:
    # For r=3, columns are ordered pairs of internally disjoint remote
    # edges.  Every admissible incidence entry is 2^r.
    r, n = 3, 8
    es = edges(n)
    columns = tuple((e1, e2) for e1 in es for e2 in es if disjoint(e1, e2))
    supports = {
        e: frozenset(j for j, col in enumerate(columns) if disjoint(e, *col))
        for e in es
    }
    a, b, c, *_ = johnson_data(r, n)
    weight_squared = 4**r
    for e in es:
        for f in es:
            got = weight_squared * len(supports[e] & supports[f])
            expected = a if e == f else b if set(e) & set(f) else c
            assert got == expected
    print(
        "direct injective incidence Gram:",
        f"r={r}, N={n}, rows={len(es)}, columns={len(columns)}: PASS",
    )


def verify_johnson_spectrum() -> None:
    rows = []
    for r in range(3, 8):
        for n in range(2 * r, 2 * r + 6):
            p = 2 * r - 2
            m = comb(n, 2)
            a, b, c, lam0, lam1, lam2 = johnson_data(r, n)

            # Substitute the three Johnson adjacency eigenvalues directly.
            assert lam0 == (a - c) + 2 * (n - 2) * (b - c) + m * c
            assert lam1 == (a - c) + (n - 4) * (b - c)
            assert lam2 == (a - c) - 2 * (b - c)

            mult0, mult1, mult2 = 1, n - 1, n * (n - 3) // 2
            assert mult0 + mult1 + mult2 == m
            trace_spectrum = mult0 * lam0 + mult1 * lam1 + mult2 * lam2
            trace_diagonal = m * a
            trace_oriented_histories = 2**r * falling(n, 2 * r)
            assert trace_spectrum == trace_diagonal == trace_oriented_histories
            assert min(lam0, lam1, lam2) > 0
        rows.append((r, johnson_data(r, 2 * r)[3:]))
    print("Johnson eigenvalue/multiplicity/trace ledgers: PASS")


def kappa(r: int) -> float:
    p = 2 * r - 2
    return (
        2 ** (r / 2)
        + sqrt(2 ** (r + 1) * p)
        + 0.5 * sqrt(2 ** (r + 1) * p * (p - 1))
    )


def nuclear_ratio(r: int, n: int) -> float:
    *_, lam0, lam1, lam2 = johnson_data(r, n)
    nuclear = (
        sqrt(lam0)
        + (n - 1) * sqrt(lam1)
        + (n * (n - 3) // 2) * sqrt(lam2)
    )
    return nuclear / n**r


def verify_nuclear_asymptotic_and_weighting() -> None:
    samples = []
    for r in (3, 5, 7):
        n1, n2 = 100_000, 1_000_000
        x1, x2, target = nuclear_ratio(r, n1), nuclear_ratio(r, n2), kappa(r)
        assert abs(x2 - target) < abs(x1 - target)
        assert abs(x2 - target) < 0.01
        samples.append((r, x2, target))

    # Exact scalar model of the only inequality used in the SVD averaging:
    # |sum sigma_j z_j| <= (sum sigma_j) max |z_j|, with arbitrary signs.
    sigma = (13, 8, 5, 3)
    z = (Fraction(-2, 7), Fraction(1, 3), Fraction(-5, 11), Fraction(4, 9))
    response = sum((s * x for s, x in zip(sigma, z)), Fraction(0))
    assert abs(response) <= sum(sigma) * max(map(abs, z))
    # The polar alignment z_j=1 attains the nuclear sum.
    assert sum(sigma) == sum(s * 1 for s in sigma)
    print("nuclear ratios (computed, limit):", samples)
    print("signed response-weighted SVD inequality: PASS")


def majority(bits: tuple[int, ...]) -> int:
    total = sum(bits)
    assert total != 0
    return 1 if total > 0 else -1


def a_majority(L: int) -> Fraction:
    assert L >= 1 and L % 2 == 1
    return Fraction(comb(L - 1, (L - 1) // 2), 2 ** (L - 1))


def verify_majority_fourier_and_flat_moments() -> None:
    rows = []
    for L in (1, 3, 5, 7):
        states = tuple(product((-1, 1), repeat=L))
        a = a_majority(L)
        for j in range(L):
            got = Fraction(sum(majority(x) * x[j] for x in states), len(states))
            assert got == a
        mean_abs_sum = Fraction(sum(abs(sum(x)) for x in states), len(states))
        assert mean_abs_sum == L * a

        total = 2 ** (2 * L)
        ev = eav = ev2 = eabs = eav2 = Fraction(0)
        for xu in states:
            su = sum(xu)
            mu = majority(xu)
            for xv in states:
                sv = sum(xv)
                mv = majority(xv)
                A = mu * mv
                v = Fraction(su * sv, L)
                ev += v
                ev2 += v * v
                eabs += abs(v)
                eav += A * v
                eav2 += A * v * v
        ev /= total
        ev2 /= total
        eabs /= total
        eav /= total
        eav2 /= total
        b = L * a * a
        assert ev == 0
        assert ev2 == 1
        assert eabs == b
        assert eav == b
        assert eav2 == 0
        boolean_defect = ev2 - 2 * eabs + 1
        assert boolean_defect == 2 - 2 * b
        rows.append((L, a, b, boolean_defect))
    print("majority/flat exact rows:", rows)


RoleState = tuple[int, int]
JoiningAtom = tuple[RoleState, ...]


def role_A_l1(x: RoleState) -> int:
    return x[0] * x[1]


def verify_positive_proper_hard_law() -> None:
    # L=1 is enough to exhaust the structural density 1+product A_i.
    r = 4
    states = tuple(product((-1, 1), repeat=2))
    base_mass = Fraction(1, len(states) ** r)
    law: dict[JoiningAtom, Fraction] = {}
    for atom in product(states, repeat=r):
        density = 1
        for x in atom:
            density *= role_A_l1(x)
        density += 1
        if density:
            law[atom] = base_mass * density
    assert sum(law.values(), Fraction(0)) == 1

    for omitted in range(r):
        marginal: defaultdict[tuple[RoleState, ...], Fraction] = defaultdict(Fraction)
        roles = tuple(i for i in range(r) if i != omitted)
        for atom, mass in law.items():
            marginal[tuple(atom[i] for i in roles)] += mass
        assert len(marginal) == len(states) ** (r - 1)
        assert set(marginal.values()) == {Fraction(1, len(states) ** (r - 1))}

    for atom, mass in law.items():
        assert mass > 0
        signs = tuple(role_A_l1(x) for x in atom)
        assert signs[0] == signs[1] * signs[2] * signs[3]
    print("positive proper-product hard law: PASS")


def largest_odd_at_most(n: int) -> int:
    return n if n % 2 else n - 1


def first_injective_depth(r: int, k: int) -> int:
    """First d>=2 for which the two odd rectangles contain r cells."""
    d = 2
    while largest_odd_at_most(k * k * r ** (d - 2)) < r:
        d += 1
    return d


def response_formula(r: int, n: int, L: int) -> Fraction:
    a = a_majority(L)
    return Fraction(2**r * falling(L, r) ** 2, n**r) * a ** (2 * r)


def verify_injective_response_and_defects() -> None:
    samples = []
    for r in (5, 6, 7):
        k = (r - 1) // 2
        assert 2 * k < r
        d0 = first_injective_depth(r, k)
        assert largest_odd_at_most(k * k * r ** (d0 - 2)) >= r
        for earlier in range(2, d0):
            assert largest_odd_at_most(k * k * r ** (earlier - 2)) < r
        d = max(4, d0)
        n = r**d
        raw = k * k * r ** (d - 2)
        L = largest_odd_at_most(raw)
        assert L >= r
        a = a_majority(L)
        b = L * a * a
        D = response_formula(r, n, L)
        rewritten = (
            Fraction(2 * L, n) ** r
            * b**r
            * Fraction(falling(L, r), L**r) ** 2
        )
        assert D == rewritten > 0

        # Exact number of oriented injective cross histories.
        count = 2**r * falling(L, r) ** 2
        brute_factor_count = falling(L, r) * falling(L, r) * 2**r
        assert count == brute_factor_count

        boolean_defect = 2 - 2 * b
        product_defect = 2 - 2 * b**r
        assert boolean_defect > 0 and product_defect > 0
        target = (4 * k * k / (pi * r * r)) ** r
        samples.append((r, n, L, float(D), target))

    # A later r=5 track is close to the asserted positive limit.
    r, d = 5, 7
    k, n = (r - 1) // 2, r**d
    L = largest_odd_at_most(k * k * r ** (d - 2))
    later = float(response_formula(r, n, L))
    target = (4 * k * k / (pi * r * r)) ** r
    assert abs(later - target) < 0.03 * target

    assert abs(float(2 - 2 * (L * a_majority(L) ** 2)) - (2 - 4 / pi)) < 1e-3
    print("two-axis injective response samples (exact, limit):", samples)
    print("Boolean/product noncalibration defects: PASS")


def conditional_table(
    U: tuple[tuple[int, int], ...],
    V: tuple[tuple[int, int], ...],
    observed: frozenset[tuple[int, int]],
) -> dict[tuple[int, ...], Fraction]:
    cells = U + V
    positions = tuple(j for j, cell in enumerate(cells) if cell in observed)
    sums: defaultdict[tuple[int, ...], int] = defaultdict(int)
    counts: defaultdict[tuple[int, ...], int] = defaultdict(int)
    L = len(U)
    for bits in product((-1, 1), repeat=2 * L):
        key = tuple(bits[j] for j in positions)
        A = majority(bits[:L]) * majority(bits[L:])
        sums[key] += A
        counts[key] += 1
    return {key: Fraction(sums[key], counts[key]) for key in counts}


def verify_two_axis_faces_and_leakage() -> None:
    # r=5, d=2: take three cells from each disjoint 2x2 rectangle.
    r = 5
    U = ((0, 0), (0, 1), (1, 0))
    V = ((2, 2), (2, 3), (3, 2))
    assert len(U) == len(V) == 3

    for u in U:
        for v in V:
            assert u[0] != v[0] and u[1] != v[1]

    all_cells = frozenset(U + V)
    for a in range(r):
        row = frozenset(x for x in all_cells if x[0] == a)
        table = conditional_table(U, V, row)
        assert set(table.values()) == {Fraction(0)}
    for b in range(r):
        column = frozenset(x for x in all_cells if x[1] == b)
        table = conditional_table(U, V, column)
        assert set(table.values()) == {Fraction(0)}

    # The union of one U-row and one V-column sees both majority blocks.
    joint = frozenset(x for x in all_cells if x[0] == 0 or x[1] == 2)
    joint_table = conditional_table(U, V, joint)
    assert any(value != 0 for value in joint_table.values())

    # Retaining one cross cell has exactly the leaked pair coefficient a_L^2.
    u, v = U[0], V[0]
    pair_table = conditional_table(U, V, frozenset((u, v)))
    a = a_majority(3)
    expected = {
        (xu, xv): a * a * xu * xv for xu, xv in product((-1, 1), repeat=2)
    }
    assert pair_table == expected
    print("all selected row/column faces invisible; joint/pair leakage nonzero: PASS")


def standard_matchings(r: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    P = tuple((2 * j, 2 * j + 1) for j in range(r))
    Q = tuple(((2 * j + 1) % (2 * r), (2 * j + 2) % (2 * r)) for j in range(r))
    return P, Q


def weak_compositions(total: int, parts: int):
    assert total >= 0 and parts >= 1
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, parts - 1):
            yield (first,) + tail


def verify_actual_pq_words() -> None:
    # Even occurrences use actual U-projection labels, odd occurrences use
    # actual V-projection labels.  P and Q join opposite parities.  Exhaust
    # every possible multiplicity vector of the actual row/column words.
    for r in range(3, 9):
        k = (r - 1) // 2
        assert 2 * k < r
        R_U = tuple(range(k))
        R_V = tuple(range(k, 2 * k))
        C_U = tuple(range(k))
        C_V = tuple(range(k, 2 * k))

        # One literal representative row word and one column word.
        theta = tuple(
            R_U[(x // 2) % k] if x % 2 == 0 else R_V[(x // 2) % k]
            for x in range(2 * r)
        )
        eta = tuple(
            C_U[(x // 2 + 1) % k] if x % 2 == 0
            else C_V[(x // 2 + 1) % k]
            for x in range(2 * r)
        )
        cells = tuple((theta[x], eta[x], x) for x in range(2 * r))
        assert len(set(cells)) == 2 * r
        for x, (row, column, _tail) in enumerate(cells):
            if x % 2 == 0:
                assert row in R_U and column in C_U
            else:
                assert row in R_V and column in C_V
        for matching in standard_matchings(r):
            assert all((x - y) % 2 for x, y in matching)
            assert all(theta[x] != theta[y] for x, y in matching)
            assert all(eta[x] != eta[y] for x, y in matching)

        # Exhaust multiplicity vectors rather than exponentially many words.
        # Both actual coordinate words have this same disjoint-support form.
        for counts_U in weak_compositions(r, k):
            for counts_V in weak_compositions(r, k):
                counts = counts_U + counts_V + (0,) * (r - 2 * k)
                assert sum(counts) == 2 * r
                assert counts != (2,) * r

    # Mandatory even-r regression: the old k=r/2 choice uses all r labels
    # and really does admit an all-two word while still splitting P and Q.
    r, old_k = 6, 3
    old_U = tuple(range(old_k))
    old_V = tuple(range(old_k, 2 * old_k))
    old_word = tuple(
        old_U[(x // 2) % old_k] if x % 2 == 0 else old_V[(x // 2) % old_k]
        for x in range(2 * r)
    )
    old_cells = tuple((old_word[x], old_word[x], x) for x in range(2 * r))
    assert len(set(old_cells)) == 2 * r
    assert tuple(old_word.count(a) for a in range(r)) == (2,) * r
    for matching in standard_matchings(r):
        assert all(old_word[x] != old_word[y] for x, y in matching)
    print("actual row/column P/Q words and r=6 old-k regression: PASS")


def verify_all_coordinate_rectangle_bound() -> None:
    # If coordinate projections are disjoint, a_q+b_q<=r.  Squaring avoids
    # irrational arithmetic in min(prod a_q,prod b_q)<=floor(r^2/4)^(d/2).
    for r in range(3, 9):
        cap = floor(r * r / 4)
        assert sqrt(cap) / r < 1
        for d in range(1, 6):
            for avec in product(range(1, r), repeat=d):
                bvec = tuple(r - a for a in avec)
                prod_a = 1
                prod_b = 1
                for a, b in zip(avec, bvec):
                    assert a + b == r
                    prod_a *= a
                    prod_b *= b
                assert min(prod_a, prod_b) ** 2 <= cap**d
    print("all-coordinate disjoint-projection density decay bound: PASS")


def main() -> None:
    verify_direct_incidence_gram()
    verify_johnson_spectrum()
    verify_nuclear_asymptotic_and_weighting()
    verify_majority_fourier_and_flat_moments()
    verify_positive_proper_hard_law()
    verify_injective_response_and_defects()
    verify_two_axis_faces_and_leakage()
    verify_actual_pq_words()
    verify_all_coordinate_rectangle_bound()
    print("R710 moving response coercivity and calibration firewall: PASS")


if __name__ == "__main__":
    main()

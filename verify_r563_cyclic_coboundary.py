#!/usr/bin/env python3
"""Exact combinatorial checks for the R-563 cyclic-gap expansion."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb


def triangular_weights(n: int) -> tuple[Fraction, ...]:
    return tuple(Fraction(n - 1 - k, n) for k in range(n - 1))


def coboundary_coefficients(n: int) -> tuple[Fraction, ...]:
    weights = triangular_weights(n)
    answer = [Fraction(0) for _ in range(n)]
    for k, weight in enumerate(weights):
        answer[k] += weight
        answer[k + 1] -= weight
    return tuple(answer)


def check_coboundary_identity() -> None:
    for n in range(2, 20):
        coefficients = coboundary_coefficients(n)
        assert coefficients[0] == Fraction(n - 1, n)
        assert coefficients[1:] == (Fraction(-1, n),) * (n - 1)
        assert sum(coefficients) == 0


def placed_vertices(selector: tuple[int, ...]) -> tuple[int, ...]:
    r = len(selector)
    return tuple((i + selector[i]) % r for i in range(r))


def check_two_bijections() -> None:
    for r in range(3, 10):
        bijections = [
            selector
            for selector in product((0, 1), repeat=r)
            if len(set(placed_vertices(selector))) == r
        ]
        assert bijections == [(0,) * r, (1,) * r]


def cyclic_sites(times: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    r = len(times)
    return tuple(
        times[i] + q[i] * (times[(i + 1) % r] - times[i])
        for i in range(r)
    )


def check_internal_shift_restoration() -> None:
    # r=3 AP: selector (0,1,0) collides at the base vertices, but the
    # internal k=(0,1,0) gives q=(0,2,0) and three distinct sites.
    times3 = (0, 10, 20)
    selector3 = (0, 1, 0)
    assert len(set(cyclic_sites(times3, selector3))) < 3
    assert cyclic_sites(times3, (0, 2, 0)) == (0, 30, 20)

    # The signed closing edge restores a top configuration as well.
    closing_selector = (0, 0, 1)
    assert len(set(cyclic_sites(times3, closing_selector))) < 3
    assert cyclic_sites(times3, (0, 0, 2)) == (0, 10, -20)

    # r=4 AP needs one longer internal shift.
    times4 = (0, 10, 20, 30)
    selector4 = (0, 1, 0, 0)
    assert len(set(cyclic_sites(times4, selector4))) < 4
    assert cyclic_sites(times4, (0, 3, 0, 0)) == (0, 40, 20, 30)

    # Superlacunary triples have the same restoration.
    super_times = (0, 100, 10_000)
    restored = cyclic_sites(super_times, (0, 2, 0))
    assert restored == (0, 19_900, 10_000)
    assert len(set(restored)) == 3


def check_many_top_internal_terms() -> None:
    for r in (3, 4):
        times = tuple(100 * i for i in range(r))
        for n in range(3, 8):
            all_q = list(product(range(n), repeat=r))
            top_count = sum(len(set(cyclic_sites(times, q))) == r for q in all_q)
            assert top_count > 2  # far more than the two edge bijections

            original = times
            original_mod_translation = []
            for q in all_q:
                sites = cyclic_sites(times, q)
                normalized = tuple(site - sites[0] for site in sites)
                if normalized == original:
                    original_mod_translation.append(q)
            assert original_mod_translation == [(0,) * r]

    # With incommensurate/superlacunary gaps and N below the common-multiple
    # scale, q -> root configuration is injective.
    super_times = (0, 101, 101 + 101**2)
    n = 8
    normalized_sites = {
        tuple(site - cyclic_sites(super_times, q)[0] for site in cyclic_sites(super_times, q))
        for q in product(range(n), repeat=3)
    }
    assert len(normalized_sites) == n**3


def check_original_root_is_unique() -> None:
    rows = ((-7, 11, 53), (0, 10, 20, 30), (4, 105, 10_306))
    for times in rows:
        r = len(times)
        original_root = tuple(time - times[0] for time in times)
        matches = []
        for q in product(range(9), repeat=r):
            sites = cyclic_sites(times, q)
            root = tuple(site - sites[0] for site in sites)
            if root == original_root:
                matches.append(q)
        assert matches == [(0,) * r]


def q_coefficient(n: int, q: tuple[int, ...]) -> Fraction:
    return Fraction(n - 1, n) ** q.count(0) * Fraction(-1, n) ** (
        len(q) - q.count(0)
    )


def check_top_coefficient_mass() -> None:
    """Collision hyperplanes carry only O_r(1/n) absolute mass.

    After normalizing |d_q| in one coordinate, q=0 has mass 1/2 and
    every q>0 has mass 1/[2(n-1)].  For a fixed pair of roles, a site
    equality has at most one solution in either coordinate, giving the
    uniform 3/[4(n-1)] pair bound used below.
    """

    rows = ((0, 10, 20), (0, 10, 20, 30), (0, 100, 10_000))
    for times in rows:
        r = len(times)
        for n in range(3, 9):
            top_signed = Fraction(0)
            collision_signed = Fraction(0)
            top_absolute = Fraction(0)
            collision_absolute = Fraction(0)
            for q in product(range(n), repeat=r):
                coefficient = q_coefficient(n, q)
                if len(set(cyclic_sites(times, q))) == r:
                    top_signed += coefficient
                    top_absolute += abs(coefficient)
                else:
                    collision_signed += coefficient
                    collision_absolute += abs(coefficient)

            total_absolute = (Fraction(2 * (n - 1), n)) ** r
            pair_union_bound = Fraction(3 * comb(r, 2), 4 * (n - 1))
            assert top_absolute + collision_absolute == total_absolute
            assert collision_absolute <= total_absolute * pair_union_bound
            assert collision_absolute >= total_absolute / (4 * (n - 1))
            assert top_signed == -collision_signed
            assert abs(top_signed) <= collision_absolute

            original_mass = Fraction(n - 1, n) ** r
            assert top_absolute >= original_mass


def check_expanding_near_collision_mass() -> None:
    rows_and_radii = (((0, 1_000, 3_000), 100), ((0, 1_000, 2_000, 4_000), 100))
    for times, radius in rows_and_radii:
        r = len(times)
        assert 2 * radius < min(
            abs(times[(i + 1) % r] - times[i]) for i in range(r)
        )
        for n in range(3, 9):
            near_absolute = Fraction(0)
            for q in product(range(n), repeat=r):
                sites = cyclic_sites(times, q)
                if min(
                    abs(sites[i] - sites[j])
                    for i in range(r)
                    for j in range(i + 1, r)
                ) <= radius:
                    near_absolute += abs(q_coefficient(n, q))
            total_absolute = (Fraction(2 * (n - 1), n)) ** r
            bound = Fraction(3 * comb(r, 2), 4 * (n - 1))
            assert near_absolute <= total_absolute * bound


def walsh_singleton_moment(sites: tuple[int, ...]) -> int:
    """Moment of Bernoulli singleton signs at the displayed sites."""

    return 1 if all(sites.count(site) % 2 == 0 for site in set(sites)) else 0


def walsh_support_moment(supports: tuple[frozenset[int], ...]) -> int:
    parity: set[int] = set()
    for support in supports:
        parity.symmetric_difference_update(support)
    return int(not parity)


def check_bernoulli_collision_ledger() -> None:
    times = (0, 10, 20, 30)
    for selector in product((0, 1), repeat=4):
        sites = cyclic_sites(times, selector)
        assert walsh_singleton_moment(sites) in (0, 1)

    # A base collision and its internally restored top term have different
    # site partitions, so lower-order treatment of the former says nothing
    # about the latter.
    base = cyclic_sites((0, 10, 20), (0, 1, 0))
    restored = cyclic_sites((0, 10, 20), (0, 2, 0))
    assert sorted(multiplicities(base)) == [1, 2]
    assert sorted(multiplicities(restored)) == [1, 1, 1]

    # The two r=3 base bijections need not agree, despite their opposite
    # signs.  These are the supports of U^(n_i)g_i and their successors.
    m = 100
    base_supports = (frozenset({0}), frozenset({1}), frozenset({0, 1}))
    gaps = (m, m, -2 * m)
    successor_supports = tuple(
        frozenset(site + gap for site in support)
        for support, gap in zip(base_supports, gaps)
    )
    assert walsh_support_moment(base_supports) == 1
    assert walsh_support_moment(successor_supports) == 0


def check_xor_proper_marginals() -> None:
    for r in range(3, 8):
        rows = []
        for bits in product((-1, 1), repeat=r - 1):
            rows.append(bits + (product_sign(bits),))

        for mask in product((0, 1), repeat=r):
            moment = sum(
                product_sign(value for value, keep in zip(row, mask) if keep)
                for row in rows
            ) / len(rows)
            if all(mask):
                assert moment == 1
            elif any(mask):
                assert moment == 0


def product_sign(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def multiplicities(values: tuple[int, ...]) -> list[int]:
    return [values.count(value) for value in set(values)]


def main() -> None:
    check_coboundary_identity()
    check_two_bijections()
    check_internal_shift_restoration()
    check_many_top_internal_terms()
    check_original_root_is_unique()
    check_top_coefficient_mass()
    check_expanding_near_collision_mass()
    check_bernoulli_collision_ledger()
    check_xor_proper_marginals()
    print("R-563 cyclic-coboundary ledgers: PASS")


if __name__ == "__main__":
    main()

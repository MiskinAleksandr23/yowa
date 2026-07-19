#!/usr/bin/env python3
"""Exact finite ledgers for R-598 leash/category calculations.

The Baire theorems themselves are proved topologically in the report.  This
checker covers every finite calculation used there: uniform set errors,
leash weight tails, the moving-witness quantifier trap, Laurent syzygies and
two-block ranks, the hard triple spike, and three-scale rigidity.
"""

from fractions import Fraction as F
from itertools import product


Poly = frozenset[int]
ZERO: Poly = frozenset()
ONE: Poly = frozenset((0,))
P0: Poly = frozenset((0, 1))
P1: Poly = frozenset((0, 2, 5))


def padd(*polys: Poly) -> Poly:
    out: set[int] = set()
    for poly in polys:
        out.symmetric_difference_update(poly)
    return frozenset(out)


def pshift(poly: Poly, amount: int) -> Poly:
    return frozenset(exponent + amount for exponent in poly)


def pmul(left: Poly, right: Poly) -> Poly:
    out: set[int] = set()
    for a in left:
        for b in right:
            exponent = a + b
            if exponent in out:
                out.remove(exponent)
            else:
                out.add(exponent)
    return frozenset(out)


def p2(n: int) -> Poly:
    return padd(pshift(P0, -2 * n), pshift(P1, -n))


def pdot(vector: tuple[Poly, Poly, Poly], filters) -> Poly:
    return padd(*(pmul(value, filt) for value, filt in zip(vector, filters)))


def all_subsets(size: int):
    return tuple(frozenset(i for i in range(size) if mask >> i & 1)
                 for mask in range(1 << size))


def mass(subset, size: int) -> F:
    return F(len(subset), size)


def check_uniform_set_errors():
    # Exhaust all triples of pairs of subsets on a three-atom probability
    # space: 8^6=262144 exact cases.
    universe = frozenset(range(3))
    subsets = all_subsets(3)
    checked = 0
    for choices in product(product(subsets, repeat=2), repeat=3):
        a = tuple(pair[0] for pair in choices)
        b = tuple(pair[1] for pair in choices)
        eta = sum((mass(a[i] ^ b[i], 3) for i in range(3)), F(0))
        intersection_a = set(universe)
        intersection_b = set(universe)
        for i in range(3):
            intersection_a.intersection_update(a[i])
            intersection_b.intersection_update(b[i])
        inter_error = abs(mass(intersection_a, 3) - mass(intersection_b, 3))
        prod_a = F(1)
        prod_b = F(1)
        for i in range(3):
            prod_a *= mass(a[i], 3)
            prod_b *= mass(b[i], 3)
        product_error = abs(prod_a - prod_b)
        corr_error = abs((mass(intersection_a, 3) - prod_a)
                         - (mass(intersection_b, 3) - prod_b))
        assert inter_error <= eta
        assert product_error <= eta
        assert corr_error <= 2 * eta
        checked += 1
    assert checked == 8**6
    print(f"uniform symmetric-difference correlation bounds: {checked} cases: PASS")


def check_leash_weight_tails():
    for cutoff in range(1, 20):
        # Sum of 2^-i over i>cutoff.
        one_tail = F(1, 2**cutoff)
        prefix = 1 - one_tail
        pair_tail = 1 - prefix * prefix
        assert pair_tail == 2 * one_tail - one_tail * one_tail
        assert pair_tail <= 2 * one_tail
        # d has two terms, each at most one, in every omitted coordinate.
        assert 2 * one_tail == F(1, 2 ** (cutoff - 1))
    print("weak and pair-correlation leash weight tails: PASS")


def cyclic_image(subset, power: int, size: int):
    return frozenset((value + power) % size for value in subset)


def check_moving_witness_trap():
    size = 7
    target = frozenset((0, 1, 3))
    times = (0, 2, 5)
    witnesses = tuple(cyclic_image(target, -time, size) for time in times)
    images = tuple(cyclic_image(witnesses[i], times[i], size)
                   for i in range(3))
    assert images == (target,) * 3
    defect = mass(target, size) - mass(target, size)**3
    assert defect == F(120, 343) and defect > 0

    # Truncated quantifier model: each scale can select a new witness, but no
    # one witness persists through the tail.
    horizon = 12
    spikes = [[int(witness == scale) for scale in range(horizon)]
              for witness in range(horizon)]
    assert all(max(spikes[w][scale] for w in range(horizon)) == 1
               for scale in range(horizon))
    assert all(sum(row) == 1 for row in spikes)
    print("moving-witness aligned-powers defect and quantifier swap: PASS")


def gf2_rank(columns: list[set[tuple[int, int]]]) -> int:
    coordinates = sorted(set().union(*columns)) if columns else []
    index = {coordinate: i for i, coordinate in enumerate(coordinates)}
    encoded = []
    for column in columns:
        bits = 0
        for coordinate in column:
            bits ^= 1 << index[coordinate]
        encoded.append(bits)
    pivots: dict[int, int] = {}
    for bits in encoded:
        while bits:
            pivot = bits.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = bits
                break
            bits ^= pivots[pivot]
    return len(pivots)


def relation_rank(radius: int, offsets: tuple[int, ...], n: int | None) -> int:
    columns: list[set[tuple[int, int]]] = []
    for block in offsets:
        for component in range(3):
            for exponent in range(-radius, radius + 1):
                location = block + exponent
                if n is None:
                    if component == 0:
                        columns.append({(0, e) for e in pshift(P0, location)})
                    elif component == 1:
                        columns.append({(0, e) for e in pshift(P1, location)})
                    else:
                        columns.append({(1, location)})
                else:
                    filt = (P0, P1, p2(n))[component]
                    columns.append({(0, e) for e in pshift(filt, location)})
    return gf2_rank(columns)


def normalized_shape(poly: Poly):
    if not poly:
        return ZERO
    low = min(poly)
    return pshift(poly, -low)


def check_laurent_kernel_and_slices():
    bezout = frozenset((2, 3, 4))
    assert padd(P1, pmul(bezout, P0)) == ONE
    for n in range(1, 31):
        filters = (P0, P1, p2(n))
        local = (P1, P0, ZERO)
        moving = (ONE, frozenset((n,)), frozenset((2 * n,)))
        assert pdot(local, filters) == ZERO
        assert pdot(moving, filters) == ZERO

    # For n>=10 the seven nonzero time-zero subset characters have distinct
    # translation shapes, which is equivalent to independence of two whole
    # time slices at every nonzero lag.
    for n in range(10, 31):
        filters = (P0, P1, p2(n))
        sums = []
        for mask in range(1, 8):
            sums.append(padd(*(filters[i] for i in range(3) if mask >> i & 1)))
        assert ZERO not in sums
        shapes = [normalized_shape(poly) for poly in sums]
        assert len(set(shapes)) == 7
    print("Bezout, local/moving syzygies, and two-slice shapes: PASS")


def check_uniform_two_block_ranks():
    tests = 0
    for radius in range(4):
        n = 12 * radius + 25
        assert relation_rank(radius, (0,), n) == relation_rank(radius, (0,), None)
        lag_radius = 3 * n + 4 * radius + 16
        for lag in range(-lag_radius, lag_radius + 1):
            assert relation_rank(radius, (0, lag), n) == relation_rank(
                radius, (0, lag), None
            )
            tests += 1
    assert tests == sum(2 * (3 * (12 * L + 25) + 4 * L + 16) + 1
                        for L in range(4))
    print(f"uniform bounded two-block relation ranks: {tests} tests: PASS")


def relation_at_scales(q0: Poly, q1: Poly, q2: Poly, scales) -> bool:
    return all(padd(q0, pshift(q1, n), pshift(q2, 2 * n)) == ZERO
               for n in scales)


def check_three_scale_rigidity():
    polys = tuple(frozenset(e for e in range(-2, 3) if mask >> (e + 2) & 1)
                  for mask in range(32))
    scale_triples = ((0, 1, 2), (-1, 1, 3), (1, 2, 5))
    solutions = 0
    for q0, q1, q2 in product(polys, repeat=3):
        if relation_at_scales(q0, q1, q2, scale_triples[0]):
            assert (q0, q1, q2) == (ZERO, ZERO, ZERO)
            solutions += 1
    assert solutions == 1

    for scales in scale_triples:
        q2 = ONE
        n, m, _ = scales
        q1 = padd(frozenset((n,)), frozenset((m,)))
        q0 = padd(pshift(q1, n), frozenset((2 * n,)))
        assert q0 == frozenset((n + m,))
        assert relation_at_scales(q0, q1, q2, (n, m))
        assert not relation_at_scales(q0, q1, q2, scales)
    print("exact two-scale examples and three-scale fixed-triple rigidity: PASS")


def biased_sign_expectation(mean: F, count: int) -> F:
    p_plus = (1 + mean) / 2
    p_minus = (1 - mean) / 2
    expectation = F(0)
    for signs in product((-1, 1), repeat=count):
        probability = F(1)
        value = 1
        for sign in signs:
            probability *= p_plus if sign == 1 else p_minus
            value *= sign
        expectation += value * probability
    return expectation


def check_soft_bias_is_not_defect():
    beta = F(3, 5)
    theta = F(2, 5)
    # Three disjoint two-site blocks in an iid biased process.
    joint_iid = biased_sign_expectation(beta, 6)
    product_iid = biased_sign_expectation(beta, 2) ** 3
    assert joint_iid == beta**6 == product_iid

    # Three distinct Markov increments E_0,E_n,E_2n are iid signs of mean
    # theta.  Their uncentered coefficient is nonzero but equals the product
    # of the three individual means; the centered coefficient is zero.
    joint_markov = biased_sign_expectation(theta, 3)
    assert joint_markov == theta**3
    centered = F(0)
    p_plus = (1 + theta) / 2
    p_minus = (1 - theta) / 2
    for signs in product((-1, 1), repeat=3):
        probability = F(1)
        value = F(1)
        for sign in signs:
            probability *= p_plus if sign == 1 else p_minus
            value *= sign - theta
        centered += value * probability
    assert centered == 0
    print("iid/Markov nonzero bias versus centered-defect separation: PASS")


def check_triple_spike_and_telescoping():
    finite_probability = F(1, 4)
    product_probability = F(1, 8)
    assert finite_probability - product_probability == F(1, 8)
    # Three sign-factor L1 errors bounded by 2*(1/24) telescope below 1/4.
    sign_product_error = 3 * 2 * F(1, 24)
    assert sign_product_error == F(1, 4)
    assert 1 - sign_product_error == F(3, 4)
    print("hard triple cell spike and fixed-time telescoping budget: PASS")


def main():
    check_uniform_set_errors()
    check_leash_weight_tails()
    check_moving_witness_trap()
    check_laurent_kernel_and_slices()
    check_uniform_two_block_ranks()
    check_three_scale_rigidity()
    check_soft_bias_is_not_defect()
    check_triple_spike_and_telescoping()
    print("R-598 leash/rank-one/category ledgers: PASS")


if __name__ == "__main__":
    main()

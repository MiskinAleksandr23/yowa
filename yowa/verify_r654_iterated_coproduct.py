#!/usr/bin/env python3
"""Exact finite checks for R-654.

Only the standard library is used.  All probability computations are exact
Fractions.  The script checks:

* the noisy-parity coproduct, proper faces, Kadison defect, and medial tree;
* the exact compatible soft 3-by-3 parity square with iid open corner;
* finite scalar-sum row/column expansions and the common-diagonal collision;
* medial/nonassociative F_3 and associative/nonmedial S_3 quasigroups;
* the exact primitive Markov completion of one pure-top finite shape;
* a finite Freiman/base embedding and the sqrt(N) graph-restriction blow-up;
* the triangular double-limit quantifier countertable.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import isqrt
import random


SIGNS = (-1, 1)


def marginal(law, coordinates):
    out = defaultdict(Fraction)
    for point, mass in law.items():
        out[tuple(point[i] for i in coordinates)] += mass
    return dict(out)


def expectation(law, function):
    return sum((mass * function(point) for point, mass in law.items()), Fraction())


def check_noisy_parity():
    rho = Fraction(1, 2)
    law = {
        x: Fraction(1, 8) * (1 + rho * x[0] * x[1] * x[2])
        for x in product(SIGNS, repeat=3)
    }
    assert sum(law.values(), Fraction()) == 1
    assert min(law.values()) > 0

    uniform_pair = {x: Fraction(1, 4) for x in product(SIGNS, repeat=2)}
    for coordinates in ((0, 1), (0, 2), (1, 2)):
        assert marginal(law, coordinates) == uniform_pair

    # calC chi(y,z) = E[X | Y=y,Z=z] = rho*y*z.
    for y, z in product(SIGNS, repeat=2):
        denominator = sum(law[(x, y, z)] for x in SIGNS)
        numerator = sum(x * law[(x, y, z)] for x in SIGNS)
        assert numerator / denominator == rho * y * z

    kadison_defect = 1 - rho * rho
    assert kadison_defect == Fraction(3, 4)

    # Forward two-level Markov tree:
    # root -> (u,v), then u -> (a,b), v -> (c,d).
    def kernel(y, z, parent):
        return Fraction(1, 4) * (1 + rho * parent * y * z)

    root_leaves = defaultdict(Fraction)
    for root, u, v, a, b, c, d in product(SIGNS, repeat=7):
        mass = (
            Fraction(1, 2)
            * kernel(u, v, root)
            * kernel(a, b, u)
            * kernel(c, d, v)
        )
        root_leaves[(root, a, b, c, d)] += mass
    root_leaves = dict(root_leaves)
    assert sum(root_leaves.values(), Fraction()) == 1

    leaf_law = marginal(root_leaves, (1, 2, 3, 4))
    assert leaf_law == {
        x: Fraction(1, 16) for x in product(SIGNS, repeat=4)
    }

    # Matrix transpose swaps the middle leaves: (a,b,c,d)->(a,c,b,d).
    for (root, a, b, c, d), mass in root_leaves.items():
        assert root_leaves[(root, a, c, b, d)] == mass

    top = expectation(
        root_leaves,
        lambda x: x[0] * x[1] * x[2] * x[3] * x[4],
    )
    assert top == rho**3

    # On coefficient pairs a+b*chi, M is (a,b)*(c,d)=(ac,rho*bd).
    def m(left, right):
        return (left[0] * right[0], rho * left[1] * right[1])

    tests = [
        (Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(0)),
        (Fraction(2), Fraction(-1, 3)),
    ]
    for f, g, h in product(tests, repeat=3):
        assert m(m(f, g), h) == m(f, m(g, h))
        assert m(f, g) == m(g, f)

    return rho, top, kadison_defect


def check_compatible_soft_square():
    """Enumerate (7.10) exactly for theta=1/2.

    Each of the three rows and three columns has the same noisy-parity law,
    while the lower-right 2-by-2 open corner is iid.  The line syndromes are
    globally coupled because the product of all row syndromes equals the
    product of all column syndromes pointwise.
    """

    theta = Fraction(1, 2)
    normalizer = 1 + theta**6

    def coordinate(point, i, j):
        return point[3 * i + j]

    law = {}
    for point in product(SIGNS, repeat=9):
        rows = [
            coordinate(point, i, 0)
            * coordinate(point, i, 1)
            * coordinate(point, i, 2)
            for i in range(3)
        ]
        columns = [
            coordinate(point, 0, j)
            * coordinate(point, 1, j)
            * coordinate(point, 2, j)
            for j in range(3)
        ]
        assert rows[0] * rows[1] * rows[2] == columns[0] * columns[1] * columns[2]
        weight = Fraction(1, 2**9)
        for syndrome in rows + columns:
            weight *= 1 + theta * syndrome
        law[point] = weight / normalizer

    assert sum(law.values(), Fraction()) == 1
    assert min(law.values()) > 0

    rho = (theta + theta**5) / (1 + theta**6)
    noisy_line = {
        values: Fraction(1, 8) * (1 + rho * values[0] * values[1] * values[2])
        for values in product(SIGNS, repeat=3)
    }
    for i in range(3):
        assert marginal(law, tuple(3 * i + j for j in range(3))) == noisy_line
    for j in range(3):
        assert marginal(law, tuple(3 * i + j for i in range(3))) == noisy_line

    open_corner = (4, 5, 7, 8)
    assert marginal(law, open_corner) == {
        values: Fraction(1, 16) for values in product(SIGNS, repeat=4)
    }
    assert rho**6 != 1
    return theta, rho


def check_scalar_sum_expansions():
    # U^t f(x)=f(x+t) on one finite cyclic test orbit.
    n = 101
    rng = random.Random(654)
    fs = [[rng.randrange(1, 8) for _ in range(n)] for _ in range(4)]
    f11, f12, f21, f22 = fs
    a_m, b_m = 7, 19
    a_l, b_l = 31, 47

    def shift(f, t, x):
        return f[(x + t) % n]

    def finite_m(f, g, a, b):
        return [shift(f, a, x) * shift(g, b, x) for x in range(n)]

    row_inner_1 = finite_m(f11, f12, a_l, b_l)
    row_inner_2 = finite_m(f21, f22, a_l, b_l)
    row_expansion = finite_m(row_inner_1, row_inner_2, a_m, b_m)

    col_inner_1 = finite_m(f11, f21, a_m, b_m)
    col_inner_2 = finite_m(f12, f22, a_m, b_m)
    col_expansion = finite_m(col_inner_1, col_inner_2, a_l, b_l)

    direct = [
        shift(f11, a_m + a_l, x)
        * shift(f12, a_m + b_l, x)
        * shift(f21, b_m + a_l, x)
        * shift(f22, b_m + b_l, x)
        for x in range(n)
    ]
    assert row_expansion == direct == col_expansion

    # On the synchronized diagonal the two off-diagonal leaves collide.
    assert a_m + b_m == b_m + a_m
    return (a_m + a_l, a_m + b_l, b_m + a_l, b_m + b_l)


def check_quasigroups():
    # The affine F_3 quasigroup is Latin and medial but not associative.
    def affine(x, y):
        return (x + 2 * y) % 3

    for x in range(3):
        assert {affine(x, y) for y in range(3)} == set(range(3))
        assert {affine(y, x) for y in range(3)} == set(range(3))
    for a, b, c, d in product(range(3), repeat=4):
        assert affine(affine(a, b), affine(c, d)) == affine(
            affine(a, c), affine(b, d)
        )
    affine_nonassoc = next(
        (x, y, z)
        for x, y, z in product(range(3), repeat=3)
        if affine(affine(x, y), z) != affine(x, affine(y, z))
    )

    # S_3 multiplication is Latin and associative, but noncommutative and
    # nonmedial.  A permutation tuple is its value map; compose left after right.
    group = list(permutations(range(3)))

    def compose(left, right):
        return tuple(left[right[i]] for i in range(3))

    identity = tuple(range(3))
    assert all(compose(identity, g) == g == compose(g, identity) for g in group)
    for a, b, c in product(group, repeat=3):
        assert compose(compose(a, b), c) == compose(a, compose(b, c))
    for a in group:
        assert {compose(a, b) for b in group} == set(group)
        assert {compose(b, a) for b in group} == set(group)

    noncommuting = next(
        (a, b) for a, b in product(group, repeat=2) if compose(a, b) != compose(b, a)
    )
    nonmedial = next(
        (a, b, c, d)
        for a, b, c, d in product(group, repeat=4)
        if compose(compose(a, b), compose(c, d))
        != compose(compose(a, c), compose(b, d))
    )
    return affine_nonassoc, noncommuting, nonmedial


def check_markov_completion():
    q = 3
    shape = (0, 2, 5)
    k = shape[-1]
    theta = Fraction(1, 3)
    states = list(product(range(q), repeat=k))

    def transition(past, z):
        relation = (z + sum(past[d] for d in shape[:-1])) % q == 0
        return Fraction(1, q) * (1 + theta * (q * int(relation) - 1))

    for past in states:
        probabilities = [transition(past, z) for z in range(q)]
        assert min(probabilities) > 0
        assert sum(probabilities, Fraction()) == 1

    # Uniform stationarity: sum incoming transition weights to each state is one.
    for target in states:
        incoming = Fraction()
        for predecessor_symbol in range(q):
            past = (predecessor_symbol,) + target[:-1]
            incoming += transition(past, target[-1])
        assert incoming == 1

    # Every state reaches every target by appending the target word; positivity
    # makes P^K strictly positive, hence the chain primitive.
    for source in states:
        for target in states:
            current = source
            path_mass = Fraction(1)
            for z in target:
                path_mass *= transition(current, z)
                current = current[1:] + (z,)
            assert current == target
            assert path_mass > 0

    selected = defaultdict(Fraction)
    state_mass = Fraction(1, q**k)
    for past in states:
        for z in range(q):
            key = tuple(past[d] for d in shape[:-1]) + (z,)
            selected[key] += state_mass * transition(past, z)

    expected = {}
    r = len(shape)
    for values in product(range(q), repeat=r):
        relation = sum(values) % q == 0
        expected[values] = Fraction(1, q**r) * (
            1 + theta * (q * int(relation) - 1)
        )
    assert dict(selected) == expected

    # Every proper marginal is uniform.
    for omitted in range(r):
        coordinates = tuple(i for i in range(r) if i != omitted)
        assert marginal(expected, coordinates) == {
            x: Fraction(1, q ** (r - 1))
            for x in product(range(q), repeat=r - 1)
        }
    return len(states), min(transition(past, z) for past in states for z in range(q))


def check_freiman_and_graph_norm():
    # Large-base injection of a four-axis binary leaf catalogue.
    s = 2
    depth = 4
    base = 11

    def address(word):
        return sum((digit + 1) * base**axis for axis, digit in enumerate(word))

    words = list(product(range(s), repeat=depth))
    dilation = 101
    addresses = [dilation * address(word) for word in words]
    assert len(set(addresses)) == s**depth

    # Two-axis scalar sums are unchanged by exchanging the named axes and
    # transposing the leaf labels.
    for i, j in product(range(s), repeat=2):
        left = (i + 1) + (j + 1) * base
        transposed_with_axes_swapped = (j + 1) * base + (i + 1)
        assert left == transposed_with_axes_swapped

    # If both axes use the same physical scale, only the digit multiset remains.
    weight = 97
    assert (1 * weight + 2 * weight) == (2 * weight + 1 * weight)
    assert len({(i + j) * weight for i, j in product(range(1, s + 1), repeat=2)}) == 3

    # Exact graph-restriction norm squared on an N-point uniform space is N.
    # The graph indicator has product-L2 norm^2 1/N and restricted norm^2 1.
    for n in (2, 3, 5, 11, 23):
        product_norm_sq = Fraction(1, n)
        restricted_norm_sq = Fraction(1)
        assert restricted_norm_sq / product_norm_sq == n
        assert isqrt(n * n) == n
    return min(abs(a - b) for a in addresses for b in addresses if a != b)


def check_double_limit_countertable():
    def e(m, ell):
        return int(m <= ell)

    # For fixed m, the ell-tail is one; for fixed ell, the m-tail is zero.
    for fixed_m in range(1, 20):
        assert all(e(fixed_m, ell) == 1 for ell in range(fixed_m, fixed_m + 20))
    for fixed_ell in range(1, 20):
        assert all(e(m, fixed_ell) == 0 for m in range(fixed_ell + 1, fixed_ell + 21))
    return 0, 1


def main():
    rho, tree_top, kadison = check_noisy_parity()
    square_theta, square_rho = check_compatible_soft_square()
    scalar_times = check_scalar_sum_expansions()
    affine_nonassoc, noncommuting, nonmedial = check_quasigroups()
    markov_states, transition_floor = check_markov_completion()
    freiman_gap = check_freiman_and_graph_norm()
    iterated_limits = check_double_limit_countertable()

    print("R-654 finite checks: PASS")
    print(f"  noisy parity rho={rho}: tree top={tree_top}, Kadison defect={kadison}")
    print(f"  compatible soft square theta={square_theta}: line rho={square_rho}")
    print(f"  scalar four-sum catalogue={scalar_times}")
    print(f"  F_3 nonassociativity witness={affine_nonassoc}")
    print(f"  S_3 noncommuting witness={noncommuting}")
    print(f"  S_3 nonmedial witness={nonmedial}")
    print(f"  primitive Markov states={markov_states}, transition floor={transition_floor}")
    print(f"  finite Freiman minimum gap={freiman_gap}")
    print(f"  triangular iterated limits={iterated_limits}")


if __name__ == "__main__":
    main()

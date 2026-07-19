#!/usr/bin/env python3
"""Exact finite ledgers for R-617.

The infinite mixing and ultrapower conclusions are proved in the report.
This checker verifies the finite cocycle, residue, renewal, algebraic, and
quasigroup identities on which those proofs rely.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


def floor_fraction(x: Fraction) -> int:
    return x.numerator // x.denominator


def fracpart(x: Fraction) -> Fraction:
    return x - floor_fraction(x)


def alpha(g: Fraction, c: Fraction) -> int:
    value = c + g - fracpart(c + g)
    assert value.denominator == 1
    return value.numerator


def check_coinduced_cocycle_and_roots() -> None:
    gs = [Fraction(a, b) for b in range(1, 9) for a in range(-10, 11)]
    cs = sorted({fracpart(x) for x in gs})
    for g in gs:
        for h in gs[::7]:
            for c in cs:
                assert alpha(g + h, c) == alpha(g, c) + alpha(h, fracpart(c + g))
    for n in range(-8, 9):
        for c in cs:
            assert alpha(Fraction(n), c) == n
    for q in range(1, 10):
        g = Fraction(1, q)
        for c in cs:
            total = sum(alpha(g, fracpart(c + j * g)) for j in range(q))
            assert total == 1
    for q in range(1, 7):
        for r in range(1, 7):
            assert Fraction(r, q * r) == Fraction(1, q)


def residue_partition(qs: list[Fraction]) -> list[list[int]]:
    groups: dict[Fraction, list[int]] = defaultdict(list)
    for i, q in enumerate(qs):
        groups[fracpart(q)].append(i)
    return list(groups.values())


def check_signed_residue_formula() -> None:
    rows = [-11, -4, 0, 7, 18]
    for a, b in ((1, 3), (-2, 5), (5, 4), (-3, 7)):
        qs = [Fraction(a * n, b) for n in rows]
        for block in residue_partition(qs):
            anchor = block[0]
            for i in block:
                difference = qs[i] - qs[anchor]
                assert difference.denominator == 1
                assert difference == Fraction(a * (rows[i] - rows[anchor]), b)
                assert (rows[i] - rows[anchor]) % b == 0
        for i, j in combinations(range(len(rows)), 2):
            same = fracpart(qs[i]) == fracpart(qs[j])
            assert same == ((rows[i] - rows[j]) % b == 0)


SignState = tuple[int, tuple[int, ...], int]


def build_renewal_chain(
    r: int, p: Fraction, rho: Fraction
) -> tuple[list[SignState], dict[SignState, Fraction], dict[SignState, dict[SignState, Fraction]]]:
    block_laws: list[tuple[int, tuple[int, ...], Fraction]] = []
    for payload in product((-1, 1), repeat=r):
        mass = p * (1 + rho * product_int(payload)) / (2**r)
        if mass:
            block_laws.append((r, payload, mass))
    for payload in product((-1, 1), repeat=r + 1):
        mass = (1 - p) / (2 ** (r + 1))
        block_laws.append((r + 1, payload, mass))
    assert sum((mass for _, _, mass in block_laws), Fraction(0)) == 1

    states = [(length, payload, age) for length, payload, _ in block_laws for age in range(length)]
    mean_length = r + 1 - p
    stationary: dict[SignState, Fraction] = {}
    law_by_block = {(length, payload): mass for length, payload, mass in block_laws}
    for state in states:
        length, payload, _ = state
        stationary[state] = law_by_block[(length, payload)] / mean_length
    assert sum(stationary.values(), Fraction(0)) == 1

    transition: dict[SignState, dict[SignState, Fraction]] = {}
    for state in states:
        length, payload, age = state
        if age + 1 < length:
            transition[state] = {(length, payload, age + 1): Fraction(1)}
        else:
            transition[state] = {
                (new_length, new_payload, 0): mass
                for new_length, new_payload, mass in block_laws
            }
    return states, stationary, transition


def product_int(xs: tuple[int, ...] | list[int]) -> int:
    out = 1
    for x in xs:
        out *= x
    return out


def renewal_moment(
    times: list[int],
    stationary: dict[SignState, Fraction],
    transition: dict[SignState, dict[SignState, Fraction]],
) -> Fraction:
    if not times:
        return Fraction(1)
    lo = min(times)
    wanted = {t - lo for t in times}
    current = dict(stationary)
    for t in range(max(wanted) + 1):
        if t in wanted:
            current = {
                state: mass * state[1][state[2]] for state, mass in current.items()
            }
        if t != max(wanted):
            nxt: dict[SignState, Fraction] = defaultdict(Fraction)
            for state, mass in current.items():
                for new_state, probability in transition[state].items():
                    nxt[new_state] += mass * probability
            current = nxt
    return sum(current.values(), Fraction(0))


def coinduced_moment(
    qs: list[Fraction],
    stationary: dict[SignState, Fraction],
    transition: dict[SignState, dict[SignState, Fraction]],
) -> Fraction:
    out = Fraction(1)
    for block in residue_partition(qs):
        anchor = block[0]
        times = []
        for i in block:
            difference = qs[i] - qs[anchor]
            assert difference.denominator == 1
            times.append(difference.numerator)
        out *= renewal_moment(times, stationary, transition)
    return out


def check_renewal_and_q_field() -> None:
    r = 3
    p = Fraction(2, 5)
    rho = Fraction(1, 2)
    _, stationary, transition = build_renewal_chain(r, p, rho)
    beta = rho * p / (r + 1 - p)
    assert renewal_moment([0, 1, 2], stationary, transition) == beta

    # Every Walsh moment on fewer than r distinct sites vanishes.
    sites = list(range(-4, 5))
    for size in range(1, r):
        for chosen in combinations(sites, size):
            assert renewal_moment(list(chosen), stationary, transition) == 0

    for q in range(-5, 6):
        if q == 0:
            continue
        value = renewal_moment([q * j for j in range(r)], stationary, transition)
        assert value == (beta if abs(q) == 1 else 0)

    assert coinduced_moment([Fraction(j) for j in range(r)], stationary, transition) == beta
    for denominator in range(2, 8):
        qs = [Fraction(j, denominator) for j in range(r)]
        assert coinduced_moment(qs, stationary, transition) == 0


def parity_cell_probability(cell: tuple[int, ...], rho: Fraction) -> Fraction:
    return Fraction(1, 2 ** len(cell)) * (1 + rho * product_int(cell))


def check_rolewise_permutation_failure() -> None:
    rho = Fraction(3, 5)
    cells = list(product((-1, 1), repeat=3))
    matched = Fraction(0)
    moved = Fraction(0)
    for cell0 in cells:
        for cell1 in cells:
            mass = parity_cell_probability(cell0, rho) * parity_cell_probability(cell1, rho)
            matched += mass * cell0[0] * cell0[1] * cell0[2]
            moved += mass * cell1[0] * cell0[1] * cell0[2]
    assert matched == rho
    assert moved == 0


Poly = list[int]


def trim(poly: Poly, p: int) -> Poly:
    out = [x % p for x in poly]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_mul(a: Poly, b: Poly, p: int) -> Poly:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % p
    return trim(out, p)


def poly_pow(a: Poly, n: int, p: int) -> Poly:
    out = [1]
    base = a
    while n:
        if n & 1:
            out = poly_mul(out, base, p)
        base = poly_mul(base, base, p)
        n //= 2
    return out


def poly_divmod(a: Poly, b: Poly, p: int) -> tuple[Poly, Poly]:
    a = trim(a, p)
    b = trim(b, p)
    rem = a[:]
    quo = [0] * max(1, len(a) - len(b) + 1)
    inv = pow(b[-1], -1, p)
    while len(rem) >= len(b) and rem != [0]:
        degree = len(rem) - len(b)
        coefficient = rem[-1] * inv % p
        quo[degree] = coefficient
        for j, value in enumerate(b):
            rem[degree + j] = (rem[degree + j] - coefficient * value) % p
        rem = trim(rem, p)
    return trim(quo, p), trim(rem, p)


def x_power_minus_one(n: int, p: int) -> Poly:
    out = [0] * (n + 1)
    out[0] = (-1) % p
    out[n] = 1
    return out


def check_rank_one_binomial_divisibility() -> None:
    p = 2
    samples = [
        [1, 1, 1],                 # divides x^3-1
        [1, 1, 0, 1],              # divides x^7-1
        poly_pow([1, 1, 1], 3, p), # repeated factors need Frobenius
    ]
    witnesses = [3, 7, 12]
    for polynomial, exponent in zip(samples, witnesses):
        _, remainder = poly_divmod(x_power_minus_one(exponent, p), polynomial, p)
        assert remainder == [0]

    # Clearing rational denominators turns the exponents into an ordinary
    # polynomial variable v=u^(1/N).
    rational_support = [Fraction(-1, 3), Fraction(0), Fraction(2, 3)]
    shifted = [x - min(rational_support) for x in rational_support]
    integer_exponents = [int(3 * x) for x in shifted]
    assert integer_exponents == [0, 1, 3]
    _, remainder = poly_divmod(x_power_minus_one(7, 2), [1, 1, 0, 1], 2)
    assert remainder == [0]


Permutation = tuple[int, ...]


def compose_perm(a: Permutation, b: Permutation) -> Permutation:
    return tuple(a[b[i]] for i in range(len(a)))


def check_nonmedial_quasigroup() -> None:
    # S_3 under composition is a quasigroup and is nonmedial.
    elements = list(product(range(3), repeat=3))
    elements = [x for x in elements if sorted(x) == [0, 1, 2]]
    index = {x: i for i, x in enumerate(elements)}
    size = len(elements)
    counts_ab: dict[tuple[int, int], int] = defaultdict(int)
    counts_ac: dict[tuple[int, int], int] = defaultdict(int)
    counts_bc: dict[tuple[int, int], int] = defaultdict(int)
    triples: set[tuple[int, int, int]] = set()
    for a in elements:
        for b in elements:
            c = compose_perm(a, b)
            ia, ib, ic = index[a], index[b], index[c]
            counts_ab[(ia, ib)] += 1
            counts_ac[(ia, ic)] += 1
            counts_bc[(ib, ic)] += 1
            triples.add((ia, ib, ic))
    assert len(triples) == size * size
    assert set(counts_ab.values()) == {1}
    assert set(counts_ac.values()) == {1}
    assert set(counts_bc.values()) == {1}

    found_nonmedial = False
    for a, b, c, d in product(elements, repeat=4):
        left = compose_perm(compose_perm(a, b), compose_perm(c, d))
        right = compose_perm(compose_perm(a, c), compose_perm(b, d))
        if left != right:
            found_nonmedial = True
            break
    assert found_nonmedial


Support = frozenset[tuple[Fraction, ...]]


def support_mul(a: Support, b: Support) -> Support:
    out: set[tuple[Fraction, ...]] = set()
    for x in a:
        for y in b:
            z = tuple(u + v for u, v in zip(x, y))
            if z in out:
                out.remove(z)
            else:
                out.add(z)
    return frozenset(out)


def support_square(a: Support) -> Support:
    return support_mul(a, a)


def simplex_generator(n: int, dimension: int) -> Support:
    scale = Fraction(1, 2**n)
    zero = tuple(Fraction(0) for _ in range(dimension))
    points = {zero}
    for i in range(dimension):
        point = [Fraction(0) for _ in range(dimension)]
        point[i] = scale
        points.add(tuple(point))
    return frozenset(points)


def dilate_support(a: Support, scale: int) -> Support:
    return frozenset(tuple(scale * x for x in point) for point in a)


def affine_rank(points: Support) -> int:
    pts = list(points)
    if len(pts) <= 1:
        return 0
    matrix = [[x - y for x, y in zip(point, pts[0])] for point in pts[1:]]
    rank = 0
    cols = len(matrix[0])
    for col in range(cols):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        divisor = matrix[rank][col]
        matrix[rank] = [x / divisor for x in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank and matrix[i][col]:
                factor = matrix[i][col]
                matrix[i] = [x - factor * y for x, y in zip(matrix[i], matrix[rank])]
        rank += 1
    return rank


def check_saturated_simplex_dilation() -> None:
    dimension = 3
    for n in range(5):
        gn = simplex_generator(n, dimension)
        gnext = simplex_generator(n + 1, dimension)
        assert support_square(gnext) == gn
        assert dilate_support(gnext, 2) == gn
        assert affine_rank(gn) == dimension
        for removed in gn:
            face = frozenset(set(gn) - {removed})
            assert affine_rank(face) <= dimension - 1

    g0 = simplex_generator(0, dimension)
    current = g0
    for k in range(1, 5):
        current = support_square(current)
        assert current == dilate_support(g0, 2**k)

    # Multiplication by two on Q/Z is not an internal coordinate bijection.
    assert fracpart(Fraction(2) * Fraction(0)) == fracpart(Fraction(2) * Fraction(1, 2))


def main() -> None:
    check_coinduced_cocycle_and_roots()
    check_signed_residue_formula()
    check_renewal_and_q_field()
    check_rolewise_permutation_failure()
    check_rank_one_binomial_divisibility()
    check_nonmedial_quasigroup()
    check_saturated_simplex_dilation()
    print("R-617 exact finite checks: PASS")


if __name__ == "__main__":
    main()

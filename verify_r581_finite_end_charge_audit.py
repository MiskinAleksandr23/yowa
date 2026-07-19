#!/usr/bin/env python3
"""Independent exact ledgers for the R-581 audit of R-578."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb
from random import Random


def degree(p: int) -> int:
    return p.bit_length() - 1


def poly_mul(a: int, b: int) -> int:
    answer = 0
    while b:
        if b & 1:
            answer ^= a
        a <<= 1
        b >>= 1
    return answer


def poly_divmod(a: int, b: int) -> tuple[int, int]:
    quotient = 0
    while a and degree(a) >= degree(b):
        shift = degree(a) - degree(b)
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def poly_gcd(a: int, b: int) -> int:
    while b:
        _, remainder = poly_divmod(a, b)
        a, b = b, remainder
    return a


def poly_pow(a: int, exponent: int) -> int:
    answer = 1
    while exponent:
        if exponent & 1:
            answer = poly_mul(answer, a)
        a = poly_mul(a, a)
        exponent >>= 1
    return answer


def poly_mod_pow_u(exponent: int, modulus: int) -> int:
    base = poly_divmod(0b10, modulus)[1]
    answer = 1
    while exponent:
        if exponent & 1:
            answer = poly_divmod(poly_mul(answer, base), modulus)[1]
        base = poly_divmod(poly_mul(base, base), modulus)[1]
        exponent >>= 1
    return answer


def is_irreducible(p: int) -> bool:
    d = degree(p)
    if d <= 0 or not (p & 1):
        return False
    for q_degree in range(1, d // 2 + 1):
        for low in range(1 << q_degree):
            q = (1 << q_degree) | low
            if q & 1 and poly_divmod(p, q)[1] == 0:
                return False
    return True


def factor_irreducibles(p: int) -> list[tuple[int, int]]:
    factors: list[tuple[int, int]] = []
    for d in range(1, degree(p) + 1):
        for low in range(1 << d):
            q = (1 << d) | low
            if not (q & 1) or not is_irreducible(q):
                continue
            multiplicity = 0
            while poly_divmod(p, q)[1] == 0:
                p = poly_divmod(p, q)[0]
                multiplicity += 1
            if multiplicity:
                factors.append((q, multiplicity))
    assert p == 1
    return factors


def root_order(irreducible: int) -> int:
    for order in range(1, (1 << degree(irreducible))):
        if poly_mod_pow_u(order, irreducible) == 1:
            return order
    raise AssertionError(irreducible)


def lcm(a: int, b: int) -> int:
    return a // poly_int_gcd(a, b) * b


def poly_int_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def predicted_period(g: int) -> int:
    factors = factor_irreducibles(g)
    maximum_multiplicity = max(e for _, e in factors)
    frobenius = 1
    while frobenius < maximum_multiplicity:
        frobenius *= 2
    odd_order = 1
    for factor, _ in factors:
        odd_order = lcm(odd_order, root_order(factor))
    return frobenius * odd_order


def least_period(g: int, limit: int) -> int:
    for n in range(1, limit + 1):
        if poly_divmod(1 ^ (1 << n), g)[1] == 0:
            return n
    raise AssertionError((g, limit))


def audit_all_small_binomial_periods() -> None:
    # Exhaust every normalized nonunit polynomial through degree seven.
    for d in range(1, 8):
        for middle in range(1 << (d - 1)):
            g = (1 << d) | (middle << 1) | 1
            predicted = predicted_period(g)
            assert least_period(g, predicted) == predicted


def gf4_mul(a: int, b: int) -> int:
    return poly_divmod(poly_mul(a, b), 0b111)[1]


def gf4_pow(a: int, exponent: int) -> int:
    assert a or exponent >= 0
    if exponent < 0:
        # Every nonzero F4 element has order three.
        exponent %= 3
    answer = 1
    while exponent:
        if exponent & 1:
            answer = gf4_mul(answer, a)
        a = gf4_mul(a, a)
        exponent >>= 1
    return answer


def generalized_binom_mod2(n: int, j: int) -> int:
    if j < 0:
        return 0
    if n >= 0:
        return (comb(n, j) & 1) if j <= n else 0
    return comb(-n + j - 1, j) & 1


def hasse_laurent(exponents: set[int], j: int, alpha: int) -> int:
    answer = 0
    for n in exponents:
        if generalized_binom_mod2(n, j):
            answer ^= gf4_pow(alpha, n - j)
    return answer


def audit_hasse_jets() -> None:
    f = {-5, -1, 0, 2, 7}
    for alpha in (0b10, 0b11):
        for t in range(-11, 12):
            shifted = {n + t for n in f}
            for j in range(7):
                right = 0
                for ell in range(j + 1):
                    if generalized_binom_mod2(t, ell):
                        term = gf4_mul(
                            gf4_pow(alpha, t - ell),
                            hasse_laurent(f, j - ell, alpha),
                        )
                        right ^= term
                assert hasse_laurent(shifted, j, alpha) == right

    # For g=h^e, the two root jets through order e-1 separate every residue.
    h = 0b111
    for multiplicity in range(1, 4):
        g = poly_pow(h, multiplicity)
        seen: dict[tuple[int, ...], int] = {}
        for residue in range(1 << degree(g)):
            support = {n for n in range(degree(g)) if residue >> n & 1}
            jets = tuple(
                hasse_laurent(support, j, alpha)
                for alpha in (0b10, 0b11)
                for j in range(multiplicity)
            )
            assert jets not in seen
            seen[jets] = residue


def boundary(rows: tuple[int, ...], mask: int) -> int:
    answer = 0
    for e, row in enumerate(rows):
        if mask >> e & 1:
            answer ^= row
    return answer


def gf2_rank(rows: tuple[int, ...]) -> int:
    pivots: dict[int, int] = {}
    for row in rows:
        while row:
            bit = degree(row)
            if bit in pivots:
                row ^= pivots[bit]
            else:
                pivots[bit] = row
                break
    return len(pivots)


def audit_es_and_full_conditioning() -> None:
    rows = (0b0011, 0b0110, 0b0101, 0b1110)
    kappas = (Fraction(1, 2), Fraction(1, 3), Fraction(2, 5), Fraction(1, 4))
    partitions: dict[int, Fraction] = defaultdict(Fraction)
    for mask in range(1 << len(rows)):
        weight = Fraction(1)
        for e, kappa in enumerate(kappas):
            if mask >> e & 1:
                weight *= kappa
        partitions[boundary(rows, mask)] += weight

    spin_weights = []
    for x in range(1 << 4):
        weight = Fraction(1)
        for row, kappa in zip(rows, kappas):
            character = -1 if ((row & x).bit_count() & 1) else 1
            weight *= 1 + kappa * character
        spin_weights.append(weight)
    denominator = sum(spin_weights)
    for f in range(1 << 4):
        numerator = sum(
            weight * (-1 if ((f & x).bit_count() & 1) else 1)
            for x, weight in enumerate(spin_weights)
        )
        assert Fraction(numerator, denominator) == Fraction(partitions.get(f, 0), partitions[0])

    # Directly recompute every random-cluster conditional from its rank
    # weight, including dependent and independent contexts.
    ps = tuple(2 * k / (1 + k) for k in kappas)
    for e in range(len(rows)):
        others = tuple(h for h in range(len(rows)) if h != e)
        for other_mask in range(1 << len(others)):
            opened = tuple(rows[h] for j, h in enumerate(others) if other_mask >> j & 1)
            r0 = gf2_rank(opened)
            r1 = gf2_rank(opened + (rows[e],))
            weight0 = Fraction(1, 2**r0) * (1 - ps[e])
            weight1 = Fraction(1, 2**r1) * ps[e]
            conditional = weight1 / (weight0 + weight1)
            expected = ps[e] if r1 == r0 else kappas[e]
            assert conditional == expected and conditional >= kappas[e]

    # A generic correlated full-support law verifies the abstract sequential
    # insertion product with the exact essential conditional minima.
    weights = tuple(Fraction(1 + ((7 * mask + 3) % 19)) for mask in range(16))
    normalizer = sum(weights)
    law = tuple(weight / normalizer for weight in weights)
    minima = []
    for e in range(4):
        conditional_values = []
        for others_code in range(8):
            closed = open_ = Fraction(0)
            for mask, probability in enumerate(law):
                code = (mask & ((1 << e) - 1)) | ((mask >> 1) & ~((1 << e) - 1))
                if code == others_code:
                    if mask >> e & 1:
                        open_ += probability
                    else:
                        closed += probability
            conditional_values.append(open_ / (open_ + closed))
        minima.append(min(conditional_values))
    assert law[-1] >= product_value(minima)


def product_value(values) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def polynomial_support(p: int) -> set[int]:
    return {n for n in range(p.bit_length()) if p >> n & 1}


def xor_sets(*sets: set[int]) -> set[int]:
    answer: set[int] = set()
    for values in sets:
        for value in values:
            if value in answer:
                answer.remove(value)
            else:
                answer.add(value)
    return answer


def support_product(left: set[int], right: set[int]) -> set[int]:
    return xor_sets(*({a + b for a in left} for b in right))


def audit_unit_gcd_certificate() -> None:
    # Use a different coprime pair from the R-578 checker.
    p0, p1 = 0b1011, 0b111
    assert poly_gcd(p0, p1) == 1
    # Exhaust small Q0,Q1 until one Bezout occurrence set is found.
    witness = None
    for q0 in range(1 << 7):
        for q1 in range(1 << 7):
            if poly_mul(q0, p0) ^ poly_mul(q1, p1) == 1:
                witness = (q0, q1)
                break
        if witness:
            break
    assert witness is not None
    q0, q1 = witness
    typed = {
        (0, exponent) for exponent in polynomial_support(q0)
    } ^ {
        (1, exponent) for exponent in polynomial_support(q1)
    }

    def typed_boundary(occurrences: set[tuple[int, int]]) -> set[int]:
        rows = (polynomial_support(p0), polynomial_support(p1))
        return xor_sets(*({base + site for site in rows[row_type]} for row_type, base in occurrences))

    assert typed_boundary(typed) == {0}
    diameter = max(base for _, base in typed) - min(base for _, base in typed)
    for n in (-100, -31, 37, 101):
        assert abs(n) > diameter
        doubled = typed ^ {(row_type, base + n) for row_type, base in typed}
        assert len(doubled) == 2 * len(typed)
        assert typed_boundary(doubled) == {0, n}


def trinomial_dilate(length: int) -> int:
    return 1 ^ (1 << length) ^ (1 << (2 * length))


def audit_tail_chains() -> None:
    h = 0b111
    for m in range(0, 50):
        length = 3 * m + 1
        p = trinomial_dilate(length)
        next_p = trinomial_dilate(length + 3)
        assert poly_gcd(p, next_p) == h
        quotient, remainder = poly_divmod(p, h)
        assert remainder == 0 and quotient.bit_count() == 4 * m + 1
        assert p.bit_count() == 3
        assert poly_mul(p, 1 ^ (1 << length)) == 1 ^ (1 << (3 * length))

    previous_2 = previous_5 = None
    for n in range(0, 8):
        length_2 = 1 << n
        p2 = trinomial_dilate(length_2)
        assert p2 == poly_pow(h, length_2)
        assert least_period(p2, 3 * length_2) == 3 * length_2
        if previous_2 is not None:
            assert poly_divmod(p2, previous_2)[1] == 0
        previous_2 = p2

        length_5 = 5**n
        p5 = trinomial_dilate(length_5)
        derivative = 1 << (length_5 - 1)
        assert poly_gcd(p5, derivative) == 1
        assert least_period(p5, 3 * length_5) == 3 * length_5
        if previous_5 is not None:
            assert poly_divmod(p5, previous_5)[1] == 0
        previous_5 = p5


def all_subspaces(dimension: int) -> set[frozenset[int]]:
    universe = range(1 << dimension)
    answer = set()
    for mask in range(1 << (1 << dimension)):
        subset = {x for x in universe if mask >> x & 1}
        if 0 in subset and all((x ^ y) in subset for x in subset for y in subset):
            answer.add(frozenset(subset))
    return answer


def audit_invariant_subspace_classification() -> None:
    h = 0b111
    for g in (poly_mul(h, h), poly_mul(h, 0b11)):
        dimension = degree(g)
        invariant = {
            space
            for space in all_subspaces(dimension)
            if all(poly_divmod(poly_mul(0b10, x), g)[1] in space for x in space)
        }
        divisors = [
            d
            for d_degree in range(degree(g) + 1)
            for d in range(1 << d_degree, 1 << (d_degree + 1))
            if d & 1 and poly_divmod(g, d)[1] == 0
        ]
        ideals = set()
        for divisor in divisors:
            ideal = frozenset(
                poly_divmod(poly_mul(divisor, q), g)[1]
                for q in range(1 << dimension)
            )
            ideals.add(ideal)
        assert invariant == ideals


def finite_record_parents(labels: dict[int, int], vertices: list[int]) -> dict[int, int]:
    parents = {}
    vertex_set = set(vertices)
    for t in vertices:
        candidates = [s for s in vertices if s > t and (s - t) % 4 == 0 and labels[s] < labels[t]]
        if candidates:
            parents[t] = min(candidates)
    return parents


def path_to_threshold(parents: dict[int, int], start: int, threshold: int) -> list[tuple[int, int]]:
    edges = []
    vertex = start
    while vertex <= threshold:
        parent = parents[vertex]
        edges.append((vertex, parent))
        vertex = parent
    return edges


def graph_boundary(edges: list[tuple[int, int]]) -> set[int]:
    return xor_sets(*({left, right} for left, right in edges))


def audit_actual_record_wiring() -> None:
    g_support = {0, 1, 2}
    for radius in range(0, 16):
        k = radius + 1
        cutoff = 3 * k + radius + 3
        upper = cutoff + 100
        vertices = list(range(0, upper + 1))
        rng = Random(581000 + radius)
        labels = {}
        for residue in range(4):
            residue_vertices = [t for t in vertices if t % 4 == residue]
            ranks = list(range(1, len(residue_vertices) + 1))
            rng.shuffle(ranks)
            for t, rank in zip(residue_vertices, ranks):
                labels[t] = rank
            labels[residue_vertices[-1]] = -1  # common lower sentinel
        parents = finite_record_parents(labels, vertices)

        q_support = {3 * j + offset for j in range(k) for offset in (0, 1)}
        all_edges: list[tuple[int, int]] = []
        for start in q_support:
            all_edges.extend(path_to_threshold(parents, start, cutoff))
        quotient_boundary = graph_boundary(all_edges)
        endpoints = quotient_boundary ^ q_support
        assert all(endpoint > cutoff for endpoint in endpoints)
        original_boundary = support_product(g_support, quotient_boundary)
        assert {site for site in original_boundary if -radius <= site <= radius} == {0}


def audit_record_tree_orders_and_block_overlap() -> None:
    # One-residue record tree interception/coalescence on every short order.
    for size in range(2, 8):
        for order in permutations(range(1, size)):
            values = order + (0,)
            parents = {
                i: next(j for j in range(i + 1, size) if values[j] < values[i])
                for i in range(size - 1)
            }
            for child, parent in parents.items():
                assert parent > child
                assert all(values[j] > values[child] for j in range(child + 1, parent))
            for parent in range(size - 1):
                lower_left = [i for i in range(parent) if values[i] < values[parent]]
                if lower_left:
                    last_lower = max(lower_left)
                    assert all(last_lower < child for child, p in parents.items() if p == parent)

    # Consecutive bases join all four residue components through overlapping
    # three-point blocks, away from any prescribed finite physical deletion.
    for start in range(20, 28):
        blocks = [{t, t + 1, t + 2} for t in range(start, start + 8)]
        adjacency: dict[int, set[int]] = defaultdict(set)
        for block in blocks:
            for a, b in combinations(block, 2):
                adjacency[a].add(b)
                adjacency[b].add(a)
        seen = {start}
        queue = deque([start])
        while queue:
            a = queue.popleft()
            for b in adjacency[a]:
                if b not in seen:
                    seen.add(b)
                    queue.append(b)
        assert seen == set().union(*blocks)
        assert {t % 4 for t in range(start, start + 8)} == {0, 1, 2, 3}


def main() -> None:
    audit_all_small_binomial_periods()
    audit_hasse_jets()
    audit_es_and_full_conditioning()
    audit_unit_gcd_certificate()
    audit_tail_chains()
    audit_invariant_subspace_classification()
    audit_actual_record_wiring()
    audit_record_tree_orders_and_block_overlap()
    print("R-581 independent finite end-charge audit ledgers: PASS")


if __name__ == "__main__":
    main()

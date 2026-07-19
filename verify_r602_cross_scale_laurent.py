#!/usr/bin/env python3
"""Exact finite checks for R-602.

Laurent polynomials over F_2 are odd-support exponent sets.  The script
checks Vandermonde/adjugate identities and enumerates the alternating Haar
subgroup path stress with exact rational probabilities.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, lcm
from random import Random


Poly = frozenset[int]


def add(*polys: Poly) -> Poly:
    out: set[int] = set()
    for poly in polys:
        out.symmetric_difference_update(poly)
    return frozenset(out)


def mul(left: Poly, right: Poly) -> Poly:
    out: set[int] = set()
    for a in left:
        for b in right:
            e = a + b
            if e in out:
                out.remove(e)
            else:
                out.add(e)
    return frozenset(out)


def shift(poly: Poly, amount: int) -> Poly:
    return frozenset(e + amount for e in poly)


ONE: Poly = frozenset((0,))


def determinant(matrix: list[list[Poly]]) -> Poly:
    n = len(matrix)
    out: Poly = frozenset()
    # In characteristic two determinant and permanent have the same signs.
    for sigma in permutations(range(n)):
        term = ONE
        for row, col in enumerate(sigma):
            term = mul(term, matrix[row][col])
        out = add(out, term)
    return out


def minor(matrix: list[list[Poly]], row0: int, col0: int) -> list[list[Poly]]:
    return [
        [entry for col, entry in enumerate(row) if col != col0]
        for row_index, row in enumerate(matrix)
        if row_index != row0
    ]


def vandermonde(scales: tuple[int, ...]) -> list[list[Poly]]:
    return [
        [frozenset((power * scale,)) for power in range(len(scales))]
        for scale in scales
    ]


def check_vandermonde_and_adjugate() -> None:
    rng = Random(602)
    for d in range(2, 6):
        for _ in range(12):
            scales = tuple(sorted(rng.sample(range(-9, 10), d)))
            matrix = vandermonde(scales)
            det = determinant(matrix)
            product_det = ONE
            for j, k in combinations(range(d), 2):
                product_det = mul(
                    product_det,
                    frozenset((scales[j], scales[k])),
                )
            assert det == product_det
            assert det

            p = [
                frozenset(e for e in range(-3, 4) if rng.randrange(2))
                for _ in range(d)
            ]
            q = [
                add(*(mul(matrix[j][i], p[i]) for i in range(d)))
                for j in range(d)
            ]
            for i in range(d):
                rhs = add(
                    *(
                        mul(determinant(minor(matrix, j, i)), q[j])
                        for j in range(d)
                    )
                )
                assert rhs == mul(det, p[i])
                for j in range(d):
                    assert len(determinant(minor(matrix, j, i))) <= factorial(d - 1)

    print("Laurent Vandermonde, adjugate, and cofactor-weight checks: PASS")


def parity(bits: tuple[int, ...], subset: tuple[int, ...]) -> int:
    return sum(bits[i] for i in subset) & 1


def subgroup_law(path_edges: int, selected_parity: int) -> dict[tuple[int, ...], Fraction]:
    # Coordinates are x_0,y_0,...,y_M in additive F_2 notation.
    count = path_edges + 2
    valid: list[tuple[int, ...]] = []
    for bits in product((0, 1), repeat=count):
        okay = True
        for edge in range(path_edges):
            if edge % 2 == selected_parity:
                if bits[0] ^ bits[edge + 1] ^ bits[edge + 2]:
                    okay = False
                    break
        if okay:
            valid.append(bits)
    mass = Fraction(1, len(valid))
    return {bits: mass for bits in valid}


def mix_laws(left, right):
    states = set(left) | set(right)
    return {
        state: (left.get(state, Fraction()) + right.get(state, Fraction())) / 2
        for state in states
    }


def moment(law: dict[tuple[int, ...], Fraction], subset: tuple[int, ...]) -> Fraction:
    return sum(
        mass * (-1 if parity(bits, subset) else 1)
        for bits, mass in law.items()
    )


def check_alternating_subgroup_stress() -> None:
    for edges in range(2, 9):
        law = mix_laws(subgroup_law(edges, 0), subgroup_law(edges, 1))
        coordinate_count = edges + 2
        assert sum(law.values()) == 1

        # Full nonnegative Walsh table.
        for mask in range(1 << coordinate_count):
            subset = tuple(i for i in range(coordinate_count) if mask >> i & 1)
            value = moment(law, subset)
            assert value in (Fraction(0), Fraction(1, 2), Fraction(1))

        # Fair and pairwise independent coordinate marginals.
        for i in range(coordinate_count):
            assert moment(law, (i,)) == 0
        for i, j in combinations(range(coordinate_count), 2):
            assert moment(law, (i, j)) == 0

        edge_sets = [(0, edge + 1, edge + 2) for edge in range(edges)]
        for edge_set in edge_sets:
            assert moment(law, edge_set) == Fraction(1, 2)
        for edge in range(edges - 1):
            symmetric_difference = tuple(
                sorted(set(edge_sets[edge]) ^ set(edge_sets[edge + 1]))
            )
            assert moment(law, symmetric_difference) == 0

    print("alternating pairwise-independent Haar-subgroup path stress: PASS")


def check_ap_cancellation() -> None:
    for n in range(-20, 21):
        if n == 0:
            continue
        q_n = frozenset((0, n, 2 * n))
        q_2n = frozenset((0, 2 * n, 4 * n))
        assert add(q_n, q_2n) == frozenset((n, 4 * n))
    print("triple-AP adjacent dilation cancellation: PASS")


def poly_divmod(dividend: Poly, divisor: Poly) -> tuple[Poly, Poly]:
    assert divisor
    quotient: Poly = frozenset()
    remainder = dividend
    divisor_degree = max(divisor)
    while remainder and max(remainder) >= divisor_degree:
        amount = max(remainder) - divisor_degree
        monomial = frozenset((amount,))
        quotient = add(quotient, monomial)
        remainder = add(remainder, shift(divisor, amount))
    return quotient, remainder


def poly_gcd(left: Poly, right: Poly) -> Poly:
    while right:
        _, remainder = poly_divmod(left, right)
        left, right = right, remainder
    return left


def check_dilation_gcd() -> None:
    tested = 0
    for r in range(2, 7):
        for tail in combinations(range(1, 10), r - 1):
            exponents = (0,) + tail
            filters = [frozenset(k * a for a in exponents) for k in range(1, r + 1)]
            common = filters[0]
            for filt in filters[1:]:
                common = poly_gcd(common, filt)
            if r % 2:
                assert common == ONE, (r, exponents, common)
            else:
                period = 1
                for a, b in combinations(exponents, 2):
                    period = lcm(period, abs(a - b))
                frobenius = 1
                while frobenius <= max(common):
                    frobenius *= 2
                target = frozenset((0, period * frobenius))
                _, remainder = poly_divmod(target, common)
                assert not remainder, (r, exponents, common, period, frobenius)
            tested += 1
    print(f"dilation-catalogue gcd/cyclotomic checks ({tested} sparse filters): PASS")


def check_trinomial_certificate() -> None:
    for a in range(1, 12):
        for b in range(a + 1, 14):
            x = frozenset((a,))
            y = frozenset((b,))
            p = add(ONE, x, y)
            p3 = frozenset(3 * e for e in p)
            one_plus_x = add(ONE, x)
            q = add(
                mul(y, y),
                mul(y, one_plus_x),
                mul(one_plus_x, one_plus_x),
            )
            assert len(q) <= 5
            assert add(p3, mul(q, p)) == frozenset((a, 2 * a))
    print("uniform trinomial dilation-1/3 binomial certificate: PASS")


def main() -> None:
    check_vandermonde_and_adjugate()
    check_ap_cancellation()
    check_alternating_subgroup_stress()
    check_dilation_gcd()
    check_trinomial_certificate()
    print("R-602 cross-scale Laurent checker: PASS")


if __name__ == "__main__":
    main()

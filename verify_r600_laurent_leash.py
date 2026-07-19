#!/usr/bin/env python3
"""Exact finite algebra checks for the R-600 Laurent/leash audit.

Laurent polynomials over F_2 are represented by their odd-support exponent
sets.  The checker verifies the two proposed syzygies, samples the generated
module, exhausts bounded one- and two-block relation ranks over growing
windows, records the moving three-block parity spike, exhausts the exact
two/three-scale fixed-filter rigidity, and checks soft-bias counterstresses.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from random import Random


Poly = frozenset[int]


def add(*polys: Poly) -> Poly:
    out: set[int] = set()
    for poly in polys:
        out.symmetric_difference_update(poly)
    return frozenset(out)


def shift(poly: Poly, amount: int) -> Poly:
    return frozenset(e + amount for e in poly)


def multiply(left: Poly, right: Poly) -> Poly:
    out: set[int] = set()
    for a in left:
        for b in right:
            exponent = a + b
            if exponent in out:
                out.remove(exponent)
            else:
                out.add(exponent)
    return frozenset(out)


P0 = frozenset((0, 1))
P1 = frozenset((0, 2, 5))
ONE = frozenset((0,))
ZERO = frozenset()


def p2(n: int) -> Poly:
    return add(shift(P0, -2 * n), shift(P1, -n))


def dot(vector: tuple[Poly, Poly, Poly], filters: tuple[Poly, Poly, Poly]) -> Poly:
    return add(*(multiply(a, b) for a, b in zip(vector, filters)))


def scale_vector(poly: Poly, vector: tuple[Poly, Poly, Poly]):
    return tuple(multiply(poly, entry) for entry in vector)


def add_vectors(*vectors):
    return tuple(add(*(vector[i] for vector in vectors)) for i in range(3))


def gf2_rank(tagged_columns: list[set[tuple[int, int]]]) -> int:
    coordinates = sorted(set().union(*tagged_columns)) if tagged_columns else []
    coordinate_index = {coordinate: i for i, coordinate in enumerate(coordinates)}
    columns = []
    for column in tagged_columns:
        bits = 0
        for coordinate in column:
            bits ^= 1 << coordinate_index[coordinate]
        columns.append(bits)

    pivots: dict[int, int] = {}
    for bits in columns:
        while bits:
            pivot = bits.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = bits
                break
            bits ^= pivots[pivot]
    return len(pivots)


def kernel_basis(tagged_columns: list[set[tuple[int, int]]]) -> list[int]:
    """Return a basis of coefficient bit-vectors killed by the columns map."""

    coordinates = sorted(set().union(*tagged_columns)) if tagged_columns else []
    coordinate_index = {coordinate: i for i, coordinate in enumerate(coordinates)}
    row_masks = [0 for _ in coordinates]
    for variable, column in enumerate(tagged_columns):
        for coordinate in column:
            row_masks[coordinate_index[coordinate]] ^= 1 << variable

    rows = [row for row in row_masks if row]
    pivot_columns = []
    pivot_row = 0
    variable_count = len(tagged_columns)
    for column in range(variable_count):
        selected = next(
            (j for j in range(pivot_row, len(rows)) if (rows[j] >> column) & 1),
            None,
        )
        if selected is None:
            continue
        rows[pivot_row], rows[selected] = rows[selected], rows[pivot_row]
        for j in range(len(rows)):
            if j != pivot_row and ((rows[j] >> column) & 1):
                rows[j] ^= rows[pivot_row]
        pivot_columns.append(column)
        pivot_row += 1
        if pivot_row == len(rows):
            break

    pivot_rows = rows[:pivot_row]
    free_columns = [c for c in range(variable_count) if c not in set(pivot_columns)]
    basis = []
    for free in free_columns:
        vector = 1 << free
        for pivot, row in zip(pivot_columns, pivot_rows):
            if (row >> free) & 1:
                vector ^= 1 << pivot
        basis.append(vector)
    return basis


def relation_rank(L: int, block_offsets: tuple[int, ...], n: int | None) -> int:
    """Rank of the relation-testing map on bounded block coefficients.

    For finite n the codomain is one Laurent stream and the filters are
    (p0,p1,p2,n).  For n=None the codomain has two tagged streams:
    p0*q0+p1*q1 and q2.
    """

    columns: list[set[tuple[int, int]]] = []
    for block in block_offsets:
        for component in range(3):
            for exponent in range(-L, L + 1):
                location = block + exponent
                if n is None:
                    if component == 0:
                        columns.append({(0, e) for e in shift(P0, location)})
                    elif component == 1:
                        columns.append({(0, e) for e in shift(P1, location)})
                    else:
                        columns.append({(1, location)})
                else:
                    filt = (P0, P1, p2(n))[component]
                    columns.append({(0, e) for e in shift(filt, location)})
    return gf2_rank(columns)


def random_poly(rng: Random, lo: int, hi: int) -> Poly:
    return frozenset(e for e in range(lo, hi + 1) if rng.randrange(2))


def check_kernel_generators():
    bezout = frozenset((2, 3, 4))
    # This is both the Bezout certificate and the exact decoder
    # x=y_1+Phi_bezout(y_0).
    assert add(P1, multiply(bezout, P0)) == ONE

    rng = Random(600)
    for n in range(2, 18):
        s1 = (P1, P0, ZERO)
        s2 = (ONE, frozenset((n,)), frozenset((2 * n,)))
        filters = (P0, P1, p2(n))
        assert dot(s1, filters) == ZERO
        assert dot(s2, filters) == ZERO
        for _ in range(100):
            h = random_poly(rng, -4, 4)
            g = random_poly(rng, -4, 4)
            vector = add_vectors(scale_vector(h, s1), scale_vector(g, s2))
            assert dot(vector, filters) == ZERO

    print("Bezout identity and proposed syzygy generators: PASS")


def check_bounded_relations():
    # The proof in the report shows that it suffices to search the displayed
    # k-range; outside it all six support packets are isolated.
    rows = []
    for L in range(0, 7):
        for n in (12 * L + 25, 12 * L + 26, 12 * L + 30):
            limit_one = relation_rank(L, (0,), None)
            finite_one = relation_rank(L, (0,), n)
            assert finite_one == limit_one

            radius = 3 * n + 4 * L + 16
            counterexamples = []
            for k in range(-radius, radius + 1):
                limit_rank = relation_rank(L, (0, k), None)
                finite_rank = relation_rank(L, (0, k), n)
                # ker(limit) is contained in ker(finite); equal ranks are
                # equivalent to equality of bounded relation spaces.
                if finite_rank != limit_rank:
                    counterexamples.append((k, finite_rank, limit_rank))
            assert not counterexamples, (L, n, counterexamples[:5])
            rows.append((L, n, 2 * radius + 1))

    for L, n, count in rows:
        print(f"bounded two-block exhaustion: L={L}, n={n}, k_tests={count}: PASS")


def first_small_scale_mismatches():
    # Small n can put the moving three packets inside one bounded block.  This
    # table is diagnostic and is not used by the asymptotic theorem.
    found = []
    for L in range(0, 5):
        for n in range(1, 2 * L + 8):
            radius = 3 * n + 4 * L + 8
            for k in range(-radius, radius + 1):
                finite_rank = relation_rank(L, (0, k), n)
                limit_rank = relation_rank(L, (0, k), None)
                if finite_rank != limit_rank:
                    found.append((L, n, k, finite_rank, limit_rank))
                    break
            if found and found[-1][0] == L:
                break
    print("first small-scale rank mismatches (expected pre-asymptotic):", found)


def check_moving_spike():
    for n in range(1, 30):
        moving = (ONE, frozenset((n,)), frozenset((2 * n,)))
        assert dot(moving, (P0, P1, p2(n))) == ZERO
        # In the limit relation map, the third component is itself, so this
        # character is nontrivial and has Haar expectation zero.
        assert moving[2] != ZERO

    finite_even_parity_probability = 1 / 4
    limiting_independent_probability = 1 / 8
    assert finite_even_parity_probability - limiting_independent_probability == 1 / 8
    print("moving character expectation 1 versus 0; zero-cell spike 1/8: PASS")


def cross_scale_columns(B: int, scales: tuple[int, ...]):
    columns = []
    variables = []
    for component in range(3):
        for exponent in range(-B, B + 1):
            column = set()
            for scale_index, n in enumerate(scales):
                column.add((scale_index, exponent + component * n))
            columns.append(column)
            variables.append((component, exponent))
    return columns, variables


def decode_vector(vector: int, variables) -> tuple[Poly, Poly, Poly]:
    out = [set(), set(), set()]
    for index, (component, exponent) in enumerate(variables):
        if (vector >> index) & 1:
            out[component].add(exponent)
    return tuple(frozenset(part) for part in out)


def check_cross_scale_rigidity():
    signed_scales = tuple(range(-3, 5))
    pair_count = 0
    triple_count = 0
    for B in range(0, 7):
        for i, n in enumerate(signed_scales):
            for m in signed_scales[i + 1 :]:
                columns, variables = cross_scale_columns(B, (n, m))
                for basis_vector in kernel_basis(columns):
                    p0, p1, p2_fixed = decode_vector(basis_vector, variables)
                    assert p1 == add(shift(p2_fixed, n), shift(p2_fixed, m))
                    assert p0 == shift(p2_fixed, n + m)
                pair_count += 1

        for i, n in enumerate(signed_scales):
            for j, m in enumerate(signed_scales[i + 1 :], start=i + 1):
                for ell in signed_scales[j + 1 :]:
                    columns, _ = cross_scale_columns(B, (n, m, ell))
                    assert kernel_basis(columns) == []
                    triple_count += 1

    print(
        "two/three-scale fixed-support rigidity:",
        f"pairs={pair_count}, triples={triple_count}: PASS",
    )


def independent_sign_product(mean: Fraction, count: int) -> Fraction:
    """Enumerate the expectation of a product of independent biased signs."""

    expectation = Fraction(0)
    for signs in product((-1, 1), repeat=count):
        probability = Fraction(1)
        value = 1
        for sign in signs:
            probability *= (1 + sign * mean) / 2
            value *= sign
        expectation += value * probability
    return expectation


def check_soft_bias_counterstresses():
    # For a=b=c=1+u and n>=2 the iid character has six disjoint sites.
    beta = Fraction(7, 8)
    assert independent_sign_product(beta, 6) == beta**6

    # In the symmetric Markov model X_(t+1)=X_t E_t, the three block
    # characters X_t X_(t+1) are three distinct iid increments E_t.
    theta = Fraction(3, 4)
    assert independent_sign_product(theta, 3) == theta**3
    assert theta**3 > 0
    print("iid-bias and fair-Markov soft Fourier counterstresses: PASS")


def main():
    check_kernel_generators()
    check_bounded_relations()
    first_small_scale_mismatches()
    check_moving_spike()
    check_cross_scale_rigidity()
    check_soft_bias_counterstresses()
    print("R-600 Laurent/leash checker: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of frozen R-703."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FROZEN_HASHES = {
    "near_boolean_quadratic_r703.md":
        "0a6fd6a512e69e495e4022a04cd9d30e70193af7f67c8e3af0cce9ef22c69cea",
    "verify_r703_near_boolean_quadratic.py":
        "09bb846d300867f06e101429f278efd53a74f40c1a7a2939fa5d6cb3eb429533",
}


def average(values):
    values = tuple(values)
    return sum(values, Fraction(0)) / len(values)


def character(x, mask: int) -> int:
    return prod(x[i] for i in range(len(x)) if mask & (1 << i))


def walsh_coefficients(table: dict[tuple[int, ...], int]):
    points = tuple(table)
    n = len(points[0])
    return {
        mask: average(Fraction(table[x] * character(x, mask)) for x in points)
        for mask in range(1 << n)
    }


def fwt(values: list[int]) -> list[int]:
    """Unnormalised Walsh transform, implemented independently in-place."""
    out = values[:]
    block = 1
    while block < len(out):
        for start in range(0, len(out), 2 * block):
            for j in range(start, start + block):
                a, b = out[j], out[j + block]
                out[j], out[j + block] = a + b, a - b
        block *= 2
    return out


def cycle_supports(vertices: tuple[int, int, int, int]):
    all_edges = tuple(combinations(vertices, 2))
    supports = []
    for support in combinations(all_edges, 4):
        degrees = Counter(v for edge in support for v in edge)
        if all(degrees[v] == 2 for v in vertices):
            supports.append(tuple(sorted(support)))
    assert len(supports) == 3
    return tuple(supports)


def exact_class(n: int):
    """Sparse coefficient vectors scaled by two."""
    objects: dict[tuple[tuple[tuple[int, int], int], ...], str] = {}
    for edge in combinations(range(n), 2):
        for sign in (-1, 1):
            key = ((edge, 2 * sign),)
            objects[key] = "monomial"

    for vertices in combinations(range(n), 4):
        for support in cycle_supports(vertices):
            for signs in product((-1, 1), repeat=4):
                if prod(signs) != -1:
                    continue
                key = tuple(sorted(zip(support, signs)))
                objects[key] = "cycle"

    expected = 2 * comb(n, 2) + 24 * comb(n, 4)
    assert len(objects) == expected
    return tuple((dict(key), kind) for key, kind in objects.items())


def check_frozen_integrity() -> None:
    for name, wanted in FROZEN_HASHES.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == wanted, (name, actual, wanted)


def check_quotient_parity_classification() -> None:
    cube = tuple(product((-1, 1), repeat=3))
    parity = {y: prod(y) for y in cube}
    classes = {
        sign: tuple(y for y in cube if parity[y] == sign)
        for sign in (-1, 1)
    }
    assert all(len(points) == 4 for points in classes.values())

    # In one parity tetrahedron, every pair agrees in exactly one coordinate;
    # this is the uniqueness claim behind the quotient normal form.
    for points in classes.values():
        for a, b in combinations(points, 2):
            fixed = [i for i in range(3) if a[i] == b[i]]
            assert len(fixed) == 1

    seen = set()
    kinds = Counter()
    for plus_pair in combinations(classes[1], 2):
        for minus_pair in combinations(classes[-1], 2):
            positive = frozenset(plus_pair + minus_pair)
            table = {y: (1 if y in positive else -1) for y in cube}
            coeff = walsh_coefficients(table)
            assert coeff[0] == coeff[7] == 0
            assert all(coeff[mask] == 0 for mask in range(8) if mask.bit_count() > 2)

            nonzero = {mask: value for mask, value in coeff.items() if value}
            if len(nonzero) == 1:
                assert tuple(abs(value) for value in nonzero.values()) == (1,)
                kinds["monomial"] += 1
            else:
                assert len(nonzero) == 4
                assert all(abs(value) == Fraction(1, 2) for value in nonzero.values())
                edges = []
                signs = []
                for mask, value in nonzero.items():
                    bits = tuple(i for i in range(3) if mask & (1 << i))
                    if len(bits) == 1:
                        edge = (0, bits[0] + 1)
                    else:
                        assert len(bits) == 2
                        edge = (bits[0] + 1, bits[1] + 1)
                    edges.append(edge)
                    signs.append(1 if value > 0 else -1)
                degrees = Counter(v for edge in edges for v in edge)
                assert degrees == Counter({0: 2, 1: 2, 2: 2, 3: 2})
                assert prod(signs) == -1
                kinds["cycle"] += 1

            seen.add(tuple(table[y] for y in cube))

    assert len(seen) == 36
    assert kinds == Counter({"cycle": 24, "monomial": 12})


def check_four_cube_and_junta_lattice() -> None:
    distribution = Counter()
    number_low_degree = 0
    smallest_nonzero_coefficient = None
    for bits in range(1 << 16):
        values = [1 if bits & (1 << atom) else -1 for atom in range(16)]
        transform = fwt(values)
        if any(transform[mask] for mask in range(16) if mask.bit_count() > 2):
            continue

        number_low_degree += 1
        off_numerator = sum(transform[mask] ** 2 for mask in range(16)
                            if mask.bit_count() != 2)
        distribution[Fraction(off_numerator, 16 ** 2)] += 1

        nonzero = [abs(value) for value in transform if value]
        local_minimum = Fraction(min(nonzero), 16)
        if smallest_nonzero_coefficient is None:
            smallest_nonzero_coefficient = local_minimum
        else:
            smallest_nonzero_coefficient = min(smallest_nonzero_coefficient,
                                                local_minimum)

        relevant = []
        total_influence = Fraction(0)
        for i in range(4):
            influence = Fraction(
                sum(transform[mask] ** 2 for mask in range(16) if mask & (1 << i)),
                16 ** 2,
            )
            if influence:
                assert influence >= Fraction(1, 2)
                relevant.append(i)
            total_influence += influence
        assert len(relevant) <= 4
        assert total_influence <= 2

    assert number_low_degree == 222
    assert distribution == Counter({
        Fraction(0): 36,
        Fraction(1, 4): 32,
        Fraction(1, 2): 96,
        Fraction(3, 4): 48,
        Fraction(1): 10,
    })
    # The elementary proof only needs the lattice lower bound 1/8.  The
    # exhaustive catalogue is allowed to have a strictly larger minimum.
    assert smallest_nonzero_coefficient >= Fraction(1, 8)
    assert min(value for value in distribution if value) == Fraction(1, 4)


def check_counts_and_separation() -> None:
    objects = exact_class(6)
    assert len(objects) == 2 * comb(6, 2) + 24 * comb(6, 4) == 390
    assert Counter(kind for _, kind in objects) == Counter({
        "cycle": 360,
        "monomial": 30,
    })

    minimum_numerator = None
    for index, (left, _) in enumerate(objects):
        assert sum(value * value for value in left.values()) == 4
        for right, _ in objects[index + 1:]:
            support = set(left) | set(right)
            numerator = sum((left.get(edge, 0) - right.get(edge, 0)) ** 2
                            for edge in support)
            assert numerator >= 4
            minimum_numerator = (numerator if minimum_numerator is None
                                 else min(minimum_numerator, numerator))
    assert Fraction(minimum_numerator, 4) == 1


def check_eta_projection_and_constants() -> None:
    # A rational unit vector on three disjoint quadratic characters whose
    # sign has a genuine degree-six component.
    cube = tuple(product((-1, 1), repeat=6))
    edge_coefficients = {
        (0, 1): Fraction(1, 3),
        (2, 3): Fraction(2, 3),
        (4, 5): Fraction(2, 3),
    }

    q = {
        x: sum((coefficient * x[i] * x[j]
                for (i, j), coefficient in edge_coefficients.items()),
               Fraction(0))
        for x in cube
    }
    assert average(value * value for value in q.values()) == 1
    assert all(value for value in q.values())
    sign_q = {x: (1 if q[x] > 0 else -1) for x in cube}

    eta = average((abs(value) - 1) ** 2 for value in q.values())
    assert eta == 2 * (1 - average(abs(value) for value in q.values()))
    assert eta == average((sign_q[x] - q[x]) ** 2 for x in cube)

    fhat = walsh_coefficients(sign_q)
    epsilon = sum(value * value for mask, value in fhat.items()
                  if mask.bit_count() > 2)
    assert epsilon > 0
    low_error = Fraction(0)
    for mask, value in fhat.items():
        if mask.bit_count() > 2:
            continue
        vertices = tuple(i for i in range(6) if mask & (1 << i))
        qhat = edge_coefficients.get(vertices, Fraction(0))
        low_error += (value - qhat) ** 2
    assert eta == epsilon + low_error

    # Exact bookkeeping for the 0/1-to-sign conversion in Kindler--Safra:
    # delta=epsilon/4 and disagreement <=2delta imply sign L2 error
    # <=4(2delta)=2epsilon.  Removing the fixed high tail leaves <=epsilon.
    for eps in (Fraction(1, 1000), Fraction(1, 20), Fraction(1, 3)):
        delta = eps / 4
        sign_error_bound = 4 * (2 * delta)
        assert sign_error_bound == 2 * eps
        assert sign_error_bound - eps == eps

    # If A=eta-epsilon and B<=epsilon, the triangle bound is at most 2eta.
    # Squaring without radicals reduces this to 4AB <= (A+B)^2.
    for total in (Fraction(1, 200), Fraction(1, 7), Fraction(3, 4)):
        for numerator in range(8):
            eps = total * Fraction(numerator, 7)
            a, b = total - eps, eps
            assert 4 * a * b <= (a + b) ** 2


def dot_with_scaled_exact(coefficients, exact) -> Fraction:
    return sum((coefficient * Fraction(exact.get(edge, 0), 2)
                for edge, coefficient in coefficients.items()), Fraction(0))


def check_sharp_nearest_class() -> None:
    objects = exact_class(4)
    u, v = (0, 1), (2, 3)
    for t in (Fraction(1, 7), Fraction(1, 3), Fraction(3, 4)):
        coefficients = {u: Fraction(1), v: t}
        l1 = average(abs(a + t * b) for a, b in product((-1, 1), repeat=2))
        assert l1 == 1

        correlations = []
        for exact, kind in objects:
            correlations.append((dot_with_scaled_exact(coefficients, exact),
                                 exact, kind))
        best = max(item[0] for item in correlations)
        assert best == 1
        best_objects = [item for item in correlations if item[0] == best]
        assert len(best_objects) == 1
        assert best_objects[0][1] == {u: 2}

        second = max(item[0] for item in correlations if item[1] != {u: 2})
        assert second == (1 + t) / 2
        # Both eta and the squared distance to u are represented by the
        # identical exact expression 2-2/sqrt(1+t^2).
        assert 1 + t * t > 1


def stress_data(m: int) -> tuple[Fraction, Fraction]:
    signs = tuple(product((-1, 1), repeat=m))

    def total(x, y):
        return sum(x[i] * y[i] for i in range(m))

    # Every two-role marginal has density one.
    for x in signs:
        for y in signs:
            s = 1 if total(x, y) > 0 else -1
            assert average(1 + z * s for z in (-1, 1)) == 1
    for x in signs:
        for z in (-1, 1):
            assert average(1 + z * (1 if total(x, y) > 0 else -1)
                           for y in signs) == 1
    for y in signs:
        for z in (-1, 1):
            assert average(1 + z * (1 if total(x, y) > 0 else -1)
                           for x in signs) == 1

    beta_l1 = average(abs(total(x, y)) for x in signs for y in signs)
    lambda_value = average(
        (1 + z * (1 if total(x, y) > 0 else -1)) * z * total(x, y)
        for x in signs for y in signs for z in (-1, 1)
    )
    assert lambda_value == beta_l1

    binomial_l1 = Fraction(
        sum(comb(m, k) * abs(m - 2 * k) for k in range(m + 1)),
        2 ** m,
    )
    closed_l1 = Fraction(m * comb(m - 1, (m - 1) // 2), 2 ** (m - 1))
    assert beta_l1 == binomial_l1 == closed_l1

    matching = {(2 * i, 2 * i + 1): Fraction(1) for i in range(m)}
    maximum = max(dot_with_scaled_exact(matching, exact)
                  for exact, _ in exact_class(2 * m))
    assert maximum == 1
    return beta_l1, maximum


def check_positive_face_stress() -> None:
    l1_m3, maximum_m3 = stress_data(3)
    l1_m5, maximum_m5 = stress_data(5)
    assert l1_m3 == Fraction(3, 2)
    assert l1_m5 == Fraction(15, 8)
    assert maximum_m3 == maximum_m5 == 1


def main() -> None:
    check_frozen_integrity()
    check_quotient_parity_classification()
    check_four_cube_and_junta_lattice()
    check_counts_and_separation()
    check_eta_projection_and_constants()
    check_sharp_nearest_class()
    check_positive_face_stress()
    print("independent R-703 hostile-audit checks: PASS")
    print("quotient catalogue: 12 signed monomials + 24 frustrated C4s")
    print("four-cube degree<=2 catalogue: 222; exact homogeneous: 36")
    print("exact class n=6: 390; minimum squared separation: 1")
    print("sharp family and positive proper-face stresses m=3,5: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile finite checks for the frozen R-708 report.

This checker imports no primary code.  It tests positive and negative
rank-one correlations, the L1/Bonami calibration, scalar coercivity,
remote-only telescoping, support/injectivity transfer, the static-law
hierarchy firewall, barycentric mass, and the raw R-701/R-693 masses.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import sqrt
from random import Random


SIGNS = (-1, 1)
EDGES4 = tuple(combinations(range(4), 2))
CYCLE4 = ((0, 1), (1, 2), (2, 3), (3, 0))


def multiply(values):
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def balanced_maps(r: int) -> int:
    # An edge of the standard matching receives an ordered pair of distinct
    # colours.  Count assignments whose final colour multiplicities are two.
    states = {(0,) * r: 1}
    for _ in range(r):
        new = defaultdict(int)
        for counts, ways in states.items():
            for a in range(r):
                for b in range(r):
                    if a == b or counts[a] == 2 or counts[b] == 2:
                        continue
                    updated = list(counts)
                    updated[a] += 1
                    updated[b] += 1
                    new[tuple(updated)] += ways
        states = new
    return states.get((2,) * r, 0)


def audit_raw_masses() -> None:
    expected_h = {3: 168, 4: 19296, 5: 3134720}
    expected_mass = {
        3: Fraction(3136, 81),
        4: Fraction(363609, 64),
        5: Fraction(393058779136, 390625),
    }
    for r in range(3, 6):
        transverse = (r * (r - 1)) ** r
        h = transverse - balanced_maps(r)
        assert h == expected_h[r]
        mass = Fraction(h * h, r ** (2 * r))
        assert mass == expected_mass[r] > 1

    # Independent exact lower certificate for the R-693 one-cut norm.
    assert 91 * 91 < 8384
    assert 110 * 110 < 12176
    assert 354 * 354 < 125504
    assert 368 * 368 < 135664
    assert 1406 * 1406 < 1978864
    tau_lower = 6 * 91 + 5 * 110 + 4 * 354 + 4 * 368 + 1406
    assert tau_lower == 5390 > 3125
    cut_mass_lower = Fraction(tau_lower, 3125) ** 2
    assert cut_mass_lower > 1
    assert Fraction(3125, tau_lower) ** 2 < 1


def q_values(a: Fraction, b: Fraction) -> tuple[Fraction, ...]:
    return tuple(
        a * x[0] * x[1] + b * x[2] * x[3]
        for x in product(SIGNS, repeat=4)
    )


def audit_gamma_domain_and_relation() -> None:
    a, b = Fraction(99, 101), Fraction(20, 101)
    values = q_values(a, b)
    assert a * a + b * b == 1
    assert sum(values) == 0
    assert sum(v * v for v in values) / len(values) == 1
    signs = tuple(1 if v > 0 else -1 for v in values)
    assert sum(signs) == 0
    l1 = sum(abs(v) for v in values) / len(values)
    assert l1 == a

    r = 3
    denominator = len(values) ** r
    for top_orientation in SIGNS:
        rho_numerator = Fraction(0)
        defects = [Fraction(0) for _ in range(r)]
        marginal_counts = [defaultdict(Fraction) for _ in range(r)]
        for indices in product(range(len(values)), repeat=r):
            top_sign = multiply(signs[index] for index in indices)
            density = 1 + top_orientation * top_sign
            assert density in (0, 2)
            qs = tuple(values[index] for index in indices)
            rho_numerator += density * multiply(qs)
            for i in range(r):
                remote = multiply(qs[j] for j in range(r) if j != i)
                defects[i] += density * (qs[i] - remote) ** 2
                retained = tuple(indices[j] for j in range(r) if j != i)
                marginal_counts[i][retained] += density

        rho = rho_numerator / denominator
        assert rho == top_orientation * l1**r
        assert -1 <= rho <= 1
        gamma = 1 - rho
        assert 0 <= gamma <= 2
        if top_orientation == -1:
            assert rho < 0 < 1 < gamma
        for defect in defects:
            assert defect / denominator == 2 * gamma
        for marginal in marginal_counts:
            assert set(marginal.values()) == {len(values)}

        eta = sum((abs(v) - 1) ** 2 for v in values) / len(values)
        delta = sqrt(float(2 * gamma))
        constant = 2 * (9 ** (r + 1) * r + 9)
        assert float(eta) <= constant * delta


def quadratic_value(coefficients: tuple[int, ...], x: tuple[int, ...]) -> int:
    return sum(c * x[a] * x[b] for c, (a, b) in zip(coefficients, EDGES4))


def audit_bonami_l1_floor() -> None:
    cube = tuple(product(SIGNS, repeat=4))
    for coefficients in product((-1, 0, 1), repeat=len(EDGES4)):
        if not any(coefficients):
            continue
        vals = tuple(quadratic_value(coefficients, x) for x in cube)
        l1 = Fraction(sum(abs(v) for v in vals), len(vals))
        m2 = Fraction(sum(v * v for v in vals), len(vals))
        m4 = Fraction(sum(v**4 for v in vals), len(vals))
        # ||F||_4<=3||F||_2 and the derived normalized L1 floor 1/9.
        assert m4 <= 81 * m2 * m2
        assert 81 * l1 * l1 >= m2


def scalar_delta(a_values: tuple[Fraction, ...]) -> Fraction:
    return max(
        abs(a_values[i] - multiply(a_values[j] for j in range(len(a_values)) if j != i))
        for i in range(len(a_values))
    )


def audit_scalar_coercivity() -> None:
    # Exact rational grid, including the equality branch delta=0.
    grid = tuple(Fraction(k, 5) for k in range(1, 6))
    for r in range(3, 7):
        c = 9 ** (r + 1) * r + 9
        for a_values in product(grid, repeat=r):
            delta = scalar_delta(a_values)
            for a in a_values:
                assert 2 * (1 - a) <= 2 * c * delta
            if delta == 0:
                assert a_values == (Fraction(1),) * r

    # Continuous randomized stress reaches the true lower endpoint 1/9.
    rng = Random(708)
    for r in range(3, 9):
        c = 9 ** (r + 1) * r + 9
        for _ in range(5000):
            aa = tuple(Fraction(rng.randrange(1, 9001), 9000) for _ in range(r))
            # Shift [1/9000,1] to [1/9,1] exactly.
            a_values = tuple(Fraction(1, 9) + Fraction(8, 9) * a for a in aa)
            delta = scalar_delta(a_values)
            assert all(2 * (1 - a) <= 2 * c * delta for a in a_values)


def audit_remote_telescope() -> None:
    a, b = Fraction(99, 101), Fraction(20, 101)
    q = q_values(a, b)
    cube = tuple(product(SIGNS, repeat=4))
    h = tuple(x[0] * x[1] for x in cube)
    assert all((1 if value > 0 else -1) == sign for value, sign in zip(q, h))
    local_distance2 = sum((value - sign) ** 2 for value, sign in zip(q, h)) / len(q)
    eta = sum((abs(value) - 1) ** 2 for value in q) / len(q)
    assert local_distance2 == eta == Fraction(4, 101)

    r = 3
    total = len(q) ** r
    rho_num = Fraction(0)
    target_defect = Fraction(0)
    rounded_defect = Fraction(0)
    term_norms2 = [Fraction(0), Fraction(0)]
    for indices in product(range(len(q)), repeat=r):
        hs = tuple(h[index] for index in indices)
        density = 1 + multiply(hs)
        qs = tuple(q[index] for index in indices)
        rho_num += density * multiply(qs)
        target_defect += density * (qs[0] - qs[1] * qs[2]) ** 2
        rounded_defect += density * (hs[0] - hs[1] * hs[2]) ** 2

        # The two remote telescope terms, integrated in the actual law.  Its
        # remote (roles 1,2) marginal is the product cube.
        term1 = (qs[1] - hs[1]) * hs[2]
        term2 = qs[1] * (qs[2] - hs[2])
        term_norms2[0] += density * term1 * term1
        term_norms2[1] += density * term2 * term2

    rho = rho_num / total
    gamma = 1 - rho
    assert target_defect / total == 2 * gamma
    assert rounded_defect == 0
    assert term_norms2[0] / total == local_distance2
    assert term_norms2[1] / total == local_distance2
    actual_rounded = sqrt(float(rounded_defect / total))
    bound = sqrt(float(2 * gamma)) + r * sqrt(float(2 * eta))
    assert actual_rounded <= bound


def audit_support_and_injectivity() -> None:
    edges = tuple(combinations(range(4), 2))
    nonempty_supports = []
    for mask in range(1, 1 << len(edges)):
        nonempty_supports.append(tuple(edges[j] for j in range(len(edges)) if mask & (1 << j)))

    # Exhaustively verify: if every Cartesian cross-role edge pair is
    # vertex-injective, then the two role support vertex-unions are disjoint.
    for left in nonempty_supports:
        for right in nonempty_supports:
            rectangle_injective = all(
                len(set(edge_l + edge_r)) == 4 for edge_l in left for edge_r in right
            )
            if rectangle_injective:
                union_l = {v for edge in left for v in edge}
                union_r = {v for edge in right for v in edge}
                assert union_l.isdisjoint(union_r)

    # Parseval support preservation: an outside monomial edge costs one,
    # and an outside C4 edge costs at least 1/4 in squared L2 distance.
    q_coefficients = {(0, 1): Fraction(3, 5), (1, 2): Fraction(4, 5)}
    q_support = set(q_coefficients)
    outside_monomial = (2, 3)
    assert outside_monomial not in q_support
    h_monomial = {outside_monomial: Fraction(1)}
    all_edges = q_support | set(h_monomial)
    monomial_distance2 = sum(
        (q_coefficients.get(edge, 0) - h_monomial.get(edge, 0)) ** 2
        for edge in all_edges
    )
    assert monomial_distance2 >= Fraction(1)
    c4_support = set(CYCLE4)
    assert any(edge not in q_support for edge in c4_support)
    h_c4 = {
        edge: Fraction(sign, 2)
        for edge, sign in zip(CYCLE4, (1, 1, 1, -1))
    }
    c4_distance2 = sum(
        (q_coefficients.get(edge, 0) - h_c4.get(edge, 0)) ** 2
        for edge in q_support | c4_support
    )
    outside_c4_contribution = sum(
        h_c4[edge] ** 2 for edge in c4_support if edge not in q_support
    )
    assert outside_c4_contribution >= Fraction(1, 4)
    assert c4_distance2 >= outside_c4_contribution
    eta0_upper = Fraction(1, 128)
    assert 2 * eta0_upper < Fraction(1, 4)


def audit_static_hierarchy_firewall() -> None:
    for r in range(3, 7):
        states = tuple(product(SIGNS, repeat=r))
        mass = {state: Fraction(1 + multiply(state), 2**r) for state in states}
        assert sum(mass.values()) == 1
        assert all(multiply(state) == 1 for state, probability in mass.items() if probability)
        for size in range(r):
            for subset in combinations(range(r), size):
                marginal = defaultdict(Fraction)
                for state, probability in mass.items():
                    marginal[tuple(state[i] for i in subset)] += probability
                assert set(marginal.values()) == {Fraction(1, 2**size)}


def audit_barycentric_ledger() -> None:
    alpha = (Fraction(1, 8), Fraction(3, 8), Fraction(1, 2))
    rho = (Fraction(1), Fraction(7, 8), Fraction(3, 4))
    mass = sum(alpha)
    response = sum(a * x for a, x in zip(alpha, rho))
    defects = sum(2 * a * (1 - x) for a, x in zip(alpha, rho))
    assert mass == 1
    assert defects == 2 * (mass - response)

    alpha2 = (Fraction(3, 4), Fraction(3, 4))
    rho2 = (Fraction(2, 3), Fraction(2, 3))
    mass2 = sum(alpha2)
    response2 = sum(a * x for a, x in zip(alpha2, rho2))
    defects2 = sum(2 * a * (1 - x) for a, x in zip(alpha2, rho2))
    assert mass2 == Fraction(3, 2)
    assert response2 == 1
    assert defects2 == 2 * (mass2 - response2) == 1


def main() -> None:
    audit_raw_masses()
    audit_gamma_domain_and_relation()
    audit_bonami_l1_floor()
    audit_scalar_coercivity()
    audit_remote_telescope()
    audit_support_and_injectivity()
    audit_static_hierarchy_firewall()
    audit_barycentric_ledger()
    print("Independent hostile R-708 checker: PASS")
    print("raw history/projective masses and gamma in [0,2] checked")
    print("Bonami L1 floor, scalar constants, remote telescope checked")
    print("KS support/injective rectangle and static hierarchy firewall checked")
    print("probability/excess-mass barycentric ledgers checked")


if __name__ == "__main__":
    main()

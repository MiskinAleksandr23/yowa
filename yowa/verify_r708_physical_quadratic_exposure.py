#!/usr/bin/env python3
"""Exact finite checks for R-708 calibrated quadratic exposure."""

from __future__ import annotations

from fractions import Fraction
from itertools import product


def history_masses() -> None:
    data = {3: 168, 4: 19296, 5: 3134720}
    expected = {
        3: Fraction(3136, 81),
        4: Fraction(363609, 64),
        5: Fraction(393058779136, 390625),
    }
    for r, h in data.items():
        assert Fraction(h * h, r ** (2 * r)) == expected[r]
        assert expected[r] > 1


def q_value(bits: tuple[int, int, int, int], a: Fraction, b: Fraction) -> Fraction:
    return a * bits[0] * bits[1] + b * bits[2] * bits[3]


def calibrated_identity() -> None:
    # Two rational Pythagorean coefficient pairs.  The second gives
    # gamma<1/8 at r=3 while remaining genuinely non-Boolean.
    pairs = ((Fraction(3, 5), Fraction(4, 5)),
             (Fraction(99, 101), Fraction(20, 101)))
    cube = tuple(product((-1, 1), repeat=4))

    for a, b in pairs:
        assert a * a + b * b == 1
        values = tuple(q_value(x, a, b) for x in cube)
        assert sum(v for v in values) == 0
        assert sum(v * v for v in values) == len(values)
        l1 = sum(abs(v) for v in values) / len(values)
        assert l1 == max(a, b)

        r = 3
        total_weight = len(values) ** r
        rho_num = Fraction(0)
        defect_num = [Fraction(0) for _ in range(r)]
        marginal_counts = [dict() for _ in range(r)]

        # density p=1+prod sign(Q_i), an exact proper-product r-role law.
        for idxs in product(range(len(values)), repeat=r):
            qs = tuple(values[k] for k in idxs)
            signs = tuple(1 if q > 0 else -1 for q in qs)
            density = 1
            for sign in signs:
                density *= sign
            density += 1
            assert density in (0, 2)

            full = Fraction(1)
            for q in qs:
                full *= q
            rho_num += density * full

            for i in range(r):
                remote = Fraction(1)
                for j, q in enumerate(qs):
                    if j != i:
                        remote *= q
                defect_num[i] += density * (qs[i] - remote) ** 2

            # Every two-role marginal is product: count completions by its
            # ordered pair of local atom indices.
            for omitted in range(r):
                key = tuple(idxs[j] for j in range(r) if j != omitted)
                marginal_counts[omitted][key] = (
                    marginal_counts[omitted].get(key, 0) + density
                )

        rho = rho_num / total_weight
        gamma = 1 - rho
        assert rho == l1 ** r
        for defect in defect_num:
            assert defect / total_weight == 2 * gamma
        for counts in marginal_counts:
            # Under reference counting, summing the density over the omitted
            # role gives exactly |cube| for every retained atom tuple.
            assert set(counts.values()) == {len(values)}

        eta = sum((abs(v) - 1) ** 2 for v in values) / len(values)
        assert eta == 2 * (1 - l1)
        if (a, b) == pairs[1]:
            assert gamma < Fraction(1, 8)


def scalar_coercivity_grid() -> None:
    # Exhaustively test the exact scalar inequalities used after (2.11).
    grid = tuple(range(1, 10))  # numerators over the common denominator 9
    for r in range(3, 7):
        constant = 9 ** (r + 1) * r + 9
        for aa in product(grid, repeat=r):
            p_num = 1
            for a_num in aa:
                p_num *= a_num
            # Every error has denominator 9^(r-1).
            error_num = max(
                abs(a_num * 9 ** (r - 2) - p_num // a_num)
                for a_num in aa
            )
            for a_num in aa:
                # |a_i^2-P|<=delta, at common denominator 9^r.
                assert abs(a_num * a_num * 9 ** (r - 2) - p_num) <= 9 * error_num
                # 1-a_i <= (9^(r+1)r+9) delta.
                assert (9 - a_num) * 9 ** (r - 2) <= constant * error_num


def telescope_identity() -> None:
    vals = (Fraction(-3, 2), Fraction(-1), Fraction(1, 3),
            Fraction(1), Fraction(5, 4))
    for r in range(2, 7):
        for q in product(vals, repeat=r):
            h = tuple(Fraction(1 if i % 2 == 0 else -1) for i in range(r))
            lhs = Fraction(1)
            rhs = Fraction(1)
            for x in q:
                lhs *= x
            for x in h:
                rhs *= x
            tel = Fraction(0)
            for k in range(r):
                term = Fraction(1)
                for j in range(k):
                    term *= q[j]
                term *= q[k] - h[k]
                for j in range(k + 1, r):
                    term *= h[j]
                tel += term
            assert tel == lhs - rhs


def barycentric_ledger() -> None:
    alpha = (Fraction(1, 7), Fraction(2, 7), Fraction(4, 7))
    rho = (Fraction(1), Fraction(5, 6), Fraction(3, 4))
    mass = sum(alpha)
    response = sum(a * x for a, x in zip(alpha, rho))
    averaged_defect = sum(a * 2 * (1 - x) for a, x in zip(alpha, rho))
    assert mass == 1
    assert averaged_defect == 2 * (mass - response)

    # The same identity with excess projective mass: response one does not
    # make the defect budget vanish when A>1.
    alpha2 = (Fraction(3, 4), Fraction(3, 4))
    rho2 = (Fraction(2, 3), Fraction(2, 3))
    mass2 = sum(alpha2)
    response2 = sum(a * x for a, x in zip(alpha2, rho2))
    assert mass2 == Fraction(3, 2)
    assert response2 == 1
    assert sum(a * 2 * (1 - x) for a, x in zip(alpha2, rho2)) == 2 * (
        mass2 - response2
    )


def static_hard_law() -> None:
    # Exact stress (3.5): one static proper-product law already has gamma=0
    # and Boolean, globally typed role signs.  It contains no recursive face
    # hierarchy, which is extra provenance rather than a finite atom fact.
    for r in range(3, 7):
        sigma = -1 if r % 2 else 1
        atoms = tuple(product((-1, 1), repeat=r))
        weights = {}
        for h in atoms:
            top = 1
            for x in h:
                top *= x
            weight = 1 + sigma * top
            assert weight in (0, 2)
            weights[h] = weight
        assert sum(weights.values()) == 2 ** r

        rho = Fraction(sum(
            weights[h] * sigma * product_value(h) for h in atoms
        ), 2 ** r)
        assert rho == 1
        for i in range(r):
            defect = Fraction(0)
            for h in atoms:
                remote = 1
                for j, x in enumerate(h):
                    if i != j:
                        remote *= x
                defect += weights[h] * (h[i] - sigma * remote) ** 2
            assert defect / 2 ** r == 0

        # Every proper-coordinate marginal has constant density one.
        for mask in range(1 << r):
            if mask == (1 << r) - 1:
                continue
            kept = tuple(i for i in range(r) if mask & (1 << i))
            counts = {}
            for h in atoms:
                key = tuple(h[i] for i in kept)
                counts[key] = counts.get(key, 0) + weights[h]
            omitted = r - len(kept)
            assert set(counts.values()) == {2 ** omitted}

    # The same static stress with a frustrated C4 in role zero.
    cube4 = tuple(product((-1, 1), repeat=4))
    c4 = tuple(
        (x[0] * x[1] + x[1] * x[2] + x[2] * x[3] - x[3] * x[0]) // 2
        for x in cube4
    )
    assert set(c4) == {-1, 1}
    assert sum(c4) == 0
    r = 3
    atoms_c4 = tuple((k, *remote) for k in range(16)
                     for remote in product((-1, 1), repeat=r - 1))
    weights_c4 = {}
    for atom in atoms_c4:
        hs = (c4[atom[0]], *atom[1:])
        weights_c4[atom] = 1 + product_value(hs)
    assert sum(weights_c4.values()) == 16 * 2 ** (r - 1)
    for mask in range(1 << r):
        if mask == (1 << r) - 1:
            continue
        kept = tuple(i for i in range(r) if mask & (1 << i))
        counts = {}
        for atom in atoms_c4:
            role_values = (atom[0], *atom[1:])
            key = tuple(role_values[i] for i in kept)
            counts[key] = counts.get(key, 0) + weights_c4[atom]
        omitted_mass = 1
        for i in range(r):
            if i not in kept:
                omitted_mass *= 16 if i == 0 else 2
        assert set(counts.values()) == {omitted_mass}


def product_value(values: tuple[int, ...]) -> int:
    out = 1
    for value in values:
        out *= value
    return out


def injective_rectangle() -> None:
    # Supports may overlap between the two endpoints of one role, but every
    # cross-role Cartesian choice is globally injective.
    supports = (
        ((0, 1), (1, 2)),
        ((3, 4), (4, 5)),
        ((6, 7), (7, 8)),
    )
    for edges in product(*supports):
        flat = tuple(v for edge in edges for v in edge)
        assert len(flat) == len(set(flat))

    rounded_monomials = ((1, 2), (3, 4), (7, 8))
    assert all(edge in supports[i] for i, edge in enumerate(rounded_monomials))
    flat = tuple(v for edge in rounded_monomials for v in edge)
    assert len(flat) == len(set(flat))

    # If supports from different roles share an address, the rectangle test
    # detects a forbidden tuple.
    bad = (supports[0], ((2, 9),), supports[2])
    assert any(
        len(tuple(v for edge in edges for v in edge))
        != len(set(v for edge in edges for v in edge))
        for edges in product(*bad)
    )


def main() -> None:
    history_masses()
    calibrated_identity()
    scalar_coercivity_grid()
    telescope_identity()
    barycentric_ledger()
    static_hard_law()
    injective_rectangle()
    print("R-708 physical quadratic exposure checks: PASS")
    print("history masses, calibrated relation, coercivity grid, telescope,")
    print("barycentric/static ledgers, and injective support checked exactly")


if __name__ == "__main__":
    main()

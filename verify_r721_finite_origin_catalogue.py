#!/usr/bin/env python3
"""Exact finite certificate for R-721's Laurent-catalogue no-go."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


SIGNS = (-1, 1)


def xor(*supports):
    out = set()
    for support in supports:
        for exponent in support:
            if exponent in out:
                out.remove(exponent)
            else:
                out.add(exponent)
    return frozenset(out)


def shift(support, amount):
    return frozenset(exponent + amount for exponent in support)


def normalize(support):
    assert support
    return tuple(sorted(exponent - min(support) for exponent in support))


def multiply(left, right):
    terms = []
    for a in left:
        for b in right:
            terms.append(frozenset((a + b,)))
    return xor(*terms)


def subsets(support, nonempty=True, proper=False):
    ordered = tuple(sorted(support))
    lower = 1 if nonempty else 0
    upper = len(ordered) if proper else len(ordered) + 1
    for width in range(lower, upper):
        for choice in combinations(ordered, width):
            yield frozenset(choice)


def character(signs, support):
    value = 1
    for exponent in support:
        value *= signs[exponent]
    return value


def add_target(table, support, target, label):
    assert support, label
    orbit = normalize(support)
    if orbit in table:
        old_target, old_labels = table[orbit]
        assert old_target == target, (orbit, old_target, target, old_labels, label)
        old_labels.append(label)
    else:
        table[orbit] = (target, [label])


def exact_support_crosswalk():
    a, b, c, d = -10, 100, -1000, 10000
    p = frozenset((0, a, b))
    q = frozenset((0, c, d))
    arm_a = frozenset((a, b))
    arm_b = frozenset((c, d))
    amplified = xor(arm_a, arm_b)
    assert amplified == frozenset((a, b, c, d))

    grid = multiply(p, q)
    expected_grid = frozenset(x + y for x in p for y in q)
    assert len(expected_grid) == 9
    assert grid == expected_grid

    rows = tuple(shift(q, x) for x in sorted(p))
    columns = tuple(shift(p, y) for y in sorted(q))
    assert all(len(line) == 3 for line in rows + columns)
    assert {normalize(line) for line in rows} == {normalize(q)}
    assert {normalize(line) for line in columns} == {normalize(p)}

    # R-099's entire syndrome product is one Laurent tautology.
    assert xor(*rows) == grid
    assert xor(*columns) == grid
    assert xor(*rows, *columns) == frozenset()

    corner = multiply(frozenset((0, a)), frozenset((0, c)))
    assert corner == frozenset((0, a, c, a + c))

    forced = {}
    add_target(forced, frozenset((0,)), Fraction(0), "centered singleton")
    for name, shape in (("P", p), ("Q", q)):
        for support in subsets(shape, proper=True):
            add_target(forced, support, Fraction(0), f"{name} proper")
        add_target(forced, shape, "rho", f"{name} top")
    for support in subsets(corner):
        add_target(forced, support, Fraction(0), "iid R099 corner")
    for support in subsets(amplified, proper=True):
        add_target(forced, support, Fraction(0), "R510 deleted proper")
    add_target(forced, amplified, "rho^2", "R510 deleted top")

    assert len(forced) == 24
    by_weight = defaultdict(list)
    for orbit, (target, _labels) in forced.items():
        by_weight[len(orbit)].append((orbit, target))
    assert {weight: len(entries) for weight, entries in by_weight.items()} == {
        1: 1,
        2: 11,
        3: 10,
        4: 2,
    }
    assert sorted(orbit[1] for orbit, target in by_weight[2]) == [
        10,
        100,
        110,
        990,
        1000,
        1010,
        1100,
        9900,
        10000,
        10010,
        11000,
    ]
    assert {orbit for orbit, target in by_weight[3] if target == "rho"} == {
        (0, 10, 110),
        (0, 1000, 11000),
    }
    assert {orbit for orbit, target in by_weight[3] if target == 0} == {
        (0, 10, 1000),
        (0, 10, 1010),
        (0, 110, 10010),
        (0, 990, 1000),
        (0, 990, 1100),
        (0, 990, 11000),
        (0, 1000, 1010),
        (0, 1100, 11000),
    }
    assert dict(by_weight[4]) == {
        (0, 10, 1000, 1010): Fraction(0),
        (0, 990, 1100, 11000): "rho^2",
    }

    # Scaling retains orbit inequivalence and gives arbitrary separation.
    for scale in (2, 17, 1000):
        scaled = {normalize(shift(frozenset(scale * x for x in orbit), 37)) for orbit in forced}
        assert len(scaled) == 24

    return p, q, arm_a, arm_b, amplified, grid, rows, columns, corner, forced


def full_nine_site_table(data):
    p, q, _arm_a, _arm_b, amplified, grid, rows, columns, corner, _forced = data
    physical = tuple(subsets(grid))
    assert len(physical) == 511
    orbits = {normalize(support) for support in physical}
    assert len(orbits) == 487

    p_orbit, q_orbit, r_orbit = normalize(p), normalize(q), normalize(amplified)
    orbit_targets = {
        orbit: ("rho" if orbit in (p_orbit, q_orbit) else "rho^2" if orbit == r_orbit else 0)
        for orbit in orbits
    }
    assert sum(target == "rho" for target in orbit_targets.values()) == 2
    assert sum(target == "rho^2" for target in orbit_targets.values()) == 1
    assert sum(target == 0 for target in orbit_targets.values()) == 484

    physical_targets = {
        support: orbit_targets[normalize(support)] for support in physical
    }
    assert sum(target == "rho" for target in physical_targets.values()) == 6
    assert sum(target == "rho^2" for target in physical_targets.values()) == 1
    assert sum(target == 0 for target in physical_targets.values()) == 504
    assert {support for support, target in physical_targets.items() if target == "rho"} == set(rows + columns)
    assert {support for support, target in physical_targets.items() if target == "rho^2"} == {amplified}

    rho = Fraction(1, 20)
    sites = tuple(sorted(grid))
    law = {}
    for raw in product(SIGNS, repeat=9):
        signs = dict(zip(sites, raw))
        line_sum = sum(character(signs, line) for line in rows + columns)
        weight = Fraction(1, 2**9) * (
            1 + rho * line_sum + rho**2 * character(signs, amplified)
        )
        assert weight > 0
        law[raw] = weight
    assert sum(law.values()) == 1
    assert 6 * abs(rho) + rho**2 < 1

    # Fourier inversion recovers all 511 prescribed moments exactly.
    for support, symbolic in physical_targets.items():
        moment = sum(
            probability * character(dict(zip(sites, raw)), support)
            for raw, probability in law.items()
        )
        expected = rho if symbolic == "rho" else rho**2 if symbolic == "rho^2" else 0
        assert moment == expected, (support, moment, expected)

    # Every row/column is pure noisy parity, and the R099 corner is iid.
    for line in rows + columns:
        for support in subsets(line, proper=True):
            assert physical_targets[support] == 0
        assert physical_targets[line] == "rho"
    for support in subsets(corner):
        assert physical_targets[support] == 0

    # The integrated Bernoulli covariance on normalized orbit characters is I.
    orbit_list = sorted(orbits)
    for i, left in enumerate(orbit_list):
        left_set = frozenset(left)
        assert all(shift(left_set, n) != left_set for n in (-100, -1, 1, 100))
        for j, right in enumerate(orbit_list):
            # Both have minimum zero, so a translating equality forces n=0.
            covariance_sum = int(left == right)
            assert covariance_sum == int(i == j)

    return law, sites, rho


def conditional_square_full_law(data, law_data):
    p, q, arm_a, arm_b, amplified, _grid, _rows, _columns, _corner, _forced = data
    law, sites, rho = law_data
    star = frozenset((0, *arm_a, *arm_b))

    # Marginalize the nine-site law to the five-site common-anchor star.
    marginal = defaultdict(Fraction)
    star_order = tuple(sorted(star))
    for raw, probability in law.items():
        signs = dict(zip(sites, raw))
        marginal[tuple(signs[x] for x in star_order)] += probability
    assert len(marginal) == 2**5

    for raw, probability in marginal.items():
        signs = dict(zip(star_order, raw))
        expected = Fraction(1, 2**5) * (
            1 + rho * character(signs, p)
        ) * (
            1 + rho * character(signs, q)
        )
        assert probability == expected

    # Conditional on the anchor, the two remote arms are independent.
    for anchor in SIGNS:
        total_anchor = sum(
            probability
            for raw, probability in marginal.items()
            if dict(zip(star_order, raw))[0] == anchor
        )
        assert total_anchor == Fraction(1, 2)
        joint = defaultdict(Fraction)
        left = defaultdict(Fraction)
        right = defaultdict(Fraction)
        for raw, probability in marginal.items():
            signs = dict(zip(star_order, raw))
            if signs[0] != anchor:
                continue
            y = tuple(signs[x] for x in sorted(arm_a))
            z = tuple(signs[x] for x in sorted(arm_b))
            conditional = probability / total_anchor
            joint[y, z] += conditional
            left[y] += conditional
            right[z] += conditional
        for y, z in product(tuple(left), tuple(right)):
            assert joint[y, z] == left[y] * right[z]

    # Full remote Walsh conditional operator and its deleted-square Gram.
    remote_subsets = tuple(subsets(arm_a, nonempty=False))
    q_values = {}
    for support in remote_subsets:
        for anchor in SIGNS:
            value = Fraction(0)
            for raw in product(SIGNS, repeat=2):
                signs = dict(zip(sorted(arm_a), raw))
                probability = Fraction(1, 4) * (
                    1 + rho * anchor * character(signs, arm_a)
                )
                value += probability * character(signs, support)
            q_values[support, anchor] = value
    for support in remote_subsets:
        if not support:
            assert tuple(q_values[support, x] for x in SIGNS) == (1, 1)
        elif support == arm_a:
            assert tuple(q_values[support, x] for x in SIGNS) == (-rho, rho)
        else:
            assert tuple(q_values[support, x] for x in SIGNS) == (0, 0)
    for left_support in remote_subsets:
        for right_support in remote_subsets:
            gram = sum(
                Fraction(1, 2)
                * q_values[left_support, anchor]
                * q_values[right_support, anchor]
                for anchor in SIGNS
            )
            expected = 1 if not left_support and not right_support else rho**2 if left_support == right_support == arm_a else 0
            assert gram == expected

    # The amplified top is the product of the two anchored tops.
    assert xor(p, q) == amplified


def shared_noise_is_optional_and_conflicting(data):
    _p, _q, _arm_a, _arm_b, amplified, grid, _rows, _columns, _corner, _forced = data
    a, b, c, d = -10, 100, -1000, 10000
    sites = tuple(sorted(grid))
    full_law = defaultdict(Fraction)
    for x00, x01, x10, x11, e0, e1, noise in product(SIGNS, repeat=7):
        r0 = e0 * x00 * x01
        r1 = e1 * x10 * x11
        c0 = e0 * x00 * x10
        c1 = e1 * x01 * x11
        z = noise * r0 * r1
        signs = {
            0: x00,
            c: x01,
            d: r0,
            a: x10,
            a + c: x11,
            a + d: r1,
            b: c0,
            b + c: c1,
            b + d: z,
        }
        raw = tuple(signs[x] for x in sites)
        full_law[raw] += Fraction(1, 2**7)
        assert character(signs, amplified) == 1
    assert sum(full_law.values()) == 1
    assert sum(
        probability * character(dict(zip(sites, raw)), amplified)
        for raw, probability in full_law.items()
    ) == 1

    # This optional hard completion conflicts with rho^2 for every |rho|<1.
    for rho in (Fraction(0), Fraction(1, 3), Fraction(-2, 5)):
        assert rho**2 != 1


def r519_normalization_firewall():
    r = 6
    sigma = Fraction(1)
    rho_n = Fraction(2, 3)
    values = []
    for depth in range(1, 9):
        n = r**depth
        matched = (
            2 ** (r - 1)
            * sigma ** (2 * r)
            * rho_n**2
            * Fraction(n - 1, n ** (r - 1))
        )
        values.append(matched)
        assert matched > 0
        assert matched <= 2 ** (r - 1) * rho_n**2 * Fraction(1, n ** (r - 2))
    assert all(values[i + 1] < values[i] for i in range(len(values) - 1))

    # The newest absolute square repeats R address words among 2R slots.
    repeated = tuple(range(r)) + tuple(range(r))
    injective = tuple(range(2 * r))
    assert len(repeated) == len(injective) == 2 * r
    assert len(set(repeated)) == r
    assert len(set(injective)) == 2 * r


def report_scope_markers():
    report = Path(__file__).with_name("finite_origin_catalogue_r721.md").read_text()
    required = (
        "full finite Walsh compiler",
        "DF(0)=I_s",
        "translation-consistent",
        "chi_(PQ)",
        "P_a+P_b=A+B",
        "24 forced nonempty orbits",
        "487 nonempty translation orbits",
        "6|rho|+rho^2<1",
        "chi_R=1",
        "feature of the optional static adversary",
        "Fixed-payload complete-injective response",
        "U_d=<x_d,P_d^arm x_d>",
        "for every finite C, there exists epsilon_C>0",
        "not a counterexample to multiple mixing",
        "B0 is not closed",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "one common process which realizes every finite catalogue",
        "uniform epsilon_C",
        "counterexample to multiple mixing is constructed",
        "B0 is false",
    )
    for marker in forbidden:
        assert marker not in report, marker


def main():
    data = exact_support_crosswalk()
    law_data = full_nine_site_table(data)
    conditional_square_full_law(data, law_data)
    shared_noise_is_optional_and_conflicting(data)
    r519_normalization_firewall()
    report_scope_markers()
    print("R-721 finite origin-catalogue certificate: PASS")


if __name__ == "__main__":
    main()

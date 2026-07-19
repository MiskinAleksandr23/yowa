#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-721 finite compiler."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import cosh, exp, log, tanh
from pathlib import Path


SIGNS = (-1, 1)


def xor(*supports):
    result = set()
    for support in supports:
        for site in support:
            if site in result:
                result.remove(site)
            else:
                result.add(site)
    return frozenset(result)


def shift(support, amount):
    return frozenset(site + amount for site in support)


def normalize(support):
    assert support
    minimum = min(support)
    return tuple(sorted(site - minimum for site in support))


def multiply(left, right):
    return xor(*(frozenset((a + b,)) for a in left for b in right))


def subsets(support, *, include_empty=False, proper=False):
    sites = tuple(sorted(support))
    first = 0 if include_empty else 1
    stop = len(sites) if proper else len(sites) + 1
    for size in range(first, stop):
        for choice in combinations(sites, size):
            yield frozenset(choice)


def character(signs, support):
    value = 1
    for site in support:
        value *= signs[site]
    return value


def exact_moment(law, sites, support):
    return sum(
        probability * character(dict(zip(sites, raw)), support)
        for raw, probability in law.items()
    )


def test_frozen_primary():
    root = Path(__file__).parent
    expected = {
        "finite_origin_catalogue_r721.md":
            "ffa3aba89b299592d30683a501ed5b0356035853c4185b3775166b880bdcad30",
        "verify_r721_finite_origin_catalogue.py":
            "8ccdf8ea532dc64a111ffc3229af0f72927a4786387d5d70def7519b065f6f63",
        "finite_origin_catalogue_r721.sha256":
            "3ff2df55d1a52c36425c3a2826249077409fe4c094f5e6eaacbc980662420011",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest

    manifest = (root / "finite_origin_catalogue_r721.sha256").read_text().splitlines()
    assert manifest == [
        "ffa3aba89b299592d30683a501ed5b0356035853c4185b3775166b880bdcad30  finite_origin_catalogue_r721.md",
        "8ccdf8ea532dc64a111ffc3229af0f72927a4786387d5d70def7519b065f6f63  verify_r721_finite_origin_catalogue.py",
    ]


def test_iid_hessian_and_order_zero_edge():
    # Every normalized nonempty support inside a six-site window.
    catalogue = tuple(
        frozenset((0, *choice))
        for size in range(6)
        for choice in combinations(range(1, 6), size)
    )
    assert len(catalogue) == 32
    assert len({normalize(support) for support in catalogue}) == 32

    for i, left in enumerate(catalogue):
        for nonzero_shift in tuple(range(-10, 0)) + tuple(range(1, 11)):
            assert shift(left, nonzero_shift) != left
        for j, right in enumerate(catalogue):
            # At fair iid E chi_S is one exactly for the empty support.
            integrated_covariance = sum(
                int(not xor(left, shift(right, amount)))
                for amount in range(-5, 6)
            )
            assert integrated_covariance == int(i == j)

    # With only {0}, D=0.  The one empty-word state has two labelled loops.
    for lam in (-1.25, -0.3, 0.0, 0.7, 1.4):
        plus, minus = exp(lam), exp(-lam)
        pressure = log(plus + minus)
        moment = (plus - minus) / (plus + minus)
        assert abs(pressure - log(2 * cosh(lam))) < 1e-14
        assert abs(moment - tanh(lam)) < 1e-14
    h = 1e-6
    derivative = (tanh(h) - tanh(-h)) / (2 * h)
    assert abs(derivative - 1) < 1e-10


def add_target(table, support, target, label):
    orbit = normalize(support)
    if orbit in table:
        old_target, labels = table[orbit]
        assert old_target == target, (orbit, old_target, target, labels, label)
        labels.append(label)
    else:
        table[orbit] = (target, [label])


def build_catalogue():
    a, b, c, d = -10, 100, -1000, 10000
    p = frozenset((0, a, b))
    q = frozenset((0, c, d))
    arm_a = frozenset((a, b))
    arm_b = frozenset((c, d))
    amplified = xor(arm_a, arm_b)
    grid = multiply(p, q)
    rows = tuple(shift(q, site) for site in sorted(p))
    columns = tuple(shift(p, site) for site in sorted(q))
    corner = multiply(frozenset((0, a)), frozenset((0, c)))

    assert grid == frozenset(x + y for x in p for y in q)
    assert len(grid) == 9
    assert len(rows) == len(columns) == 3
    assert {normalize(row) for row in rows} == {normalize(q)}
    assert {normalize(column) for column in columns} == {normalize(p)}
    assert xor(*rows) == xor(*columns) == grid
    assert not xor(*rows, *columns)
    assert corner == frozenset((0, a, c, a + c))
    assert amplified == frozenset((a, b, c, d))

    forced = {}
    add_target(forced, frozenset((0,)), Fraction(0), "centered singleton")
    for name, support in (("P", p), ("Q", q)):
        for proper in subsets(support, proper=True):
            add_target(forced, proper, Fraction(0), f"{name} proper")
        add_target(forced, support, "rho", f"{name} top")
    for support in subsets(corner):
        add_target(forced, support, Fraction(0), "iid corner")
    for proper in subsets(amplified, proper=True):
        add_target(forced, proper, Fraction(0), "deleted-square proper")
    add_target(forced, amplified, "rho2", "deleted-square top")

    assert len(forced) == 24
    assert Counter(len(orbit) for orbit in forced) == Counter({1: 1, 2: 11, 3: 10, 4: 2})
    assert Counter(target for target, _labels in forced.values()) == Counter({
        Fraction(0): 21,
        "rho": 2,
        "rho2": 1,
    })
    assert normalize(p) != normalize(q)
    assert normalize(corner) != normalize(amplified)

    # Positive scaling preserves every inequality of normalized orbit shapes.
    for scale in (2, 19, 1001):
        scaled = {
            normalize(frozenset(scale * site for site in orbit))
            for orbit in forced
        }
        assert len(scaled) == 24

    return {
        "a": a,
        "b": b,
        "c": c,
        "d": d,
        "p": p,
        "q": q,
        "arm_a": arm_a,
        "arm_b": arm_b,
        "amplified": amplified,
        "grid": grid,
        "rows": rows,
        "columns": columns,
        "corner": corner,
        "forced": forced,
    }


def test_full_nine_site_law(data):
    grid = data["grid"]
    physical = tuple(subsets(grid))
    orbits = {normalize(support) for support in physical}
    assert len(physical) == 511
    assert len(orbits) == 487

    p_orbit = normalize(data["p"])
    q_orbit = normalize(data["q"])
    r_orbit = normalize(data["amplified"])
    symbolic = {
        support: (
            "rho" if normalize(support) in (p_orbit, q_orbit)
            else "rho2" if normalize(support) == r_orbit
            else Fraction(0)
        )
        for support in physical
    }
    assert Counter(symbolic.values()) == Counter({Fraction(0): 504, "rho": 6, "rho2": 1})
    assert {support for support, target in symbolic.items() if target == "rho"} == set(data["rows"] + data["columns"])
    assert {support for support, target in symbolic.items() if target == "rho2"} == {data["amplified"]}

    rho = Fraction(1, 13)
    assert 6 * abs(rho) + rho**2 < 1
    sites = tuple(sorted(grid))
    law = {}
    for raw in product(SIGNS, repeat=9):
        signs = dict(zip(sites, raw))
        line_sum = sum(character(signs, line) for line in data["rows"] + data["columns"])
        probability = Fraction(1, 2**9) * (
            1 + rho * line_sum + rho**2 * character(signs, data["amplified"])
        )
        assert probability > 0
        law[raw] = probability
    assert sum(law.values()) == 1

    for support, target in symbolic.items():
        expected = rho if target == "rho" else rho**2 if target == "rho2" else 0
        assert exact_moment(law, sites, support) == expected

    # The open corner is exactly iid.
    for support in subsets(data["corner"]):
        assert exact_moment(law, sites, support) == 0

    return law, sites, rho


def test_common_anchor_full_law(data, law_data):
    law, sites, rho = law_data
    star = frozenset((0, *data["arm_a"], *data["arm_b"]))
    star_sites = tuple(sorted(star))
    marginal = defaultdict(Fraction)
    for raw, probability in law.items():
        signs = dict(zip(sites, raw))
        marginal[tuple(signs[site] for site in star_sites)] += probability
    assert len(marginal) == 2**5
    assert sum(marginal.values()) == 1

    for raw, probability in marginal.items():
        signs = dict(zip(star_sites, raw))
        expected = Fraction(1, 2**5) * (
            1 + rho * character(signs, data["p"])
        ) * (
            1 + rho * character(signs, data["q"])
        )
        assert probability == expected

    # Conditional independence of the remote arms, checked as full tables.
    for anchor in SIGNS:
        anchor_mass = sum(
            probability
            for raw, probability in marginal.items()
            if dict(zip(star_sites, raw))[0] == anchor
        )
        assert anchor_mass == Fraction(1, 2)
        joint = defaultdict(Fraction)
        left = defaultdict(Fraction)
        right = defaultdict(Fraction)
        for raw, probability in marginal.items():
            signs = dict(zip(star_sites, raw))
            if signs[0] != anchor:
                continue
            y = tuple(signs[site] for site in sorted(data["arm_a"]))
            z = tuple(signs[site] for site in sorted(data["arm_b"]))
            conditional = probability / anchor_mass
            joint[y, z] += conditional
            left[y] += conditional
            right[z] += conditional
        for y, z in product(left, right):
            assert joint[y, z] == left[y] * right[z]

    # Exact conditional Walsh operator and deleted-square Gram on each arm.
    for arm in (data["arm_a"], data["arm_b"]):
        arm_sites = tuple(sorted(arm))
        arm_subsets = tuple(subsets(arm, include_empty=True))
        conditional_moments = {}
        for support, anchor in product(arm_subsets, SIGNS):
            value = Fraction(0)
            for raw in product(SIGNS, repeat=2):
                signs = dict(zip(arm_sites, raw))
                probability = Fraction(1, 4) * (
                    1 + rho * anchor * character(signs, arm)
                )
                value += probability * character(signs, support)
            conditional_moments[support, anchor] = value
            expected = 1 if not support else rho * anchor if support == arm else 0
            assert value == expected

        for left_support, right_support in product(arm_subsets, repeat=2):
            gram = sum(
                Fraction(1, 2)
                * conditional_moments[left_support, anchor]
                * conditional_moments[right_support, anchor]
                for anchor in SIGNS
            )
            expected = (
                1 if not left_support and not right_support
                else rho**2 if left_support == right_support == arm
                else 0
            )
            assert gram == expected

    assert xor(data["p"], data["q"]) == data["amplified"]


def test_biased_shared_noise_is_optional(data):
    # Exact R-099 Proposition-6.1-style completion at a nonzero soft rho.
    rho = Fraction(2, 7)
    grid_sites = tuple(sorted(data["grid"]))
    law = defaultdict(Fraction)
    for x00, x01, x10, x11, e0, e1, noise in product(SIGNS, repeat=7):
        probability = Fraction(1, 2**4)
        for biased in (e0, e1, noise):
            probability *= Fraction(1 + rho * biased, 2)

        r0 = e0 * x00 * x01
        r1 = e1 * x10 * x11
        c0 = e0 * x00 * x10
        c1 = e1 * x01 * x11
        z_from_rows = noise * r0 * r1
        z_from_columns = noise * c0 * c1
        assert z_from_rows == z_from_columns

        signs = {
            0: x00,
            data["c"]: x01,
            data["d"]: r0,
            data["a"]: x10,
            data["a"] + data["c"]: x11,
            data["a"] + data["d"]: r1,
            data["b"]: c0,
            data["b"] + data["c"]: c1,
            data["b"] + data["d"]: z_from_rows,
        }
        assert character(signs, data["amplified"]) == 1
        law[tuple(signs[site] for site in grid_sites)] += probability

    assert sum(law.values()) == 1
    for line in data["rows"] + data["columns"]:
        for support in subsets(line, proper=True):
            assert exact_moment(law, grid_sites, support) == 0
        assert exact_moment(law, grid_sites, line) == rho
    for support in subsets(data["corner"]):
        assert exact_moment(law, grid_sites, support) == 0
    assert exact_moment(law, grid_sites, data["amplified"]) == 1
    assert rho**2 != 1


def test_r519_decay_and_typing():
    arity = 6
    sigma = Fraction(3, 5)
    rho_n = Fraction(2, 3)
    values = []
    for depth in range(1, 9):
        n = arity**depth
        matched = (
            2 ** (arity - 1)
            * sigma ** (2 * arity)
            * rho_n**2
            * Fraction(n - 1, n ** (arity - 1))
        )
        values.append(matched)
        assert matched > 0
        assert matched < (
            2 ** (arity - 1)
            * sigma ** (2 * arity)
            * rho_n**2
            * Fraction(1, n ** (arity - 2))
        )
    assert all(later < earlier for earlier, later in zip(values, values[1:]))

    repeated_addresses = tuple(range(arity)) + tuple(range(arity))
    complete_injective = tuple(range(2 * arity))
    assert len(repeated_addresses) == len(complete_injective) == 2 * arity
    assert len(set(repeated_addresses)) == arity
    assert len(set(complete_injective)) == 2 * arity


def test_scope_markers():
    report = Path(__file__).with_name("finite_origin_catalogue_r721.md").read_text()
    required = (
        "every sufficiently small real moment vector",
        "DF(0)=I_s",
        "translation-consistent",
        "is no further small-moment restriction",
        "24 forced nonempty orbits",
        "487 nonempty translation orbits",
        "6|rho|+rho^2<1",
        "feature of the optional static adversary",
        "For sufficiently small nonzero `rho`",
        "for every finite C, there exists epsilon_C>0",
        "It may shrink to zero",
        "nor does it give one process",
        "not a counterexample to multiple mixing",
        "B0 is not closed",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "epsilon_C is uniform in C",
        "one process realizes the infinite catalogue",
        "counterexample to multiple mixing is constructed",
        "B0 is false",
        "B0 is closed",
    )
    for marker in forbidden:
        assert marker not in report, marker


def main():
    test_frozen_primary()
    test_iid_hessian_and_order_zero_edge()
    data = build_catalogue()
    law_data = test_full_nine_site_law(data)
    test_common_anchor_full_law(data, law_data)
    test_biased_shared_noise_is_optional(data)
    test_r519_decay_and_typing()
    test_scope_markers()
    print("R-721 independent hostile audit: PASS")
    print("arbitrary finite-orbit iid Hessian and D=0 edge: PASS")
    print("24/487 orbit counts and all 511 physical moments: PASS")
    print("full conditional square, arm independence, and Gram table: PASS")
    print("biased shared-noise optionality and R-519 firewall: PASS")


if __name__ == "__main__":
    main()

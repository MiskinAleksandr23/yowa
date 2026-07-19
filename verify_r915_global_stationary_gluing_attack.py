#!/usr/bin/env python3
"""Deterministic checks for R-915.

The checker verifies finite shadows of the constant-word projective
obstruction, literal rectangle identities with arbitrary row anchors,
conditional-product collapse, gcd-period propagation, weak-mixing
correlation obstruction, and random-phase density dilution.

It does not prove the open moving-cycle closure, G_2, triple mixing, or a
same-one-T counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r915_global_stationary_gluing_attack.md"

PINNED = {
    "literal_shift_redundancy_attack_r909.sha256":
        "04c157ea9350464326727e21e3d49f2fd27fc07a1f04ce70e2b0fe9c7b520387",
    "audit_literal_shift_redundancy_r913.sha256":
        "1d1a998cfd72f4e1589948b4fa6c51b48b4de787bae15bd03e25ca308f0f279f",
    "noisy_delarue_attack_repaired2_r905.sha256":
        "3b06b0ad847563427c307de8168c1f7b9f121558157f8b5c1099fe1a4f2bb36a",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_constant_word_projective_obstruction() -> None:
    # Every length-N R-909 role word is a repetition of one fair sign.
    # Already N=2 makes the adjacent equality probability one.  Its
    # invariant fair event has variance 1/4 and hence cannot be ergodic.
    law = {(-1, -1): F(1, 2), (1, 1): F(1, 2)}
    assert sum(law.values(), F(0)) == 1
    assert all(left == right for left, right in law)
    p_plus = sum(mass for word, mass in law.items() if word[0] == 1)
    assert p_plus == F(1, 2)
    assert p_plus - p_plus * p_plus == F(1, 4) > 0


def edge(field: dict[int, int], base: int, gap: int) -> int:
    return field[base] * field[base + gap]


def check_anchored_literal_cycle() -> None:
    # Hostile anchors include negative centers and gaps of both signs.
    anchors = ((-17, 14), (101, 65), (1000, 1070))
    field_sites = set()
    for a_i, b_i in anchors:
        d_i = b_i - a_i
        for a_j, b_j in anchors:
            d_j = b_j - a_j
            for u in (-9, 0, 23):
                s = a_i + u
                field_sites.update((s, s + d_i, s + d_j,
                                    s + d_i + d_j))

    sites = sorted(field_sites)
    # Exhaust a deterministic collection of sign assignments rather than
    # all 2^|sites| assignments; cancellation is also checked symbolically
    # below on every four-sign tuple.
    for seed in range(31):
        field = {site: 1 if ((site * 37 + seed * 11) % 13) < 6 else -1
                 for site in sites}
        for a_i, b_i in anchors:
            d_i = b_i - a_i
            for a_j, b_j in anchors:
                d_j = b_j - a_j
                for u in (-9, 0, 23):
                    s = a_i + u
                    h_i_u = edge(field, a_i + u, d_i)
                    h_i_shift = edge(field, a_i + u + d_j, d_i)
                    c = a_i - a_j
                    h_j_u = edge(field, a_j + u + c, d_j)
                    h_j_shift = edge(field, a_j + u + c + d_i, d_j)
                    assert h_i_u * h_i_shift * h_j_u * h_j_shift == 1

    for v0, vp, vq, vpq in product((-1, 1), repeat=4):
        assert (v0 * vp) * (vq * vpq) * (v0 * vq) * (vp * vpq) == 1


def check_conditional_product_collapse() -> None:
    # Independent signs A,C with arbitrary rational biases cannot have
    # deterministic product unless both laws are point masses.
    grid = tuple(F(k, 8) for k in range(9))
    for p_a in grid:
        for p_c in grid:
            law = {}
            for a, c in product((-1, 1), repeat=2):
                mass_a = p_a if a == 1 else 1 - p_a
                mass_c = p_c if c == 1 else 1 - p_c
                law[(a, c)] = mass_a * mass_c
            plus = sum(mass for (a, c), mass in law.items() if a * c == 1)
            minus = 1 - plus
            deterministic = plus == 1 or minus == 1
            endpoint_pair = p_a in (0, 1) and p_c in (0, 1)
            assert deterministic == endpoint_pair
            if deterministic:
                ea = 2 * p_a - 1
                ec = 2 * p_c - 1
                assert abs(ea) == abs(ec) == 1

    # The R-909 noise is nondegenerate for every strict |rho|<1.
    for rho in (F(1, 5), F(1, 2), F(4, 5)):
        p = (1 + rho) / 2
        disagreement = 2 * p * (1 - p)
        assert disagreement == (1 - rho * rho) / 2 > 0

    # Quantitative shadow: if independent increments A,C violate a fixed
    # product sign with probability delta<=1/2, each mean has magnitude at
    # least 1-2delta, and two iid copies of A disagree with probability at
    # most 2delta.
    for p_a in grid:
        for p_c in grid:
            e_a = 2 * p_a - 1
            e_c = 2 * p_c - 1
            product_mean = e_a * e_c
            target = 1 if product_mean >= 0 else -1
            delta = (1 - target * product_mean) / 2
            assert delta <= F(1, 2)
            assert abs(e_a) * abs(e_c) == 1 - 2 * delta
            assert abs(e_a) >= 1 - 2 * delta
            assert abs(e_c) >= 1 - 2 * delta
            iid_disagreement = (1 - e_a * e_a) / 2
            assert iid_disagreement <= 2 * delta


def period_closure(values: list[int], periods: tuple[int, ...]) -> None:
    length = len(values)
    for period in periods:
        for index in range(length):
            assert values[index] == values[(index + period) % length]


def check_gcd_period_propagation() -> None:
    # On a cyclic test window, invariance under all listed periods leaves
    # exactly gcd(periods) residue classes.
    cases = ((6, 10), (6, 10, 15), (12, 20, 28), (9, 15, 21))
    length = 420
    for periods in cases:
        g = 0
        for period in periods:
            g = gcd(g, abs(period))
        assert length % g == 0
        for residue_bits in product((-1, 1), repeat=g):
            values = [residue_bits[index % g] for index in range(length)]
            period_closure(values, periods)
            assert all(values[index] == values[(index + g) % length]
                       for index in range(length))

    # A nondegenerate g-periodic sign has permanent lag-ng covariance,
    # contradicting the product limit required by weak mixing/mixing.
    p = F(3, 7)
    same_lag_expectation = F(1)
    product_expectation = (2 * p - 1) ** 2
    assert same_lag_expectation > product_expectation


def check_random_phase_dilution() -> None:
    # Under uniform random phase, the probability that the origin lies in
    # a set of good placements is exactly its phase density.
    for circumference in (17, 101, 1009):
        for good_count in (0, 1, circumference // 3, circumference):
            phases = range(circumference)
            good = set(range(good_count))
            probability = F(sum(phase in good for phase in phases),
                            circumference)
            assert probability == F(good_count, circumference)
        assert F(1, circumference) < F(1, 10) or circumference == 17


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Theorem 2.1 (literal-cycle collapse)",
        "G_R915-moving-cycle-conditional-replica-closure",
        "R_(u+d_j)=R_u",
        "g=gcd{|d_j|:j>=1}",
        "Kalikow",
        "Toeplitz",
        "Kolmogorov",
        "approximate moving-cycle conditional-replica closure",
        "strict graph gate G_2",
        "same-one-T graph counterexample",
        "No counterexample and no triple-mixing theorem is claimed.",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_constant_word_projective_obstruction()
    check_anchored_literal_cycle()
    check_conditional_product_collapse()
    check_gcd_period_propagation()
    check_random_phase_dilution()
    check_report_scope()
    print("R-915 exact stationary gluing checks: PASS")
    print("Exact conditional-iid literal sign gluing: EXCLUDED")
    print("Moving-cycle closure / G_2 / triple mixing: OPEN")


if __name__ == "__main__":
    main()

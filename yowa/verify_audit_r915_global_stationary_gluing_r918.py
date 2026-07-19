#!/usr/bin/env python3
"""Independent deterministic checks for the hostile R-918 audit of R-915.

These checks validate finite algebraic shadows and artifact integrity.
They do not replace the weak-mixing proof and do not prove moving-cycle
closure, G_2, or triple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r915_global_stationary_gluing_attack.md"
AUDIT_REPORT = ROOT / "audit_r915_global_stationary_gluing_r918.md"

PINNED = {
    "global_stationary_gluing_attack_r915.sha256":
        "39d744980c266537fb3c3643926643574f23dfc7b1da7e6187fa4e4723c69267",
    "r915_global_stationary_gluing_attack.md":
        "944e479a05c8324dcc24357aeefc3b39febaa12f3cff83989856f456e2c14579",
    "verify_r915_global_stationary_gluing_attack.py":
        "3db5dbd6fc8fdd973e019205e7a5efe9691c5b781a17c92fda14fbae8374bd78",
    "literal_shift_redundancy_attack_r909.sha256":
        "04c157ea9350464326727e21e3d49f2fd27fc07a1f04ce70e2b0fe9c7b520387",
    "audit_literal_shift_redundancy_r913.sha256":
        "1d1a998cfd72f4e1589948b4fa6c51b48b4de787bae15bd03e25ca308f0f279f",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_integrity() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)

    manifest_lines = (ROOT / "global_stationary_gluing_attack_r915.sha256").read_text().splitlines()
    manifest = {line.split(maxsplit=1)[1]: line.split(maxsplit=1)[0]
                for line in manifest_lines if line.strip()}
    assert manifest["r915_global_stationary_gluing_attack.md"] == PINNED[
        "r915_global_stationary_gluing_attack.md"]
    assert manifest["verify_r915_global_stationary_gluing_attack.py"] == PINNED[
        "verify_r915_global_stationary_gluing_attack.py"]


def edge(field: dict[int, int], anchor: int, gap: int, time: int) -> int:
    return field[anchor + time] * field[anchor + time + gap]


def check_rectangle_reindexing() -> None:
    # Includes repeated gaps, negative gaps, negative anchors and both orders.
    rows = ((-31, 17), (103, -19), (8, 56), (1001, 941))
    times = (-13, 0, 29)
    sites: set[int] = set()
    for i, (a_i, b_i) in enumerate(rows):
        d_i = b_i - a_i
        for j, (a_j, b_j) in enumerate(rows):
            if i == j:
                continue
            d_j = b_j - a_j
            for u in times:
                sites.update((a_i + u, a_i + u + d_i,
                              a_i + u + d_j, a_i + u + d_i + d_j))

    for seed in range(101):
        field = {x: 1 if ((x * 71 + seed * 43) % 23) < 11 else -1
                 for x in sites}
        for i, (a_i, b_i) in enumerate(rows):
            d_i = b_i - a_i
            for j, (a_j, b_j) in enumerate(rows):
                if i == j:
                    continue
                d_j = b_j - a_j
                shift = a_i - a_j
                for u in times:
                    factors = (
                        edge(field, a_i, d_i, u),
                        edge(field, a_i, d_i, u + d_j),
                        edge(field, a_j, d_j, u + shift),
                        edge(field, a_j, d_j, u + shift + d_i),
                    )
                    assert factors[0] * factors[1] * factors[2] * factors[3] == 1

    # Exhaust the underlying four-vertex identity independently of sampling.
    for v0, vp, vq, vpq in product((-1, 1), repeat=4):
        assert ((v0 * vp) * (vq * vpq) *
                (v0 * vq) * (vp * vpq)) == 1


def bernoulli_product_law(p: F, q: F) -> dict[tuple[int, int], F]:
    result: dict[tuple[int, int], F] = {}
    for a, c in product((-1, 1), repeat=2):
        pa = p if a == 1 else 1 - p
        pc = q if c == 1 else 1 - q
        result[(a, c)] = pa * pc
    return result


def check_conditional_independence_collapse() -> None:
    # On each root fibre, independent signs have deterministic product iff
    # both marginals are point masses.  The product may initially be +/-1.
    grid = tuple(F(k, 20) for k in range(21))
    for p in grid:
        for q in grid:
            law = bernoulli_product_law(p, q)
            for target in (-1, 1):
                error = sum(mass for (a, c), mass in law.items()
                            if a * c != target)
                deterministic = error == 0
                endpoints = p in (0, 1) and q in (0, 1)
                expected_target = ((1 if p == 1 else -1) *
                                   (1 if q == 1 else -1)) if endpoints else None
                assert deterministic == (endpoints and target == expected_target)
                if deterministic:
                    assert abs(2 * p - 1) == abs(2 * q - 1) == 1


def extended_gcd(a: int, b: int) -> tuple[int, int, int]:
    old_r, r = abs(a), abs(b)
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        quotient = old_r // r
        old_r, r = r, old_r - quotient * r
        old_s, s = s, old_s - quotient * s
        old_t, t = t, old_t - quotient * t
    sign_a = 1 if a >= 0 else -1
    sign_b = 1 if b >= 0 else -1
    return old_r, old_s * sign_a, old_t * sign_b


def bezout_many(values: tuple[int, ...]) -> tuple[int, tuple[int, ...]]:
    g = values[0]
    coeffs = [1]
    for value in values[1:]:
        new_g, x, y = extended_gcd(g, value)
        coeffs = [x * coefficient for coefficient in coeffs] + [y]
        g = new_g
    return abs(g), tuple(coeffs)


def check_gcd_bezout_and_periods() -> None:
    cases = (
        (48, -122, 74),
        (-18, 30, 42),
        (105, 70, -35, 140),
        (17, -51, 85),
        (84, 126, 198, -270),
    )
    for gaps in cases:
        g = 0
        prefix_gcds = []
        for gap in gaps:
            assert gap != 0
            g = gcd(g, abs(gap))
            prefix_gcds.append(g)
        bezout_g, coefficients = bezout_many(gaps)
        assert bezout_g == g
        assert sum(c * d for c, d in zip(coefficients, gaps)) in (g, -g)

        # Any g-residue word has every listed gap as a period, including
        # negative gaps, and conversely remains g-periodic.
        circumference = 60 * g
        for mask in range(min(1 << g, 256)):
            residues = [1 if (mask >> k) & 1 else -1 for k in range(g)]
            word = [residues[t % g] for t in range(circumference)]
            for t in range(circumference):
                for gap in gaps:
                    assert word[t] == word[(t + gap) % circumference]
                assert word[t] == word[(t + g) % circumference]

        # Finite-prefix gcd sequence can only drop finitely often; this
        # concrete extension has stabilized once it reaches one.
        extended = gaps + tuple(2 * k + 1 for k in range(101, 151))
        running = 0
        history = []
        for value in extended:
            running = gcd(running, abs(value))
            history.append(running)
        assert all(history[k + 1] <= history[k] for k in range(len(history) - 1))
        assert all(history[-1] == x for x in history[history.index(history[-1]):])


def check_replica_ratio_degeneracy() -> None:
    grid = tuple(F(k, 40) for k in range(41))
    for p in grid:
        disagreement = 2 * p * (1 - p)
        agreement = 1 - disagreement
        assert disagreement <= F(1, 2)
        if disagreement == 1:
            raise AssertionError("iid equal marginals cannot have product -1 a.s.")
        if agreement == 1:
            assert p in (0, 1)
            mean = 2 * p - 1
            assert mean * mean == 1


def check_tv_shadow() -> None:
    # If Q is supported on AC=D and P is the product of Q's marginals,
    # TV(Q,P) dominates P(AC != D).  Enumerate every fibre parameter.
    grid = tuple(F(k, 50) for k in range(51))
    for p in grid:
        for q in grid:
            ea, ec = 2 * p - 1, 2 * q - 1
            for target in (-1, 1):
                delta_event = (1 - target * ea * ec) / 2
                assert 0 <= delta_event <= 1
                if delta_event <= F(1, 2):
                    assert target * ea * ec >= 1 - 2 * delta_event
                    assert abs(ea) >= 1 - 2 * delta_event
                    assert abs(ec) >= 1 - 2 * delta_event
                    iid_disagreement = (1 - ea * ea) / 2
                    assert iid_disagreement <= 2 * delta_event
                    assert iid_disagreement <= (2 * delta_event -
                                                2 * delta_event * delta_event)


def check_scope_language() -> None:
    primary = PRIMARY_REPORT.read_text()
    audit = AUDIT_REPORT.read_text()
    primary_required = (
        "conditional on `mathcal S`, the complete processes",
        "**original** weakly mixing system",
        "distinct readers `phi,psi`",
        "No counterexample and no triple-mixing theorem is claimed.",
        "G_R915-moving-cycle-conditional-replica-closure",
        "relative-iid extension",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "PASS, WITH TWO SCOPE CLARIFICATIONS",
        "i != j",
        "fibrewise",
        "finite Bezout",
        "distinct general readers",
        "strict graph gate G_2",
        "same-one-T graph counterexample",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_integrity()
    check_rectangle_reindexing()
    check_conditional_independence_collapse()
    check_gcd_bezout_and_periods()
    check_replica_ratio_degeneracy()
    check_tv_shadow()
    check_scope_language()
    print("R-918 hostile audit of R-915: PASS")
    print("Exact same-reader conditional-iid gluing on original weakly mixing T: EXCLUDED")
    print("Moving-cycle closure / distinct readers / G_2: OPEN")


if __name__ == "__main__":
    main()

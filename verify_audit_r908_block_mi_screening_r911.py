#!/usr/bin/env python3
"""Independent exact checks for the hostile R-911 audit of R-908.

This checker deliberately does not assume a jointly iid remote triple.
It verifies the near-literal Schur signal on a non-iid law having exactly
the product pair marginals supplied by twofold mixing.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import log
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r908_block_mi_screening_countermodels.md"
PRIMARY_CHECKER = ROOT / "verify_r908_block_mi_screening_countermodels.py"
PRIMARY_MANIFEST = ROOT / "block_mi_screening_countermodels_r908.sha256"
AUDIT_REPORT = ROOT / "audit_r908_block_mi_screening_r911.md"

PINS = {
    "r908_block_mi_screening_countermodels.md":
        "f5323914e149f8987b981c71c3f6646e59d5a29bdb893b86bc12d2c587d3115c",
    "verify_r908_block_mi_screening_countermodels.py":
        "5c0d0d76e0a61009299d95f051120f0a1f8210743be1a0d49ddc9cb1b64821e2",
    "block_mi_screening_countermodels_r908.sha256":
        "90fde1a1d8e424b51883012151549f8a6a8c18c97446e006420862b5fe54c835",
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
    "audit_scalar_z_interval_entropy_r906.sha256":
        "e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5",
    "noisy_delarue_attack_repaired2_r905.sha256":
        "3b06b0ad847563427c307de8168c1f7b9f121558157f8b5c1099fe1a4f2bb36a",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINS.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, expected, actual)

    entries = {}
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        hash_value, name = line.split(maxsplit=1)
        entries[name] = hash_value
        assert digest(ROOT / name) == hash_value, name
    assert entries[PRIMARY_REPORT.name] == PINS[PRIMARY_REPORT.name]
    assert entries[PRIMARY_CHECKER.name] == PINS[PRIMARY_CHECKER.name]


def biased_probability(value: int, rho: Fraction) -> Fraction:
    return (1 + rho * value) / 2


def entropy(probabilities: list[Fraction]) -> float:
    return -sum(float(p) * log(float(p)) for p in probabilities if p)


def mutual_information(
    joint: dict[tuple[object, object], Fraction],
) -> float:
    px: defaultdict[object, Fraction] = defaultdict(Fraction)
    py: defaultdict[object, Fraction] = defaultdict(Fraction)
    for (x, y), p in joint.items():
        px[x] += p
        py[y] += p
    return sum(
        float(p) * log(float(p / (px[x] * py[y])))
        for (x, y), p in joint.items() if p
    )


def check_bsc() -> None:
    rho = Fraction(1, 2)
    joint = {
        (x, y): Fraction(1, 4) * (1 + rho * x * y)
        for x, y in product((-1, 1), repeat=2)
    }
    assert sum(joint.values()) == 1
    assert min(joint.values()) > 0
    assert all(sum(joint[x, y] for y in (-1, 1)) == Fraction(1, 2)
               for x in (-1, 1))
    assert all(sum(joint[x, y] for x in (-1, 1)) == Fraction(1, 2)
               for y in (-1, 1))
    assert mutual_information(joint) > 0


def pairwise_product_non_iid_law() -> tuple[
    Fraction, dict[tuple[int, int, int], Fraction]
]:
    rho = Fraction(1, 2)
    epsilon = Fraction(1, 4)
    law: dict[tuple[int, int, int], Fraction] = {}
    for bi, bj, bk in product((-1, 1), repeat=3):
        base = (biased_probability(bi, rho)
                * biased_probability(bj, rho)
                * biased_probability(bk, rho))
        perturbation = (1 + epsilon * (bi - rho) * (bj - rho) * (bk - rho))
        law[bi, bj, bk] = base * perturbation
    assert sum(law.values()) == 1
    assert min(law.values()) > 0

    q = {b: biased_probability(b, rho) for b in (-1, 1)}
    triples = list(law)
    for left, right in ((0, 1), (0, 2), (1, 2)):
        for x, y in product((-1, 1), repeat=2):
            marginal = sum(
                law[state] for state in triples
                if state[left] == x and state[right] == y
            )
            assert marginal == q[x] * q[y]

    centered_third = sum(
        p * (bi - rho) * (bj - rho) * (bk - rho)
        for (bi, bj, bk), p in law.items()
    )
    assert centered_third != 0
    product_third = Fraction(0)
    assert centered_third != product_third
    return rho, law


def check_schur_without_iid() -> None:
    rho, law = pairwise_product_non_iid_law()
    theta = rho * rho
    joint: defaultdict[tuple[int, Fraction], Fraction] = defaultdict(Fraction)
    means = Counter()

    # S is independent fair, but the three B variables are explicitly not iid.
    for s in (-1, 1):
        for (bi, bj, bk), p_b in law.items():
            p = Fraction(1, 2) * p_b
            x = s * bi
            y = Fraction(s * bk) - theta * s * bj
            joint[x, y] += p
            means["x"] += p * x
            means["y"] += p * y
            means["xy"] += p * x * y
            means["ij"] += p * bi * bj
            means["ik"] += p * bi * bk

    assert means["x"] == 0 and means["y"] == 0
    assert means["ij"] == theta and means["ik"] == theta
    assert means["xy"] == theta * (1 - theta)
    assert mutual_information(dict(joint)) > 0

    # Centering the B arm kills every distinct-row pair moment using only
    # the already checked product pair marginals.
    centered_gram = sum(
        p * (bi - rho) * (bj - rho)
        for (bi, bj, _bk), p in law.items()
    )
    assert centered_gram == 0


def check_cycle_identity() -> None:
    for s0, sp, sq, bp, bq, bpq in product((-1, 1), repeat=6):
        left = ((s0 * bp) * (sq * bpq)
                * (s0 * bq) * (sp * bpq))
        right = (sp * bp) * (sq * bq)
        assert left == right


def check_raw_matching() -> None:
    for n, centers in (
        (1, (-20, -12, -4, 5, 13, 21)),
        (7, (-300, -210, -120, 20, 130, 250)),
        (19, (-1000, -700, -400, 100, 500, 900)),
    ):
        assert min(abs(a - b) for a in centers for b in centers if a != b) > 3 * n
        rows = tuple(zip(centers[::2], centers[1::2]))
        degree: Counter[int] = Counter()
        for t in range(n):
            for a, b in rows:
                degree[a + t] += 1
                degree[b + t] += 1
        assert len(degree) == 6 * n
        assert set(degree.values()) == {1}
        shifts = [a - b for a in centers for b in centers if a != b]
        assert min(abs(shift) for shift in shifts) > 3 * n


def check_scope_and_defect_are_pinned() -> None:
    primary = PRIMARY_REPORT.read_text()
    checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT_REPORT.read_text()

    assert ("the remote `B_i` are iid\nbiased signs conditional on the common fair `S`"
            in primary)
    assert "This is the limiting law of far B-shifts" in checker
    assert "are iid biased signs" in checker

    required_audit = (
        "FAIL AS WRITTEN",
        "does not prove that the four-coordinate",
        "pairwise-product perturbation",
        "does not need iid",
        "There is no estimate through `H(S_[0,N))`",
        "Minimum repair prescription",
        "same-one-T graph counterexample",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase

    # Preserve the correct scope reservations in the primary report.
    for phrase in (
        "This model is not a counterexample to triple mixing",
        "strict gate G_2 and triple mixing;                       OPEN",
        "universal finite-order mixing;                          OPEN",
        "same-one-T graph counterexample;                         NONE",
    ):
        assert phrase in primary, phrase


def main() -> None:
    check_pins_and_primary_manifest()
    check_bsc()
    check_schur_without_iid()
    check_cycle_identity()
    check_raw_matching()
    check_scope_and_defect_are_pinned()
    print("R-911 independent hostile checks: PASS")
    print("R-908 verdict as written: FAIL")
    print("R-908 core firewall after minimum repair: PASS")
    print("Centered fully separated packet bounded reuse: OPEN")


if __name__ == "__main__":
    main()

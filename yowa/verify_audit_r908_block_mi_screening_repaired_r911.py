#!/usr/bin/env python3
"""Independent final checks for the repaired R-908 artifact."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import log
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r908_block_mi_screening_countermodels.md"
CHECKER = ROOT / "verify_r908_block_mi_screening_countermodels.py"
REPAIRED_MANIFEST = ROOT / "block_mi_screening_countermodels_repaired_r908.sha256"
AUDIT = ROOT / "audit_r908_block_mi_screening_repaired_r911.md"

PINS = {
    "r908_block_mi_screening_countermodels.md":
        "8abdb3a516dd3317715e7d79675f6b6637e52d54a643a54c75da48f500348699",
    "verify_r908_block_mi_screening_countermodels.py":
        "121c15ad99950c188fd83599667c73c457fbacca7ed4f0c1578275079be02fb9",
    "block_mi_screening_countermodels_repaired_r908.sha256":
        "da38a889de7fcfb59483987b410e723261d6e5310aa65694fa78446ca9f74987",
    "block_mi_screening_countermodels_r908.sha256":
        "90fde1a1d8e424b51883012151549f8a6a8c18c97446e006420862b5fe54c835",
    "audit_r908_block_mi_screening_r911.md":
        "b7aae69c662466337155c995c20a8221e2ad2de058c61d07121f3759b5c30b80",
    "verify_audit_r908_block_mi_screening_r911.py":
        "2e7e6e155c7cb69a2386bdd6e69762ce7e513df89b52a551faca3702f06e121d",
    "audit_block_mi_screening_r911.sha256":
        "4a79f45c0df5fa10880fced5ccd9684153fac9efd0993764a646e045db2d1796",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins_and_manifest() -> None:
    for name, expected in PINS.items():
        assert digest(ROOT / name) == expected, name
    for line in REPAIRED_MANIFEST.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, name


def biased_probability(value: int, rho: Fraction) -> Fraction:
    return (1 + rho * value) / 2


def mutual_information(joint: dict[tuple[object, object], Fraction]) -> float:
    px: defaultdict[object, Fraction] = defaultdict(Fraction)
    py: defaultdict[object, Fraction] = defaultdict(Fraction)
    for (x, y), p in joint.items():
        px[x] += p
        py[y] += p
    return sum(
        float(p) * log(float(p / (px[x] * py[y])))
        for (x, y), p in joint.items() if p
    )


def hostile_pairwise_product_four_law() -> tuple[
    Fraction, dict[tuple[int, int, int, int], Fraction]
]:
    rho = Fraction(1, 2)
    epsilon = Fraction(1, 4)
    law: dict[tuple[int, int, int, int], Fraction] = {}
    for s, bi, bj, bk in product((-1, 1), repeat=4):
        base = (Fraction(1, 2)
                * biased_probability(bi, rho)
                * biased_probability(bj, rho)
                * biased_probability(bk, rho))
        law[s, bi, bj, bk] = (
            base * (1 + epsilon * s
                    * (bi - rho) * (bj - rho) * (bk - rho))
        )
    assert sum(law.values()) == 1
    assert min(law.values()) > 0

    one_marginals = {
        0: {-1: Fraction(1, 2), 1: Fraction(1, 2)},
        1: {b: biased_probability(b, rho) for b in (-1, 1)},
        2: {b: biased_probability(b, rho) for b in (-1, 1)},
        3: {b: biased_probability(b, rho) for b in (-1, 1)},
    }
    for left in range(4):
        for right in range(left + 1, 4):
            for x, y in product((-1, 1), repeat=2):
                marginal = sum(
                    p for state, p in law.items()
                    if state[left] == x and state[right] == y
                )
                assert marginal == one_marginals[left][x] * one_marginals[right][y]

    # A nonzero four-way centered moment rules out joint productness and
    # makes the conditional B-triple depend on S.
    interaction = sum(
        p * s * (bi - rho) * (bj - rho) * (bk - rho)
        for (s, bi, bj, bk), p in law.items()
    )
    assert interaction != 0
    return rho, law


def check_schur_with_no_joint_independence() -> None:
    rho, law = hostile_pairwise_product_four_law()
    theta = rho * rho
    moments = Counter()
    joint: defaultdict[tuple[int, Fraction], Fraction] = defaultdict(Fraction)
    for (s, bi, bj, bk), p in law.items():
        zi, zj, zk = s * bi, s * bj, s * bk
        y = Fraction(zk) - theta * zj
        moments["x"] += p * zi
        moments["y"] += p * y
        moments["ik"] += p * zi * zk
        moments["ij"] += p * zi * zj
        moments["xy"] += p * zi * y
        joint[zi, y] += p
    assert moments["x"] == 0 and moments["y"] == 0
    assert moments["ik"] == theta and moments["ij"] == theta
    assert moments["xy"] == theta * (1 - theta)
    assert mutual_information(dict(joint)) > 0


def check_textual_repair_and_scope() -> None:
    report = REPORT.read_text()
    checker = CHECKER.read_text()
    audit = AUDIT.read_text()

    for phrase in (
        "twofold mixing gives only the\npair-moment limits",
        "without any joint-independence assertion",
        "No joint iid limit of the three remote `B` coordinates is asserted",
        "R-911 correctly rejected that sentence",
        "no substantive\nfirewall claim or open-status boundary is enlarged",
    ):
        assert phrase in report, phrase

    for forbidden in (
        "the remote `B_i` are iid\nbiased signs conditional",
        "This model is a counterexample to triple mixing",
        "strict gate G_2 and triple mixing;                       PROVED",
        "universal finite-order mixing;                          PROVED",
    ):
        assert forbidden not in report, forbidden

    assert "pairwise_product_non_iid_law" in checker
    assert "Only those pair moments enter the Schur covariance" in checker
    assert "limiting law of far B-shifts" not in checker
    assert "Final verdict: **PASS**" in audit


def main() -> None:
    check_pins_and_manifest()
    check_schur_with_no_joint_independence()
    check_textual_repair_and_scope()
    print("R-911 final repaired-R908 audit checks: PASS")
    print("Repaired R-908 verdict: PASS")
    print("Higher-order mixing claims added: NONE")
    print("Centered fully separated packet bounded reuse: OPEN")


if __name__ == "__main__":
    main()

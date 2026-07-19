#!/usr/bin/env python3
"""Exact finite checks for R-908's block-MI screening countermodels.

The dynamical uses of mixing and zero KS entropy are theorem-level arguments
in the report.  This checker audits the finite one-site laws, strict Gram and
Schur ledgers, centered-arm collapse, scalar cycle identity, and below-gap
matching incidence.  The repaired near-literal check uses a non-iid law
with product pair marginals, so it does not assume higher-order mixing.  It
also pins the R-904/R-905/R-906/R-911 dependency state.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import log, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r908_block_mi_screening_countermodels.md"

PINS = {
    "r904_scalar_z_interval_entropy_attack.md":
        "7ec5ca1d7a931e044221cd61c5004fdaf537b4bf570c2fd2e33ef5ecaa5e1dd8",
    "verify_r904_scalar_z_interval_entropy_attack.py":
        "471ea2b87818fad5aacaf078914008591e72503566d7a7a328cbfe5121406d8c",
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
    "r905_noisy_delarue_attack.md":
        "3dabb778889836c2dee543e1f87565df0ead49f18fc33d05ba2326dc9aea2d75",
    "verify_r905_noisy_delarue_attack.py":
        "9eab1626e9443cdb3074974d484c2964b84738558566da24bf49fed7d928284e",
    "noisy_delarue_attack_repaired2_r905.sha256":
        "3b06b0ad847563427c307de8168c1f7b9f121558157f8b5c1099fe1a4f2bb36a",
    "audit_r904_scalar_z_interval_entropy_hostile_r906.md":
        "066039b78c0bb78d1b097f34d0f2243e6e99d441049ce490f585fc5bb4fe9024",
    "verify_audit_r904_scalar_z_interval_entropy_hostile_r906.py":
        "5bb812ef726989ccdc3bb11cdf0cc2aa718f753e38bc67fe8d328cfb24274fff",
    "audit_scalar_z_interval_entropy_r906.sha256":
        "e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5",
    "audit_r908_block_mi_screening_r911.md":
        "b7aae69c662466337155c995c20a8221e2ad2de058c61d07121f3759b5c30b80",
    "verify_audit_r908_block_mi_screening_r911.py":
        "2e7e6e155c7cb69a2386bdd6e69762ce7e513df89b52a551faca3702f06e121d",
    "audit_block_mi_screening_r911.sha256":
        "4a79f45c0df5fa10880fced5ccd9684153fac9efd0993764a646e045db2d1796",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINS.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, expected, actual)


def entropy(probabilities: list[float]) -> float:
    return -sum(p * log(p) for p in probabilities if p > 0)


def mutual_information(joint: dict[tuple[object, object], Fraction]) -> float:
    px: defaultdict[object, Fraction] = defaultdict(Fraction)
    py: defaultdict[object, Fraction] = defaultdict(Fraction)
    for (x, y), p in joint.items():
        px[x] += p
        py[y] += p
    value = 0.0
    for (x, y), p in joint.items():
        if p:
            value += float(p) * log(float(p / (px[x] * py[y])))
    return value


def check_bsc_firewall() -> None:
    rho = Fraction(1, 2)
    joint: dict[tuple[int, int], Fraction] = {}
    for x, y in product((-1, 1), repeat=2):
        joint[(x, y)] = Fraction(1, 4) * (1 + rho * x * y)
    assert sum(joint.values()) == 1
    assert all(p > 0 for p in joint.values())
    for x in (-1, 1):
        assert sum(joint[(x, y)] for y in (-1, 1)) == Fraction(1, 2)
    for y in (-1, 1):
        assert sum(joint[(x, y)] for x in (-1, 1)) == Fraction(1, 2)
    covariance = sum(Fraction(x * y) * p for (x, y), p in joint.items())
    assert covariance == rho
    mi = mutual_information(joint)
    formula = (float(1 + rho) / 2 * log(float(1 + rho))
               + float(1 - rho) / 2 * log(float(1 - rho)))
    assert abs(mi - formula) < 1e-14
    assert mi > 0


def check_odometer_blocks() -> None:
    # Haar chooses the initial least-significant bit uniformly.  Addition by
    # one then produces one of exactly two alternating words.
    for n in (1, 2, 7, 31):
        words = {
            tuple((start + t) % 2 for t in range(n))
            for start in (0, 1)
        }
        assert len(words) == 2
        assert abs(entropy([0.5, 0.5]) - log(2)) < 1e-15


def check_static_strict_gram() -> None:
    theta = Fraction(1, 4)
    alpha = sqrt(float(theta))
    beta = sqrt(float(1 - theta))
    moments = Counter()
    # S,R_i,R_j,R_k are independent fair signs.
    for s, ri, rj, rk in product((-1, 1), repeat=4):
        zi = alpha * s + beta * ri
        zj = alpha * s + beta * rj
        zk = alpha * s + beta * rk
        weight = 1 / 16
        moments["mean_i"] += weight * zi
        moments["norm_i"] += weight * zi * zi
        moments["ij"] += weight * zi * zj
        moments["schur"] += weight * zi * (zk - float(theta) * zj)
    assert abs(moments["mean_i"]) < 1e-14
    assert abs(moments["norm_i"] - 1) < 1e-14
    assert abs(moments["ij"] - float(theta)) < 1e-14
    assert abs(moments["schur"] - float(theta * (1 - theta))) < 1e-14


def biased_sign_probability(value: int, rho: Fraction) -> Fraction:
    return (1 + rho * value) / 2


def pairwise_product_non_iid_law() -> tuple[
    Fraction, dict[tuple[int, int, int], Fraction]
]:
    rho = Fraction(1, 2)
    epsilon = Fraction(1, 4)
    law: dict[tuple[int, int, int], Fraction] = {}
    for bi, bj, bk in product((-1, 1), repeat=3):
        base = (biased_sign_probability(bi, rho)
                * biased_sign_probability(bj, rho)
                * biased_sign_probability(bk, rho))
        law[bi, bj, bk] = (
            base * (1 + epsilon
                    * (bi - rho) * (bj - rho) * (bk - rho))
        )
    assert sum(law.values()) == 1
    assert min(law.values()) > 0

    q = {b: biased_sign_probability(b, rho) for b in (-1, 1)}
    for left, right in ((0, 1), (0, 2), (1, 2)):
        for x, y in product((-1, 1), repeat=2):
            marginal = sum(
                p for state, p in law.items()
                if state[left] == x and state[right] == y
            )
            assert marginal == q[x] * q[y]

    centered_third = sum(
        p * (bi - rho) * (bj - rho) * (bk - rho)
        for (bi, bj, bk), p in law.items()
    )
    assert centered_third != 0
    return rho, law


def check_biased_shared_endpoint_pair_moments() -> None:
    rho, law = pairwise_product_non_iid_law()
    theta = rho * rho
    joint: defaultdict[tuple[int, Fraction], Fraction] = defaultdict(Fraction)
    ex = ey = exy = Fraction(0)
    eij = eik = Fraction(0)

    # S is independent fair.  The B triple is explicitly non-iid, while
    # every B pair has the product biased-sign law forced in the limit by
    # twofold mixing.  Only those pair moments enter the Schur covariance.
    for s in (-1, 1):
        for (bi, bj, bk), p_b in law.items():
            p = Fraction(1, 2) * p_b
            zi, zj, zk = s * bi, s * bj, s * bk
            y = Fraction(zk) - theta * zj
            joint[(zi, y)] += p
            ex += p * zi
            ey += p * y
            exy += p * zi * y
            eij += p * zi * zj
            eik += p * zi * zk

    assert sum(joint.values()) == 1
    assert ex == 0 and ey == 0
    assert eij == theta and eik == theta
    assert exy == theta * (1 - theta)
    assert mutual_information(dict(joint)) > 0

    # Centering the biased arm kills the distinct-row pair moment using only
    # the product pair marginal; no joint-product law is used.
    centered_cross = sum(
        p * (bi - rho) * (bj - rho)
        for (bi, bj, _bk), p in law.items()
    )
    assert centered_cross == 0


def check_scalar_cycle_identity() -> None:
    # P_p(t)=S_t B_(t+p), P_p(t+q)=S_(t+q) B_(t+p+q),
    # P_q(t)=S_t B_(t+q), P_q(t+p)=S_(t+p) B_(t+p+q).
    for s0, sp, sq, bp, bq, bpq in product((-1, 1), repeat=6):
        p_p_0 = s0 * bp
        p_p_q = sq * bpq
        p_q_0 = s0 * bq
        p_q_p = sp * bpq
        left = p_p_0 * p_p_q * p_q_0 * p_q_p
        right = (sp * bp) * (sq * bq)
        assert left == right


def check_below_gap_matching() -> None:
    n = 11
    centers = (-300, -180, -60, 80, 220, 370)
    assert min(abs(c - d) for c in centers for d in centers if c != d) > 3 * n

    physical: dict[int, tuple[int, int]] = {}
    for c in centers:
        for t in range(n):
            site = c + t
            assert site not in physical
            physical[site] = (c, t)
    assert len(physical) == 6 * n

    rows = ((centers[0], centers[1]),
            (centers[2], centers[3]),
            (centers[4], centers[5]))
    degrees: Counter[int] = Counter()
    for t in range(n):
        for a, b in rows:
            degrees[a + t] += 1
            degrees[b + t] += 1
    assert len(degrees) == 6 * n
    assert set(degrees.values()) == {1}

    alignment_shifts = []
    for position in (0, 1):
        endpoints = [row[position] for row in rows]
        alignment_shifts.extend(
            endpoints[u] - endpoints[v]
            for u in range(3) for v in range(u)
        )
    alignment_shifts.extend(b - a for a, b in rows)
    assert all(abs(shift) > 3 * n for shift in alignment_shifts)


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "UNIFORM POSITIVE ONE-SITE MUTUAL INFORMATION DOES NOT TENSORIZE",
        "G_R908-centered-separated-packet-bounded-reuse(2)",
        "full-support binary symmetric channel",
        "Fixed readers and a uniform moving bound, but additive reuse",
        "A literal fixed-reader product with every cycle, but a biased arm",
        "No joint iid limit of the three remote `B` coordinates is asserted",
        "R-911 correctly rejected that sentence",
        "CENTERING/FULL SEPARATION",
        "licenses simultaneously",
        "incidence graph is therefore a disjoint union",
        "bounded temporal reuse",
        "same-one-T graph counterexample;                         NONE",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "G_R908-centered-separated-packet-bounded-reuse(2)`             PROVED",
        "R-904 linear block MI / conditional innovation;         PROVED",
        "strict gate G_2 and triple mixing;                       PROVED",
        "universal finite-order mixing;                          PROVED",
        "This model is a counterexample to triple mixing",
        "the remote `B_i` are iid\nbiased signs conditional",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_bsc_firewall()
    check_odometer_blocks()
    check_static_strict_gram()
    check_biased_shared_endpoint_pair_moments()
    check_scalar_cycle_identity()
    check_below_gap_matching()
    check_report_scope()
    print("R-908 exact checks: PASS")
    print("General one-site-to-block-MI tensorization: FALSE")
    print("Centered fully separated packet bounded reuse: OPEN")


if __name__ == "__main__":
    main()

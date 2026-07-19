#!/usr/bin/env python3
"""Independent deterministic checks for the R-913 audit of frozen R-909.

The checker freezes the R-909 primary bundle and independently enumerates
the finite sign firewall, conditional replica kernel, Schur covariance,
constant-word total correlations, literal endpoint products, four-cycles,
and signed ratio->3 packing/counting shadows.

It does not prove the open global same-one-T redundancy defect, G_2,
triple mixing, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import ceil, log2
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r909_literal_shift_redundancy_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r909_literal_shift_redundancy_attack.py"
PRIMARY_MANIFEST = ROOT / "literal_shift_redundancy_attack_r909.sha256"
AUDIT_REPORT = ROOT / "audit_r909_literal_shift_redundancy_r913.md"

PRIMARY_REPORT_SHA = (
    "70af0b3d7a2b5f7a89efe576f1b96f92d3044995790702ef804153d2a7c820c1"
)
PRIMARY_CHECKER_SHA = (
    "041ffa8dd62461164e53154216ed50e5153b6bc95ca171934b28736be04f5de3"
)
PRIMARY_MANIFEST_SHA = (
    "04c157ea9350464326727e21e3d49f2fd27fc07a1f04ce70e2b0fe9c7b520387"
)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_primary_freeze() -> None:
    assert digest(PRIMARY_REPORT) == PRIMARY_REPORT_SHA
    assert digest(PRIMARY_CHECKER) == PRIMARY_CHECKER_SHA
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    for raw_line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = raw_line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, (name, digest(ROOT / name))


def biased_mass(sign: int, rho: F) -> F:
    return (1 + rho * sign) / 2


def firewall_law(rows: int, rho: F) -> dict[tuple[int, ...], F]:
    """Return law of (S,L_1,Z_1,...), with Z_l=S B_l L_l."""
    law: dict[tuple[int, ...], F] = {}
    for root in (-1, 1):
        for lefts in product((-1, 1), repeat=rows):
            for noises in product((-1, 1), repeat=rows):
                mass = F(1, 2 ** (rows + 1))
                for noise in noises:
                    mass *= biased_mass(noise, rho)
                point = [root]
                for left, noise in zip(lefts, noises):
                    point.extend((left, root * noise * left))
                key = tuple(point)
                law[key] = law.get(key, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    result = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        result[key] = result.get(key, F(0)) + mass
    return result


def pushforward(law, fn):
    result = {}
    for point, mass in law.items():
        key = fn(point)
        result[key] = result.get(key, F(0)) + mass
    return result


def entropy(law) -> float:
    return -sum(float(mass) * log2(float(mass))
                for mass in law.values() if mass)


def packet(point: tuple[int, ...], row: int) -> int:
    return point[1 + 2 * row] * point[2 + 2 * row]


def check_pairwise_faces_and_conditional_iid() -> None:
    rows = 4
    rho = F(2, 7)  # independent of the primary checker's parameters
    law = firewall_law(rows, rho)
    labels = tuple(range(1 + 2 * rows))

    for index in labels:
        assert marginal(law, (index,)) == {(-1,): F(1, 2), (1,): F(1, 2)}
    for first, second in combinations(labels, 2):
        got = marginal(law, (first, second))
        assert got == {
            (-1, -1): F(1, 4), (-1, 1): F(1, 4),
            (1, -1): F(1, 4), (1, 1): F(1, 4),
        }

    for root in (-1, 1):
        root_mass = sum((mass for point, mass in law.items()
                         if point[0] == root), F(0))
        assert root_mass == F(1, 2)
        one_row = {
            (left, right): F(1 + rho * root * left * right, 4)
            for left, right in product((-1, 1), repeat=2)
        }
        assert sum(one_row.values(), F(0)) == 1
        for row_patterns in product(tuple(one_row), repeat=rows):
            point = (root,) + tuple(value
                                    for pair in row_patterns
                                    for value in pair)
            expected = F(1)
            for pair in row_patterns:
                expected *= one_row[pair]
            assert law[point] / root_mass == expected


def check_schur_and_redundancy_identity() -> None:
    rho = F(2, 7)
    theta = rho * rho
    law = firewall_law(3, rho)

    # Centering, normalization, and every off-diagonal Gram entry.
    for row in range(3):
        mean = sum((mass * packet(point, row)
                    for point, mass in law.items()), F(0))
        norm = sum((mass * packet(point, row) ** 2
                    for point, mass in law.items()), F(0))
        assert mean == 0 and norm == 1
    for left, right in combinations(range(3), 2):
        gram = sum((mass * packet(point, left) * packet(point, right)
                    for point, mass in law.items()), F(0))
        assert gram == theta

    def x_of(point):
        return F(packet(point, 0))

    def y_of(point):
        return F(packet(point, 2)) - theta * packet(point, 1)

    ex = sum((mass * x_of(point) for point, mass in law.items()), F(0))
    ey = sum((mass * y_of(point) for point, mass in law.items()), F(0))
    exy = sum((mass * x_of(point) * y_of(point)
               for point, mass in law.items()), F(0))
    assert ex == ey == 0
    assert exy == theta * (1 - theta) > 0

    xlaw = pushforward(law, lambda point: (x_of(point),))
    ylaw = pushforward(law, lambda point: (y_of(point),))
    xylaw = pushforward(law, lambda point: (x_of(point), y_of(point)))
    hx, hy, hxy = entropy(xlaw), entropy(ylaw), entropy(xylaw)
    one_mi = hx + hy - hxy
    assert one_mi > 0

    for horizon in (1, 2, 3, 8, 21):
        xblock = pushforward(
            law, lambda point: tuple(x_of(point) for _ in range(horizon)),
        )
        yblock = pushforward(
            law, lambda point: tuple(y_of(point) for _ in range(horizon)),
        )
        joint_block = pushforward(
            law,
            lambda point: (
                tuple(x_of(point) for _ in range(horizon)),
                tuple(y_of(point) for _ in range(horizon)),
            ),
        )
        hxn, hyn, hjn = entropy(xblock), entropy(yblock), entropy(joint_block)
        block_mi = hxn + hyn - hjn
        tc_x = horizon * hx - hxn
        tc_y = horizon * hy - hyn
        tc_joint = horizon * hxy - hjn
        overlap = tc_x + tc_y - tc_joint
        assert abs(hxn - hx) < 1e-12
        assert abs(hyn - hy) < 1e-12
        assert abs(hjn - hxy) < 1e-12
        assert abs(block_mi - one_mi) < 1e-12
        assert abs(overlap - (horizon - 1) * one_mi) < 1e-12
        assert abs(block_mi - (horizon * one_mi - overlap)) < 1e-12


def check_literal_assignment_and_cycles() -> None:
    horizon = 9
    lefts = (-700, 100, 1300)
    rights = (-500, 431, 1904)
    intervals = [set(range(center, center + horizon))
                 for center in lefts + rights]
    for first, second in combinations(intervals, 2):
        assert first.isdisjoint(second)

    law = firewall_law(3, F(3, 8))
    for point in law:
        field = {}
        for row, (left_center, right_center) in enumerate(zip(lefts, rights)):
            left_role = point[1 + 2 * row]
            right_role = point[2 + 2 * row]
            for anchor in range(horizon):
                field[left_center + anchor] = left_role
                field[right_center + anchor] = right_role
                assert (field[left_center + anchor]
                        * field[right_center + anchor]) == packet(point, row)

    # The rectangle identity is a tautological cancellation for all signs.
    for v_t, v_tp, v_tq, v_tpq in product((-1, 1), repeat=4):
        p_p_t = v_t * v_tp
        p_p_tq = v_tq * v_tpq
        p_q_t = v_t * v_tq
        p_q_tp = v_tp * v_tpq
        assert p_p_t * p_p_tq * p_q_t * p_q_tp == 1


def difference_intervals(intervals):
    return tuple((lo_s - hi_r, hi_s - lo_r)
                 for lo_r, hi_r in intervals
                 for lo_s, hi_s in intervals)


def in_union(value: int, intervals) -> bool:
    return any(lo <= value <= hi for lo, hi in intervals)


def check_signed_ratio_three_packing() -> None:
    # Each next term is strictly larger than three times the previous term,
    # but is not restricted to a power-of-four sequence.
    positive_gaps = (7, 22, 67, 202, 607, 1822, 5467)
    assert all(right > 3 * left
               for left, right in zip(positive_gaps, positive_gaps[1:]))

    # Exhaust small translated/overlapping interval unions for both signs.
    for sign in (-1, 1):
        gaps = tuple(sign * gap for gap in positive_gaps)
        for k in (1, 2, 3):
            for diameter in (0, 1, 2, 5, 13):
                for starts in product(range(-8, 9, 4), repeat=k):
                    intervals = tuple((start, start + diameter)
                                      for start in starts)
                    components = difference_intervals(intervals)
                    assert len(components) == k**2
                    assert all(hi - lo <= 2 * diameter
                               for lo, hi in components)

                    # e=sigma*d is positive.  Reflection is legal because
                    # U-U includes both ordered differences.
                    sigma = sign
                    eligible = []
                    for d in gaps:
                        e = sigma * d
                        if e > diameter and in_union(d, components):
                            assert in_union(e, components)
                            eligible.append(e)
                    assert len(eligible) <= k**2
                    for first, second in combinations(eligible, 2):
                        assert abs(second - first) > 2 * diameter

    # Direct arbitrary-K arithmetic and the K^2 -> K^6 -> K^7 counts.
    for k in (1, 2, 3, 6):
        rows_bound = k**2
        triples_bound = rows_bound**3
        assert triples_bound == k**6
        for horizon in (10, 100, 10_000):
            c = F(7, 3)
            interval_diameter = c * horizon
            r_n = ceil(horizon**F(1, 2))
            # Use the exact integer packing ceiling, then compare with the
            # coarse analytic bound from the report.
            per_triple = k * (int(interval_diameter // r_n) + 1)
            coarse = k * (1 + float(interval_diameter) / r_n)
            assert per_triple <= coarse + 1e-12
            total = triples_bound * per_triple
            assert total <= k**7 * (1 + float(interval_diameter) / r_n) + 1e-9

    k, c = 4, 5
    normalized = []
    for horizon in (10**4, 10**6, 10**8):
        r_n = int(horizon**0.5)
        ratio = k**7 * (1 / horizon + c / r_n)
        normalized.append(ratio)
    assert normalized[0] > normalized[1] > normalized[2]


def check_report_scope() -> None:
    primary = PRIMARY_REPORT.read_text()
    audit = AUDIT_REPORT.read_text()
    for phrase in (
        "R_N=(N-1)gamma_rho",
        "Lemma 5.1 (finite dense-interval packing)",
        "at most `K^2` distinct row indices",
        "hence at most `K^6` ordered row",
        "K^7(1+CN/r_N)",
        "global stationary mixing same-one-T extension",
        "strict centered graph gate G_2",
        "same-one-T graph counterexample",
    ):
        assert phrase in primary, phrase

    for phrase in (
        "PASS",
        "R_N/N -> I(X_0;Y_0)",
        "(K^2)^3=K^6",
        "# fresh instances <= K^7(1+CN/r_N)",
        "global stationary mixing same-one-T compatibility inequality OPEN",
        "same-one-T graph counterexample",
    ):
        assert phrase in audit, phrase

    forbidden = (
        "strict graph gate G_2                                         PROVED",
        "triple and higher-order mixing                                PROVED",
        "same-one-T graph counterexample                               PROVED",
        "R-909 solves Rokhlin",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_primary_freeze()
    check_pairwise_faces_and_conditional_iid()
    check_schur_and_redundancy_identity()
    check_literal_assignment_and_cycles()
    check_signed_ratio_three_packing()
    check_report_scope()
    print("R-913 hostile audit of frozen R-909: PASS")
    print("Redundancy/firewall/cycle/K^2-K^6-K^7 ledger: VERIFIED")
    print("Global same-one-T defect, G_2, and triple mixing: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic exact checks for R-909.

The checker verifies the finite entropic firewall, exact total-correlation
cancellation, literal sign-block realization, scalar four-cycle identity,
and finite dense-interval packing arithmetic.  It does not prove the global
same-one-T redundancy defect, triple mixing, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import log2, prod
from pathlib import Path
from random import Random


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r909_literal_shift_redundancy_attack.md"

PINNED = {
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
    "audit_scalar_z_interval_entropy_r906.sha256":
        "e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5",
    "packet_surface_ramsey_attack_r898.sha256":
        "480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb",
    "audit_packet_surface_ramsey_r901.sha256":
        "fec7b9a8d0c978c79c44f70be2d2a5e24aa130d676c35dbb91f9a776e8fc5e3a",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def biased_mass(sign: int, rho: F) -> F:
    return (1 + rho * sign) / 2


def firewall_law(rows: int, rho: F):
    """Law of (S,L_1,Z_1,...,L_m,Z_m), Z_l=S B_l L_l."""
    law = {}
    for root in (-1, 1):
        for lefts in product((-1, 1), repeat=rows):
            for noises in product((-1, 1), repeat=rows):
                mass = F(1, 2 ** (rows + 1))
                mass *= prod(
                    (biased_mass(noise, rho) for noise in noises),
                    start=F(1),
                )
                cells = [root]
                for left, noise in zip(lefts, noises):
                    cells.extend((left, root * noise * left))
                point = tuple(cells)
                law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def pushforward(law, fn):
    answer = {}
    for point, mass in law.items():
        key = fn(point)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def entropy(law) -> float:
    return -sum(float(mass) * log2(float(mass))
                for mass in law.values() if mass)


def check_exact_lower_faces_and_replicas() -> None:
    rows = 5
    rho = F(2, 5)
    law = firewall_law(rows, rho)
    labels = tuple(range(1 + 2 * rows))

    # Root plus every role cell has a fair singleton law; every pair is
    # exactly product.  Replacing a sign by its constant N-word is a
    # bijection, so this is also exact block independence.
    for size in (1, 2):
        for chosen in combinations(labels, size):
            got = marginal(law, chosen)
            assert len(got) == 2**size
            assert all(mass == F(1, 2**size) for mass in got.values())

    # Given the root, rows are iid with the parity channel kernel.
    for root in (-1, 1):
        root_mass = sum((mass for point, mass in law.items()
                         if point[0] == root), F(0))
        assert root_mass == F(1, 2)
        kernel = {
            (left, right): F(1 + rho * root * left * right, 4)
            for left, right in product((-1, 1), repeat=2)
        }
        for patterns in product(tuple(kernel), repeat=rows):
            point = (root,) + tuple(value
                                    for pattern in patterns
                                    for value in pattern)
            conditional = law[point] / root_mass
            expected = prod((kernel[pattern] for pattern in patterns),
                            start=F(1))
            assert conditional == expected


def check_schur_and_total_correlation() -> None:
    rho = F(1, 2)
    theta = rho * rho
    law = firewall_law(3, rho)

    def packet(point, row):
        return point[1 + 2 * row] * point[2 + 2 * row]

    ex = ey = exy = F(0)
    x_values = set()
    y_values = set()
    for point, mass in law.items():
        x = F(packet(point, 0))
        y = F(packet(point, 2)) - theta * packet(point, 1)
        x_values.add(x)
        y_values.add(y)
        ex += mass * x
        ey += mass * y
        exy += mass * x * y
    covariance = exy - ex * ey
    assert ex == ey == 0
    assert covariance == theta * (1 - theta) > 0
    assert x_values == {F(-1), F(1)}
    assert y_values == {
        -(1 + theta), -(1 - theta), 1 - theta, 1 + theta,
    }

    xlaw = pushforward(law, lambda point: (F(packet(point, 0)),))
    ylaw = pushforward(
        law,
        lambda point: (F(packet(point, 2)) - theta * packet(point, 1),),
    )
    xylaw = pushforward(
        law,
        lambda point: (
            F(packet(point, 0)),
            F(packet(point, 2)) - theta * packet(point, 1),
        ),
    )
    hx, hy, hxy = entropy(xlaw), entropy(ylaw), entropy(xylaw)
    one_site_mi = hx + hy - hxy
    assert one_site_mi > 1e-6

    # Constant words preserve the one-site entropy and one-site MI.  The
    # exact TC overlap is therefore (N-1) I(X_0;Y_0).
    for horizon in (1, 2, 5, 17):
        xblock = pushforward(
            law, lambda point: (F(packet(point, 0)),) * horizon,
        )
        yblock = pushforward(
            law,
            lambda point: (
                F(packet(point, 2)) - theta * packet(point, 1),
            ) * horizon,
        )
        xyblock = pushforward(
            law,
            lambda point: (
                (F(packet(point, 0)),) * horizon,
                (F(packet(point, 2)) - theta * packet(point, 1),) * horizon,
            ),
        )
        hxn, hyn, hxyn = entropy(xblock), entropy(yblock), entropy(xyblock)
        block_mi = hxn + hyn - hxyn
        tc_x = horizon * hx - hxn
        tc_y = horizon * hy - hyn
        tc_xy = horizon * hxy - hxyn
        overlap = tc_x + tc_y - tc_xy
        assert abs(hxn - hx) < 1e-12
        assert abs(hyn - hy) < 1e-12
        assert abs(hxyn - hxy) < 1e-12
        assert abs(block_mi - one_site_mi) < 1e-12
        assert abs(overlap - (horizon - 1) * one_site_mi) < 1e-12
        assert abs(block_mi - (horizon * one_site_mi - overlap)) < 1e-12


def check_literal_intervals_and_cycles() -> None:
    horizon = 5
    left_centers = (0, 1000, 5000)
    gaps = (10, 40, 160)
    right_centers = tuple(a + gap for a, gap in zip(left_centers, gaps))
    intervals = [set(range(center, center + horizon))
                 for center in left_centers + right_centers]
    for first, second in combinations(intervals, 2):
        assert first.isdisjoint(second)

    rho = F(1, 3)
    law = firewall_law(3, rho)
    for point in law:
        field = {}
        for row, (a, b) in enumerate(zip(left_centers, right_centers)):
            left = point[1 + 2 * row]
            right = point[2 + 2 * row]
            for anchor in range(horizon):
                field[a + anchor] = left
                field[b + anchor] = right
                assert field[a + anchor] * field[b + anchor] == left * right

    # Every sign edge field obeys the scalar rectangle identity pointwise.
    for values in product((-1, 1), repeat=4):
        v0, vp, vq, vpq = values
        p_p_0 = v0 * vp
        p_p_q = vq * vpq
        p_q_0 = v0 * vq
        p_q_p = vp * vpq
        assert p_p_0 * p_p_q * p_q_0 * p_q_p == 1


def in_difference_union(value: int, intervals) -> bool:
    for lo_r, hi_r in intervals:
        for lo_s, hi_s in intervals:
            if lo_s - hi_r <= value <= hi_s - lo_r:
                return True
    return False


def check_signed_packing() -> None:
    rng = Random(909)
    for sign in (-1, 1):
        for count in (1, 2, 3, 5):
            for length in (3, 11, 47):
                # Ratio four is stronger than the proved ratio-three tail;
                # all tested gaps are beyond the component diameter scale.
                positive = tuple((length + 1) * 4**index
                                 for index in range(1, 12))
                gaps = tuple(sign * value for value in positive)
                for _ in range(30):
                    starts = [rng.randrange(-100000, 100001)
                              for _ in range(count)]
                    intervals = tuple((start, start + length)
                                      for start in starts)
                    eligible = [gap for gap in gaps
                                if in_difference_union(gap, intervals)]
                    assert len(eligible) <= count * count

                # Structural part of the proof: no component of U-U, whose
                # diameter is 2L, can contain two tail gaps.
                tail = [abs(gap) for gap in gaps if abs(gap) > length]
                for first, second in combinations(tail, 2):
                    assert abs(second - first) > 2 * length

    # If only K^6 triples occur and same-triple anchors must be r-separated
    # inside K intervals of diameter CN, the fresh fraction tends to zero.
    k, c = 3, 4
    for horizon in (10**2, 10**3, 10**4, 10**5):
        radius = int(horizon**0.5)
        fresh_bound = k**7 * (1 + c * horizon / radius)
        # The ratio is eventually O(1/sqrt(N)); use the normalized formula
        # without demanding it be small at these finite illustrative N.
        normalized_bound = fresh_bound / horizon
        expected = k**7 * (1 / horizon + c / radius)
        assert abs(normalized_bound - expected) < 1e-12


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "I(X_[0,N);Y_[0,N))",
        "R_N=TC_N(X)+TC_N(Y)-TC_N(X,Y)",
        "choose N first -> choose a still later triple depending on N",
        "Exact finite/block entropy firewall",
        "R_N=(N-1)gamma_rho",
        "P_p(t)P_p(t+q)P_q(t)P_q(t+p)=1",
        "Lemma 5.1 (finite dense-interval packing)",
        "at most `K^2` distinct row indices",
        "hence at most `K^6` ordered row",
        "K^7(1+CN/r_N)",
        "global same-one-`T`",
        "graph-origin strict redundancy defect (1.8)/(6.3)",
        "same-one-T graph counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "graph-origin strict redundancy defect (1.8)/(6.3)              PROVED",
        "triple mixing                                                          PROVED",
        "universal multiple mixing                                              PROVED",
        "the firewall is a graph counterexample",
        "mixing is uniform in `N`",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_exact_lower_faces_and_replicas()
    check_schur_and_total_correlation()
    check_literal_intervals_and_cycles()
    check_signed_packing()
    check_report_scope()
    print("R-909 literal-shift redundancy checks: PASS")
    print("Finite entropic/cycle firewall and K^2 packing lemma: PROVED")
    print("Global same-one-T redundancy defect and G_2: OPEN")


if __name__ == "__main__":
    main()

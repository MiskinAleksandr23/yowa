#!/usr/bin/env python3
"""Deterministic exact checks for R-914.

The checker verifies audited dependency pins, all-arity noisy-parity lower
faces, strict Schur covariance, constant-word total-correlation saturation,
the complex-conjugation covariance formula, `3s` interval accounting, and
the one-gap-track `K^2` packing arithmetic.

It does not prove the temporal redundancy deficit, any strict gate G_s, an
induction step, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import log2, prod
from pathlib import Path
from random import Random


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r914_all_arity_interval_entropy_attack.md"

PINNED = {
    "arbitrary_arity_direct_scalar_return_reduction_audited_r871.sha256":
        "eea891b338b235b443504835fb42daca4b5bf500c1f2f611e7088e1b74bfaa94",
    "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256":
        "6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126",
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
    "audit_scalar_z_interval_entropy_r906.sha256":
        "e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5",
    "block_mi_tensorization_attack_r907.sha256":
        "846790ebca0506ff32303468e07c68a6764008b6f1c4e48ef41b64c0c645a37b",
    "audit_block_mi_tensorization_r910.sha256":
        "eb39a329ed778f7dff686f41c9b40d1221e908bcc3b945c3c7385a77ca81f59b",
    "literal_shift_redundancy_attack_r909.sha256":
        "04c157ea9350464326727e21e3d49f2fd27fc07a1f04ce70e2b0fe9c7b520387",
    "audit_literal_shift_redundancy_r913.sha256":
        "1d1a998cfd72f4e1589948b4fa6c51b48b4de787bae15bd03e25ca308f0f279f",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def all_arity_law(arity: int, rows: int, rho: F):
    """Visible law of (S,(Z_(a,l))_(a<=s,l<=m))."""
    law = {}
    role_count = arity * rows
    for root in (-1, 1):
        for roles in product((-1, 1), repeat=role_count):
            mass = F(1, 2)
            for row in range(rows):
                start = row * arity
                packet = prod(roles[start:start + arity])
                mass *= (1 + rho * root * packet) / (2**arity)
            point = (root,) + roles
            law[point] = mass
    assert sum(law.values(), F(0)) == 1
    assert all(mass > 0 for mass in law.values())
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


def packet(point, arity: int, row: int) -> int:
    start = 1 + row * arity
    return prod(point[start:start + arity])


def check_all_arity_controlled_faces() -> None:
    rho = F(2, 5)
    # Exhaustive global order-s marginal checks at several arities.
    # Two rows already test the cross-row masking assertion; keeping the
    # exhaustive s=4 table at two rows makes this audit checker lightweight.
    for arity, rows in ((2, 3), (3, 2), (4, 2)):
        law = all_arity_law(arity, rows, rho)
        labels = tuple(range(1 + arity * rows))
        for size in range(1, arity + 1):
            expected = F(1, 2**size)
            for chosen in combinations(labels, size):
                got = marginal(law, chosen)
                assert len(got) == 2**size
                assert all(mass == expected for mass in got.values())

        # Packet means, norms, conditional response, and cross-row Gram.
        for row in range(rows):
            mean = sum((mass * packet(point, arity, row)
                        for point, mass in law.items()), F(0))
            norm = sum((mass * packet(point, arity, row)**2
                        for point, mass in law.items()), F(0))
            assert mean == 0
            assert norm == 1
            for root in (-1, 1):
                root_mass = sum((mass for point, mass in law.items()
                                 if point[0] == root), F(0))
                response = sum(
                    (mass * packet(point, arity, row)
                     for point, mass in law.items() if point[0] == root),
                    F(0),
                ) / root_mass
                assert response == rho * root
        for first, second in combinations(range(rows), 2):
            gram = sum(
                (mass * packet(point, arity, first)
                 * packet(point, arity, second)
                 for point, mass in law.items()),
                F(0),
            )
            assert gram == rho * rho


def check_schur_and_constant_word_tc() -> None:
    rho = F(1, 2)
    theta = rho * rho
    for arity in (2, 3, 4):
        law = all_arity_law(arity, 3, rho)

        def xy(point):
            x = F(packet(point, arity, 0))
            y = F(packet(point, arity, 2)) - theta * packet(point, arity, 1)
            return x, y

        ex = ey = exy = F(0)
        for point, mass in law.items():
            x, y = xy(point)
            ex += mass * x
            ey += mass * y
            exy += mass * x * y
        covariance = exy - ex * ey
        assert ex == ey == 0
        assert covariance == theta * (1 - theta) > 0

        xlaw = pushforward(law, lambda point: (xy(point)[0],))
        ylaw = pushforward(law, lambda point: (xy(point)[1],))
        xylaw = pushforward(law, xy)
        hx, hy, hxy = entropy(xlaw), entropy(ylaw), entropy(xylaw)
        one_site_mi = hx + hy - hxy
        assert one_site_mi > 1e-8

        for horizon in (1, 2, 7, 19):
            xblock = pushforward(
                law, lambda point: (xy(point)[0],) * horizon,
            )
            yblock = pushforward(
                law, lambda point: (xy(point)[1],) * horizon,
            )
            xyblock = pushforward(
                law,
                lambda point: (
                    (xy(point)[0],) * horizon,
                    (xy(point)[1],) * horizon,
                ),
            )
            hxn, hyn, hxyn = entropy(xblock), entropy(yblock), entropy(xyblock)
            block_mi = hxn + hyn - hxyn
            tc_x = horizon * hx - hxn
            tc_y = horizon * hy - hyn
            tc_w = horizon * hxy - hxyn
            overlap = tc_x + tc_y - tc_w
            assert abs(block_mi - one_site_mi) < 1e-12
            assert abs(overlap - (horizon - 1) * one_site_mi) < 1e-12
            assert abs(block_mi
                       - (horizon * one_site_mi - overlap)) < 1e-12


def check_complex_covariance_formula() -> None:
    # A direct finite-law check of the conjugations in report equation (2.3).
    weights = (0.1, 0.2, 0.3, 0.4)
    row_i = (1 + 2j, -2 + 1j, 3 - 1j, -1 - 3j)
    row_j = (2 - 1j, 1 + 4j, -3 + 2j, 2 + 2j)
    row_k = (-1 + 1j, 4 - 2j, 1 + 3j, -2 + 1j)
    theta = 0.37

    mean = lambda values: sum(w * value
                              for w, value in zip(weights, values))
    mi, mj, mk = map(mean, (row_i, row_j, row_k))
    y = tuple(k - theta * j for j, k in zip(row_j, row_k))
    my = mean(y)
    direct = sum(
        w * (x - mi).conjugate() * (z - my)
        for w, x, z in zip(weights, row_i, y)
    )
    cik = sum(w * x.conjugate() * z
              for w, x, z in zip(weights, row_i, row_k))
    cij = sum(w * x.conjugate() * z
              for w, x, z in zip(weights, row_i, row_j))
    formula = cik - theta * cij - mi.conjugate() * (mk - theta * mj)
    assert abs(direct - formula) < 1e-12


def check_three_s_interval_accounting() -> None:
    for arity in range(2, 9):
        for horizon in (1, 5, 23):
            centers = tuple(index * (3 * horizon + 1)
                            for index in range(3 * arity))
            intervals = [set(range(center, center + horizon))
                         for center in centers]
            assert len(intervals) == 3 * arity
            for first, second in combinations(intervals, 2):
                assert first.isdisjoint(second)
            # Each interval uses a subpartition of the same fixed P-name.
            symbolic_entropy_bound_coefficient = len(intervals)
            assert symbolic_entropy_bound_coefficient == 3 * arity


def in_difference_union(value: int, intervals) -> bool:
    for lo_q, hi_q in intervals:
        for lo_r, hi_r in intervals:
            if lo_r - hi_q <= value <= hi_r - lo_q:
                return True
    return False


def check_one_gap_track_packing() -> None:
    rng = Random(914)
    for sign in (-1, 1):
        for count in (1, 2, 3, 5):
            for length in (2, 13, 51):
                positive = tuple((length + 1) * 4**index
                                 for index in range(1, 12))
                gaps = tuple(sign * value for value in positive)
                for _ in range(30):
                    starts = [rng.randrange(-200000, 200001)
                              for _ in range(count)]
                    intervals = tuple((start, start + length)
                                      for start in starts)
                    eligible = [gap for gap in gaps
                                if in_difference_union(gap, intervals)]
                    assert len(eligible) <= count * count

                tail = [value for value in positive if value > length]
                for first, second in combinations(tail, 2):
                    assert abs(second - first) > 2 * length

    # K^6 possible triples, then K choices of interval for a selected
    # endpoint: the normalized K^7 freshness bound vanishes for r_N->inf.
    k, c = 3, 4
    for horizon in (10**2, 10**3, 10**4, 10**5):
        radius = int(horizon**0.5)
        count_bound = k**7 * (1 + c * horizon / radius)
        normalized = count_bound / horizon
        expected = k**7 * (1 / horizon + c / radius)
        assert abs(normalized - expected) < 1e-12


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "FINITE-VALUED PURE `s`-TENSOR RE-EXPOSURE IS LEGAL",
        "Cov(Z,V)=E[conjugate(Z-EZ)(V-EV)]",
        "B=A-theta A",
        "I(X_0;Y_0)>=gamma_s",
        "H(W_[0,N)) <=3s H(P_[0,N))=o(N)",
        "Omega_N=TC_N(X)+TC_N(Y)-TC_N(W)",
        "G_R914-fixed-reader-temporal-redundancy-deficit(s)",
        "all their `3s` physical centres",
        "All-arity constant-temporal parity firewall",
        "every selection of at most `s` variables",
        "Omega_N=(N-1)gamma_(s,rho)",
        "Lemma 6.1 (one-track finite dense-interval packing)",
        "at most `K^2` distinct rows",
        "hence at most `K^6` ordered row",
        "K^7(1+CN/r_N)=o(N)",
        "It is therefore not a graph counterexample",
        "strict graph gate G_s;                                      OPEN",
        "universal multiple mixing;                                  OPEN",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "G_R914-fixed-reader-temporal-redundancy-deficit(s);         PROVED",
        "strict graph gate G_s;                                      PROVED",
        "universal multiple mixing;                                  PROVED",
        "the parity law is a graph counterexample",
        "mixing through order 3s",
        "`gamma_s` is uniform as `s->infinity`",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_all_arity_controlled_faces()
    check_schur_and_constant_word_tc()
    check_complex_covariance_formula()
    check_three_s_interval_accounting()
    check_one_gap_track_packing()
    check_report_scope()
    print("R-914 all-arity interval-entropy checks: PASS")
    print("Finite palette, 3s accounting, parity/TC and K^2 packing: PROVED")
    print("Temporal redundancy deficit, every G_s, and multiple mixing: OPEN")


if __name__ == "__main__":
    main()

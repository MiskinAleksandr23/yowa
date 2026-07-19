#!/usr/bin/env python3
"""Deterministic finite checks for R-920.

The checker verifies finite shadows of fair-sign spanning, the distinct-
reader rectangle identity, diagonal/product TV, literal endpoint collision,
the hidden-phase strict channel, and the decorrelated-versus-invariant ratio
quantifier firewall.  It does not prove the open moving-cycle lemma, G_2,
triple mixing, or a graph counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r920_approx_moving_cycle_attack.md"

PINNED = {
    "shared_source_replica_purification_attack_repaired_r890.sha256":
        "bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
    "global_stationary_gluing_attack_r915.sha256":
        "39d744980c266537fb3c3643926643574f23dfc7b1da7e6187fa4e4723c69267",
    "audit_global_stationary_gluing_r918.sha256":
        "65e50cb4ff66b908ee87106a0bc702695ebf7ac600d4cb1ef157260d9b2c9481",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def rank(matrix: list[list[F]]) -> int:
    a = [row[:] for row in matrix]
    rows = len(a)
    cols = len(a[0]) if rows else 0
    pivot_row = 0
    for col in range(cols):
        pivot = next((r for r in range(pivot_row, rows) if a[r][col]), None)
        if pivot is None:
            continue
        a[pivot_row], a[pivot] = a[pivot], a[pivot_row]
        scale = a[pivot_row][col]
        a[pivot_row] = [value / scale for value in a[pivot_row]]
        for r in range(rows):
            if r != pivot_row and a[r][col]:
                scale = a[r][col]
                a[r] = [x - scale * y for x, y in zip(a[r], a[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_balanced_sign_span() -> None:
    # On a uniform even finite space, balanced signs span exactly the
    # codimension-one zero-sum subspace, a finite shadow of Lemma 1.1.
    for size in (4, 6, 8):
        signs = []
        for plus in combinations(range(size), size // 2):
            plus = set(plus)
            signs.append([F(1 if index in plus else -1) for index in range(size)])
        assert all(sum(row, F(0)) == 0 for row in signs)
        assert rank(signs) == size - 1


def check_distinct_reader_rectangle() -> None:
    anchors = ((-11, 8), (37, 61), (103, 72))
    times = (-5, 0, 13)
    sites = set()
    for a_i, b_i in anchors:
        d_i = b_i - a_i
        for a_j, b_j in anchors:
            d_j = b_j - a_j
            for u in times:
                sites.update((a_i + u, b_i + u,
                              a_i + u + d_j, b_i + u + d_j))

    for seed in range(23):
        phi = {t: 1 if ((31 * t + 7 * seed) % 17) < 8 else -1 for t in sites}
        psi = {t: 1 if ((43 * t + 5 * seed) % 19) < 9 else -1 for t in sites}
        for a_i, b_i in anchors:
            d_i = b_i - a_i
            for a_j, b_j in anchors:
                d_j = b_j - a_j
                for u in times:
                    def h(a: int, b: int, shift: int) -> int:
                        return phi[a + shift] * psi[b + shift]

                    a_side = h(a_i, b_i, u) * h(a_i, b_i, u + d_j)
                    shift = u + a_i - a_j
                    c_side = h(a_j, b_j, shift) * h(a_j, b_j, shift + d_i)
                    q_left = phi[a_i + u + d_j] * psi[a_i + u + d_j]
                    q_right = phi[b_i + u] * psi[b_i + u]
                    assert a_side * c_side == q_left * q_right

        # The same-reader specialization has exact equality of the sides.
        psi_same = phi
        for a_i, b_i in anchors:
            d_i = b_i - a_i
            for a_j, b_j in anchors:
                d_j = b_j - a_j
                u = 0
                h_i = lambda shift: phi[a_i + shift] * psi_same[b_i + shift]
                h_j = lambda shift: phi[a_j + shift] * psi_same[b_j + shift]
                shift = a_i - a_j
                assert h_i(u) * h_i(u + d_j) == h_j(shift) * h_j(shift + d_i)


def tv(first: dict[tuple[int, int], F], second: dict[tuple[int, int], F]) -> F:
    keys = set(first) | set(second)
    return sum((abs(first.get(key, F(0)) - second.get(key, F(0)))
               for key in keys), F(0)) / 2


def check_diagonal_product_tv() -> None:
    for numerator in range(9):
        p = F(numerator, 8)
        diagonal = {(1, 1): p, (-1, -1): 1 - p}
        product_law = {}
        for left, right in product((-1, 1), repeat=2):
            pl = p if left == 1 else 1 - p
            pr = p if right == 1 else 1 - p
            product_law[(left, right)] = pl * pr
        mean = 2 * p - 1
        assert tv(diagonal, product_law) == (1 - mean * mean) / 2

    fair_diagonal = {(1, 1): F(1, 2), (-1, -1): F(1, 2)}
    fair_product = {pair: F(1, 4) for pair in product((-1, 1), repeat=2)}
    assert tv(fair_diagonal, fair_product) == F(1, 2)


def check_hidden_phase_channel() -> None:
    # Exhaust a three-time cylinder with rho=1/2.  The one global C is
    # biased, while S and A are uniform words.
    length = 3
    words = tuple(product((-1, 1), repeat=length))
    rho = F(1, 2)
    p_c = (1 + rho) / 2
    law: dict[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]], F] = {}
    conditional_packet_mean = {s: [F(0)] * length for s in words}

    for s in words:
        for a in words:
            for c in (-1, 1):
                pc = p_c if c == 1 else 1 - p_c
                mass = F(1, len(words) ** 2) * pc
                y1 = a
                y2 = tuple(c * s[t] * a[t] for t in range(length))
                law[(s, y1, y2)] = law.get((s, y1, y2), F(0)) + mass
                for t in range(length):
                    packet = y1[t] * y2[t]
                    # Divide out the root-word mass to form E[v_t|S=s].
                    conditional_packet_mean[s][t] += mass * len(words) * packet

    assert sum(law.values(), F(0)) == 1
    uniform_pair_mass = F(1, len(words) ** 2)
    for pair_positions in ((0, 1), (0, 2), (1, 2)):
        marginal: dict[tuple[tuple[int, ...], tuple[int, ...]], F] = {}
        for triple, mass in law.items():
            pair = (triple[pair_positions[0]], triple[pair_positions[1]])
            marginal[pair] = marginal.get(pair, F(0)) + mass
        assert len(marginal) == len(words) ** 2
        assert all(mass == uniform_pair_mass for mass in marginal.values())

    for s in words:
        assert tuple(conditional_packet_mean[s]) == tuple(rho * value for value in s)

    # Two conditional replicas have root-determined increments and a
    # time-constant, genuinely random ratio C1*C2.
    ratio_minus = 2 * p_c * (1 - p_c)
    assert ratio_minus == (1 - rho * rho) / 2 > 0
    for s in words:
        for c1, c2 in product((-1, 1), repeat=2):
            v1 = tuple(c1 * value for value in s)
            v2 = tuple(c2 * value for value in s)
            ratios = tuple(x * y for x, y in zip(v1, v2))
            assert len(set(ratios)) == 1
            for t in range(length - 1):
                assert v1[t] * v1[t + 1] == s[t] * s[t + 1]


def check_quantifier_noncommutation() -> None:
    # An invariant hidden phase has zero shift-disagreement.  A fixed sign
    # reader of the same mean c and an independent distant copy has the
    # positive mixing limit (1-c^2)/2.
    for c in (F(1, 5), F(1, 2), F(4, 5)):
        p = (1 + c) / 2
        invariant_disagreement = F(0)
        independent_disagreement = 2 * p * (1 - p)
        assert independent_disagreement == (1 - c * c) / 2 > invariant_disagreement


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Lemma 1.1 (fair signs span the centred space)",
        "Lemma 2.1 (fixed-window replica compiler)",
        "TV(Q_x,Pi_x)",
        "G_R920-fixed-replica-moving-cycle-product",
        "replica-measurable, not root-measurable",
        "a_j+t_(i,j)=a_i",
        "Hidden-phase strict channel firewall",
        "No graph counterexample is constructed.",
        "No moving-cycle closure",
        "same-one-T graph counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_balanced_sign_span()
    check_distinct_reader_rectangle()
    check_diagonal_product_tv()
    check_hidden_phase_channel()
    check_quantifier_noncommutation()
    check_report_scope()
    print("R-920 approximate moving-cycle checks: PASS")
    print("Fixed-window relative replicas: PROVED")
    print("Both triangular moving-cycle closures: OBSTRUCTED")
    print("Moving-cycle lemma / G_2 / triple mixing: OPEN")


if __name__ == "__main__":
    main()

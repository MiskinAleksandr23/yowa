#!/usr/bin/env python3
"""Finite algebra checks for the strict R-788 gate statement.

This checker verifies the Cantor packet counts, the barycenter/cross-energy
identity, and the four-relative-replica expansion in a rational finite
kernel.  It deliberately does not certify the open cofinal product lemma.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r788_strict_cofinal_two_leaf_product_gate.md"

PINNED = {
    "dynamic_syndrome_tower_r235.md":
        "9eb257de04482c3fb86ca9e7df2d2711272d1db328c331e31450b86c6d728949",
    "offdiag_quasifactor_rigidity_r237.md":
        "9d42f64a38c38e1711579b9fc1fef9d7d64df62a3f37091da425d1a50e84c5f6",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
    "audit_r786_cantor_barycenter_weak_escape_hostile.md":
        "fb564220ea91dfea86d64d1ccb7d32fdfc9b7444f97d67bf3afe49a69218ae95",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def c_value(depth: int) -> int:
    return sum(3**j for j in range(depth))


def words(depth: int) -> set[int]:
    values = {0}
    for j in range(depth - 1):
        values |= {x + 3**j for x in tuple(values)}
    return values


def check_cantor_packet() -> None:
    for depth in range(2, 10):
        packet = words(depth)
        assert len(packet) == 2 ** (depth - 1)
        c = c_value(depth)
        old_c = c_value(depth - 1)
        for x in packet:
            assert c - 2 * x >= (3 ** (depth - 1) + 1) // 2
        for x in packet:
            for y in packet:
                assert c - x - y >= (3 ** (depth - 1) + 1) // 2

        # For fixed L, only O(L*N) ordered path pairs have a small
        # same-side gap; this is the finite form of a.s. separation.
        limit = 4
        near = sum(abs(x - y) <= limit for x in packet for y in packet)
        assert near <= (2 * limit + 1) * len(packet)


def check_triangular_physical_times() -> None:
    # A concrete separated signed-row schedule checks the complete ledger
    # n_(p,j_v)+x and n_(p,j_v)+C_d-x.  The report's general existence proof
    # uses the same finite-avoidance diagonalization, not this special rate.
    roles = range(1, 5)
    for depth in range(2, 8):
        c = c_value(depth)
        packet = words(depth)
        scale = 100 * (c + depth + 1)
        row_scales = [scale * 10**v for v in range(1, 5)]
        for x in packet:
            for y in packet:
                labels: list[int] = [0]
                for replica, row_scale in enumerate(row_scales):
                    address = x if replica < 2 else y
                    for role in roles:
                        base = role * row_scale
                        labels.extend((base + address, base + c - address))
                assert len(labels) == len(set(labels))
                assert min(
                    abs(left - right)
                    for index, left in enumerate(labels)
                    for right in labels[index + 1:]
                ) >= depth


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum(x * y for x, y in zip(left, right)) / len(left)


def add(vectors: list[tuple[Fraction, ...]]) -> tuple[Fraction, ...]:
    n = len(vectors)
    return tuple(sum(v[i] for v in vectors) / n for i in range(len(vectors[0])))


def check_barycenter_identity() -> None:
    leaves = [
        (Fraction(1), Fraction(-1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(-1), Fraction(0)),
        (Fraction(1), Fraction(0), Fraction(-1), Fraction(0)),
    ]
    barycenter = add(leaves)
    lhs = inner(barycenter, barycenter)
    rhs = sum(inner(x, y) for x in leaves for y in leaves) / len(leaves) ** 2
    assert lhs == rhs


def check_four_replica_identity() -> None:
    # Source law is uniform on z=0,1; each source has a rational remote
    # conditional law on a=0,1,2.
    kernel = {
        0: (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        1: (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10)),
    }
    a_x = (Fraction(2), Fraction(-1), Fraction(3))
    a_y = (Fraction(-2), Fraction(4), Fraction(1))

    def conditional_mean(z: int, values: tuple[Fraction, ...]) -> Fraction:
        return sum(p * value for p, value in zip(kernel[z], values))

    q_x = tuple(conditional_mean(z, a_x) for z in (0, 1))
    q_y = tuple(conditional_mean(z, a_y) for z in (0, 1))
    alpha_x = sum(q * q for q in q_x) / 2
    alpha_y = sum(q * q for q in q_y) / 2
    covariance = sum(
        (q_x[z] * q_x[z] - alpha_x) * (q_y[z] * q_y[z] - alpha_y)
        for z in (0, 1)
    ) / 2

    four_replica = Fraction(0)
    for z in (0, 1):
        subtotal = Fraction(0)
        for i, p_i in enumerate(kernel[z]):
            for j, p_j in enumerate(kernel[z]):
                for k, p_k in enumerate(kernel[z]):
                    for ell, p_ell in enumerate(kernel[z]):
                        subtotal += (
                            p_i * p_j * p_k * p_ell
                            * a_x[i] * a_x[j] * a_y[k] * a_y[ell]
                        )
        four_replica += subtotal / 2

    assert covariance == four_replica - alpha_x * alpha_y


def check_report_contract() -> None:
    text = REPORT.read_text()
    markers = [
        "G_cofinal-two-leaf-square-product",
        "common-sequence four-replica origin certificate",
        "R-235 conditional-iid star theorem",
        "licensed quantifier order is triangular",
        "Arithmetic separation is not grouped productness",
        "Minimal averaged form",
        "||b_d||_2^2",
        "H_d(xi):=U^(-M_d)b_d",
        "does not by itself identify two different `P/Q`",
        "sufficient terminal analytic",
        "does **not** prove the lemma",
        "No proof of (7.1)",
    ]
    for marker in markers:
        assert marker in text, marker

    forbidden = [
        "<V^(-M_d)m,H_d",
        "single infinitary lemma left",
        "last new analytic statement",
        "proves the universal theorem",
        "equivalent to the universal theorem",
    ]
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_pins()
    check_cantor_packet()
    check_triangular_physical_times()
    check_barycenter_identity()
    check_four_replica_identity()
    check_report_contract()
    print("R-788 strict two-leaf gate finite identities: PASS")
    print("Scope: formulation/implication only; cofinal graph-product lemma remains OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent finite audit checks for frozen R-788.

This checker pins the repaired primary, verifies the signed triangular time
ledger, recomputes the four-replica identity with exact Gaussian-rational
amplitudes, and checks the barycenter/midpoint implication.  It does not
prove the open cofinal product gate or any multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r788_strict_cofinal_two_leaf_product_gate.md"
AUDIT = ROOT / "audit_r788_strict_cofinal_two_leaf_product_gate_hostile.md"

PINNED = {
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "verify_r788_strict_cofinal_two_leaf_product_gate.py":
        "34890e0bcfe2405994c08b4dee9155269f2e819a18e3ce80e69289be5d416997",
    "strict_cofinal_two_leaf_product_gate_r788.sha256":
        "bdcec7637f82b4ee5c220c76f9df42ada63e83d07800b7e13006520e00bde90b",
    "dynamic_syndrome_tower_r235.md":
        "9eb257de04482c3fb86ca9e7df2d2711272d1db328c331e31450b86c6d728949",
    "offdiag_quasifactor_rigidity_r237.md":
        "9d42f64a38c38e1711579b9fc1fef9d7d64df62a3f37091da425d1a50e84c5f6",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def c_value(depth: int) -> int:
    return (3**depth - 1) // 2


def starts(depth: int) -> tuple[int, ...]:
    return tuple(
        sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in itertools.product((0, 1), repeat=depth - 1)
    )


def check_signed_triangular_times() -> None:
    # One explicit signed separated sequence.  At each finite depth the row
    # indices are chosen afterward and dominate all Cantor offsets.
    for depth in range(2, 8):
        c = c_value(depth)
        margin = 100 * (c + depth + 1)
        row_scales = [margin * 20**replica for replica in range(1, 5)]
        for x in starts(depth):
            for y in starts(depth):
                times = [0]
                for replica, scale in enumerate(row_scales):
                    address = x if replica < 2 else y
                    for role in range(1, 5):
                        signed_base = (1 if role % 2 else -1) * role * scale
                        times.extend((signed_base + address, signed_base + c - address))
                assert len(times) == len(set(times))
                minimum_gap = min(
                    abs(left - right)
                    for index, left in enumerate(times)
                    for right in times[index + 1:]
                )
                assert minimum_gap >= (3 ** (depth - 1) + 1) // 2


Gaussian = tuple[Fraction, Fraction]


def gadd(left: Gaussian, right: Gaussian) -> Gaussian:
    return (left[0] + right[0], left[1] + right[1])


def gmul(left: Gaussian, right: Gaussian) -> Gaussian:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def gscale(value: Fraction, z: Gaussian) -> Gaussian:
    return (value * z[0], value * z[1])


def gconj(z: Gaussian) -> Gaussian:
    return (z[0], -z[1])


def gabs2(z: Gaussian) -> Fraction:
    return z[0] ** 2 + z[1] ** 2


ZERO: Gaussian = (Fraction(0), Fraction(0))


def check_complex_four_replica_conditioning() -> None:
    kernel = {
        0: (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        1: (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10)),
    }
    a_x: tuple[Gaussian, ...] = (
        (Fraction(2), Fraction(1)),
        (Fraction(-1), Fraction(3, 2)),
        (Fraction(3), Fraction(-2)),
    )
    a_y: tuple[Gaussian, ...] = (
        (Fraction(-2), Fraction(1, 3)),
        (Fraction(4), Fraction(-1)),
        (Fraction(1), Fraction(5, 2)),
    )

    def conditional(z: int, values: tuple[Gaussian, ...]) -> Gaussian:
        total = ZERO
        for probability, value in zip(kernel[z], values):
            total = gadd(total, gscale(probability, value))
        return total

    q_x = {z: conditional(z, a_x) for z in (0, 1)}
    q_y = {z: conditional(z, a_y) for z in (0, 1)}
    alpha_x = sum(gabs2(q_x[z]) for z in (0, 1)) / 2
    alpha_y = sum(gabs2(q_y[z]) for z in (0, 1)) / 2
    covariance = sum(
        (gabs2(q_x[z]) - alpha_x) * (gabs2(q_y[z]) - alpha_y)
        for z in (0, 1)
    ) / 2

    four = ZERO
    for z in (0, 1):
        subtotal = ZERO
        for i, p_i in enumerate(kernel[z]):
            for j, p_j in enumerate(kernel[z]):
                for k, p_k in enumerate(kernel[z]):
                    for ell, p_ell in enumerate(kernel[z]):
                        term = gmul(
                            gmul(a_x[i], gconj(a_x[j])),
                            gmul(a_y[k], gconj(a_y[ell])),
                        )
                        weight = p_i * p_j * p_k * p_ell
                        subtotal = gadd(subtotal, gscale(weight, term))
        four = gadd(four, gscale(Fraction(1, 2), subtotal))

    assert four[1] == 0
    assert covariance == four[0] - alpha_x * alpha_y


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum(a * b for a, b in zip(left, right))


def average(vectors: tuple[tuple[Fraction, ...], ...]) -> tuple[Fraction, ...]:
    return tuple(
        sum(vector[index] for vector in vectors) / len(vectors)
        for index in range(len(vectors[0]))
    )


def shift(vector: tuple[Fraction, ...], amount: int) -> tuple[Fraction, ...]:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def check_minimal_gate_and_midpoint() -> None:
    leaves = (
        (Fraction(2), Fraction(-1), Fraction(0), Fraction(1)),
        (Fraction(-1), Fraction(3), Fraction(1), Fraction(-2)),
        (Fraction(0), Fraction(1), Fraction(-2), Fraction(2)),
        (Fraction(3), Fraction(-2), Fraction(1), Fraction(-1)),
    )
    barycenter = average(leaves)
    cross_average = sum(inner(left, right) for left in leaves for right in leaves) / len(leaves) ** 2
    assert cross_average == inner(barycenter, barycenter)

    mark = (Fraction(1), Fraction(-2), Fraction(3), Fraction(-1))
    for midpoint in range(-11, 12):
        h_d = shift(barycenter, -midpoint)
        moved_mark = shift(mark, -midpoint)
        assert inner(moved_mark, h_d) == inner(mark, barycenter)


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    primary_required = (
        "a precise sufficient",
        "R-235 conditional-iid star theorem",
        "licensed quantifier order is triangular",
        "H_d(xi):=U^(-M_d)b_d",
        "does not by itself identify two different `P/Q`",
        "not proved that it is",
        "No proof of (7.1)",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "PASS after three material typing/scope repairs",
        "Same-sequence four-replica certificate",
        "Four-replica expansion and conditioning",
        "The minimal averaged statement",
        "Logical strength and non-equivalence",
        "NOT PROVED",
        "OPEN.",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "R-788 proves the universal theorem",
        "R-788 is equivalent to multiple mixing",
        "the cofinal product gate is proved",
    )
    for marker in forbidden:
        assert marker not in primary
        assert marker not in audit


def main() -> None:
    check_pins()
    check_signed_triangular_times()
    check_complex_four_replica_conditioning()
    check_minimal_gate_and_midpoint()
    check_scope_contract()
    print("R-788 hostile audit checks: PASS")
    print("Scope: single-Q sufficient branch gate only; cofinal decay remains OPEN")


if __name__ == "__main__":
    main()

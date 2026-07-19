#!/usr/bin/env python3
"""Exact checks for the R-792 density/IP audit.

The checker verifies the phase-density threshold inequality on a finite
exact grid, the drifting and parity cube firewalls, literal complementary
endpoint arithmetic, the finite-dimensional WAP/PSD leaf model, its exact
four-point centered-square realization, and affine-versus-unbased block
quantifiers.  It does not certify a graph-origin idempotent bridge or a
multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r792_complement_cube_density_ip_bridge_audit.md"

PINNED = {
    "ip_idempotent_badsets_r236.md":
        "cffabba95a1857d539e64485e239af2acb98590422432502a8cffb6c8d75d152",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
    "audit_r786_cantor_barycenter_weak_escape_hostile.md":
        "fb564220ea91dfea86d64d1ccb7d32fdfc9b7444f97d67bf3afe49a69218ae95",
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "audit_r790_adaptive_superincreasing_riesz_diagonal_hostile.md":
        "9a87a611c9cc49884f9707e5d4f958b66b7f3da627e89783bac4d872cf3cec5d",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_phase_density_bound() -> None:
    # After freezing the level phase, the analytic proof has real variables
    # X in [-B,B], E X>=delta/2.  Exhaust an exact grid shadow of the sharp
    # threshold count used in (1.3).
    bound = Fraction(1)
    delta = Fraction(1, 2)
    threshold = delta / 4
    density_floor = delta / (4 * bound)
    grid = tuple(Fraction(value, 4) for value in range(-4, 5))
    for values in product(grid, repeat=5):
        mean = sum(values, Fraction(0)) / len(values)
        if mean < delta / 2:
            continue
        density = Fraction(sum(value >= threshold for value in values), len(values))
        assert density >= density_floor

        # This is the exact one-line proof, checked on every retained row.
        upper = density * bound + (1 - density) * threshold
        assert mean <= upper


def masks(dimension: int) -> range:
    return range(1 << dimension)


def cardinality(mask: int) -> int:
    return mask.bit_count()


def disjoint(left: int, right: int) -> bool:
    return not (left & right)


def check_drifting_half_cubes() -> None:
    fixed = 0b10101
    memberships = []
    for dimension in range(1, 13):
        newest = 1 << (dimension - 1)
        drifting = tuple(mask for mask in masks(dimension) if mask & newest)
        assert len(drifting) == 2 ** (dimension - 1)
        memberships.append(bool(fixed < (1 << dimension) and fixed & newest))

        # Every two members share the newest coordinate, so there are no
        # two disjoint block generators inside one drifting sector.
        assert not any(
            left != right and disjoint(left, right)
            for left in drifting for right in drifting
        )
    assert sum(memberships) == 1
    assert not any(memberships[fixed.bit_length() + 1:])


def parity_scalar(mask: int) -> Fraction:
    return Fraction(cardinality(mask) % 2)


def check_coherent_parity_no_fu() -> None:
    for dimension in range(1, 10):
        odd = tuple(mask for mask in masks(dimension) if cardinality(mask) % 2)
        assert len(odd) == 2 ** (dimension - 1)
        for left in odd:
            for right in odd:
                if left and right and disjoint(left, right):
                    assert parity_scalar(left | right) == 0

    # Arbitrarily high affine bad cubes: one odd base plus even variable
    # blocks.  Their unbased variable unions are all good.
    for rank in range(1, 8):
        base = 1
        blocks = tuple((1 << (2 * j + 1)) | (1 << (2 * j + 2)) for j in range(rank))
        assert all(cardinality(block) == 2 for block in blocks)
        for choices in product((0, 1), repeat=rank):
            union = base
            unbased = 0
            for chosen, block in zip(choices, blocks):
                if chosen:
                    union |= block
                    unbased |= block
            assert parity_scalar(union) == 1
            assert parity_scalar(unbased) == 0


def terminal(dimension: int) -> int:
    # Address digits are 0,...,dimension-1 and the complement has one extra
    # top digit at dimension.
    return sum(3**j for j in range(dimension + 1))


def start(mask: int, dimension: int) -> int:
    return sum(((mask >> j) & 1) * 3**j for j in range(dimension))


def root_gap(mask: int, dimension: int) -> int:
    x = start(mask, dimension)
    c = terminal(dimension)
    return min(abs(x), abs(c - x), abs(c - 2 * x))


def check_complement_endpoint_arithmetic() -> None:
    radius = 20
    exceptional_counts = []
    for dimension in range(1, 11):
        c = terminal(dimension)
        lower_sum = sum(3**j for j in range(dimension))
        uniform_cross_margin = (3**dimension + 1) // 2
        odd = tuple(mask for mask in masks(dimension) if cardinality(mask) % 2)
        assert all(c - 2 * start(mask, dimension) >= uniform_cross_margin for mask in odd)
        assert all(c - start(mask, dimension) >= 3**dimension for mask in odd)

        exceptional = sum(root_gap(mask, dimension) <= radius for mask in odd)
        exceptional_counts.append(exceptional)
        # Only x can remain small; its digit patterns are bounded
        # independently of the ambient dimension.
        assert exceptional <= sum(start(mask, dimension) <= radius for mask in masks(dimension))
        assert exceptional <= 2 ** min(dimension, 4)
        assert lower_sum == (3**dimension - 1) // 2
    assert Fraction(exceptional_counts[-1], 2**9) < Fraction(1, 50)


Point = tuple[int, int]
Vector = tuple[Fraction, ...]
POINTS: tuple[Point, ...] = tuple(product((-1, 1), repeat=2))
EPSILON = Fraction(1, 2)


def average(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return average(tuple(a * b for a, b in zip(left, right)))


def mark() -> Vector:
    return tuple(Fraction(s + t) for s, t in POINTS)


def leaf(parity: int) -> Vector:
    sign = -1 if parity else 1
    return tuple(Fraction(s - sign * t, 2) for s, t in POINTS)


def check_wap_psd_centered_square_stress() -> None:
    m = mark()
    even = leaf(0)
    odd = leaf(1)
    assert average(even) == average(odd) == 0
    assert inner(m, even) == 0
    assert inner(m, odd) == 1
    assert inner(m, tuple((a + b) / 2 for a, b in zip(even, odd))) == Fraction(1, 2)

    # The period-two representation fixes the s coordinate and flips t.
    flipped_even = tuple(Fraction(s + t, 2) for s, t in POINTS)
    assert flipped_even == odd
    assert leaf(2 % 2) == even

    # Exact centered-square realization: q^2=1+epsilon*Y is positive and
    # S(q)=q^2-E(q^2)=epsilon*Y.
    for value in (even, odd):
        q_squared = tuple(1 + EPSILON * entry for entry in value)
        assert min(q_squared) >= Fraction(1, 2)
        centered = tuple(entry - average(q_squared) for entry in q_squared)
        assert centered == tuple(EPSILON * entry for entry in value)

    # Gram PSD: ||sum c_i Y_i||^2 is nonnegative for every tested list;
    # the explicit two-coordinate formula makes this exact.
    leaves = (even, odd, even, odd)
    gram = [[inner(left, right) for right in leaves] for left in leaves]
    for coefficients in product(range(-2, 3), repeat=len(leaves)):
        qform = sum(
            Fraction(coefficients[i] * coefficients[j]) * gram[i][j]
            for i in range(len(leaves)) for j in range(len(leaves))
        )
        combined = tuple(
            sum((Fraction(coefficients[i]) * leaves[i][point] for i in range(len(leaves))), Fraction(0))
            for point in range(len(POINTS))
        )
        assert qform == inner(combined, combined) >= 0

    # The marked coefficient has only two translates (parity toggles), a
    # finite translation orbit and hence an exact finite-dimensional WAP
    # shadow.
    coefficient = tuple(parity_scalar(mask) for mask in masks(8))
    toggled = tuple(1 - value for value in coefficient)
    assert set(coefficient) == {Fraction(0), Fraction(1)}
    assert set(toggled) == {Fraction(0), Fraction(1)}


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "delta/(4B)",
        "triangular family",
        "does not prescribe the color",
        "odd-cardinality",
        "moving bases",
        "R-236 forces",
        "finite-dimensional unitary cross coefficient",
        "leaf Gram kernel is PSD",
        "period-two compact mode",
        "not mixing",
        "pairwise-separated graph-origin top channel",
        "No proof or counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "positive density on complementary cubes\n -> bad finite-unions/IP subsystem.                (0.3) PROVED",
        "R-792 proves universal multiple mixing",
        "compact parity stress is a graph-origin counterexample",
        "actual cofinal graph-origin phase sector\n -> membership in an off-diagonal idempotent;                  PROVED",
        "Levelwise density does not provide one coloring of `FIN`",
    )
    for phrase in forbidden:
        assert phrase not in text


def main() -> None:
    check_pins()
    check_phase_density_bound()
    check_drifting_half_cubes()
    check_coherent_parity_no_fu()
    check_complement_endpoint_arithmetic()
    check_wap_psd_centered_square_stress()
    check_report_scope()
    print("R792 complement-cube density/IP bridge checks: PASS")
    print("Scope: density gives a phase sector, not a bad IP subsystem")


if __name__ == "__main__":
    main()

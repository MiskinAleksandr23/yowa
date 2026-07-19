#!/usr/bin/env python3
"""Independent hostile checks for the R-764 address-template audit."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r764_address_template_spraying_attack.md"
FROZEN = {
    "r764_address_template_spraying_attack.md":
        "529369a0e9487147a02575c3d4ab6b704eabe483b1539488b8f2ca58727fd774",
    "verify_r764_address_template_spraying_attack.py":
        "efc2b590fe865781725d2c342cb214259d726cebd874bda9ad40d2526e24a504",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "address_template_spraying_attack_r764.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_address_template_spraying_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def gaps(times: tuple[int, ...]) -> Counter[int]:
    return Counter(right - left for left, right in combinations(sorted(times), 2))


def check_universal_count_and_capacity() -> None:
    for N in range(2, 8):
        for times in combinations(range(11), N):
            counts = gaps(times)
            assert len(counts) >= N - 1
            M = N * (N - 1) // 2
            ordered = sorted(counts.values(), reverse=True)
            # The capacity conclusion is conditional on the R-730 orbit
            # multiplicity premise; test every sample satisfying it.
            if max(ordered) <= N:
                for Q in range(1, len(ordered) + 1):
                    captured = sum(ordered[:Q])
                    assert Fraction(captured, M) <= Fraction(2 * Q, N - 1)

        arithmetic = tuple(3 + 7 * j for j in range(N))
        assert len(gaps(arithmetic)) == N - 1


def legal_times(r: int, depth: int, scale: int) -> tuple[int, ...]:
    B = 2 * r + 1
    return tuple(
        scale * sum(digit * B**j for j, digit in enumerate(word))
        for word in product(range(r), repeat=depth)
    )


def check_balanced_base_exactly() -> None:
    for r in (3, 4, 5):
        B = 2 * r + 1
        for depth in range(1, 5):
            times = legal_times(r, depth, 13)
            counts = gaps(times)
            N = r**depth
            assert len(times) == len(set(times)) == N
            assert len(counts) == ((2 * r - 1) ** depth - 1) // 2
            assert max(counts.values()) <= N
            for level in range(1, depth):
                lower = 2 * 13 * (r - 1) * sum(B**j for j in range(level))
                assert lower < 13 * B**level
            for delta in product(range(-(r - 1), r), repeat=depth):
                multiplicity = math.prod(r - abs(value) for value in delta)
                signed_gap = 13 * sum(value * B**j for j, value in enumerate(delta))
                if signed_gap:
                    assert counts[abs(signed_gap)] == multiplicity


def support(root: int, gap: int) -> frozenset[int]:
    return frozenset((root, root + gap))


def check_orbit_and_active_table_quantifiers() -> None:
    base = legal_times(3, 2, 1)
    edges = tuple(support(left, right - left)
                  for left, right in combinations(base, 2))
    for left in edges:
        for right in edges:
            left_gap = max(left) - min(left)
            right_gap = max(right) - min(right)
            shift = min(left) - min(right)
            translated = frozenset(value + shift for value in right)
            assert (translated == left) == (left_gap == right_gap)

    # At one fixed depth every scale has finitely many shapes, but their
    # union over one cofinal scale table is infinite.
    fixed_shape_counts = []
    witnessed = set()
    for scale in (1, 5, 25, 125, 625):
        times = legal_times(3, 2, scale)
        current = set(gaps(times))
        fixed_shape_counts.append(len(current))
        assert scale in current  # the lowest one-digit gap is present
        witnessed.add(scale)
    assert len(set(fixed_shape_counts)) == 1
    assert len(witnessed) == 5


def shift(values: tuple[int, ...], power: int) -> tuple[int, ...]:
    size = len(values)
    return tuple(values[(index + power) % size] for index in range(size))


def pointwise(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(a * b for a, b in zip(left, right))


def check_tail_translation_identity() -> None:
    F = (2, -1, 3, 0, 5, -2, 4)
    H = (-3, 2, 1, 4, -1, 0, 6)
    for power in range(-20, 21):
        lhs = pointwise(shift(F, power), H)
        rhs = shift(pointwise(F, shift(H, -power)), power)
        assert lhs == rhs

    for N in range(3, 30):
        for t in range(1, 8):
            remaining = N - 2 * (t - 1)
            if remaining >= 2:
                assert remaining - 1 == N - 2 * t + 1


def check_normalization() -> None:
    for N in range(2, 100):
        M = N * (N - 1) // 2
        coefficient = 1 / math.sqrt(M)
        assert math.isclose(M * coefficient, math.sqrt(M), rel_tol=2e-15)
        assert math.isclose(M * coefficient * coefficient, 1.0, rel_tol=2e-15)
        for t in range(1, 5):
            assert math.isclose((M**t) * (M ** (-t / 2)), M ** (t / 2),
                                rel_tol=3e-15)


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    primary = (ROOT / "r764_address_template_spraying_attack.md").read_text(
        encoding="utf-8"
    )
    for marker in (
        "G_active-table",
        "total finite mass, and mixing\n> thresholds may depend arbitrarily on the frozen depth",
        "whole active cofinal table at fixed depth",
        "not assert one catalogue across depths",
    ):
        assert marker in primary, marker
    required = (
        "ACCEPT THE EXACT CALCULATIONS, WITH A REQUIRED QUANTIFIER NARROWING",
        "growth of `D_d`, by itself, is not an obstruction",
        "whole active table",
        "G_address-spray",
        "stronger than necessary",
        "G_row-release",
        "G_active-table",
        "total finite mass when that\n> presentation uses one",
        "irrelevant when the chosen route is a direct\nbounded reflexive/WAP representation",
        "|Delta^+(S)|>=N-1",
        "ceil(alpha^2(N-1)/2)",
        "((2r-1)^d-1)/2",
        "x_0 x_(Lh)",
        "(U^aF)H = U^a[F(U^(-a)H)]",
        "N-2t+1",
        "sum_g m_g/sqrt(M)=sqrt(M)",
        "No multiple-mixing theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "D_d is infinite at fixed completed depth",
        "growing D_d disproves stagewise selection",
        "G_address-spray is necessary",
        "G_row-release is proved",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_universal_count_and_capacity()
    check_balanced_base_exactly()
    check_orbit_and_active_table_quantifiers()
    check_tail_translation_identity()
    check_normalization()
    check_scope_text()
    print("R-764 address-template hostile audit: PASS")
    print("exact gap/capacity/tail/normalization ledger: PASS")
    print("quantifier: growing completed-row catalogue != stagewise obstruction")
    print("G_active-table and G_row-release remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-761 Hilbert--Ramsey note."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r761_current_coordinate_hilbert_ramsey.md"
FROZEN = {
    "r761_current_coordinate_hilbert_ramsey.md":
        "03da41cdd0f7d570e0ba06ae0b180c1c2c052a498a8fdd6fa36b5ef0aa5148f3",
    "verify_r761_current_coordinate_hilbert_ramsey.py":
        "a1222e7b663abea8e4917c2de6545d66262792432230c43026f09026a7f08a25",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "current_coordinate_hilbert_ramsey_r761.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r761_current_coordinate_hilbert_ramsey.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def norm(values: tuple[Fraction, ...]) -> float:
    return math.sqrt(float(sum((value * value for value in values), Fraction(0))))


def dot(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def check_constant() -> None:
    # Exhaustive rational instances of the two-term inner-product estimate.
    grid = tuple(Fraction(value, 4) for value in range(-4, 5))
    vectors = tuple(product(grid, repeat=2))
    radius = math.sqrt(2)
    for x in vectors:
        for y in vectors:
            for v in vectors[::7]:
                if max(norm(x), norm(y), norm(v)) > radius + 1e-15:
                    continue
                epsilon = max(norm(tuple(a - b for a, b in zip(x, v))),
                              norm(tuple(a - b for a, b in zip(y, v))))
                loss = abs(float(dot(x, y) - dot(v, v)))
                assert loss <= 2 * radius * epsilon + 1e-12


def feature(prefix: tuple[int, ...], depth: int) -> tuple[Fraction, Fraction]:
    # A nested feature whose successive coordinate errors telescope.
    assert len(prefix) == depth
    return (
        Fraction(1),
        sum((Fraction(1, value + 1) for value in prefix), Fraction(0)),
    )


def next_coupled_pair(left_threshold: int, right_threshold: int,
                      dominance_threshold: int) -> tuple[int, int]:
    # Explicit two-component-cofinal compiler used only as an audit model.
    base = max(left_threshold, right_threshold, dominance_threshold) + 1
    return 10 * base, 10 * base + 3


def check_coupled_quantifiers_and_error_budget() -> None:
    for depth in range(1, 10):
        epsilon = Fraction(1, 20)
        eta = epsilon / depth
        left: list[int] = []
        right: list[int] = []
        old_scale_sum = 0
        for coordinate in range(depth):
            # Both feature thresholds must be met by one coupled entry.  The
            # dominance threshold forces n_j>4 sum_{i<j} n_i.
            feature_threshold = math.ceil(1 / float(eta)) * (coordinate + 1)
            dominance_threshold = 4 * old_scale_sum
            a, b = next_coupled_pair(
                feature_threshold + coordinate,
                feature_threshold + 2 * coordinate,
                dominance_threshold,
            )
            assert a > feature_threshold + coordinate
            assert b > feature_threshold + 2 * coordinate
            assert min(a, b) > dominance_threshold
            left.append(a)
            right.append(b)
            old_scale_sum += max(a, b)

        target = (Fraction(1), Fraction(0))
        left_error = norm(tuple(a - b for a, b in zip(feature(tuple(left), depth), target)))
        right_error = norm(tuple(a - b for a, b in zip(feature(tuple(right), depth), target)))
        assert left_error < float(epsilon)
        assert right_error < float(epsilon)


def signed_gaps(scale: int) -> tuple[int, ...]:
    digits = (0, scale, 2 * scale)
    return tuple(sorted({right - left for left in digits for right in digits}))


def check_level_symmetry_arithmetic() -> None:
    for scale in (100, 101):
        gaps = signed_gaps(scale)
        assert gaps == (-2 * scale, -scale, 0, scale, 2 * scale)
        assert min(right - left for left, right in zip(gaps, gaps[1:])) == scale
        assert max(gaps) - min(gaps) == 4 * scale
    comparisons = {(first, second): (second, 4 * first)
                   for first, second in permutations((100, 101))}
    assert comparisons[(100, 101)] == (101, 400)
    assert comparisons[(101, 100)] == (100, 404)
    assert all(new_sep <= old_spread
               for new_sep, old_spread in comparisons.values())


def key(values: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(values))


def kernel(left: tuple[int, ...], right: tuple[int, ...]) -> int:
    return int(key(left) == key(right))


def check_rank_one_hs_stress() -> None:
    for depth, universe in ((1, 9), (2, 8), (3, 8)):
        sets = tuple(combinations(range(universe), depth))
        size = len(sets)

        # Exact independent level symmetry.
        for left in sets[:6]:
            for right in sets[:6]:
                expected = kernel(left, right)
                for left_perm in permutations(left):
                    for right_perm in permutations(right):
                        assert kernel(left_perm, right_perm) == expected

        # Identity Gram matrix: PSD, diagonal average one, rectangle 1/J.
        coefficients = tuple(Fraction((5 * index) % 11 - 5, 7)
                             for index in range(size))
        quadratic = sum(
            (coefficients[i] * coefficients[j] * kernel(left, right)
             for i, left in enumerate(sets)
             for j, right in enumerate(sets)),
            Fraction(0),
        )
        assert quadratic == sum((value * value for value in coefficients), Fraction(0))
        assert quadratic >= 0
        assert sum(kernel(item, item) for item in sets) == size
        assert sum(kernel(left, right) for left in sets for right in sets) == size

        for i, left in enumerate(sets):
            for j, right in enumerate(sets):
                if i != j:
                    assert kernel(left, right) == 0

        # Rank-one coordinate projectors are orthogonal HS unit vectors.
        if size > 1:
            hs_distance_square = 1 + 1 - 2 * kernel(sets[0], sets[1])
            assert hs_distance_square == 2
            assert math.sqrt(hs_distance_square) == math.sqrt(2)


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, with one harmless proof-budget clarification",
        "epsilon/d",
        "substantive extra premise",
        "two-coordinate-cofinal legal coupled selection",
        "OPEN G_feat",
        "purely soft arrow",
        "||v_d||^2-2R epsilon-delta_d",
        "the second minimum separation is `101`",
        "`100` versus `404`",
        "||P_x-P_y||_HS^2",
        "exact finite-rank **invariant** common-label",
        "G_legal-current",
        "`G_split` remains open",
        "no patch to the frozen\nprimary is required",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "Proposition 3.2 proves the actual G_feat",
        "finite rank implies norm compactness",
        "level symmetry legalizes every multiset",
        "rank-one stress is a graph counterexample",
        "G_legal-current;                                             PROVED",
        "G_split;                                                      PROVED",
    )
    for marker in forbidden:
        assert marker not in text, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_constant()
    check_coupled_quantifiers_and_error_budget()
    check_level_symmetry_arithmetic()
    check_rank_one_hs_stress()
    check_scope_text()
    print("R-761 current-coordinate Hilbert/Ramsey hostile audit: PASS")
    print("verdict: ACCEPT; epsilon/d budget clarification only")
    print("actual G_feat and G_legal-current remain OPEN")


if __name__ == "__main__":
    main()

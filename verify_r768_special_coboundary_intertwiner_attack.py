#!/usr/bin/env python3
"""Exact checks for R-768A's special-coboundary intertwiner attack."""

from __future__ import annotations

import hashlib
import itertools
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r768_special_coboundary_intertwiner_attack.md"
PINNED = {
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "corner_defect_root_cycle_attack_r767.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r767_corner_defect_root_cycle_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


Vector = tuple[Fraction, ...]


def add(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def sub(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def scale(value: Fraction, vector: Vector) -> Vector:
    return tuple(value * entry for entry in vector)


def shift(vector: Vector, power: int) -> Vector:
    return tuple(vector[(index + power) % len(vector)]
                 for index in range(len(vector)))


def center(vector: Vector) -> Vector:
    mean = sum(vector, Fraction(0)) / len(vector)
    return tuple(entry - mean for entry in vector)


def multiply(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def K(f: Vector, h: Vector) -> Vector:
    # Finite cyclic model with V=identity and P_top=P_0.
    return center(multiply(f, center(h)))


def check_exact_conjugacy_coboundary() -> None:
    f = tuple(Fraction(value) for value in (3, -1, 4, 2, -5, 1, 0, -4, 6, -2, 5))
    h = tuple(Fraction(value) for value in (-2, 7, 1, -3, 5, 0, -6, 4, 2, -1, 3))
    x = center(tuple(Fraction(value) for value in (5, 1, -4, 2, -3, 7, 0, -5, 4, 3, -2)))
    for power in (-17, -4, 0, 3, 19):
        direct = K(shift(f, power), h)
        conjugated = shift(K(f, shift(h, -power)), power)
        assert direct == conjugated

    for L, R in ((1, 4), (-7, 3), (13, -9)):
        d = sub(shift(f, L), shift(f, R))
        lhs = K(d, h)
        rhs = sub(
            shift(K(f, shift(h, -L)), L),
            shift(K(f, shift(h, -R)), R),
        )
        assert lhs == rhs
        paired = inner(x, lhs)
        diagonal_difference = (
            inner(shift(x, -L), K(f, shift(h, -L)))
            - inner(shift(x, -R), K(f, shift(h, -R)))
        )
        assert paired == diagonal_difference


Support = frozenset[int]


def walsh_product(left: Support, right: Support) -> Support:
    return left.symmetric_difference(right)


def walsh_inner(left: Support, right: Support) -> Fraction:
    return Fraction(int(left == right))


def check_parity_joining_and_walsh_stress() -> None:
    # One-coordinate r=5 parity law: z_0 is the product of four iid signs.
    samples = tuple(
        (math.prod(remote),) + remote
        for remote in itertools.product((-1, 1), repeat=4)
    )
    assert len(set(samples)) == 16

    # Every nonempty proper Walsh moment vanishes; the full moment is one.
    for size in range(1, 6):
        for coordinates in itertools.combinations(range(5), size):
            moment = sum(
                (math.prod(sample[index] for index in coordinates)
                 for sample in samples),
                0,
            )
            if size < 5:
                assert moment == 0
            else:
                assert moment == len(samples)

    L, R = 2, 11
    q_values = (101, 211, 307, 401, 503, 601)
    x_supports: list[Support] = []
    h_supports: list[tuple[Support, ...]] = []
    for q in q_values:
        f = frozenset((0,))
        left_color = frozenset((L,))
        right_color = frozenset((R,))
        x = frozenset((q,))
        remote_character = frozenset((L, q))
        h = (remote_character,) * 4

        # The parity conditional operator maps four matched remote Walsh
        # characters to the same root Walsh character.
        Vh = remote_character
        first = walsh_product(left_color, Vh)
        second = walsh_product(right_color, Vh)
        coefficient = walsh_inner(x, first) - walsh_inner(x, second)
        assert f == frozenset((0,))
        assert first == x
        assert second == frozenset((L, R, q))
        assert coefficient == 1
        assert all(component for component in h)  # P_top leaves h unchanged.
        x_supports.append(x)
        h_supports.append(h)

    # Exact orthogonality is the finite-support version of weak nullness for
    # escaping Bernoulli-Walsh characters.
    for i, j in itertools.combinations(range(len(q_values)), 2):
        assert walsh_inner(x_supports[i], x_supports[j]) == 0
        assert h_supports[i] != h_supports[j]


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "special side-coboundary intertwiner attack",
        "K_(d_(L,R))",
        "B_n(L)-B_n(R)",
        "difference of two **synchronized diagonals**",
        "G_conjugacy-diagonal-stability",
        "parity joining",
        "=1.              (2.6)",
        "cannot be an off-diagonal separated graph cluster",
        "do not form a common",
        "telescoping chain, and their polynomial response multipliers differ",
        "same fixed-test/moving-test",
        "quantifier loss as R-766B",
        "hard-atom previsible transfer at one fixed depth",
        "CLOSED R-767",
        "hard R-749 boundary transfer is",
        "already **CLOSED** by R-767",
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
        "d6c3a9d6f79792b19ea8c5c60db12ff539679a62973d1395bd5cbc1f8379589a",
        "72d6d8e321ad7dbd2561b4564723d5a8c9f1ec112847e167e264e49f5cdacf48",
        "No positive graph-origin counterexample and no multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "special coboundaries always decay",
        "intertwining proves compactness",
        "the parity joining is a graph cluster",
        "g_conjugacy-diagonal-stability is proved",
        "hard-atom previsible transfer;                               separate open",
        "multiple mixing theorem is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_exact_conjugacy_coboundary()
    check_parity_joining_and_walsh_stress()
    check_scope_text()
    print("R-768A special-coboundary intertwiner attack: PASS")
    print("coboundary identity: EXACT CONJUGACY DIFFERENCE")
    print("synchronized weak-weak decay: FALSE FROM INTERTWINING ALONE")
    print("literal graph-origin diagonal stability: OPEN")


if __name__ == "__main__":
    main()

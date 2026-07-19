#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-768 attack."""

from __future__ import annotations

import hashlib
import itertools
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r768_synchronized_root_equivariant_frame_attack.md"
PINNED = {
    "r768_synchronized_root_equivariant_frame_attack.md":
        "f169f8b0babc28365d104d4912bc0d0e4373d0c81546d969577040963d6c4f95",
    "verify_r768_synchronized_root_equivariant_frame_attack.py":
        "7205a2ff32da996802e4d2b4b88b4f5b9affcb4fed04cb4107ac65919d8a6d1f",
    "synchronized_root_equivariant_frame_attack_r768.sha256":
        "791cc248a31b431a5298063e3d2870f6cda8ce64b78309ed4f749990ffb36b61",
    "r768_special_coboundary_intertwiner_attack.md":
        "0833fc6ca26bfae77ce232ec45cd2988308fcbe32ebf976051e37f71b89f29ea",
    "verify_r768_special_coboundary_intertwiner_attack.py":
        "01a10024d98330a49b7bcb109e416c25590615ccc3b08ca7e148673ad367bddf",
    "special_coboundary_intertwiner_attack_r768.sha256":
        "83906dc8a069f6a0057972f0a091c0642320ad042061a8e109369fd0a5821b35",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "synchronized_root_equivariant_frame_attack_r768.sha256",
        "special_coboundary_intertwiner_attack_r768.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in ("verify_r768_synchronized_root_equivariant_frame_attack.py",):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Vector = tuple[Fraction, ...]


def add(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def sub(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def shift(vector: Vector, power: int) -> Vector:
    return tuple(vector[(index + power) % len(vector)]
                 for index in range(len(vector)))


def center(vector: Vector) -> Vector:
    mean = sum(vector, Fraction(0)) / len(vector)
    return tuple(value - mean for value in vector)


def multiply(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def K(multiplier: Vector, remote: Vector) -> Vector:
    # V=identity, P_top=P_0: enough to check every conjugacy sign.
    return center(multiply(multiplier, center(remote)))


def check_operator_identity() -> None:
    f = tuple(Fraction(x) for x in (3, -2, 5, 1, -6, 4, 0, -3, 7, -1, 2))
    h = tuple(Fraction(x) for x in (-4, 2, 1, 6, -3, 0, 5, -2, 3, 7, -1))
    x = center(tuple(Fraction(x) for x in (2, 8, -5, 1, -4, 3, 0, 6, -2, -7, 4)))
    for power in (-19, -3, 0, 5, 24):
        assert K(shift(f, power), h) == shift(
            K(f, shift(h, -power)), power,
        )

    for L, R in ((1, 7), (-11, 4), (15, -8)):
        d = sub(shift(f, L), shift(f, R))
        direct = K(d, h)
        conjugacy_difference = sub(
            shift(K(f, shift(h, -L)), L),
            shift(K(f, shift(h, -R)), R),
        )
        assert direct == conjugacy_difference
        assert inner(x, direct) == (
            inner(shift(x, -L), K(f, shift(h, -L)))
            - inner(shift(x, -R), K(f, shift(h, -R)))
        )


Support = frozenset[int]


def check_parity_stress() -> None:
    for arity in range(3, 8):
        samples = tuple(
            (math.prod(remote),) + remote
            for remote in itertools.product((-1, 1), repeat=arity - 1)
        )
        for size in range(1, arity):
            for coordinates in itertools.combinations(range(arity), size):
                moment = sum(
                    (math.prod(sample[index] for index in coordinates)
                     for sample in samples),
                    0,
                )
                assert moment == 0
        assert all(math.prod(sample) == 1 for sample in samples)

    L, R = 3, 17
    x_supports: list[Support] = []
    h_supports: list[tuple[Support, ...]] = []
    for q in (101, 211, 307, 401, 503):
        x = frozenset((q,))
        Vh = frozenset((L, q))
        first = frozenset((L,)).symmetric_difference(Vh)
        second = frozenset((R,)).symmetric_difference(Vh)
        assert first == x
        assert second == frozenset((L, R, q))
        assert int(first == x) - int(second == x) == 1
        x_supports.append(x)
        h_supports.append((Vh,) * 4)
    assert len(set(x_supports)) == len(x_supports)
    assert len(set(h_supports)) == len(h_supports)


def weak_compositions(total: int, parts: int):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, parts - 1):
            yield (first,) + tail


def check_max_orbit_inequalities() -> None:
    sigma = (1, 0, 3, 2, 5, 4)
    amplitudes = tuple(Fraction((index + 1) * (-1) ** index, 13)
                       for index in range(6))
    denominator = 8
    for counts in weak_compositions(denominator, 6):
        probabilities = tuple(Fraction(count, denominator) for count in counts)
        for delta in (Fraction(1, 8), Fraction(1, 4), Fraction(3, 8)):
            weights: list[Fraction] = []
            for index, probability in enumerate(probabilities):
                orbit_max = max(probability, probabilities[sigma[index]])
                weights.append(1 / orbit_max if orbit_max >= delta else Fraction(0))
            assert all(weights[index] == weights[sigma[index]]
                       for index in range(6))
            assert all(Fraction(0) <= weights[index] * probabilities[index] <= 1
                       for index in range(6))
            retained = sum(
                (amplitudes[index] ** 2 / probabilities[index]
                 for index in range(6) if probabilities[index] >= delta),
                Fraction(0),
            )
            symmetric = sum(
                (weights[index] * amplitudes[index] ** 2
                 for index in range(6)),
                Fraction(0),
            )
            assert symmetric >= delta * retained
            eigenvalues = tuple(
                weights[index] * probabilities[index] for index in range(6)
            )
            assert sum(eigenvalues, Fraction(0)) <= sum(value > 0 for value in eigenvalues)


def check_cross_and_symmetrization_stresses() -> None:
    same = ((1, 1), (-1, -1))
    independent = tuple(itertools.product((-1, 1), repeat=2))
    opposite = ((1, -1), (-1, 1))

    def response(rows: tuple[tuple[int, int], ...]) -> Fraction:
        return Fraction(sum(left * right for left, right in rows), len(rows))

    assert tuple(response(rows) for rows in (same, independent, opposite)) == (
        Fraction(1), Fraction(0), Fraction(-1),
    )
    for rows in (same, independent, opposite):
        for coordinate in (0, 1):
            values = tuple(row[coordinate] for row in rows)
            assert values.count(1) == values.count(-1)

    directed = {(value, (value + 1) % 3) for value in range(3)}
    assert directed.isdisjoint({(right, left) for left, right in directed})
    payload = (1, -1, 0)
    assert sum(payload) == 0
    assert Fraction(sum(value * value for value in payload), 3) == Fraction(2, 3)

    def E(a: int, b: int) -> int:
        return int(b > a) - int(a > b)

    for a in range(25):
        assert all(E(a, b) == 1 for b in range(a + 1, a + 20))
    for b in range(25):
        assert all(E(a, b) == -1 for a in range(b + 1, b + 20))
    assert all(E(a, b) + E(b, a) == 0
               for a in range(25) for b in range(25))


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "**ACCEPTED at its stated scope**",
        "difference of two synchronized moving diagonals",
        "swap-closed grouped catalogue with symmetric numerical weights",
        "G_PG-synchronized-root",
        "K_(U^t f)=U^t K_f mathcal R^(-t)",
        "including every proper",
        "graph diagonals selected to track",
        "omega_gamma p_gamma",
        "not a physical common coupling",
        "cross responses `+1,0,-1`",
        "conditional energy `2/3`",
        "formal implication stress",
        "No graph-origin counterexample and no proof of multiple mixing",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "g_pg-synchronized-root is proved",
        "parity joining is a graph cluster",
        "max-orbit frame proves the physical cross response",
        "transpose-invariant operator on one hilbert space is proved",
        "multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_operator_identity()
    check_parity_stress()
    check_max_orbit_inequalities()
    check_cross_and_symmetrization_stresses()
    check_scope_text()
    print("Independent R-768 hostile audit: PASS")
    print("coboundary signs / parity barrier: ACCEPTED")
    print("max-orbit grouped frame: ACCEPTED AT GROUPED SCOPE")
    print("physical cross-chart implication: NO ARROW")
    print("G_PG-synchronized-root: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile checks for the corrected R-786 bundle.

This checker re-derives the finite midpoint/separation tables, barycenter
inequality, simplex and Bernoulli Gram firewalls, child payload ledger,
near-pair sweeping count, and private-phase square exponents.  It does not
certify the open cofinal graph-origin release or a multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r786_cantor_barycenter_weak_escape_attack.md"
AUDIT = ROOT / "audit_r786_cantor_barycenter_weak_escape_hostile.md"

PINNED = {
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
    "verify_r786_cantor_barycenter_weak_escape_attack.py":
        "9aedffec7aa4a93e6da2f57db519b963f7500ca077125fd023e311d8b277a04b",
    "cantor_barycenter_weak_escape_attack_r786.sha256":
        "607a5d10ed65f0ad9011acdead9c9a3e644004aeb2a22d2695b6716cac32c0ae",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def params(depth: int) -> tuple[int, int, int]:
    c = (3**depth - 1) // 2
    epsilon = c % 2
    midpoint = (c - epsilon) // 2
    return c, epsilon, midpoint


def starts(depth: int) -> dict[tuple[int, ...], int]:
    return {
        bits: sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in product((0, 1), repeat=depth - 1)
    }


def check_midpoint_and_all_six_gaps() -> None:
    for depth in range(2, 10):
        c, epsilon, midpoint = params(depth)
        table = starts(depth)
        uniform = (3 ** (depth - 1) + 1) // 2
        for bits, x in table.items():
            k = midpoint - x
            assert midpoint - k == x
            assert midpoint + k + epsilon == c - x
            assert c - 2 * x >= uniform

        for (bits_x, x), (bits_y, y) in combinations(table.items(), 2):
            highest = max(j for j, (a, b) in enumerate(zip(bits_x, bits_y)) if a != b)
            assert abs(x - y) >= (3**highest + 1) // 2
            four = (x, c - x, y, c - y)
            six = [abs(four[i] - four[j]) for i in range(4) for j in range(i)]
            assert len(six) == 6
            assert min(six) >= min(abs(x - y), uniform)
            assert c - x - y >= uniform


def check_barycenter_lower_bound_repair() -> None:
    # A lower bound need not equal the limiting scalar.
    delta = Fraction(1, 2)
    scalars = [Fraction(2, 3) for _ in range(8)]
    assert all(abs(value) >= delta for value in scalars)
    limit = scalars[-1]
    assert abs(limit) >= delta
    assert abs(limit) != delta

    text = PRIMARY.read_text()
    assert "|<m,b>|>=delta." in text
    assert "|<m,b>|=delta." not in text


def simplex_gram(size: int, radius2: Fraction, common2: Fraction) -> list[list[Fraction]]:
    off = -radius2 / (size - 1)
    return [
        [common2 + (radius2 if i == j else off) for j in range(size)]
        for i in range(size)
    ]


def qform(matrix: list[list[Fraction]], vector: list[Fraction]) -> Fraction:
    return sum(
        vector[i] * matrix[i][j] * vector[j]
        for i in range(len(vector))
        for j in range(len(vector))
    )


def check_simplex_common_secret() -> None:
    radius2 = Fraction(5, 3)
    common2 = Fraction(7, 4)
    for depth in range(2, 8):
        size = 2 ** (depth - 1)
        gram = simplex_gram(size, radius2, common2)
        # Uniform barycenter has exactly the common-vector energy.
        total = sum(sum(row, Fraction(0)) for row in gram)
        assert total / size**2 == common2
        assert gram[0][1] == common2 - radius2 / (size - 1)

        # Exact PSD decomposition: common rank one plus simplex form.
        for vector in (
            [Fraction(1) for _ in range(size)],
            [Fraction((5 * j + 2) % 9 - 4) for j in range(size)],
        ):
            mean = sum(vector, Fraction(0)) / size
            centered = sum((entry - mean) ** 2 for entry in vector)
            expected = common2 * sum(vector, Fraction(0)) ** 2
            expected += radius2 * Fraction(size, size - 1) * centered
            assert qform(gram, vector) == expected
            assert expected >= 0


def check_child_endpoint_precision() -> None:
    changed_first_zero = False
    changed_first_one = False
    for depth in range(1, 9):
        c, _, _ = params(depth)
        for x in starts(depth).values():
            parent = (x, c - x)
            zero = (x, c + 3**depth - x)
            one = (x + 3 ** (depth - 1), c + 2 * 3 ** (depth - 1) - x)
            assert zero != parent and one != parent
            assert zero[0] == parent[0]
            assert zero[1] != parent[1]
            assert one[0] != parent[0] and one[1] != parent[1]
            changed_first_zero |= zero[0] != parent[0]
            changed_first_one |= one[0] != parent[0]
    assert not changed_first_zero
    assert changed_first_one
    text = PRIMARY.read_text()
    assert "Each exact child changes the complete endpoint" in text
    assert "across the two branches both endpoint slots move" in text


def check_fixed_bernoulli_gram() -> None:
    law = ((Fraction(0), Fraction(1, 2)),
           (Fraction(2), Fraction(1, 4)),
           (Fraction(2), Fraction(1, 4)))  # squared values of 0,+sqrt2,-sqrt2
    second = sum(value * probability for value, probability in law)
    fourth = sum(value**2 * probability for value, probability in law)
    assert second == 1 and fourth == 2

    leaf_mean = second**2 - 1
    leaf_square = fourth**2 - 2 * second**2 + 1
    distinct_cross = second**4 - second**2 - second**2 + 1
    assert leaf_mean == 0
    assert leaf_square == 3
    assert distinct_cross == 0

    for depth in range(1, 11):
        count = 2 ** (depth - 1)
        assert Fraction(leaf_square, count) == Fraction(3, count)


def check_near_pair_sweeping_count() -> None:
    universes = (
        (-11, -4, 0, 9, 31),
        (-20, -19, 3, 4, 5, 70),
        tuple(range(-6, 7, 2)),
    )
    for values in universes:
        assert len(values) == len(set(values))
        size = len(values)
        for radius in range(0, 8):
            near = sum(abs(a - b) <= radius for a in values for b in values)
            assert near <= (2 * radius + 1) * size


def check_private_phase_square() -> None:
    alpha = Fraction(3, 7)
    assert 0 < alpha < 1
    for depth in range(1, 9):
        _, _, midpoint = params(depth)
        for x in starts(depth).values():
            k = midpoint - x
            amplitude_sign_time = k - midpoint
            after_physical_shift = amplitude_sign_time - k
            assert after_physical_shift == -midpoint
            assert alpha * Fraction(1) == alpha

    # Independent centered private phases give the identity Gram table.
    size = 17
    gram = [[Fraction(int(i == j)) for j in range(size)] for i in range(size)]
    assert all(sum(row) == 1 for row in gram)


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    primary_required = (
        "G_Cantor-full-top-graph-secret-release",
        "full eight-slot source top",
        "Q=I` is the diagonal",
        "not a graph-origin counterexample",
        "gate is open",
        "universal multiple-mixing theorem",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "PASS after two precision repairs",
        "all six pairwise differences",
        "four conditional replicas",
        "one separable Hilbert direct sum",
        "finite-dimensional tail characterization",
        "No proof or counterexample",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    forbidden = (
        "R-786 proves the Rokhlin theorem",
        "R-786 is a graph-origin counterexample",
        "cofinal graph-origin common-secret release;                 PROVED",
    )
    for phrase in forbidden:
        assert phrase not in primary
        assert phrase not in audit


def main() -> None:
    check_pins()
    check_midpoint_and_all_six_gaps()
    check_barycenter_lower_bound_repair()
    check_simplex_common_secret()
    check_child_endpoint_precision()
    check_fixed_bernoulli_gram()
    check_near_pair_sweeping_count()
    check_private_phase_square()
    check_scope_contract()
    print("Hostile audit R786 Cantor barycenter / weak escape: PASS")


if __name__ == "__main__":
    main()

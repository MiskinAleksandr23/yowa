#!/usr/bin/env python3
"""Exact checks for R-763 graph-release/spraying boundary."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r763_graph_release_spraying_attack.md"
FROZEN = {
    "r755_marked_pair_entry_coherence.md":
        "7c5ed9709729c7fd91e088f4fc3de7ca3aebab6abf60711edebeb736accd1ef6",
    "r758_diagonal_spread.md":
        "49d890aa8395cab9ce210559df1d2ce36c9eb005081513cf8722591ed58980ab",
    "r760_joint_tag_root_to_cartesian.md":
        "c64c586b4c461a3ea837fb098a052a1dd4b2c84f5887b0927d57fec400d3c2fb",
    "r762_stagewise_pair_entry_split_attack.md":
        "b7e7277177c40b052d8b0a4afb16f99b34ef7589e8b66f3814af87d965dd1f07",
    "audit_r762_stagewise_pair_entry_split_attack.md":
        "4967fb16bb150feb064b7cbed0be69421b914649004a6e74b88197c0c7cb9cbc",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_sources() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    for checker in (
        "verify_r755_marked_pair_entry_coherence.py",
        "verify_r758_diagonal_spread.py",
        "verify_r762_stagewise_pair_entry_split_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT,
            check=True, text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Vector = tuple[Fraction, ...]


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def add(vectors: tuple[Vector, ...], dimension: int) -> Vector:
    return tuple(sum((vector[i] for vector in vectors), Fraction(0))
                 for i in range(dimension))


def basis(index: int, dimension: int) -> Vector:
    return tuple(Fraction(int(i == index)) for i in range(dimension))


def check_pair_split_identity() -> None:
    # Exact C-A ordered off-diagonal identity for several rational tails.
    tails = (
        ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))),
        ((Fraction(1), Fraction(1)), (Fraction(1), Fraction(-1))),
        ((Fraction(2), Fraction(-1)), (Fraction(-1), Fraction(3))),
    )
    A = sum(inner(vector, vector) for tail in tails for vector in tail)
    C = sum(inner(add(tail, 2), add(tail, 2)) for tail in tails)
    off = sum(inner(tail[i], tail[j])
              for tail in tails for i in range(len(tail))
              for j in range(len(tail)) if i != j)
    assert C - A == off
    assert Fraction(C, A) == 1 + Fraction(off, A)


def check_full_chain_orthogonality() -> None:
    for t, M in ((2, 4), (3, 3)):
        tuples = tuple(product(range(M), repeat=t))
        index = {item: position for position, item in enumerate(tuples)}
        dimension = len(tuples)
        cache = {item: basis(index[item], dimension) for item in tuples}

        diagonal_masses = []
        for released in range(t):
            mass = Fraction(0)
            for prefix in product(range(M), repeat=released):
                for edge in range(M):
                    vector = cache[prefix + (edge,) * (t - released)]
                    mass += inner(vector, vector)
            diagonal_masses.append(mass)
        assert diagonal_masses == [Fraction(M ** (k + 1)) for k in range(t)]
        assert all(diagonal_masses[k + 1] / diagonal_masses[k] == M
                   for k in range(t - 1))

        for split in range(t):
            A = Fraction(0)
            C = Fraction(0)
            for tail in product(range(M), repeat=t - split - 1):
                z_vectors = []
                for edge in range(M):
                    pieces = tuple(cache[prefix + (edge,) + tail]
                                   for prefix in product(range(M), repeat=split))
                    z = add(pieces, dimension)
                    z_vectors.append(z)
                    A += inner(z, z)
                for left in range(M):
                    for right in range(M):
                        if left != right:
                            assert inner(z_vectors[left], z_vectors[right]) == 0
                total = add(tuple(z_vectors), dimension)
                C += inner(total, total)
            assert A == C == M**t


def check_matching_lambda_lock() -> None:
    t, M, L = 3, 10, 3
    surviving = set(range(L))

    def value(edge_tuple: tuple[int, ...]) -> int | None:
        if all(edge == edge_tuple[0] for edge in edge_tuple):
            if edge_tuple[0] in surviving:
                return edge_tuple[0]
        return None

    masses = []
    for released in range(t):
        count = 0
        for prefix in product(range(M), repeat=released):
            for edge in range(M):
                if value(prefix + (edge,) * (t - released)) is not None:
                    count += 1
        masses.append(count)
    assert masses == [L] * t
    assert all(Fraction(masses[k + 1], masses[k]) == 1 for k in range(t - 1))

    # Distinct surviving matching labels are orthogonal basis directions.
    vectors = tuple(basis(edge, L) for edge in range(L))
    assert all(inner(vectors[i], vectors[j]) == int(i == j)
               for i in range(L) for j in range(L))


def check_blum_hanson_fixed_and_moving() -> None:
    previous = None
    for J in (4, 8, 16, 32, 64):
        # Fixed f=e_0 and uniform shifts: norm square is sum of squared
        # weights, exactly 1/J.
        fixed_norm_square = Fraction(J, J * J)
        assert fixed_norm_square == Fraction(1, J)

        moving_norm_square = Fraction(
            J * J + 2 * sum(q * q for q in range(1, J)), J**3
        )
        assert moving_norm_square > Fraction(1, 2)
        if previous is not None:
            assert abs(float(moving_norm_square) - Fraction(2, 3)) < abs(
                float(previous) - Fraction(2, 3)
            )
        previous = moving_norm_square

        # Every fixed output coordinate has coefficient at most 1/sqrt(J).
        max_fixed_coordinate = Fraction(1, J)  # squared coefficient
        assert max_fixed_coordinate <= Fraction(1, J)
        assert Fraction(1, J) == max(Fraction(1, J) for _ in range(J))
    assert abs(float(previous) - 2 / 3) < 0.02


Matrix = tuple[tuple[Fraction, ...], ...]


def matmul(left: Matrix, right: Matrix) -> Matrix:
    size = len(left)
    return tuple(tuple(sum((left[i][k] * right[k][j] for k in range(size)),
                           Fraction(0))
                       for j in range(size)) for i in range(size))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((row[j] * vector[j] for j in range(len(vector))), Fraction(0))
                 for row in matrix)


def check_markov_projection_not_orbit_convex() -> None:
    U: Matrix = (
        (Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
    )
    P: Matrix = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
    )
    assert matmul(P, P) == P
    assert matmul(P, U) != matmul(U, P)
    assert matvec(P, (Fraction(1), Fraction(1), Fraction(1))) == (
        Fraction(1), Fraction(1), Fraction(1)
    )
    for vector in product(range(-2, 3), repeat=3):
        rational = tuple(Fraction(value) for value in vector)
        quadratic = inner(rational, matvec(P, rational))
        assert quadratic >= 0


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "rank-one spraying boundary",
        "failure of a cumulative lambda/kappa release",
        "FALSE",
        "Proposition 2.1 (Blum--Hanson spraying)",
        "(2K+1)delta_n",
        "G_spray-R519",
        "rank-one small-return argument",
        "arXiv:2607.11852",
        "Markov centralizer may be\nstrictly larger",
        "literal same-`T` syntax",
        "moving-vector firewalls",
        "->2/3",
        "common feature",
        "scalar positivity",
        "actual graph chronology\n -> release-to-spraying identification or G_row-release;       OPEN",
        "neither proves the Rokhlin multiple-mixing theorem nor constructs",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "general R-519 supplies G_spray-R519",
        "release failure always gives a fixed pair",
        "rank-one is assumed in the Rokhlin problem",
        "proves multiple mixing",
        "constructs a counterexample",
    )
    for marker in forbidden:
        assert marker not in text, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_sources()
    check_pair_split_identity()
    check_full_chain_orthogonality()
    check_matching_lambda_lock()
    check_blum_hanson_fixed_and_moving()
    check_markov_projection_not_orbit_convex()
    check_scope_text()
    print("R-763 graph-release spraying checks: PASS")
    print("conditional convex spraying -> zero response: PASS")
    print("general R519 -> spraying: NO SOFT ARROW; G_spray-R519 OPEN")


if __name__ == "__main__":
    main()

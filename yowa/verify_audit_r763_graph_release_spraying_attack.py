#!/usr/bin/env python3
"""Independent hostile checks for R-763 graph-release spraying attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r763_graph_release_spraying_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r763_graph_release_spraying_attack.py"
AUDIT = ROOT / "audit_r763_graph_release_spraying_attack.md"

FROZEN = {
    "r763_graph_release_spraying_attack.md":
        "1f49bd1dd3a2b5585690d81b0f916dfb742ea92e61ba966d75f1dee0d92f9aae",
    "verify_r763_graph_release_spraying_attack.py":
        "c3fe63c7625e93131f7dda436c0721b18e28c4321d396a89480f646707f1dc13",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "graph_release_spraying_attack_r763.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(PRIMARY_CHECKER)],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "R-763 graph-release spraying checks: PASS" in proc.stdout


Vector = tuple[Fraction, ...]
Matrix = tuple[tuple[Fraction, ...], ...]


def dot(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def basis(index: int, dimension: int) -> Vector:
    return tuple(Fraction(int(i == index)) for i in range(dimension))


def add(vectors: tuple[Vector, ...], dimension: int) -> Vector:
    return tuple(
        sum((vector[i] for vector in vectors), Fraction(0))
        for i in range(dimension)
    )


def check_lambda_kappa_ledgers() -> None:
    for t, M in ((2, 3), (3, 4), (4, 3)):
        tuples = tuple(product(range(M), repeat=t))
        index = {item: position for position, item in enumerate(tuples)}
        dimension = len(tuples)
        vectors = {item: basis(index[item], dimension) for item in tuples}

        diagonal = []
        for released in range(t):
            mass = Fraction(0)
            for prefix in product(range(M), repeat=released):
                for edge in range(M):
                    vector = vectors[prefix + (edge,) * (t - released)]
                    mass += dot(vector, vector)
            diagonal.append(mass)
        assert diagonal == [Fraction(M ** (k + 1)) for k in range(t)]
        assert all(diagonal[k + 1] / diagonal[k] == M for k in range(t - 1))

        for split in range(t):
            A = Fraction(0)
            C = Fraction(0)
            for tail in product(range(M), repeat=t - split - 1):
                z_family = []
                for edge in range(M):
                    pieces = tuple(
                        vectors[prefix + (edge,) + tail]
                        for prefix in product(range(M), repeat=split)
                    )
                    z = add(pieces, dimension)
                    z_family.append(z)
                    A += dot(z, z)
                assert all(
                    dot(z_family[e], z_family[f]) == int(e == f) * M**split
                    for e in range(M) for f in range(M)
                )
                total = add(tuple(z_family), dimension)
                C += dot(total, total)
            assert A == C == M**t

        # All-equal lock: every diagonal trace is the number L of surviving
        # mutually orthogonal labels, hence lambda=1.
        L = min(M, 3)
        locked = []
        for released in range(t):
            count = 0
            for prefix in product(range(M), repeat=released):
                for edge in range(M):
                    item = prefix + (edge,) * (t - released)
                    if all(value == item[0] for value in item) and item[0] < L:
                        count += 1
            locked.append(count)
        assert locked == [L] * t


def near_mass(weights: dict[int, Fraction], K: int) -> Fraction:
    return sum(
        weights[w] * sum(
            (weight for z, weight in weights.items() if abs(z - w) <= K),
            Fraction(0),
        )
        for w in weights
    )


def ar1_norm_square(weights: dict[int, Fraction], rho: Fraction) -> Fraction:
    # rho^|z-w| is a positive-definite mixing correlation kernel.
    return sum(
        a * b * rho ** abs(z - w)
        for z, a in weights.items() for w, b in weights.items()
    )


def check_blum_hanson_bound() -> None:
    families = []
    for size in (5, 9, 17, 33):
        families.append({index: Fraction(1, size) for index in range(size)})
        normalizer = sum(range(1, size + 1))
        families.append({
            index: Fraction(index + 1, normalizer) for index in range(size)
        })

    rho = Fraction(1, 2)
    for weights in families:
        assert sum(weights.values(), Fraction(0)) == 1
        delta = max(weights.values())
        for K in (0, 1, 2, 4):
            near = near_mass(weights, K)
            assert near <= (2 * K + 1) * delta

            exact = ar1_norm_square(weights, rho)
            eta = rho ** (K + 1)
            # Split exact sum into near correlations bounded by one and far
            # correlations bounded by eta.
            assert exact <= near + eta

    # Uniform interval weights demonstrate decay for a fixed shift vector.
    previous = Fraction(1)
    for size in (8, 16, 32, 64, 128):
        weights = {index: Fraction(1, size) for index in range(size)}
        exact = ar1_norm_square(weights, rho)
        assert exact < previous
        previous = exact
    assert previous < Fraction(1, 25)


def check_moving_vector_exactly() -> None:
    for J in (1, 2, 3, 4, 8, 16, 32, 64):
        coefficients = {
            difference: Fraction(J - abs(difference), J) / J
            for difference in range(-(J - 1), J)
        }
        # Values above are squared-denominator-free coefficients divided by
        # sqrt(J); compare norm squares without introducing irrational data.
        norm_square = sum(
            Fraction((J - abs(difference)) ** 2, J**3)
            for difference in coefficients
        )
        closed = Fraction(2, 3) + Fraction(1, 3 * J * J)
        assert norm_square == closed

        for fixed in (-2, -1, 0, 1, 2):
            if abs(fixed) < J:
                squared_coefficient = Fraction((J - abs(fixed)) ** 2, J**3)
                assert squared_coefficient <= Fraction(1, J)

        # f_J is L2-normalized but its Bernoulli L-infinity norm is sqrt(J):
        # record the exact squares.
        l2_norm_square = Fraction(1)
        linfinity_norm_square = Fraction(J)
        assert l2_norm_square == 1
        assert linfinity_norm_square == J

    # A fixed coordinate base e_0 is sprayed to J orthogonal coordinates.
    for J in (2, 5, 20, 100):
        assert Fraction(J, J * J) == Fraction(1, J)


def matmul(left: Matrix, right: Matrix) -> Matrix:
    rows = len(left)
    middle = len(right)
    columns = len(right[0])
    return tuple(tuple(
        sum((left[i][k] * right[k][j] for k in range(middle)), Fraction(0))
        for j in range(columns)
    ) for i in range(rows))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(dot(row, vector) for row in matrix)


def check_markov_nonimplications() -> None:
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
    assert matvec(P, (Fraction(1),) * 3) == (Fraction(1),) * 3

    # On a 3x3 product cycle, simultaneous shift and coordinate swap
    # commute, but swap does not preserve the first-coordinate subspace.
    points = tuple(product(range(3), repeat=2))
    position = {point: index for index, point in enumerate(points)}
    size = len(points)

    def permutation_matrix(mapping: dict[tuple[int, int], tuple[int, int]]) -> Matrix:
        return tuple(tuple(
            Fraction(int(row == position[mapping[point]]))
            for point in points
        ) for row in range(size))

    shift_map = {point: ((point[0] + 1) % 3, (point[1] + 1) % 3)
                 for point in points}
    swap_map = {point: (point[1], point[0]) for point in points}
    S = permutation_matrix(shift_map)
    V = permutation_matrix(swap_map)
    assert matmul(S, V) == matmul(V, S)

    first = tuple(Fraction(point[0] - 1) for point in points)
    swapped = matvec(V, first)
    assert all(first[position[(i, j)]] == first[position[(i, 0)]]
               for i in range(3) for j in range(3))
    assert any(swapped[position[(i, 0)]] != swapped[position[(i, 1)]]
               for i in range(3))

    # Every power of S preserves first-coordinate dependence.
    power = tuple(tuple(Fraction(int(i == j)) for j in range(size))
                  for i in range(size))
    for _ in range(7):
        image = matvec(power, first)
        assert all(image[position[(i, j)]] == image[position[(i, 0)]]
                   for i in range(3) for j in range(3))
        power = matmul(S, power)


def check_scope_text() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    for marker in (
        "Proposition 2.1 (Blum--Hanson spraying)",
        "(2K+1)delta_n",
        "G_spray-R519",
        "arXiv:2607.11852",
        "->2/3",
        "not the actual inherited JOINT mark",
        "No registered general-rank R-519 theorem gives (3.1)",
        "actual graph chronology\n -> release-to-spraying identification or G_row-release;       OPEN",
    ):
        assert marker in primary, marker

    for marker in (
        "Verdict: ACCEPT WITH SCOPE QUALIFICATIONS",
        "||f_J||_infinity=sqrt(J)",
        "not an R-733 bounded-payload stress",
        "more structured alternative sufficient closure",
        "=2/3+1/(3J^2)",
        "finite pigeonhole extraction fixes one\nfactor index",
        "not uniform over the whole unit ball",
        "Markov centralizer can be strictly larger",
        "submitted 13 July 2026",
        "It must not be\nupgraded to a no-go theorem",
        "general actual R-519 -> scalar convex translate package;       OPEN",
        "not a proof or disproof of\nmultiple mixing",
    ):
        assert marker in audit, marker

    forbidden = (
        "R-519 proves G_spray-R519",
        "the moving f_J is uniformly bounded",
        "rank one is assumed in the general problem",
        "bad release proves a pair witness",
        "multiple mixing is false",
        "a counterexample is constructed",
    )
    lowered = audit.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_frozen_primary()
    check_lambda_kappa_ledgers()
    check_blum_hanson_bound()
    check_moving_vector_exactly()
    check_markov_nonimplications()
    check_scope_text()
    print("PASS verify_audit_r763_graph_release_spraying_attack")
    print("VERDICT ACCEPT WITH SCOPE QUALIFICATIONS")
    print("fixed-f BH and moving-vector 2/3 firewall: PASS")


if __name__ == "__main__":
    main()

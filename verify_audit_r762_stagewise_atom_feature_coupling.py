#!/usr/bin/env python3
"""Independent hostile checks for R-762 stagewise atom-feature coupling."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r762_stagewise_atom_feature_coupling.md"
PRIMARY_CHECKER = ROOT / "verify_r762_stagewise_atom_feature_coupling.py"
AUDIT = ROOT / "audit_r762_stagewise_atom_feature_coupling.md"

FROZEN = {
    "r762_stagewise_atom_feature_coupling.md":
        "e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77",
    "verify_r762_stagewise_atom_feature_coupling.py":
        "bcd959cc905e08f97bd903cd84e39b2834e595a46c41851b80347d6086a39521",
}


Vector = tuple[Fraction, ...]
Matrix = tuple[tuple[Fraction, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dot(left: Vector, right: Vector) -> Fraction:
    assert len(left) == len(right)
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(dot(row, vector) for row in matrix)


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "stagewise_atom_feature_coupling_r762.sha256"],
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
    assert "stagewise atom-feature coupling checks: PASS" in proc.stdout


def fair_cross_chart(q: Fraction) -> tuple[Matrix, Matrix]:
    assert 0 <= q <= Fraction(1, 2)
    joint = (
        (q, Fraction(1, 2) - q),
        (Fraction(1, 2) - q, q),
    )
    chart = tuple(tuple(2 * entry for entry in row) for row in joint)
    return joint, chart


def check_full_binary_coupling_segment() -> None:
    constant = (Fraction(1), Fraction(1))
    centered = (Fraction(1), Fraction(-1))

    for numerator in range(21):
        q = Fraction(numerator, 40)
        joint, chart = fair_cross_chart(q)
        assert tuple(sum(row, Fraction(0)) for row in joint) == (
            Fraction(1, 2), Fraction(1, 2)
        )
        assert tuple(
            sum((joint[row][column] for row in range(2)), Fraction(0))
            for column in range(2)
        ) == (Fraction(1, 2), Fraction(1, 2))

        assert matvec(chart, constant) == constant
        centered_eigenvalue = 4 * q - 1
        assert matvec(chart, centered) == tuple(
            centered_eigenvalue * value for value in centered
        )
        assert -1 <= centered_eigenvalue <= 1

        # For a unit centered direction, the response is 4q-1.  The
        # unnormalized vector used here has norm squared two.
        response = dot(centered, matvec(chart, centered)) / 2
        assert response == centered_eigenvalue

        # Direct contraction check on an exact rational grid.
        for left, right in product(range(-5, 6), repeat=2):
            vector = (Fraction(left, 3), Fraction(right, 4))
            image = matvec(chart, vector)
            assert dot(image, image) <= dot(vector, vector)

    cases = {
        Fraction(1, 2): Fraction(1),
        Fraction(1, 4): Fraction(0),
        Fraction(0): Fraction(-1),
    }
    for q, expected in cases.items():
        _, chart = fair_cross_chart(q)
        assert dot(centered, matvec(chart, centered)) / 2 == expected

    assert fair_cross_chart(Fraction(1, 2))[1] == (
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(1)),
    )
    assert fair_cross_chart(Fraction(1, 4))[1] == (
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(1, 2)),
    )
    assert fair_cross_chart(Fraction(0))[1] == (
        (Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(0)),
    )


def mean(values: tuple[int | Fraction, ...]) -> Fraction:
    return sum((Fraction(value) for value in values), Fraction(0)) / len(values)


def check_shared_anchor_majority_exactly() -> None:
    for N in (1, 3, 5, 7, 9):
        configurations = tuple(product((-1, 1), repeat=N))
        sums = tuple(sum(configuration) for configuration in configurations)
        assert all(total != 0 for total in sums)
        labels = tuple(1 if total > 0 else -1 for total in sums)
        assert mean(labels) == 0

        expected_abs = mean(tuple(abs(total) for total in sums))
        beta = expected_abs / N
        c_square = expected_abs * expected_abs / N
        assert c_square == N * beta * beta
        assert c_square <= 1

        # Conditional projections onto the two majority atoms.
        for word in range(N):
            correlation = mean(tuple(
                configuration[word] * label
                for configuration, label in zip(configurations, labels)
            ))
            assert correlation == beta
            for sign in (-1, 1):
                conditional = mean(tuple(
                    configuration[word]
                    for configuration, label in zip(configurations, labels)
                    if label == sign
                ))
                assert conditional == sign * beta

        for left, right in product(range(N), repeat=2):
            bare = mean(tuple(
                configuration[left] * configuration[right]
                for configuration in configurations
            ))
            assert bare == int(left == right)
            projected = beta * beta
            residual = bare - projected
            assert bare == projected + residual
            if left != right:
                assert residual == -beta * beta

        # Residual Gram eigenvalues: one on the centered word subspace and
        # 1-c_N^2 on the constant direction.
        assert 1 - c_square >= 0

        bare_flat = mean(tuple(Fraction(total * total, N) for total in sums))
        bare_diagonal = Fraction(1)
        grouped_flat = c_square
        grouped_diagonal = beta * beta
        residual_flat = bare_flat - grouped_flat
        residual_diagonal = bare_diagonal - grouped_diagonal

        E_bare = bare_flat - bare_diagonal
        E_grouped = grouped_flat - grouped_diagonal
        E_residual = residual_flat - residual_diagonal
        assert bare_flat == 1
        assert E_bare == 0
        assert E_grouped == c_square * Fraction(N - 1, N)
        assert E_residual == -E_grouped
        assert E_bare == E_grouped + E_residual
        if N == 1:
            assert E_grouped == 0
        else:
            assert E_grouped > 0


def check_independent_anchor_density() -> None:
    catalogues = (
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        (Fraction(1, 10), Fraction(2, 10), Fraction(3, 10), Fraction(4, 10)),
    )
    for masses in catalogues:
        assert sum(masses, Fraction(0)) == 1
        unweighted = tuple(mass * mass for mass in masses)
        assert sum(unweighted, Fraction(0)) < 1
        reweighted = tuple(square / mass for square, mass in zip(unweighted, masses))
        assert reweighted == masses
        assert sum(reweighted, Fraction(0)) == 1


def check_recursive_limit_quantifier() -> None:
    # Diagonal convergence is not the ordered recursive limit used in the
    # proof: phi(n,n)=1, while lim_a lim_b phi(a,b)=0.
    def phi(first: int, second: int) -> Fraction:
        return Fraction(int(second <= first))

    assert all(phi(index, index) == 1 for index in range(1, 100))
    for first in range(1, 30):
        assert all(phi(first, second) == 0
                   for second in range(first + 1, first + 20))
    ordered_limit = Fraction(0)
    diagonal_limit = Fraction(1)
    assert ordered_limit != diagonal_limit

    # Recursive tail selection can realize the ordered limit after an
    # arbitrary first coordinate and arbitrary external second threshold.
    for first in range(1, 50):
        for threshold in (0, 10, 100):
            second = max(first, threshold) + 1
            assert phi(first, second) == ordered_limit


def check_proposition_constant_and_depth_diagonal() -> None:
    # Exhaustively check the 2R epsilon perturbation estimate on a rational
    # grid whenever all four required norm/error constraints hold.
    R = Fraction(2)
    epsilon = Fraction(1, 2)
    grid = tuple(Fraction(value, 2) for value in range(-2, 3))
    checked = 0
    for coordinates in product(grid, repeat=8):
        v_left = coordinates[0:2]
        v_right = coordinates[2:4]
        phi_left = coordinates[4:6]
        phi_right = coordinates[6:8]
        error_left = tuple(x - y for x, y in zip(phi_left, v_left))
        error_right = tuple(x - y for x, y in zip(phi_right, v_right))
        if dot(v_left, v_left) > R * R:
            continue
        if dot(v_right, v_right) > R * R:
            continue
        if dot(phi_left, phi_left) > R * R:
            continue
        if dot(phi_right, phi_right) > R * R:
            continue
        if dot(error_left, error_left) > epsilon * epsilon:
            continue
        if dot(error_right, error_right) > epsilon * epsilon:
            continue
        defect = abs(dot(phi_left, phi_right) - dot(v_left, v_right))
        assert defect <= 2 * R * epsilon
        checked += 1
    assert checked > 1000

    # Explicit depth diagonal behind c-o(1).
    c = Fraction(3, 5)
    R = Fraction(7, 4)
    for depth in range(10, 100):
        epsilon_d = Fraction(1, depth)
        delta_d = Fraction(1, depth * depth)
        lower = c - 2 * R * epsilon_d - delta_d
        error = c - lower
        assert error == 2 * R / depth + Fraction(1, depth * depth)
        if depth >= 20:
            assert lower > 0


def check_primary_repairs_and_scope() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    wrong_references = tuple(
        line for line in primary.splitlines()
        if "satisfy (2.5)" in line or "cross chart (2.5)" in line
    )
    assert wrong_references == ()
    assert "Re <z_L,Sz_R> >= c_0.                               (2.6)" in primary
    assert "S^opp=[[0,1],[1,0]],             <z,S^opp z>=-1.     (2.5)" in primary
    assert "actual cross charts satisfy (2.6)" in primary
    assert "positive response-weighted cross chart (2.6)" in primary
    for marker in (
        "recursive norm-tail maps",
        "after every already selected prefix",
        "Let `epsilon_d>0` be any prescribed sequence tending to zero",
        "Re K_d >= c-2R epsilon_d-delta_d",
        "error budget `epsilon_d/d`",
        "Telescoping the `d` successive norm-tail increments",
    ):
        assert marker in primary, marker

    for marker in (
        "Verdict: ACCEPT AFTER REVISION",
        "The central negative result is correct",
        "current frozen revision has made both repairs",
        "response +1",
        "response  0",
        "response -1",
        "E_bare=E_grouped+E_residual",
        "Correct recursive hypothesis",
        "Re K_d>=c-2R epsilon-delta_d",
        "conditional theorem",
        "G_split OPEN",
        "no audited defect remains",
        "No proof or counterexample for multiple mixing",
    ):
        assert marker in audit, marker

    for marker in (
        "strictly weaker than full `G_feat`",
        "not a counterexample to multiple mixing",
        "no stress is claimed\nto be the actual R-425 adjacent swap",
        "No statement here proves or disproves multiple mixing",
        "G_split OPEN",
    ):
        assert marker in primary, marker

    forbidden_audit_claims = (
        "Proposition 5.1 is false",
        "multiple mixing is false",
        "graph counterexample is constructed",
        "G_stage-cross is proved",
        "G_split is proved",
    )
    lowered = audit.lower()
    for marker in forbidden_audit_claims:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_frozen_primary()
    check_full_binary_coupling_segment()
    check_shared_anchor_majority_exactly()
    check_independent_anchor_density()
    check_recursive_limit_quantifier()
    check_proposition_constant_and_depth_diagonal()
    check_primary_repairs_and_scope()
    print("PASS verify_audit_r762_stagewise_atom_feature_coupling")
    print("VERDICT ACCEPT AFTER REVISION")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic exact checks for R-900.

The checker verifies finite shadows of the top-parity product-face model,
finite common support, conditional-expectation strictness, the replica LLN,
posterior maximal correlations, diagonal tensor rank, and the distinction
between independent-root and shared-root products.

It does not prove or disprove chronology-specific finite-pure extraction
for a mixing zero-entropy same-T graph cluster, any strict Schur release,
universal multiple mixing, or Rokhlin's problem.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r900_replica_rank_one_extraction_attack.md"

PINNED = {
    "shared_source_replica_purification_attack_repaired_r890.sha256":
        "bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
    "audit_cartesian_power_noise_stability_r882.sha256":
        "220f89187a047c32e30ee7822c380cf6b7c529b53fdbc74cc196ff2eab0ea265",
    "current_direct_scalar_route_dependency_audit_r881.sha256":
        "695f97382b0e41bbde52efa3d265a50297d7c5c3c803efbbd30bb3880480687e",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def parity_kernel(s: int, rho: F, root: int):
    law = {
        row: F(1, 2**s) * (1 + rho * root * prod(row))
        for row in product((-1, 1), repeat=s)
    }
    assert sum(law.values(), F(0)) == 1
    assert all(mass > 0 for mass in law.values())
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_all_product_faces() -> None:
    for s in (2, 3, 4, 5):
        rho = F(s, 2 * s + 3)
        joint = {}
        for root in (-1, 1):
            kernel = parity_kernel(s, rho, root)
            for row, mass in kernel.items():
                joint[(root,) + row] = F(1, 2) * mass
        assert sum(joint.values(), F(0)) == 1

        labels = tuple(range(s + 1))
        # Every proper subset of root plus all s remote cells is fair
        # product.  This includes every proper root/remote face.
        for size in range(s + 1):
            for selected in combinations(labels, size):
                got = marginal(joint, selected)
                assert len(got) == 2**size
                assert all(mass == F(1, 2**size)
                           for mass in got.values())

        # The complete remote marginal is also mu^s.
        remote = marginal(joint, tuple(range(1, s + 1)))
        assert len(remote) == 2**s
        assert all(mass == F(1, 2**s) for mass in remote.values())

        # Disintegrated proper remote faces are product for each root.
        for root in (-1, 1):
            kernel = parity_kernel(s, rho, root)
            for size in range(s):
                for selected in combinations(tuple(range(s)), size):
                    got = marginal(kernel, selected)
                    assert len(got) == 2**size
                    assert all(mass == F(1, 2**size)
                               for mass in got.values())

            response = sum((mass * prod(row)
                            for row, mass in kernel.items()), F(0))
            assert response == rho * root


def packet_law(rows: int, rho: F, root: int):
    """Conditional law of H_ell=A D_ell in the parity channel."""
    law = {}
    for hs in product((-1, 1), repeat=rows):
        mass = prod((F(1 + rho * root * h, 2) for h in hs),
                    start=F(1))
        law[hs] = mass
    assert sum(law.values(), F(0)) == 1
    assert all(mass > 0 for mass in law.values())
    return law


def check_finite_common_support_and_boolean_distillation() -> None:
    rho = F(2, 5)
    rows = 2
    plus = packet_law(rows, rho, 1)
    minus = packet_law(rows, rho, -1)
    points = tuple(plus)
    assert set(plus) == set(minus)
    assert all(plus[p] > 0 and minus[p] > 0 for p in points)

    # Exhaust every Boolean hash on two observed packet signs.  Equality
    # in the conditional-expectation contraction occurs only for the two
    # constant hashes.  This is a finite shadow of Theorem 2.1.
    equality_hashes = 0
    for outputs in product((-1, 1), repeat=len(points)):
        values = dict(zip(points, outputs))
        mean_plus = sum((plus[p] * values[p] for p in points), F(0))
        mean_minus = sum((minus[p] * values[p] for p in points), F(0))
        response_norm2 = (mean_plus**2 + mean_minus**2) / 2
        input_norm2 = F(1)
        assert response_norm2 <= input_norm2
        if response_norm2 == input_norm2:
            equality_hashes += 1
            assert len(set(outputs)) == 1
    assert equality_hashes == 2

    # Every nonempty root-blind postselection event has positive mass under
    # both roots; restriction cannot separate their supports.
    for mask in range(1, 1 << len(points)):
        event = tuple(points[index] for index in range(len(points))
                      if mask & (1 << index))
        assert sum((plus[p] for p in event), F(0)) > 0
        assert sum((minus[p] for p in event), F(0)) > 0


def posterior_correlation2(rows: int, rho: F) -> F:
    plus = packet_law(rows, rho, 1)
    minus = packet_law(rows, rho, -1)
    total = F(0)
    for point in plus:
        mixture = (plus[point] + minus[point]) / 2
        posterior = (plus[point] - minus[point]) / (
            plus[point] + minus[point]
        )
        assert -1 < posterior < 1
        total += mixture * posterior**2
    return total


def check_replica_lln_and_maximal_correlation() -> None:
    rho = F(2, 5)
    theta = rho * rho
    previous_q2 = F(-1)
    for rows in range(1, 9):
        joint = {}
        for root in (-1, 1):
            for hs, mass in packet_law(rows, rho, root).items():
                joint[(root,) + hs] = mass / 2

        average = lambda point: sum(point[1:], F(0)) / rows
        input_norm2 = sum((mass * average(point)**2
                           for point, mass in joint.items()), F(0))
        expected = theta + (1 - theta) / rows
        assert input_norm2 == expected

        for root in (-1, 1):
            response = sum((2 * mass * average(point)
                            for point, mass in joint.items()
                            if point[0] == root), F(0))
            assert response == rho * root

        ratio2 = theta / input_norm2
        assert ratio2 < 1
        if rows > 1:
            assert ratio2 > theta / (theta + (1 - theta) / (rows - 1))

        q2 = posterior_correlation2(rows, rho)
        assert q2 < 1
        assert q2 > previous_q2
        previous_q2 = q2
        if rows == 1:
            assert q2 == theta


def matrix_rank(matrix: list[list[F]]) -> int:
    matrix = [row[:] for row in matrix]
    height = len(matrix)
    width = len(matrix[0]) if height else 0
    rank = 0
    for column in range(width):
        pivot = next((row for row in range(rank, height)
                      if matrix[row][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][column]
        matrix[rank] = [entry / scale for entry in matrix[rank]]
        for row in range(height):
            if row == rank:
                continue
            scale = matrix[row][column]
            matrix[row] = [left - scale * right
                           for left, right in zip(matrix[row], matrix[rank])]
        rank += 1
    return rank


def check_diagonal_tensor_rank() -> None:
    catalogues = (
        (F(1),),
        (F(1), F(2)),
        (F(1), F(0), F(-3), F(0)),
        tuple(F(index - 3, 7) for index in range(7)),
    )
    for coefficients in catalogues:
        matrix = [
            [coefficient if row == column else F(0)
             for column, coefficient in enumerate(coefficients)]
            for row in range(len(coefficients))
        ]
        support = sum(coefficient != 0 for coefficient in coefficients)
        assert matrix_rank(matrix) == support
        assert (support == 1) == (matrix_rank(matrix) == 1)

    for rows in range(1, 10):
        average = tuple(F(1, rows) for _ in range(rows))
        matrix = [[average[row] if row == column else F(0)
                   for column in range(rows)] for row in range(rows)]
        assert matrix_rank(matrix) == rows


def check_cartesian_vs_relative() -> None:
    rho = F(2, 5)
    previous_relative = F(0)
    for rows in range(1, 7):
        # Independent-root product channel: nonconstant tensor sectors have
        # singular values rho^k, and the maximum is always rho.
        sector_values = []
        for active in product((0, 1), repeat=rows):
            if not any(active):
                continue
            sector_values.append(rho ** sum(active))
        assert max(sector_values) == rho
        assert rho**rows <= rho

        # Shared-root relative replicas accumulate information about one
        # root bit and approach, but do not attain, one at finite arity.
        relative = posterior_correlation2(rows, rho)
        assert previous_relative < relative < 1
        previous_relative = relative


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "SHARP FINITE COMMON-SUPPORT NO-DISTILLATION THEOREM",
        "||F||_2^2-||K_QF||_2^2",
        "P_+^(tensor m) ~ P_-^(tensor m)",
        "subset of `(A,Y_1,...,Y_s)` is independent fair product",
        "P_+^(tensor infinity)` and `P_-^(tensor infinity)` are mutually singular",
        "Schmidt-rank(L_c)=CP-rank(L_c)=r",
        "G_same-T-finite-pure-common-factor-singularization(s)",
        "No such chronological singularization is proved here",
        "not a dynamical counterexample",
        "possible chronological singularization is exactly the extra open content",
    )
    # The exact final wording uses the same scope claim without allowing a
    # same-T impossibility conclusion.
    for phrase in required[:-1]:
        assert phrase in text, phrase
    assert "Whether zero entropy and coherence of all powers of one `T` force" in text
    assert "its negation for graph clusters" in text

    forbidden = (
        "same-one-`T` finite-pure extraction is impossible",
        "zero entropy implies finite no-distillation",
        "universal multiple mixing;                      PROVED",
        "Rokhlin's theorem;                              PROVED",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_all_product_faces()
    check_finite_common_support_and_boolean_distillation()
    check_replica_lln_and_maximal_correlation()
    check_diagonal_tensor_rank()
    check_cartesian_vs_relative()
    check_report_scope()
    print("R-900 exact checks: PASS")
    print("Finite common-support no-distillation: PROVED (abstract channel)")
    print("Same-one-T chronological finite-pure extraction: OPEN")


if __name__ == "__main__":
    main()

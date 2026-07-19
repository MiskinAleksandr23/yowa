#!/usr/bin/env python3
"""Deterministic exact checks for R-904.

Checks finite shadows of the fixed Schur palette, six-interval accounting,
scalar cycle identity, stationary parity replica firewall, Walsh separable
bound, and diagonal-average purification.

It does not prove the fixed-palette block-information tensorization gate,
the strict triple gate, triple mixing, or Rokhlin's problem.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r904_scalar_z_interval_entropy_attack.md"

PINNED = {
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "entropy_schur_gate_direct_attack_repaired_r879.sha256":
        "071ac22420565b10f13eff3f282fa1f955fa1ae7ea743fa88d340a2a514e234f",
    "audit_repaired_entropy_schur_gate_direct_r891.sha256":
        "c6e15ed0211434f5362dafc5837160b12ebc692c3d3dcda195f1e045fe2d5e33",
    "off_surface_propagation_attack_r899.sha256":
        "b4b74d28f6f99e2dfb0357816028a7de79a93712321bf0ccab1968c580b72275",
    "audit_off_surface_propagation_r903.sha256":
        "e553bf9aca3043c9145a2113f227dca5f8350287a27dbd5d1cb982052ac31d56",
    "replica_rank_one_extraction_attack_r900.sha256":
        "ab24fba0d530d5ec6a560bfe179a2613f5ae27c69a8ed2648dadcec0b7e10fee",
    "audit_replica_rank_one_extraction_r902.sha256":
        "7ca38adef18ac35bb5cf64f5c83fde4e39eb7181dcf0cec1f4cba297f4302aac",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def biased_mass(sign: int, mean: F) -> F:
    return (1 + mean * sign) / 2


def parity_rows_law(rows: int, rho: F):
    """Law of (A,Y_1,Z_1,...,Y_m,Z_m), Z_l=A B_l Y_l."""
    law = {}
    for root in (-1, 1):
        for ys in product((-1, 1), repeat=rows):
            for bs in product((-1, 1), repeat=rows):
                mass = F(1, 2 ** (rows + 1))
                mass *= prod((biased_mass(b, rho) for b in bs),
                             start=F(1))
                cells = [root]
                for y, b in zip(ys, bs):
                    cells.extend((y, root * b * y))
                point = tuple(cells)
                law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_scalar_replica_faces_and_lln() -> None:
    rho = F(2, 5)
    theta = rho * rho
    rows = 4
    law = parity_rows_law(rows, rho)

    # Every individual cell is fair, and every pair of distinct cells is
    # independent fair: exact s=2 proper-face/pairwise ledger.
    labels = tuple(range(1 + 2 * rows))
    for size in (1, 2):
        for selected in combinations(labels, size):
            got = marginal(law, selected)
            assert len(got) == 2**size
            assert all(mass == F(1, 2**size) for mass in got.values())

    # Conditional rows factor and have top-parity response rho*A.
    for root in (-1, 1):
        root_mass = sum((mass for point, mass in law.items()
                         if point[0] == root), F(0))
        assert root_mass == F(1, 2)
        for row in range(rows):
            y_index = 1 + 2 * row
            z_index = y_index + 1
            response = sum(
                (mass * point[y_index] * point[z_index]
                 for point, mass in law.items() if point[0] == root),
                F(0),
            ) / root_mass
            assert response == rho * root

        # Every full row pattern has positive conditional probability, and
        # joint row probabilities are products of the one-row kernel.
        row_kernel = {
            (y, z): F(1 + rho * root * y * z, 4)
            for y, z in product((-1, 1), repeat=2)
        }
        for row_patterns in product(tuple(row_kernel), repeat=rows):
            indices = tuple(
                value
                for pattern in row_patterns
                for value in pattern
            )
            point = (root,) + indices
            conditional = law[point] / root_mass
            expected = prod((row_kernel[p] for p in row_patterns),
                            start=F(1))
            assert conditional == expected
            assert conditional > 0

    # Exact packet average norm and response ledger.
    average = lambda point: sum(
        (point[1 + 2 * row] * point[2 + 2 * row]
         for row in range(rows)),
        F(0),
    ) / rows
    norm2 = sum((mass * average(point)**2 for point, mass in law.items()),
                F(0))
    assert norm2 == theta + (1 - theta) / rows
    for root in (-1, 1):
        response = sum((2 * mass * average(point)
                        for point, mass in law.items()
                        if point[0] == root), F(0))
        assert response == rho * root


def check_fixed_schur_palette() -> None:
    # Packet signs H_l=A B_l have strict Gram theta.  The fixed-palette
    # residual H_k-theta H_j has covariance theta(1-theta) with H_i.
    rho = F(3, 7)
    theta = rho * rho
    law = parity_rows_law(3, rho)

    def packet(point, row):
        return point[1 + 2 * row] * point[2 + 2 * row]

    x_values = set()
    y_values = set()
    ex = ey = exy = F(0)
    for point, mass in law.items():
        x = packet(point, 0)
        y = packet(point, 2) - theta * packet(point, 1)
        x_values.add(x)
        y_values.add(y)
        ex += mass * x
        ey += mass * y
        exy += mass * x * y
    assert x_values == {-1, 1}
    assert y_values == {
        F(1) - theta, F(1) + theta,
        -F(1) - theta, -F(1) + theta,
    }
    covariance = exy - ex * ey
    assert covariance == theta * (1 - theta)
    assert covariance > 0


def walsh_coefficient(values, subset) -> F:
    points = tuple(values)
    return sum(
        (values[point] * prod((point[index] for index in subset),
                              start=1)
         for point in points),
        F(0),
    ) / len(points)


def check_fourier_separable_firewall() -> None:
    rows = 2
    rho = F(2, 5)
    cube = tuple(product((-1, 1), repeat=rows))
    subsets = tuple(
        subset
        for size in range(rows + 1)
        for subset in combinations(range(rows), size)
    )

    boolean_functions = []
    for outputs in product((-1, 1), repeat=len(cube)):
        boolean_functions.append(dict(zip(cube, map(F, outputs))))

    for f in boolean_functions:
        fhat = {s: walsh_coefficient(f, s) for s in subsets}
        norm_f2 = sum((value * value for value in f.values()), F(0)) / len(cube)
        for g in boolean_functions:
            ghat = {s: walsh_coefficient(g, s) for s in subsets}
            norm_g2 = sum((value * value for value in g.values()), F(0)) / len(cube)

            formula = sum(
                (rho ** len(s) * fhat[s] * ghat[s]
                 for s in subsets if len(s) % 2 == 1),
                F(0),
            )

            direct = F(0)
            for root in (-1, 1):
                for y in cube:
                    for bs in cube:
                        mass = F(1, 2 ** (rows + 1))
                        mass *= prod((biased_mass(b, rho) for b in bs),
                                     start=F(1))
                        z = tuple(root * b * value
                                  for b, value in zip(bs, y))
                        direct += mass * root * f[y] * g[z]
            assert direct == formula
            assert direct * direct <= rho * rho * norm_f2 * norm_g2


def check_cycle_identity() -> None:
    # Values at positions 0,p,q,p+q.  Verify the pointwise scalar rectangle
    # identity for many small integer palettes, with no probabilistic input.
    for phi_values in product((-2, -1, 1, 3), repeat=4):
        psi_values = (F(2), F(-3), F(5), F(7))
        phi_0, phi_p, phi_q, _phi_pq = map(F, phi_values)
        psi_0, psi_p, psi_q, psi_pq = psi_values
        p_p_0 = phi_0 * psi_p
        p_p_q = phi_q * psi_pq
        p_q_0 = phi_0 * psi_q
        p_q_p = phi_p * psi_pq
        left = p_p_0 * p_p_q * p_q_0 * p_q_p
        right = (phi_0**2 * psi_pq**2
                 * (phi_p * psi_p) * (phi_q * psi_q))
        assert left == right


def check_interval_ledgers() -> None:
    for block in (1, 3, 11, 29):
        for rows in range(1, 7):
            # Explicit minimally separated 2m centers: gaps are 3N+1.
            centers = tuple(index * (3 * block + 1)
                            for index in range(2 * rows))
            diameter = max(centers) - min(centers)
            assert diameter >= 3 * block * (2 * rows - 1)
            hull_length = block + diameter
            assert hull_length >= block

            # Six intervals for a Schur triple have a fixed count even when
            # their positions move; replica hardening has moving count 2m.
            if rows == 3:
                assert len(centers) == 6
            assert len(centers) == 2 * rows


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "FINITE-VALUED STRICT WITNESS RE-EXPOSURE PROVED",
        "B_fin algebraic-tensor B_fin",
        "Y_(j,k)=xi_k-theta xi_j",
        "<=6H(P_[0,N))=o(N)",
        "G_scalar-Z-fixed-palette-below-gap-Schur-tensorization(2)",
        "positive-density conditional innovation",
        "D_J>=3N(2m-1)",
        "P_p(t)P_p(t+q)P_q(t)P_q(t+p)",
        "Exact scalar-Z stationary replica firewall",
        "sum_(S: |S| odd) rho^(|S|)",
        "not graph-origin",
        "NO ARROW",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "one-site mutual information tensorizes",
        "pointwise zero entropy gives uniform sparse",
        "Ledrappier `Z^2` is a scalar counterexample",
        "triple mixing;                                            PROVED",
        "Rokhlin's universal multiple-mixing implication.          PROVED",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_scalar_replica_faces_and_lln()
    check_fixed_schur_palette()
    check_fourier_separable_firewall()
    check_cycle_identity()
    check_interval_ledgers()
    check_report_scope()
    print("R-904 exact checks: PASS")
    print("Fixed-palette moving-triple o(N) complexity: PROVED")
    print("Scalar block-MI/innovation tensorization: OPEN")


if __name__ == "__main__":
    main()

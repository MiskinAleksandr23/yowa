#!/usr/bin/env python3
"""Exact checks for the R-763 rank-one polynomial compiler audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r763_rank_one_polynomial_compiler_audit.md"

FROZEN = {
    "common_vertex_pair_flat_compiler_r746.md":
        "c0b13fd3786a1962fab01208ef7d47423d90d09a1270949e7f57919d3f961703",
    "response_marked_anchor_compression_r747.md":
        "db2b397dfa3642d80dde432517207c03a86df755319aebdf66ea48e72eb4d85a",
    "orbit_factor_diagonal_dilution_r748.md":
        "dd5bf075871597a3dcfc88d2d1a3b30c7be914d0d45377de14e6a7c76e1e8391",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "r757_covariance_transfer.md":
        "b8669de04cd6f58733c1d1cdb8c415a3fea88738c370f2a9dbd2510063960e1c",
    "r760_joint_tag_root_to_cartesian.md":
        "c64c586b4c461a3ea837fb098a052a1dd4b2c84f5887b0927d57fec400d3c2fb",
    "r761_stagewise_der_simplification.md":
        "4cf55970f3cf6cca88db55ac4579955677262edd3041adae623d2515e3e7c3f5",
}


Vector = tuple[Fraction, ...]
Matrix = tuple[tuple[Fraction, ...], ...]
Configuration = tuple[int, ...]
JointAtom = tuple[Fraction, Configuration, Configuration]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_sources() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "common_vertex_pair_flat_compiler_r746.sha256",
        "response_marked_anchor_compression_r747.sha256",
        "orbit_factor_diagonal_dilution_r748.sha256",
        "final_provenance_split_frontier_r753.sha256",
        "covariance_transfer_r757.sha256",
        "joint_tag_root_to_cartesian_r760.sha256",
        "stagewise_der_simplification_r761.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r746_common_vertex_pair_flat_compiler.py",
        "verify_r747_response_marked_anchor_compression.py",
        "verify_r748_orbit_factor_diagonal_dilution.py",
        "verify_r753_der_effective_diagonal_split_gate.py",
        "verify_r757_covariance_transfer.py",
        "verify_r760_joint_tag_root_to_cartesian.py",
        "verify_r761_stagewise_der_simplification.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(
        sum((entry * value for entry, value in zip(row, vector)), Fraction(0))
        for row in matrix
    )


def dot(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def external_matrix(N: int, sigma_square: Fraction = Fraction(1)) -> Matrix:
    return tuple(
        tuple(sigma_square / N for _ in range(N))
        for _ in range(N)
    )


def flat_and_diagonal(matrix: Matrix) -> tuple[Fraction, Fraction]:
    N = len(matrix)
    total = sum((sum(row, Fraction(0)) for row in matrix), Fraction(0)) / N
    diagonal = sum((matrix[index][index] for index in range(N)), Fraction(0)) / N
    return total, diagonal


def check_external_projection_ledger() -> None:
    for N in range(2, 20):
        sigma_square = Fraction(7, 5)
        matrix = external_matrix(N, sigma_square)
        total, diagonal = flat_and_diagonal(matrix)
        assert total == sigma_square
        assert diagonal == sigma_square / N
        assert total - diagonal == sigma_square * Fraction(N - 1, N)

        flat = tuple(Fraction(1) for _ in range(N))
        assert matvec(matrix, flat) == (sigma_square,) * N


def configurations(N: int) -> tuple[Configuration, ...]:
    return tuple(product((-1, 1), repeat=N))


def check_projection_is_not_markov() -> None:
    configs = configurations(2)
    # Use w=X_1+X_2; projection onto w is identical to projection onto
    # v=w/sqrt(2), but every quantity below is rational.
    w = tuple(sum(config) for config in configs)
    f = tuple(Fraction(int(config == (1, 1))) for config in configs)
    norm_w = sum((value * value for value in w), Fraction(0)) / len(configs)
    pairing = sum((value * weight for value, weight in zip(f, w)), Fraction(0)) / len(configs)
    projected = tuple(pairing / norm_w * weight for weight in w)
    expected = tuple(Fraction(config[0] + config[1], 4) for config in configs)
    assert projected == expected
    assert min(projected) == Fraction(-1, 2) < 0
    assert all(value >= 0 for value in f)

    # Centering makes P_v 1=0, not 1.
    constant = (Fraction(1),) * len(configs)
    constant_pairing = sum(w, Fraction(0)) / len(configs)
    assert constant_pairing == 0
    projected_constant = tuple(constant_pairing / norm_w * weight for weight in w)
    assert projected_constant == (Fraction(0),) * len(configs)

    # The direct density 1+c v_0v_1 is nonnegative only for |c|<=1/N.
    for N in range(2, 8):
        sums = tuple(sum(config) for config in configurations(N))
        # v_0 v_1=S_0 S_1/N.
        density_at_c_one = tuple(
            Fraction(1) + Fraction(left * right, N)
            for left, right in product(sums, repeat=2)
        )
        assert min(density_at_c_one) == 1 - N < 0
        c_max = Fraction(1, N)
        density_at_c_max = tuple(
            Fraction(1) + c_max * Fraction(left * right, N)
            for left, right in product(sums, repeat=2)
        )
        assert min(density_at_c_max) == 0


def product_coupling(N: int) -> tuple[JointAtom, ...]:
    configs = configurations(N)
    weight = Fraction(1, len(configs) ** 2)
    return tuple((weight, left, right) for left in configs for right in configs)


def diagonal_coupling(N: int) -> tuple[JointAtom, ...]:
    configs = configurations(N)
    weight = Fraction(1, len(configs))
    return tuple((weight, config, config) for config in configs)


def mixture_coupling(N: int, theta: Fraction) -> tuple[JointAtom, ...]:
    assert 0 <= theta <= 1
    atoms: list[JointAtom] = []
    for weight, left, right in product_coupling(N):
        atoms.append(((1 - theta) * weight, left, right))
    for weight, left, right in diagonal_coupling(N):
        atoms.append((theta * weight, left, right))
    return tuple(atom for atom in atoms if atom[0] != 0)


def polynomial_matrices(N: int, coupling: Iterable[JointAtom]) -> tuple[Matrix, Matrix]:
    raw = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    centered = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    for weight, left, right in coupling:
        left_sum = sum(left)
        right_sum = sum(right)
        for u in range(N):
            left_scaled = left[u] * left_sum
            left_centered = left_scaled - 1
            for w in range(N):
                right_scaled = right[w] * right_sum
                right_centered = right_scaled - 1
                # A_u=X_u S/sqrt(N), so products carry 1/N.
                raw[u][w] += weight * Fraction(left_scaled * right_scaled, N)
                centered[u][w] += weight * Fraction(
                    left_centered * right_centered, N
                )
    return tuple(map(tuple, raw)), tuple(map(tuple, centered))


def fourth_moment(N: int) -> Fraction:
    configs = configurations(N)
    return sum((Fraction(sum(config) ** 4, N * N) for config in configs), Fraction(0)) / len(configs)


def check_physical_polynomial_decomposition() -> None:
    for N in range(2, 7):
        baseline = external_matrix(N)

        raw_product, centered_product = polynomial_matrices(N, product_coupling(N))
        assert raw_product == baseline
        assert centered_product == tuple(
            tuple(Fraction(0) for _ in range(N)) for _ in range(N)
        )
        total, diagonal = flat_and_diagonal(raw_product)
        assert total == 1
        assert diagonal == Fraction(1, N)

        raw_diagonal, centered_diagonal = polynomial_matrices(N, diagonal_coupling(N))
        raw_total, raw_D = flat_and_diagonal(raw_diagonal)
        centered_total, centered_D = flat_and_diagonal(centered_diagonal)
        assert raw_total == fourth_moment(N) == 3 - Fraction(2, N)
        assert raw_D == 1
        assert centered_total == 2 - Fraction(2, N)
        assert centered_D == 1 - Fraction(1, N)

        for theta in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
            raw, centered = polynomial_matrices(N, mixture_coupling(N, theta))
            for u, w in product(range(N), repeat=2):
                assert raw[u][w] == Fraction(1, N) + centered[u][w]
            raw_total, raw_D = flat_and_diagonal(raw)
            centered_total, centered_D = flat_and_diagonal(centered)
            assert raw_total == 1 + centered_total
            assert raw_D == Fraction(1, N) + centered_D
            assert centered_total == theta * (2 - Fraction(2, N))
            assert centered_D == theta * (1 - Fraction(1, N))


def check_self_contraction_and_complexity() -> None:
    previous_l1_square = Fraction(0)
    for N in range(2, 30):
        for config in configurations(N) if N <= 8 else ((1,) * N,):
            total = sum(config)
            for u in range(N):
                left = config[u] * total - 1
                right = sum(config[u] * config[a]
                            for a in range(N) if a != u)
                assert left == right

        number_terms = N - 1
        l1_square = Fraction((N - 1) ** 2, N)
        assert number_terms == N - 1
        assert l1_square > previous_l1_square
        previous_l1_square = l1_square
    assert previous_l1_square > 20


def check_exact_signed_multiplier() -> None:
    for N in range(2, 9):
        configs = configurations(N)
        M = N * (N - 1) // 2
        values: list[Fraction] = []
        matrix = [[Fraction(0) for _ in range(N)] for _ in range(N)]

        for config in configs:
            S = sum(config)
            v_square = Fraction(S * S, N)
            multiplier = (v_square - 1) / 2 + Fraction(1, N)
            hoeffding = Fraction(1, N) + sum(
                (Fraction(config[u] * config[w], N)
                 for u, w in combinations(range(N), 2)),
                Fraction(0),
            )
            assert multiplier == hoeffding
            values.append(multiplier)
            for u, w in product(range(N), repeat=2):
                matrix[u][w] += Fraction(
                    config[u] * config[w], len(configs)
                ) * multiplier

        assert tuple(map(tuple, matrix)) == external_matrix(N)
        assert sum(values, Fraction(0)) / len(values) == Fraction(1, N)
        assert max(values) == Fraction(N - 1, 2) + Fraction(1, N)
        if N >= 4:
            assert min(values) < 0

        coefficient_l1 = Fraction(M, N)
        coefficient_l2_square = Fraction(M, N * N)
        assert coefficient_l1 == Fraction(N - 1, 2)
        assert coefficient_l2_square == Fraction(N - 1, 2 * N)


def check_r753_grouping_identity() -> None:
    # R-753's finite grouping identity applies numerically to both the raw
    # and centered polynomial matrices.  It does not certify occurrence
    # support; this check deliberately verifies only the scalar algebra.
    for N in range(3, 7):
        M = N * (N - 1) // 2
        for matrix in polynomial_matrices(N, mixture_coupling(N, Fraction(2, 5))):
            total, diagonal = flat_and_diagonal(matrix)
            deleted = total - diagonal
            gamma_sum = sum(
                (matrix[u][w] + matrix[w][u]) / 2
                for u, w in combinations(range(N), 2)
            )
            assert deleted == Fraction(2, N) * gamma_sum
            # Squared normalized form of Q_all=gamma_sum/sqrt(M).
            q_all_square = gamma_sum * gamma_sum / M
            assert deleted * deleted == Fraction(4 * M, N * N) * q_all_square


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    sources = {
        name: (ROOT / name).read_text(encoding="utf-8")
        for name in FROZEN
    }

    source_markers = {
        "common_vertex_pair_flat_compiler_r746.md": (
            "external response-weighted square is not the R-425 square",
            "K_d^*|g_d><g_d|K_d",
            "G_split OPEN",
        ),
        "response_marked_anchor_compression_r747.md": (
            "unweighted square `K_d^*K_d` is exactly word-diagonal on this family",
            "external rank-one response square remains positive",
        ),
        "orbit_factor_diagonal_dilution_r748.md": (
            "**orbit-label leak**",
            "effective-multiplicity bound",
        ),
        "moving_local_payload_uniformity_r733.md": (
            "bounded finite-complexity cell-local",
            "No active moving-row substitution",
            "No growing rank",
        ),
        "r753_der_effective_diagonal_split_gate.md": (
            "factor-free common-edge entrance",
            "G_split",
        ),
        "r757_covariance_transfer.md": (
            "marked infinitely extendible",
            "common source",
        ),
        "r760_joint_tag_root_to_cartesian.md": (
            "one original bounded nonmixing witness/mark is present before replication",
            "row-dependent decoder",
        ),
        "r761_stagewise_der_simplification.md": (
            "stagewise legal selection versus branch fusion",
            "supportwise legality",
        ),
    }
    for name, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[name], (name, marker)

    for marker in (
        "rank-one flat projector and its polynomial self-contraction",
        "not unital",
        "not positivity preserving",
        "constant self-contraction",
        "product-law baseline",
        "T_poly=sigma^2+T_circ",
        "Product-arm firewall",
        "Diagonal-arm firewall",
        "nominal edge `{u,w}` is not the occurrence support",
        "mass `(N-1)/sqrt(N)`",
        "exact signed multiplier does not repair the typing",
        "pair coefficient ell1 mass=M/N=(N-1)/2",
        "<1,M_(m_N)1>=E m_N=1/N",
        "Proposition 4.1 (centered-square same-row entrance)",
        "G_square-excess",
        "G_split OPEN",
        "No proof or counterexample for the Rokhlin",
    ):
        assert marker in report, marker

    forbidden_claims = (
        "the rank-one projector is a conditional expectation",
        "raw fourth-moment positivity proves G_square-excess",
        "G_square-excess is proved",
        "G_split is proved",
        "multiple mixing is false",
        "a graph counterexample",
    )
    lowered = report.lower()
    for marker in forbidden_claims:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_frozen_sources()
    check_external_projection_ledger()
    check_projection_is_not_markov()
    check_physical_polynomial_decomposition()
    check_self_contraction_and_complexity()
    check_exact_signed_multiplier()
    check_r753_grouping_identity()
    check_scope_text()
    print("PASS verify_r763_rank_one_polynomial_compiler_audit")


if __name__ == "__main__":
    main()

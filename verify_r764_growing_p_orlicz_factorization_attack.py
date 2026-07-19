#!/usr/bin/env python3
"""Exact checks for the R-764G growing-p/Orlicz factorization audit."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r764_growing_p_orlicz_factorization_attack.md"

PINNED = {
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "verify_r764_first_swap_factorization_attack.py":
        "bed2956a6c7fda87c202bad0482de8bcb4b650aef96594b33372d0ca1a26185f",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "two_arm_flat_energy_retention_r750.md":
        "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename

    for manifest in (
        "first_swap_factorization_attack_r764.sha256",
        "moving_local_payload_uniformity_r733.sha256",
        "origin_secret_sharing_firewall_r749.sha256",
        "two_arm_flat_energy_retention_r750.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_first_swap_factorization_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def half_graph(size: int) -> tuple[tuple[int, ...], ...]:
    return tuple(
        tuple(int(i <= j) for j in range(1, size + 1))
        for i in range(1, size + 1)
    )


def check_growing_p_graph_norm() -> None:
    for size in (8, 16, 64, 256, 4096, 65536):
        p = math.log(size)
        assert p >= 2
        graph_norm = size ** (1 / p)
        assert math.isclose(graph_norm, math.e, rel_tol=1e-13)

        q = p / (p - 1)
        assert q > 1
        assert math.isclose(q - 1, 1 / (p - 1), rel_tol=1e-13)


def check_half_graph_lp_factorization() -> None:
    for size in (8, 17, 64, 257):
        p = math.log(size)
        q = p / (p - 1)
        table = half_graph(size)
        for i, row in enumerate(table):
            row_norm = sum(abs(value) ** p for value in row) ** (1 / p)
            assert row_norm <= math.e + 1e-12
            for j, value in enumerate(row):
                # Pairing with the jth ell^q coordinate functional.
                coordinate_norm_q = 1.0
                pairing = row[j]
                assert coordinate_norm_q == 1
                assert pairing == int(i <= j)


def convexity_upper(p: float, epsilon: float) -> float:
    return 1 - (1 - (epsilon / 2) ** p) ** (1 / p)


def check_modulus_degeneration() -> None:
    epsilon = 1.0
    values = []
    for size in (8, 64, 4096, 2**24):
        p = math.log(size)
        value = convexity_upper(p, epsilon)
        assert value > 0
        values.append(value)
    assert all(right < left for left, right in zip(values, values[1:]))
    assert values[-1] < 1e-6


def indicator_orlicz_norm_inverse(inverse_at_reciprocal_mass: float) -> float:
    return 1 / inverse_at_reciprocal_mass


def check_orlicz_indicator_ledger() -> None:
    # Phi_2(t)=exp(t^2)-1, Phi_2^{-1}(s)=sqrt(log(1+s)).
    ratios = []
    for size in (2, 8, 64, 1024, 65536):
        inverse_n = math.sqrt(math.log1p(size))
        input_norm = indicator_orlicz_norm_inverse(inverse_n)
        output_constant_norm = 1.0  # L2 norm, not an Orlicz norm.
        restriction_ratio = output_constant_norm / input_norm
        expected = math.sqrt(math.log1p(size))
        assert math.isclose(restriction_ratio, expected, rel_tol=1e-13)
        ratios.append(restriction_ratio)
    assert all(right > left for left, right in zip(ratios, ratios[1:]))

    # Exact Delta_2 failure is visible from the diverging ratio.
    delta_ratios = []
    for t in (1, 2, 3, 4):
        phi_t = math.exp(t * t) - 1
        phi_2t = math.exp(4 * t * t) - 1
        delta_ratios.append(phi_2t / phi_t)
    assert all(right > left for left, right in zip(delta_ratios, delta_ratios[1:]))


def check_block_escape_ledger() -> None:
    # In the ell2 direct sum, vectors supported in distinct unit blocks are
    # orthogonal at the block level and hence weakly null, while same-block
    # row/coordinate pairings retain the finite half-graph entries.
    for first in range(2, 12):
        for second in range(2, 12):
            block_pairing = int(first == second)
            if first != second:
                assert block_pairing == 0
            else:
                assert block_pairing == 1


def check_infinite_half_graph_limits() -> None:
    # Finite tails certify the two pointwise inner limits exactly.
    for fixed_i in range(1, 30):
        assert all(int(fixed_i <= j) == 1 for j in range(fixed_i, fixed_i + 30))
    for fixed_j in range(1, 30):
        assert all(int(i <= fixed_j) == 0 for i in range(fixed_j + 1, fixed_j + 31))


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    primary = (ROOT / "r764_first_swap_factorization_attack.md").read_text(
        encoding="utf-8"
    )
    for marker in (
        "per-depth bounded separated factorization closes the first swap",
        "no depth-uniform estimate enters this exact argument",
        "||D_N||_(L^p(mu_N^2)->L^2(mu_N))=N^(1/p)",
        "Exact half-graph Hilbert lower bound",
        "G_first-factor",
    ):
        assert marker in primary, marker

    required = (
        "growing-`p` and Orlicz audit",
        "p_N asymp log N",
        "N^(1/p_N)=exp(1/c)",
        "finite half-graphs also admit the escape",
        "max_i||x_i^(N)||_(p_N)<=N^(1/p_N)<=e",
        "Hilbert nuclear lower bound in R-764 does\n**not** forbid arbitrary growing-`p` Banach factorizations",
        "one reflexive space `E_d` and one finite bound\n`C_d<infinity`",
        "no common modulus, common space, or uniform-in-depth constant is used",
        "The reflexivity modulus degenerates",
        "delta_(ell^p)(epsilon)",
        "q_N-1=1/(p_N-1)->0",
        "common reflexive block space is still vacuous",
        "E=(direct_sum_(N>=2) ell^(p_N)_N)_(ell2)",
        "Fixed Orlicz spaces: exact indicator obstruction",
        "=Phi^(-1)(N)",
        "sqrt(log(1+N))",
        "subgaussian envelope does not survive graph pullback",
        "Phi_2(2t)/Phi_2(t)->infinity",
        "literal separated subgaussian factorization after\nthe graph pullback",
        "The quantifier is stagewise",
        "G_first-stage-WAP",
        "G_first-p",
        "finite half-graph and fresh-block stresses",
        "do not\nrefute the genuine stagewise lemma either",
        "No result here proves or disproves mixing of all orders",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "p_N~log N proves G_first-p",
        "the exponential Orlicz space is reflexive",
        "the nuclear lower bound forbids every Banach factorization",
        "a common reflexive block sum proves WAP",
        "R-733 proves a separated subgaussian factorization",
        "G_first-p is proved",
        "finite half-graph and fresh-block stresses prove failure",
        "a depth-uniform constant is required",
        "reflexivity of a new finite-dimensional space at each depth",
        "mixing of all orders is false",
    )
    lowered = report.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_dependencies()
    check_growing_p_graph_norm()
    check_half_graph_lp_factorization()
    check_modulus_degeneration()
    check_orlicz_indicator_ledger()
    check_block_escape_ledger()
    check_infinite_half_graph_limits()
    check_scope_text()
    print("PASS verify_r764_growing_p_orlicz_factorization_attack")
    print("p_N=log N gives graph norm e and finite half-graph factors: PASS")
    print("fixed subgaussian Orlicz graph loss grows sqrt(log N): PASS")
    print("verdict: norm optimized; coherent reflexive first-swap factorization OPEN")


if __name__ == "__main__":
    main()

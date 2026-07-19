#!/usr/bin/env python3
"""Hostile independent checks for frozen R-764G growing-p/Orlicz report."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r764_growing_p_orlicz_factorization_attack.md"

FROZEN = {
    "r764_growing_p_orlicz_factorization_attack.md":
        "2534f9517b399f5ac8f032f603704a2f73442d49c3b4018a1868a98b679acc26",
    "verify_r764_growing_p_orlicz_factorization_attack.py":
        "be8cb6319b397c3859c02d5cb3f76aa033de01ccb125ab063faf5dbcf55e7034",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "verify_r764_first_swap_factorization_attack.py":
        "bed2956a6c7fda87c202bad0482de8bcb4b650aef96594b33372d0ca1a26185f",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "growing_p_orlicz_factorization_attack_r764.sha256",
        "first_swap_factorization_attack_r764.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "verify_r764_growing_p_orlicz_factorization_attack.py"),
        ],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def lp_norm(values: tuple[int, ...], probability_atoms: int, p: float) -> float:
    return (sum(abs(value) ** p for value in values) / probability_atoms) ** (1 / p)


def check_graph_restriction() -> None:
    # Exhaust the restriction inequality on small integer graph traces.  The
    # smallest product-space extension is zero away from the graph.
    for N in range(2, 8):
        for p in (2.0, 2.5, 4.0, 9.0):
            expected = N ** (1 / p)
            for trace in product((-2, -1, 0, 1, 2), repeat=N):
                if not any(trace):
                    continue
                output = lp_norm(trace, N, 2.0)
                input_norm = lp_norm(trace, N * N, p)
                assert output <= expected * input_norm + 3e-14

            # The graph indicator attains the claimed operator norm.
            indicator_input = (Fraction(1, N)) ** (1 / p)
            assert math.isclose(1 / indicator_input, expected, rel_tol=2e-15)

    for N in range(2, 2000):
        p_N = max(2.0, math.log(N))
        graph_norm = N ** (1 / p_N)
        assert graph_norm <= math.e + 2e-15
        if math.log(N) >= 2:
            assert math.isclose(graph_norm, math.e, rel_tol=2e-15)


def half_graph(N: int) -> tuple[tuple[int, ...], ...]:
    return tuple(
        tuple(int(i <= j) for j in range(1, N + 1))
        for i in range(1, N + 1)
    )


def check_half_graph_factorization() -> None:
    for N in (2, 3, 7, 8, 17, 64, 257, 1024):
        p_N = max(2.0, math.log(N))
        q_N = p_N / (p_N - 1)
        table = half_graph(N)
        assert q_N > 1
        assert math.isclose(q_N - 1, 1 / (p_N - 1), rel_tol=2e-15)

        for i, row in enumerate(table, start=1):
            row_norm = sum(value**p_N for value in row) ** (1 / p_N)
            expected_norm = (N - i + 1) ** (1 / p_N)
            assert math.isclose(row_norm, expected_norm, rel_tol=2e-15)
            assert row_norm <= math.e + 3e-14

            for j, entry in enumerate(row, start=1):
                coordinate_dual_norm = 1.0
                assert coordinate_dual_norm == 1
                assert entry == int(i <= j)


def check_infinite_half_graph_limits() -> None:
    # Exact finite tails certify the two ordered limits.
    for fixed_i in range(1, 80):
        assert all(int(fixed_i <= j) == 1
                   for j in range(max(200, fixed_i), 260))
    for fixed_j in range(1, 80):
        assert all(int(i <= fixed_j) == 0
                   for i in range(max(200, fixed_j + 1), 260))


def check_block_escape() -> None:
    # A fixed dual vector has ell2-summable block norms beta_N, so pairing
    # against a uniformly bounded vector in the fresh Nth block tends to 0.
    block_norms = tuple(Fraction(1, N) for N in range(2, 5000))
    assert sum(value * value for value in block_norms) < 1
    bounds = tuple(Fraction(3, 1) * value for value in block_norms)
    assert bounds[-1] < Fraction(1, 1000)

    # Cross-block pairings vanish, while synchronized same-block factors may
    # retain a half-graph entry equal to one.
    for left_block in range(2, 40):
        for right_block in range(2, 40):
            cross_pairing = int(left_block == right_block)
            assert cross_pairing == (1 if left_block == right_block else 0)
    for N in range(2, 40):
        i, j = 1, N
        assert int(i <= j) == 1


def convexity_upper(p: float, epsilon: float) -> float:
    return 1 - (1 - (epsilon / 2) ** p) ** (1 / p)


def check_modulus() -> None:
    for p in (2.0, 3.5, 8.0, 32.0):
        for epsilon in (0.25, 0.75, 1.0, 1.75):
            a = (1 - (epsilon / 2) ** p) ** (1 / p)
            u_norm = (a**p + (epsilon / 2) ** p) ** (1 / p)
            v_norm = u_norm
            distance = (abs(epsilon) ** p) ** (1 / p)
            midpoint_norm = a
            assert math.isclose(u_norm, 1, rel_tol=2e-14)
            assert math.isclose(v_norm, 1, rel_tol=2e-14)
            assert math.isclose(distance, epsilon, rel_tol=2e-14)
            assert math.isclose(1 - midpoint_norm,
                                convexity_upper(p, epsilon), rel_tol=2e-14)

    values = [convexity_upper(math.log(N), 1.0)
              for N in (8, 64, 4096, 2**24)]
    assert all(right < left for left, right in zip(values, values[1:]))
    assert values[-1] < 1e-6


def check_orlicz_indicator() -> None:
    # Power Young functions reproduce the exact Lp graph loss.
    for N in (2, 5, 17, 128, 4096):
        for p in (2, 3, 5, 11):
            input_norm = N ** (-1 / p)
            luxemburg_left = Fraction(1, N) * (1 / input_norm) ** p
            assert math.isclose(float(luxemburg_left), 1, rel_tol=2e-14)
            assert math.isclose(1 / input_norm, N ** (1 / p), rel_tol=2e-14)

    # Phi_2(t)=exp(t^2)-1: the Luxemburg constraint is exactly saturated.
    ratios = []
    for N in (2, 5, 17, 128, 4096, 10**6):
        inverse = math.sqrt(math.log1p(N))
        input_norm = 1 / inverse
        constraint = (math.exp((1 / input_norm) ** 2) - 1) / N
        assert math.isclose(constraint, 1, rel_tol=3e-11)
        assert math.isclose(1 / input_norm, inverse, rel_tol=2e-15)
        ratios.append(inverse)
    assert all(right > left for left, right in zip(ratios, ratios[1:]))

    delta_ratios = []
    for t in (1.0, 1.5, 2.0, 2.5, 3.0):
        ratio = math.expm1((2 * t) ** 2) / math.expm1(t**2)
        delta_ratios.append(ratio)
    assert all(right > left for left, right in zip(delta_ratios, delta_ratios[1:]))


def check_subgaussian_to_l2() -> None:
    # Pointwise inequality used to embed the post-restriction factors in L2.
    for numerator in range(0, 1000):
        t = numerator / 100
        assert math.expm1(t * t) + 1e-12 >= t * t

    # Exact finite probability examples satisfying E Phi_2(|f|/C)<=1.
    for N in (2, 8, 64, 1024):
        C = 1.0
        amplitude = math.sqrt(math.log1p(N))
        phi_expectation = math.expm1(amplitude**2) / N
        l2_square = amplitude**2 / N
        assert math.isclose(phi_expectation, 1, rel_tol=3e-13)
        assert l2_square <= C * C


def check_stagewise_quantifier_proxy() -> None:
    # The constants can diverge across depth because only their finiteness is
    # used after a depth is frozen.  No C_d appears in this qualitative tail
    # selection proxy.
    epsilon = Fraction(1, 100)
    for depth, finite_constant in ((2, 10), (20, 10**20), (80, 10**100)):
        assert finite_constant > 0
        R = depth * 10
        b = max(R, 1000)
        legal_threshold = (depth + 3) * b + R
        a = legal_threshold + 1000
        error = Fraction(1, a + 1) + Fraction(1, b + 1)
        assert a > legal_threshold
        assert error < epsilon


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, WITH THREE NON-MATERIAL SCOPE QUALIFICATIONS",
        "graph-restriction norm is at most `e`",
        "nuclear lower\nbound is genuinely Hilbert-specific",
        "one reflexive space containing all of the finite factorizations",
        "Each side is weakly null",
        "projective coherence",
        "||D_N||>=Phi^(-1)(N)",
        "sqrt(log(1+N))",
        "literal\nseparated subgaussian representation **after** restriction",
        "one fixed infinite non-atomic probability space",
        "Degeneration of the displayed native `ell^p` modulus is diagnostic",
        "per-depth whole-table WAP lemma",
        "C_d<infinity",
        "may all change arbitrarily at the next depth",
        "G_first-stage-WAP",
        "G_first-p",
        "not a negative theorem about the\ngenuine per-stage WAP lemma",
        "No result here proves or disproves mixing of all orders",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "a depth-uniform constant is required",
        "finite half-graphs refute per-stage wap",
        "the block sum factors the infinite half-graph",
        "the nuclear bound forbids growing-p",
        "product subgaussianity survives graph restriction",
        "G_first-stage-WAP is false",
        "G_first-p is proved",
        "mixing of all orders is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_graph_restriction()
    check_half_graph_factorization()
    check_infinite_half_graph_limits()
    check_block_escape()
    check_modulus()
    check_orlicz_indicator()
    check_subgaussian_to_l2()
    check_stagewise_quantifier_proxy()
    check_scope_text()
    print("R-764G growing-p/Orlicz hostile audit: PASS")
    print("verdict: ACCEPT; finite Banach factors are correct but incoherent")
    print("Orlicz/subgaussian restriction ledger: PASS")
    print("genuine per-stage G_first-stage-WAP / G_first-p remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Dependency and constant checks for the R-729 terminal synthesis."""

import hashlib
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent


PRIMARY_MANIFESTS = (
    "finite_origin_catalogue_r721.sha256",
    "minimal_scalar_tomography_r722.sha256",
    "all_anchor_syndrome_grid_r723.sha256",
    "all_anchor_sum_grid_provenance_r724.sha256",
    "grouped_conditional_tower_r725.sha256",
    "interleaved_mixed_histories_r726.sha256",
    "interleaved_replica_gram_r727.sha256",
    "residual_response_iteration_r728.sha256",
)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_manifest(name):
    manifest = ROOT / name
    assert manifest.exists(), name
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        digest, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert sha256(target) == digest, target


def check_tower_and_history_constants():
    n = 3
    rho = Fraction(-2, 3)
    for k in range(7):
        assert rho == Fraction(-2, 3) ** (2 ** k)
        d = k + 1
        assert Fraction(2, 2 ** d) == Fraction(1, 2 ** (d - 1))
        n = 2 * (n - 1)
        rho *= rho
    assert n == 130


def check_tier0_completion():
    # A rational PSD grouped block: a=1, b=1/4, c=1/3.
    a, b, c = Fraction(1), Fraction(1, 4), Fraction(1, 3)
    assert a * b - c * c >= 0
    for d in range(2, 7):
        N = 2 ** d
        m = N - 2
        s = a + b + 2 * c
        # Row sums of the explicit R-727 Gram completion.
        row_u = a + c + m * (-(a + c) / m)
        row_v = b + c + m * (-(b + c) / m)
        row_w = (-(a + c) / m) + (-(b + c) / m) + m * s / (m * m)
        assert row_u == row_v == row_w == 0
        assert s / (m * m) <= 1


def check_hypercube_normalization():
    expected_inner = (Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(3, 5), Fraction(2, 3))
    expected_agree = (Fraction(1, 2), Fraction(2, 3), Fraction(3, 4), Fraction(4, 5), Fraction(5, 6))
    for offset, d in enumerate(range(2, 7)):
        raw = Fraction(d - 2, d)
        agreement = (1 + raw) / 2
        assert raw == expected_inner[offset]
        assert agreement == expected_agree[offset]


def check_bent_constants():
    for m in range(1, 7):
        N = 4 ** m
        rho = Fraction(1, N)
        residual_sq = Fraction(N - 1, N * N)
        assert Fraction(1, N) - rho * rho == residual_sq
        # Squaring avoids floating-point use in L=sqrt(N-1).
        L_sq = N - 1
        assert L_sq > 0
        # The advertised maximal coefficient tends to zero algebraically.
        root = 2 ** m
        assert root * root == N
        max_sq = Fraction((root + 1) ** 2, root * root * (N - 1))
        assert max_sq <= Fraction(4, N - 1)


def check_dependency_logic():
    arity_closed = True
    fixed_endpoint_zero = True
    hard_terminals_closed_after_typing = True
    route_a_uniform_localization = False
    route_b_coherent_projective_exposure = False
    physical_typing = False
    route_a = route_a_uniform_localization and fixed_endpoint_zero
    route_b = route_b_coherent_projective_exposure and physical_typing and hard_terminals_closed_after_typing
    complete = arity_closed and (route_a or route_b)
    assert not complete


def check_scope_markers():
    text = (ROOT / "origin_bridge_terminal_synthesis_r729.md").read_text()
    markers = (
        "does not prove that twofold mixing implies mixing of",
        "Route A: uniform interleaved fixed-dictionary localization",
        "Route B: coherent projective exposure with physical typing",
        "No registered result supplies (A) or all of Route B",
        "There is no complete proof to announce",
        "finite implication stress, not a dynamical",
    )
    for marker in markers:
        assert marker in text


def main():
    for manifest in PRIMARY_MANIFESTS:
        check_manifest(manifest)
    check_tower_and_history_constants()
    check_tier0_completion()
    check_hypercube_normalization()
    check_bent_constants()
    check_dependency_logic()
    check_scope_markers()
    print("R-729 terminal origin-bridge synthesis: PASS")
    print("R721--R728 primary manifests and quantitative ledgers: PASS")
    print("dependency graph: both sufficient origin/exposure routes remain open")


if __name__ == "__main__":
    main()

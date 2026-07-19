#!/usr/bin/env python3
"""Exact ledgers for the R-731 CI-projective exposure reduction."""

import hashlib
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent

PRIMARY_MANIFESTS = (
    "physical_quadratic_exposure_r708.sha256",
    "robust_quadratic_terminal_r709.sha256",
    "moving_response_coercivity_r710.sha256",
    "matrix_coalgebra_bridge_r716.sha256",
    "real_character_concentration_r720.sha256",
    "residual_response_iteration_r728.sha256",
    "origin_bridge_terminal_synthesis_r729.sha256",
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_manifest(name: str) -> None:
    manifest = ROOT / name
    assert manifest.exists(), name
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        digest, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert sha256(target) == digest, target


def check_atomic_duality_ledger() -> None:
    # In an orthonormal diagonal atom family, these are respectively the
    # Hilbert square, displayed atomic mass, and largest atom correlation.
    probes = (
        (Fraction(3, 10), Fraction(-2, 10), Fraction(1, 10)),
        (Fraction(4, 7), Fraction(2, 7), Fraction(-1, 7)),
        (Fraction(1, 5),) * 8,
    )
    for coefficients in probes:
        hilbert_sq = sum(c * c for c in coefficients)
        atomic_mass = sum(abs(c) for c in coefficients)
        dual_score = max(abs(c) for c in coefficients)
        assert hilbert_sq <= atomic_mass * dual_score

    # R-716's diffuse equality case, kept rational by N=k^2.
    for k in range(2, 10):
        n = k * k
        coefficients = (Fraction(1, k),) * n
        hilbert_sq = sum(c * c for c in coefficients)
        atomic_mass = sum(abs(c) for c in coefficients)
        dual_score = max(abs(c) for c in coefficients)
        assert hilbert_sq == 1
        assert atomic_mass == k
        assert dual_score == Fraction(1, k)
        assert hilbert_sq == atomic_mass * dual_score


def rectangle_is_complete_injective(*supports) -> bool:
    # Every Cartesian choice of one edge per role has pairwise distinct
    # complete occurrence addresses.
    choices = [()]
    for support in supports:
        choices = [prefix + (edge,) for prefix in choices for edge in support]
    for edge_tuple in choices:
        vertices = [v for edge in edge_tuple for v in edge]
        if len(vertices) != len(set(vertices)):
            return False
    return True


def check_ci_rectangle() -> None:
    target = ((0, 1), (2, 3))
    role_1 = ((4, 5), (6, 7))
    role_2 = ((8, 9), (10, 11))
    role_3 = ((12, 13),)
    role_4 = ((14, 15), (16, 17))
    assert rectangle_is_complete_injective(
        target, role_1, role_2, role_3, role_4
    )

    # One unrestricted rank-one support can contain a forbidden collision.
    bad_role = ((1, 18), (6, 19))
    assert not rectangle_is_complete_injective(
        target, bad_role, role_2, role_3, role_4
    )

    # Shrinking supports preserves admissibility, as used after rounding.
    assert rectangle_is_complete_injective(
        (target[0],), (role_1[1],), (role_2[0],), role_3, (role_4[1],)
    )


def majority_constants(ell: int):
    assert ell % 2 == 1
    a = Fraction(math.comb(ell - 1, (ell - 1) // 2), 2 ** (ell - 1))
    return a, ell * a * a


def check_r710_majority_separation() -> None:
    for ell in range(3, 32, 2):
        a, b = majority_constants(ell)
        assert a > 0
        assert 0 < b < 1
        for r in (5, 6, 7):
            # T=b^r v^{tensor(r-1)}: exact unrestricted rank one, but the
            # Hilbert-square/projective ratio stays b^r below one.
            norm = b ** r
            norm_sq = norm * norm
            projective = norm
            assert norm_sq / projective == b ** r
            assert b ** r < 1
            assert 2 - 2 * b ** r > 0


def check_r728_bent_residual() -> None:
    previous_bound = None
    for m in range(1, 8):
        root_n = 2 ** m
        n = root_n * root_n
        projective_sq = n - 1
        max_coefficient_sq = Fraction(
            (root_n + 1) ** 2, n * (n - 1)
        )
        assert projective_sq > 0
        assert max_coefficient_sq <= Fraction(4, n - 1)
        if previous_bound is not None:
            assert Fraction(4, n - 1) < previous_bound
        previous_bound = Fraction(4, n - 1)


def check_r720_finite_field_threshold() -> None:
    probes = (
        (Fraction(1, 100), Fraction(1, 100)),
        (Fraction(1, 20), Fraction(1, 50)),
        (Fraction(1, 10), Fraction(1, 10)),
    )
    for beta, zeta in probes:
        w_lower = 1 - Fraction(2, 3) * beta
        ell_bound = 1 + zeta
        ratio = w_lower / ell_bound
        assert ratio * ratio > Fraction(1, 2)
        error_sq = 2 * (1 - ratio)
        advertised = 2 * (zeta + Fraction(2, 3) * beta) / (1 + zeta)
        assert error_sq == advertised


def ceil_sqrt(n: int) -> int:
    floor = math.isqrt(n)
    return floor if floor * floor == n else floor + 1


def check_terminal_constant() -> None:
    for r in range(5, 11):
        a_r = 9 ** (r + 1) * r + 9
        b_r = ceil_sqrt(a_r)
        assert (b_r - 1) ** 2 < a_r <= b_r * b_r
        y = Fraction(1, 1024 * r * b_r)
        gamma = y ** 4 / 2
        eta_upper = 2 * a_r * y * y
        rounded_upper = y * y + 2 * r * b_r * y
        assert 2 * eta_upper < Fraction(1, 4)
        assert rounded_upper < Fraction(1, 256)
        assert gamma == Fraction(1, 2 * (1024 * r * b_r) ** 4)


def check_dependency_logic() -> None:
    typed_window = False
    e1_near_isometry = False
    e2_ci_projective_tightness = False
    atomic_extraction = True
    r708_r709_terminal = True
    route_b = (
        typed_window
        and e1_near_isometry
        and e2_ci_projective_tightness
        and atomic_extraction
        and r708_r709_terminal
    )
    assert not route_b


def check_scope_markers() -> None:
    text = (ROOT / "coherent_projective_exposure_r731.md").read_text()
    markers = (
        "does **not** derive Route B",
        "Literal complete-injective admissibility",
        "No completion of the atomic span",
        "There is no compactness, closure, or attainment assumption",
        "E1. Quadratic cochannel near-isometry",
        "E2. CI-projective tightness",
        "R-710 majority: rank one without near-isometry",
        "R-716 diffuse abelian field: isometry without projective tightness",
        "R-728 bent residual: iteration does not create (E2)",
        "No complete proof of",
    )
    for marker in markers:
        assert marker in text, marker


def main() -> None:
    for manifest in PRIMARY_MANIFESTS:
        check_manifest(manifest)
    check_atomic_duality_ledger()
    check_ci_rectangle()
    check_r710_majority_separation()
    check_r728_bent_residual()
    check_r720_finite_field_threshold()
    check_terminal_constant()
    check_dependency_logic()
    check_scope_markers()
    print("R-731 coherent CI-projective exposure ledger: PASS")
    print("R710/R716/R720/R728 mandatory adversaries and thresholds: PASS")
    print("raw typed-window, E1, and E2 arrows remain OPEN")


if __name__ == "__main__":
    main()


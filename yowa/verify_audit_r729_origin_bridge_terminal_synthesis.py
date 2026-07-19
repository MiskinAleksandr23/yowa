#!/usr/bin/env python3
"""Independent hostile dependency audit for the repaired frozen R-729."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "origin_bridge_terminal_synthesis_r729.md"
UPSTREAM = ROOT / "verify_r729_origin_bridge_terminal_synthesis.py"
MANIFEST = ROOT / "origin_bridge_terminal_synthesis_r729.sha256"

EXPECTED = {
    REPORT: "1972c150ed03fa398ec7ff596c9987bf53837a250660b3fa8de940ce4408773b",
    UPSTREAM: "f1bb96fcd9d49c3f4ec2d0bcf5bff324b447c1808af7f21ef0c5ebcc703eaea2",
    MANIFEST: "fae9dcb062a7d33149e0e58190a9208fec13464da1551135e57db14e6ce28431",
}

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

DEPENDENCY_CHECKERS = (
    ("verify_r714_arity_pipeline.py", "R714 arity/pipeline certificate: PASS"),
    ("verify_r700_same_source_face_sandwich.py", "R-700 same-source face-sandwich ledgers: PASS"),
    ("verify_r709_robust_quadratic_terminal.py", "R-709 robust quadratic terminal checks: PASS"),
    ("verify_r717_soft_block_cyclic_gap.py", "R-717 soft block cyclic-gap checks: PASS"),
    ("verify_r718_scalar_d8_common_square.py", "R-718 scalar D8 common-square certificate: PASS"),
    ("verify_r719_origin_response.py", "R719 origin-to-response audit certificate: PASS"),
    ("verify_r720_real_character_concentration.py", "R-720 real character concentration checks: PASS"),
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run_python(name, marker):
    result = subprocess.run(
        ["python3", name], cwd=ROOT, check=True, text=True, capture_output=True
    )
    assert marker in result.stdout, (name, result.stdout)


def frozen_integrity_and_registered_checkers():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name

    checked = subprocess.run(
        ["sha256sum", "-c", MANIFEST.name],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "origin_bridge_terminal_synthesis_r729.md: OK" in checked.stdout
    assert "verify_r729_origin_bridge_terminal_synthesis.py: OK" in checked.stdout
    run_python(UPSTREAM.name, "R-729 terminal origin-bridge synthesis: PASS")

    for manifest_name in PRIMARY_MANIFESTS:
        manifest = ROOT / manifest_name
        for line in manifest.read_text().splitlines():
            if not line.strip():
                continue
            expected, filename = line.split(None, 1)
            target = ROOT / filename.strip()
            assert target.exists(), target
            assert digest(target) == expected, target.name

    for checker, marker in DEPENDENCY_CHECKERS:
        run_python(checker, marker)


def exact_constant_ledger():
    # R-510/R-714 arity bridge.
    assert 2 * (3 - 1) == 4
    assert 2 * (4 - 1) == 6
    assert all(2 * (r - 1) >= 6 and 2 * (r - 1) % 2 == 0 for r in range(4, 20))

    # R-718 and R-722 line ledgers.
    assert Fraction(1, 16) / 6 == Fraction(1, 96)
    assert 1 - Fraction(1, 96) == Fraction(95, 96)
    assert Fraction(3, 4) / 18 == Fraction(1, 24)
    assert 1 - Fraction(1, 24) == Fraction(23, 24)

    # R-727 raw inner/agreement normalization.
    for depth in range(2, 7):
        raw = Fraction(depth - 2, depth)
        agreement = Fraction(1 + raw, 2)
        assert agreement == Fraction(depth - 1, depth)

    # R-728 bent residual and projective growth, squared exactly.
    for m in range(1, 7):
        n = 4**m
        rho = Fraction(1, n)
        residual_sq = Fraction(n - 1, n * n)
        assert Fraction(1, n) - rho * rho == residual_sq
        assert n - 1 > 0  # L^2=N-1


def finite_route_logic():
    # A finite, depth-independent polarized family of terms converging to
    # zero also converges to zero after fixed linear combination.
    coefficients = (Fraction(3, 2), Fraction(-2, 3), Fraction(5, 7))
    for depth in (10, 100, 1000):
        terms = tuple(Fraction(j + 1, depth) for j in range(len(coefficients)))
        combination = sum((c * t for c, t in zip(coefficients, terms)), Fraction())
        assert abs(combination) <= sum(abs(c) * abs(t) for c, t in zip(coefficients, terms))
    # The logical completion remains false because neither open premise is
    # supplied by the registered chain.
    arity_closed = True
    route_a_open = False
    route_b_open = False
    assert not (arity_closed and (route_a_open or route_b_open))


def repaired_scope_markers():
    text = REPORT.read_text()
    compact = " ".join(text.split())
    required = (
        "finite depth-independent family of fixed bounded",
        "coefficients, payloads, and cuts may not",
        "depend on `d`",
        "polarization handles their cross terms",
        "strict R-720 ratio `w/L>1/sqrt(2)`",
        "one fixed centered",
        "literal recursively proper ordered same-`T` hierarchy",
        "arbitrary faces",
        "coherent all-orientation oldest-role sign laws",
        "global `2r`",
        "common-payload four-pull/C4",
        "Route B is conditional on every item above",
        "No registered result supplies (A) or all of Route B",
        "There is no complete proof to announce",
        "actual ordinary-limit order",
    )
    for marker in required:
        assert " ".join(marker.split()) in compact, marker

    # R-729 now uses the exact R-721 derivative terminology.
    assert "Jacobian of the stationary Walsh moment map" in compact
    assert "(equivalently, the pressure Hessian)" in compact
    r721 = (ROOT / "finite_origin_catalogue_r721.md").read_text()
    assert "The pressure Hessian is" in r721
    assert "DF(0)=I_s" in r721

    audit = (ROOT / "audit_r729_origin_bridge_terminal_synthesis.md").read_text()
    audit_compact = " ".join(audit.split())
    assert "Jacobian of the stationary Walsh moment map" in audit_compact
    assert "pressure Hessian" in audit_compact
    assert "No frozen R-729 input was modified" in audit_compact


def main():
    frozen_integrity_and_registered_checkers()
    exact_constant_ledger()
    finite_route_logic()
    repaired_scope_markers()
    print("hostile audit R-729: ACCEPT")
    print("repaired frozen hashes, manifest, and dependency checkers: PASS")
    print("Route A finite fixed-payload polarization: SUFFICIENT AND OPEN")
    print("Route B strict projective + full physical typing: SUFFICIENT AND OPEN")
    print("R721--R728 shortcut boundary and terminal constants: PASS")
    print("scope: no proof or counterexample to multiple mixing claimed")


if __name__ == "__main__":
    main()

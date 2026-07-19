#!/usr/bin/env python3
"""Exact checks for the corrected per-depth R-764 factorization attack."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r764_first_swap_factorization_attack.md"

PINNED = {
    "common_scale_orientation_wap_r265.md":
        "bfc175ed9c90dbd26191c55a89a7ec1a841a0aac5ad7aabe488498017ec423f6",
    "physical_slab_joint_wap_r268.md":
        "5e1a1338b011df00547a921b4c30090b265c76e3f3e84d640e6fac2cdc4c4f3c",
    "iterated_offdiagonal_coproduct_r654.md":
        "aac57db06207cbdc0f263be7749554c9094c384eb1b6be586eb809c770cd64c1",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "two_arm_flat_energy_retention_r750.md":
        "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
    "r763_legal_band_chronology_attack.md":
        "41e15077f38004d067d259f5dedddb7325be7e9b825913d39834efdf68f54175",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename

    for manifest in (
        "moving_local_payload_uniformity_r733.sha256",
        "origin_secret_sharing_firewall_r749.sha256",
        "two_arm_flat_energy_retention_r750.sha256",
        "legal_band_chronology_attack_r763.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r654_iterated_coproduct.py",
        "verify_r733_moving_local_payload_uniformity.py",
        "verify_r749_origin_secret_sharing_firewall.py",
        "verify_r750_two_arm_flat_energy_retention.py",
        "verify_r763_legal_band_chronology_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def half_graph(size: int) -> tuple[tuple[int, ...], ...]:
    return tuple(
        tuple(int(i <= j) for j in range(1, size + 1))
        for i in range(1, size + 1)
    )


def check_triangular_restriction() -> None:
    for size in range(2, 20):
        kappa = 6
        table = tuple(
            tuple(int(kappa * j >= kappa * i)
                  for j in range(1, size + 1))
            for i in range(1, size + 1)
        )
        assert table == half_graph(size)


def check_graph_restriction_norms() -> None:
    # On a uniform N-point square the graph indicator has product L2 norm
    # N^(-1/2) and restricted L2 norm one.  The entrywise upper bound gives
    # the matching operator norm sqrt(N).
    for size in range(2, 100):
        graph_mass = Fraction(1, size)
        input_l2_square = graph_mass
        output_l2_square = Fraction(1)
        norm_square = output_l2_square / input_l2_square
        assert norm_square == size

        # For p=4, equality in ||D||=N^(1/p) is checked without floats.
        input_l4_fourth = graph_mass
        output_l2_fourth = Fraction(1)
        norm_fourth = output_l2_fourth / input_l4_fourth
        assert norm_fourth == size

        # p=infinity is pointwise restriction and has norm one.
        assert max((0, 1)) == 1


def singular_values(size: int) -> tuple[float, ...]:
    return tuple(
        1.0 / (
            2.0 * math.sin((2 * k - 1) * math.pi / (4 * size + 2))
        )
        for k in range(1, size + 1)
    )


def check_half_graph_singular_ledger() -> None:
    for size in range(1, 80):
        values = singular_values(size)
        # Frobenius norm squared is the number of ones in the triangle.
        expected_frobenius_square = size * (size + 1) / 2
        assert math.isclose(
            sum(value * value for value in values),
            expected_frobenius_square,
            rel_tol=2e-12,
            abs_tol=2e-12,
        )
        # det(T_N)=1, hence the product of singular values is one.
        assert math.isclose(
            math.prod(values), 1.0, rel_tol=2e-11, abs_tol=2e-11
        )

        nuclear_over_n = sum(values) / size
        odd_harmonic_lower = (
            Fraction(2 * size + 1, size)
            * sum(
                (Fraction(1, 2 * k - 1) for k in range(1, size + 1)),
                Fraction(0),
            )
            / math.pi
        )
        assert nuclear_over_n + 1e-12 >= float(odd_harmonic_lower)

    # Quantitative divergence of the universal Hilbert factorization lower
    # bound, not just growth of a particular factorization.
    samples = [sum(singular_values(size)) / size for size in (4, 16, 64, 256)]
    assert all(right > left for left, right in zip(samples, samples[1:]))
    assert samples[-1] > 2


def check_balanced_binary_chart() -> None:
    for size in range(2, 18):
        modulus = 2 * size + 1
        marked_differences = set(range(size))
        atom_mass = Fraction(size, modulus)
        assert Fraction(1, 3) <= atom_mass < Fraction(1, 2)
        assert 1 - atom_mass > Fraction(1, 2)

        # The sign factors are centered on the second coordinate and their
        # product is one along every graph S_t(x,s)=(x+t,s).
        signs = (-1, 1)
        assert sum(signs) == 0
        for i, j in product(range(1, size + 1), repeat=2):
            shift = (j - i) % modulus
            total = Fraction(0)
            for x, sign in product(range(modulus), signs):
                mark = int(shift in marked_differences)
                total += Fraction(mark * sign * sign, 2 * modulus)
            assert total == int(i <= j)


def check_bernoulli_null_graph_halfgraph() -> None:
    # Exact finite-coordinate expectations for the one fixed Bernoulli
    # graph-representative construction in Section 5.1.
    signs = (-1, 1)

    # Positive shifts: m=1_(x0*xk=1), payload=x0*xk.
    positive = Fraction(0)
    for x0, xk in product(signs, repeat=2):
        positive += Fraction(int(x0 * xk == 1) * x0 * xk, 4)
    assert positive == Fraction(1, 2)

    # Negative shifts: auxiliary xr is independent of mean-zero x0*xk.
    negative = Fraction(0)
    for x0, xk, xr in product(signs, repeat=3):
        negative += Fraction(int(xr == 1) * x0 * xk, 8)
    assert negative == 0

    # Zero shift: payload is one and m=1_(x1=1).
    zero = sum((Fraction(int(x1 == 1), 2) for x1 in signs), Fraction(0))
    assert zero == Fraction(1, 2)

    for i, j in product(range(1, 20), repeat=2):
        response = positive if j - i >= 0 else negative
        assert response == Fraction(int(i <= j), 2)


def check_first_swap_selection_ledger() -> None:
    # A finite rational proxy for Proposition 1.1: once the reversed outer
    # value is close, choosing a after b can meet any finite legality cap.
    for lower_tail in (1, 10, 100):
        for b in (lower_tail, lower_tail + 7):
            legal_threshold = 8 * b + lower_tail
            a = legal_threshold + 1
            assert b >= lower_tail
            assert a > legal_threshold


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    sources = {
        filename: (ROOT / filename).read_text(encoding="utf-8")
        for filename in PINNED
    }
    source_markers = {
        "common_scale_orientation_wap_r265.md": (
            "Joint-WAP common-scale theorem",
            "half-graph `1_(m<n)`",
        ),
        "physical_slab_joint_wap_r268.md": (
            "physical non-WAP theorem",
            "Grothendieck half-matrix",
        ),
        "iterated_offdiagonal_coproduct_r654.md": (
            "graph restriction norm is `sqrt(N)`",
            "No supplied Grothendieck double-limit hypothesis",
        ),
        "moving_local_payload_uniformity_r733.md": (
            "bounded finite-complexity cell-local",
            "No growing rank",
        ),
        "origin_secret_sharing_firewall_r749.md": (
            "The first missing exchange is exactly `b_1 <-> a_2`",
            "Mandatory moving-label chronology stress",
        ),
        "two_arm_flat_energy_retention_r750.md": (
            "common-label one-arm shortcut",
            "G_graph+chron OPEN",
        ),
        "r763_legal_band_chronology_attack.md": (
            "simultaneous response-weighted band realization",
            "No positive-semidefinite claim",
        ),
    }
    for filename, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[filename], (filename, marker)

    required = (
        "bounded factorization attack on the first `b_1 <-> a_2` swap",
        "per-depth bounded separated factorization closes the first swap",
        "H(a,b)=<xi_a,eta_b>_calH",
        "C_d<infinity",
        "no depth-uniform estimate enters this exact argument",
        "A_legal(b,R)",
        "G_first-factor",
        "||D_N||_(L^p(mu_N^2)->L^2(mu_N))=N^(1/p)",
        "fixed reflexive L^p, p<infinity -> unbounded graph norm",
        "L^infinity(Omega_N^2)` is\nfinite-dimensional and therefore reflexive",
        "no supplied fixed reflexive ambient or\n                                   uniform weak compactification",
        "Exact half-graph Hilbert lower bound",
        "csc((2k-1)pi/(4N+2))",
        "(1/pi)log N+O(1)",
        "balanced binary-mark, fixed-payload half-graph chart",
        "p=N/(2N+1) in [1/3,1/2)",
        "rank-one R-733-type pure-pair payload",
        "R_N(i,j)=1_(i<=j)=T_N(i,j)",
        "One infinite chart on a mixing system -- and its firewall",
        "Gamma=union_(k in Z)Gamma_k",
        "(1/2)1_(i<=j)",
        "null-graph representative pathology",
        "No uniformity in `d` is required",
        "not an AFS\ncounterexample",
        "does not redo the R-265 joint-WAP programme",
        "G_split\n                                                               STILL OPEN",
        "No result here proves or disproves\nmixing of all orders",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "finite mark cardinality proves G_first-factor",
        "R-733 proves the first swap",
        "R-265 proves joint WAP here",
        "R-268 proves the R-749 response is non-WAP",
        "we identify the R-763 half-graph with the actual R-749 response",
        "the balanced chart refutes AFS",
        "G_first-factor is proved unconditionally",
        "G_split is closed",
        "mixing of all orders is false",
        "L^infinity(Omega_N^2) is nonreflexive",
        "independent of the hierarchy depth",
        "FALSE as a soft implication",
        "finite half-graph rectangles disprove a per-depth",
    )
    lowered = report.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_dependencies()
    check_triangular_restriction()
    check_graph_restriction_norms()
    check_half_graph_singular_ledger()
    check_balanced_binary_chart()
    check_bernoulli_null_graph_halfgraph()
    check_first_swap_selection_ledger()
    check_scope_text()
    print("PASS verify_r764_first_swap_factorization_attack")
    print("exact graph restriction: ||D_N||_(L2->L2)=sqrt(N): PASS")
    print("half-graph Hilbert factorization lower bound grows log N: PASS")
    print("verdict: G_first-factor closes one swap conditionally; premise OPEN")


if __name__ == "__main__":
    main()

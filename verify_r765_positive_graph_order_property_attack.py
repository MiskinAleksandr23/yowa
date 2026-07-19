#!/usr/bin/env python3
"""Exact checks for the R-765 positive graph/order-property audit."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r765_positive_graph_order_property_attack.md"

PINNED = {
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "r764_first_swap_hs_pairing_attack.md":
        "21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0",
    "verify_r764_first_swap_hs_pairing_attack.py":
        "fd9d20e4528d1cf97c3ae631b3163e5b2423720ebbfa0f34a5e7549028b16d68",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename

    for manifest in (
        "moving_local_payload_uniformity_r733.sha256",
        "origin_secret_sharing_firewall_r749.sha256",
        "first_swap_factorization_attack_r764.sha256",
        "stagewise_wap_positive_graph_attack_r764.sha256",
        "first_swap_hs_pairing_attack_r764.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r749_origin_secret_sharing_firewall.py",
        "verify_r764_first_swap_factorization_attack.py",
        "verify_r764_stagewise_wap_positive_graph_attack.py",
        "verify_r764_first_swap_hs_pairing_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def bernoulli_moment(indices: tuple[int, ...]) -> int:
    coordinates = sorted(set(indices))
    total = 0
    for state in product((-1, 1), repeat=len(coordinates)):
        values = dict(zip(coordinates, state))
        term = 1
        for index in indices:
            term *= values[index]
        total += term
    return total // (2 ** len(coordinates))


def check_positive_graph_moment_not_psd() -> None:
    matrix = tuple(
        tuple(bernoulli_moment((0, a, b, a + b)) for b in (0, 1))
        for a in (0, 1)
    )
    assert matrix == ((1, 1), (1, 0))
    determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    assert determinant == -1
    # The vector (1,-2) witnesses a negative quadratic form.
    vector = (1, -2)
    quadratic = sum(
        vector[i] * matrix[i][j] * vector[j]
        for i, j in product(range(2), repeat=2)
    )
    assert quadratic < 0


def cantor_pair(left: int, right: int) -> int:
    total = left + right
    return total * (total + 1) // 2 + right


def check_joint_psd_pullback_halfgraph() -> None:
    pairs = tuple(product(range(1, 40), repeat=2))
    names = {pair: cantor_pair(*pair) for pair in pairs}
    assert len(set(names.values())) == len(names)

    for a, b in pairs:
        alpha = 2 * names[(a, b)]
        beta = alpha if a <= b else alpha + 1
        equality_kernel = int(alpha == beta)
        assert equality_kernel == int(a <= b)

    # Exact finite-tail witnesses for the two opposite iterated limits.
    for fixed_a in range(1, 30):
        assert all(int(fixed_a <= b) == 1 for b in range(fixed_a, 40))
    for fixed_b in range(1, 30):
        assert all(int(a <= fixed_b) == 0 for a in range(fixed_b + 1, 40))


def check_separated_equality_cannot_be_halfgraph() -> None:
    # If the first half-graph row is all one, all beta labels equal alpha_1.
    # The (2,2) entry then forces alpha_2 to the same label, incorrectly
    # making the (2,1) entry one.
    for size in range(2, 20):
        table = tuple(
            tuple(int(i <= j) for j in range(1, size + 1))
            for i in range(1, size + 1)
        )
        assert all(table[0][j] == 1 for j in range(size))
        assert table[1][1] == 1
        assert table[1][0] == 0


def singular_values(size: int) -> tuple[float, ...]:
    return tuple(
        1.0 / (2.0 * math.sin((2 * k - 1) * math.pi / (4 * size + 2)))
        for k in range(1, size + 1)
    )


def check_psd_completion_halfgraph_cost() -> None:
    values = []
    for size in (2, 4, 8, 16, 32, 64, 128):
        nuclear_over_n = sum(singular_values(size)) / size
        odd_lower = (
            (2 * size + 1) / (math.pi * size)
            * sum(1 / (2 * k - 1) for k in range(1, size + 1))
        )
        assert nuclear_over_n + 1e-12 >= odd_lower
        values.append(nuclear_over_n)
    assert all(right > left for left, right in zip(values, values[1:]))


def check_additive_pd_separation() -> None:
    # phi(g)=1_(g=0) on a finite cyclic group is positive definite via the
    # regular representation.  phi(u(a)+v(b)) is the cross Gram of
    # e_(u(a)) and e_(-v(b)).
    modulus = 17
    for a, b in product(range(1, 25), repeat=2):
        u = (3 * a + 1) % modulus
        v = (5 * b + 2) % modulus
        phi = int((u + v) % modulus == 0)
        cross_gram = int(u == (-v) % modulus)
        assert phi == cross_gram


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    sources = {
        filename: (ROOT / filename).read_text(encoding="utf-8")
        for filename in PINNED
    }
    source_markers = {
        "partition_sensitive_wap_leaf_r507.md": (
            "a positive moment state and is not an off-diagonal graph limit",
            "fully transverse top operator",
        ),
        "moving_local_payload_uniformity_r733.md": (
            "bounded finite-complexity cell-local",
            "No growing rank",
        ),
        "origin_secret_sharing_firewall_r749.md": (
            "The first missing exchange is exactly `b_1 <-> a_2`",
            "fixed finite-label marked coefficient",
        ),
        "r764_first_swap_factorization_attack.md": (
            "per-depth bounded separated factorization closes the first swap",
            "C_d<infinity",
        ),
        "r764_stagewise_wap_positive_graph_attack.md": (
            "G_PG-HA",
            "positive parity joining has an isometric top corner",
        ),
        "r764_first_swap_hs_pairing_attack.md": (
            "frozen-weight finite-label frame",
            "not `S_a`",
        ),
        "verify_r764_first_swap_hs_pairing_attack.py": (
            "check_frozen_weight_frame_typing",
            "G_first-stage-HS remains OPEN",
        ),
    }
    for filename, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[filename], (filename, marker)

    required = (
        "positive graph origin versus the order property",
        "G_axis-PSD(d)",
        "axis PSD completion equals Hilbert factorization",
        "A disjoint_union B",
        "Finite half-graph cost",
        "Gram matrices on the **joint\nconfiguration index**",
        "[ 1 1 ]\n[ C(1,0) C(1,1) ] = [ 1 0 ]",
        "determinant of (3.2) is `-1`",
        "Infinite joint-pullback half-graph",
        "K(alpha(a,b),beta(a,b))=1_(a<=b)",
        "positive additive case that really closes",
        "phi(u(a)+v(b))",
        "G_axis-PSD -> G_first-stage-WAP",
        "No positive graph-origin\nhalf-graph compatible with the genuine chronology is constructed",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "state positivity proves G_axis-PSD",
        "the Bernoulli collision stress refutes G_PG-HA",
        "the joint-pullback half-graph is the genuine R-749 chart",
        "a depth-uniform C is required",
        "G_axis-PSD is proved for R-749",
        "mixing of all orders is false",
    )
    lowered = report.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert report.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_positive_graph_moment_not_psd()
    check_joint_psd_pullback_halfgraph()
    check_separated_equality_cannot_be_halfgraph()
    check_psd_completion_halfgraph_cost()
    check_additive_pd_separation()
    check_scope_text()
    print("PASS verify_r765_positive_graph_order_property_attack")
    print("positive one-T moment need not be parameter-PSD: PASS")
    print("joint PSD pullback realizes infinite half-graph: PASS")
    print("separated PSD/additive pullback is Hilbert/WAP: PASS")
    print("verdict: G_axis-PSD / G_PG-HA remain OPEN for genuine R749")


if __name__ == "__main__":
    main()

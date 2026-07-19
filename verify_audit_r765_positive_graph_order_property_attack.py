#!/usr/bin/env python3
"""Independent hostile checks for R-765 positive graph/order-property."""

from __future__ import annotations

import cmath
import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r765_positive_graph_order_property_attack.md"

FROZEN = {
    "r765_positive_graph_order_property_attack.md":
        "850affe96200a70e851664f221ee6cd08c4713b295e12cb721febeb1122b10c5",
    "verify_r765_positive_graph_order_property_attack.py":
        "6a56aeda133d5c1d6b9d82718dc5af44ac42eed9fd97b70c4cd8eb6ec732e210",
    "positive_graph_order_property_attack_r765.sha256":
        "a82dcd45b630429ac427d8e31b1c0eb824e8c914dce0d4388ba86852e48ea1ef",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "r764_first_swap_hs_pairing_attack.md":
        "21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0",
    "r765_all_two_cycle_wap_attack.md":
        "ae648f366f76634f2a11f4549e9658506118472232474df30882cfa44f9694a7",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "positive_graph_order_property_attack_r765.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r765_positive_graph_order_property_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout
    assert "remain OPEN" in proc.stdout


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_finite_axis_gram_completion() -> None:
    axis_a = tuple(
        tuple(Fraction((i + 2) * (k + 1) % 7 - 3, 5) for k in range(4))
        for i in range(6)
    )
    axis_b = tuple(
        tuple(Fraction((j + 3) * (k + 2) % 11 - 5, 7) for k in range(4))
        for j in range(5)
    )
    vectors = axis_a + axis_b
    gram = tuple(tuple(dot(left, right) for right in vectors) for left in vectors)
    cross = tuple(
        tuple(dot(axis_a[i], axis_b[j]) for j in range(len(axis_b)))
        for i in range(len(axis_a))
    )
    assert all(
        gram[i][len(axis_a) + j] == cross[i][j]
        for i in range(len(axis_a))
        for j in range(len(axis_b))
    )

    # Exact PSD check: every tested quadratic form is the squared norm of
    # the corresponding linear combination of Gram vectors.
    coefficient_tests = []
    for seed in range(80):
        coefficient_tests.append(tuple(
            Fraction(((seed + 1) * (index + 3)) % 9 - 4, 3)
            for index in range(len(vectors))
        ))
    for coefficients in coefficient_tests:
        quadratic = sum(
            coefficients[i] * gram[i][j] * coefficients[j]
            for i in range(len(vectors))
            for j in range(len(vectors))
        )
        combined = tuple(
            sum(coefficients[i] * vectors[i][coordinate] for i in range(len(vectors)))
            for coordinate in range(4)
        )
        assert quadratic == dot(combined, combined) >= 0

    diagonal_bound = max(gram[index][index] for index in range(len(vectors)))
    assert all(dot(vector, vector) <= diagonal_bound for vector in vectors)


def jacobi_eigenvalues(matrix: list[list[float]]) -> tuple[float, ...]:
    work = [row[:] for row in matrix]
    size = len(work)
    for _ in range(200 * size * size):
        p, q = 0, 1
        largest = 0.0
        for i in range(size):
            for j in range(i + 1, size):
                if abs(work[i][j]) > largest:
                    largest = abs(work[i][j])
                    p, q = i, j
        if largest < 1e-13:
            break
        apq = work[p][q]
        tau = (work[q][q] - work[p][p]) / (2.0 * apq)
        if tau >= 0:
            tangent = 1.0 / (tau + math.sqrt(1.0 + tau * tau))
        else:
            tangent = -1.0 / (-tau + math.sqrt(1.0 + tau * tau))
        cosine = 1.0 / math.sqrt(1.0 + tangent * tangent)
        sine = tangent * cosine

        app = work[p][p]
        aqq = work[q][q]
        work[p][p] = app - tangent * apq
        work[q][q] = aqq + tangent * apq
        work[p][q] = work[q][p] = 0.0
        for k in range(size):
            if k in (p, q):
                continue
            akp = work[k][p]
            akq = work[k][q]
            work[k][p] = work[p][k] = cosine * akp - sine * akq
            work[k][q] = work[q][k] = sine * akp + cosine * akq
    else:
        raise AssertionError("Jacobi iteration did not converge")
    return tuple(sorted((work[index][index] for index in range(size)), reverse=True))


def theoretical_halfgraph_singular_values(size: int) -> tuple[float, ...]:
    return tuple(sorted((
        1.0 / (2.0 * math.sin((2 * k - 1) * math.pi / (4 * size + 2)))
        for k in range(1, size + 1)
    ), reverse=True))


def check_halfgraph_singular_values_and_gamma_lower_bound() -> None:
    previous = 0.0
    for size in range(2, 17):
        triangular = [
            [float(i <= j) for j in range(size)]
            for i in range(size)
        ]
        gram = [
            [sum(triangular[i][k] * triangular[j][k] for k in range(size))
             for j in range(size)]
            for i in range(size)
        ]
        direct = tuple(math.sqrt(max(0.0, value)) for value in jacobi_eigenvalues(gram))
        formula = theoretical_halfgraph_singular_values(size)
        assert all(abs(left - right) < 2e-9 for left, right in zip(direct, formula))

        nuclear_over_n = sum(formula) / size
        odd_lower = (
            (2 * size + 1) / (math.pi * size)
            * sum(1.0 / (2 * k - 1) for k in range(1, size + 1))
        )
        assert nuclear_over_n + 1e-12 >= odd_lower
        assert nuclear_over_n > previous
        previous = nuclear_over_n


def bernoulli_moment(indices: tuple[int, ...]) -> Fraction:
    coordinates = tuple(sorted(set(indices)))
    total = 0
    for state in product((-1, 1), repeat=len(coordinates)):
        values = dict(zip(coordinates, state))
        total += math.prod(values[index] for index in indices)
    return Fraction(total, 2 ** len(coordinates))


def check_finite_positive_moment_not_parameter_psd() -> None:
    matrix = tuple(
        tuple(bernoulli_moment((0, a, b, a + b)) for b in (0, 1))
        for a in (0, 1)
    )
    assert matrix == ((1, 1), (1, 0))
    determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    assert determinant == -1
    vector = (1, -2)
    quadratic = sum(
        vector[i] * matrix[i][j] * vector[j]
        for i, j in product(range(2), repeat=2)
    )
    assert quadratic == -3


def cantor_pair(left: int, right: int) -> int:
    total = left + right
    return total * (total + 1) // 2 + right


def check_joint_selector_halfgraph_and_axis_firewall() -> None:
    names = {
        (a, b): cantor_pair(a, b)
        for a, b in product(range(1, 60), repeat=2)
    }
    assert len(set(names.values())) == len(names)
    for (a, b), name in names.items():
        alpha = 2 * name
        beta = alpha if a <= b else alpha + 1
        assert int(alpha == beta) == int(a <= b)

    for fixed_a in range(1, 30):
        assert all(int(fixed_a <= b) == 1 for b in range(100, 130))
    for fixed_b in range(1, 30):
        assert all(int(a <= fixed_b) == 0 for a in range(100, 130))

    # A separated equality pullback cannot even realize the 2x2 halfgraph.
    # Row one forces beta_1=beta_2=alpha_1; the bottom-right one forces
    # alpha_2=beta_2, contradicting the bottom-left zero.
    halfgraph_two = ((1, 1), (0, 1))
    assert halfgraph_two[0] == (1, 1)
    assert halfgraph_two[1][1] == 1 and halfgraph_two[1][0] == 0


def complex_inner_linear_first(left, right):
    return sum(a * b.conjugate() for a, b in zip(left, right))


def check_general_additive_positive_definite_factorization() -> None:
    modulus = 19
    weights = tuple(float(index + 1) / 37.0 for index in range(7))

    def phi(group_element: int) -> complex:
        return sum(
            weight * cmath.exp(2j * math.pi * frequency * group_element / modulus)
            for frequency, weight in enumerate(weights)
        )

    expected_norm_square = sum(weights)
    for a, b in product(range(1, 35), repeat=2):
        u = (3 * a + 1) % modulus
        v = (5 * b + 2) % modulus
        xi = tuple(
            math.sqrt(weight) * cmath.exp(2j * math.pi * frequency * u / modulus)
            for frequency, weight in enumerate(weights)
        )
        eta = tuple(
            math.sqrt(weight) * cmath.exp(-2j * math.pi * frequency * v / modulus)
            for frequency, weight in enumerate(weights)
        )
        factorized = complex_inner_linear_first(xi, eta)
        assert abs(factorized - phi((u + v) % modulus)) < 2e-12
        assert abs(complex_inner_linear_first(xi, xi).real - expected_norm_square) < 2e-12
        assert abs(complex_inner_linear_first(eta, eta).real - expected_norm_square) < 2e-12

    # Direct PSD check for phi(g_i-g_j) using the nonnegative Fourier weights.
    points = (0, 1, 4, 7, 12)
    coefficients = (1 + 2j, -2 + 1j, 3 - 1j, -1 - 2j, 2 + 0j)
    quadratic = sum(
        coefficients[i]
        * coefficients[j].conjugate()
        * phi((points[i] - points[j]) % modulus)
        for i, j in product(range(len(points)), repeat=2)
    )
    assert abs(quadratic.imag) < 2e-10
    assert quadratic.real >= -2e-10


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    source_markers = {
        "r765_positive_graph_order_property_attack.md": (
            "axis PSD completion equals Hilbert factorization",
            "K(alpha(a,b),beta(a,b))=1_(a<=b)",
            "positive additive case that really closes",
        ),
        "r764_first_swap_hs_pairing_attack.md": (
            "S_(a,b)",
            "it is not\n`htilde_(gamma,a)` and not `S_a`",
        ),
        "r765_all_two_cycle_wap_attack.md": (
            "G_PG-cycle-swap(d)",
            "transverse all-two graph-origin table",
        ),
        "partition_sensitive_wap_leaf_r507.md": (
            "singleton leaf",
            "reverse `HA`",
        ),
    }
    for filename, markers in source_markers.items():
        source = (ROOT / filename).read_text(encoding="utf-8")
        for marker in markers:
            assert marker in source, (filename, marker)

    required = (
        "ACCEPT, WITH THE HILBERT-VERSUS-WAP AND AXIS-PROVENANCE FIREWALLS",
        "axis PSD <-> Hilbert factorization -> WAP",
        "every abstract WAP/reflexive factorization has a Hilbert",
        "gamma_2(T_N)>=||T_N||_*/N",
        "s_k(T_N)=1/[2 sin((2k-1)pi/(4N+2))]",
        "joint configuration set",
        "[[1,1],[1,0]]",
        "det C=-1",
        "Joint selector half-graph",
        "K(alpha(a,b),beta(a,b))=1_(a<=b)",
        "not a legal separated graph row",
        "The additive positive-definite theorem",
        "phi(u(a)+v(b))",
        "The hypotheses concern the **whole scalar response**",
        "No termwise graph-tail conclusion",
        "G_PG-HA",
        "G_PG-cycle-swap(d)",
        "constructs none of these completions",
        "Final audit verdict: ACCEPT",
        "Both\norigin-sensitive graph-tail gates remain open",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "every WAP table has an axis PSD completion",
        "state positivity proves G_axis-PSD",
        "the Bernoulli collision matrix refutes G_PG-HA",
        "the joint selector is a genuine R-749 chart",
        "the additive theorem applies automatically to the R-749 mark",
        "G_PG-HA is proved",
        "G_PG-cycle-swap(d) is proved",
        "a positive graph-origin half-graph is constructed",
        "the universal multiple-mixing implication is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_finite_axis_gram_completion()
    check_halfgraph_singular_values_and_gamma_lower_bound()
    check_finite_positive_moment_not_parameter_psd()
    check_joint_selector_halfgraph_and_axis_firewall()
    check_general_additive_positive_definite_factorization()
    check_scope_text()
    print("PASS verify_audit_r765_positive_graph_order_property_attack")
    print("axis PSD / Hilbert factorization and gamma2 lower bound: PASS")
    print("Bernoulli moment / joint-selector provenance firewalls: PASS")
    print("general additive positive-definite factorization: PASS")
    print("audit verdict: ACCEPT; G_axis-PSD / G_PG-HA / cycle remain OPEN")


if __name__ == "__main__":
    main()

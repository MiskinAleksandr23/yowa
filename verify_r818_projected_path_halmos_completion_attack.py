#!/usr/bin/env python3
"""Exact finite checks for R-818.

The checker verifies the Halmos two-projection block, scaling of an arbitrary
response coefficient, the full complex weight convention, failure of the
sector projection to be Markov/unital, the conditional-rho lower floor, and
the equal-reader/unequal-tail completion firewall.

It does not construct physical conditional expectations for the selected
path, identify intermediate sorting vertices, prove rho decay, close the
matching-row compiler, prove multiple mixing, or construct a graph-origin
counterexample.
"""

from __future__ import annotations

from cmath import exp
from math import pi, sqrt
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r818_projected_path_halmos_completion_attack.md"

PINNED = {
    "r816_decorated_common_reader_covariance_attack.md":
        "b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc",
    "verify_r816_decorated_common_reader_covariance_attack.py":
        "a8d601ceb19cbf758f532934770afe807e4d75728a6c9b258ea5c30612770e4d",
    "decorated_common_reader_covariance_r816.sha256":
        "24328c49b2e0172c42e5bff96389853d73ad3f6b81631ab5976916ff72610c96",
    "audit_r816_decorated_common_reader_covariance_hostile.md":
        "7aed7103e67b51666f1c7c7c09131b0f293eb50be1ff31387bea8f10d9934802",
    "verify_audit_r816_decorated_common_reader_covariance_hostile.py":
        "027903405dd22770fd098503adcfb32aaec90e87fcd40af5d90953169c2096d9",
    "audit_decorated_common_reader_covariance_r816.sha256":
        "1acaf22c5967c58e02f3926419039e0a7c479d2973d545830e4d17d9ca13288d",
    "r814_matching_row_frame_spatialization_attack.md":
        "af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969",
    "audit_r814_matching_row_frame_spatialization_hostile.md":
        "32c32d73ccfab67cb20947b389487a73e02ec4d66d4e36250c2931b2b0ec5328",
    "r802_actual_physical_path_commutator_attack.md":
        "8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7",
    "r751_physical_kernel_soft_no_go.md":
        "e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052",
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Matrix = tuple[tuple[complex, ...], ...]
Vector = tuple[complex, ...]


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(len(right)))
              for j in range(len(right[0])))
        for i in range(len(left))
    )


def matsub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(left[i][j] - right[i][j] for j in range(len(left[0])))
                 for i in range(len(left)))


def adjoint(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i].conjugate() for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum(matrix[i][j] * vector[j] for j in range(len(vector)))
                 for i in range(len(matrix)))


def inner(left: Vector, right: Vector) -> complex:
    return sum(x.conjugate() * y for x, y in zip(left, right))


def max_error(left: Matrix, right: Matrix) -> float:
    return max(abs(left[i][j] - right[i][j])
               for i in range(len(left)) for j in range(len(left[0])))


def check_scalar_halmos_blocks() -> None:
    for magnitude, phase in ((.1, .0), (.3, .37), (.49, 1.13), (.5, .61)):
        k = magnitude * exp(1j * phase)
        d = (1 - sqrt(max(0.0, 1 - 4 * magnitude * magnitude))) / 2
        a = 1 - d
        p: Matrix = ((1 + 0j, 0j), (0j, 0j))
        q: Matrix = ((a + 0j, k), (k.conjugate(), d + 0j))
        assert max_error(matmul(p, p), p) < 1e-12
        assert max_error(matmul(q, q), q) < 1e-12
        assert max_error(adjoint(q), q) < 1e-12
        comm = matsub(matmul(p, q), matmul(q, p))
        expected: Matrix = ((0j, k), (-k.conjugate(), 0j))
        assert max_error(comm, expected) < 1e-12
        assert max_error(adjoint(comm), tuple(tuple(-x for x in row) for row in comm)) < 1e-12


def check_scaled_response_coefficient() -> None:
    # An arbitrary scalar rectangular operator K is scaled to norm <=1/2.
    k = 3.0 * exp(.71j)
    c = max(1.0, 2 * abs(k))
    ell = k / c
    d = (1 - sqrt(1 - 4 * abs(ell) ** 2)) / 2
    a = 1 - d
    p: Matrix = ((1 + 0j, 0j), (0j, 0j))
    q: Matrix = ((a + 0j, ell), (ell.conjugate(), d + 0j))
    comm = matsub(matmul(p, q), matmul(q, p))
    u = 2 - 1j
    h = -1 + 4j
    left = u.conjugate() * k * h
    embedded_u: Vector = (u, 0j)
    embedded_h: Vector = (0j, h)
    right = c * inner(embedded_u, matvec(comm, embedded_h))
    assert abs(left - right) < 1e-11


def check_complex_weight_direct_sum_convention() -> None:
    # Conjugate weights are placed in the first vector because the scalar
    # product is conjugate-linear there.
    data = (
        (1 + 2j, 2 - 1j, 3 + .5j, -1 + 4j),
        (-2 + .25j, -1j, 1 - 3j, 2 + 0j),
    )
    scalar = 0j
    block_scalar = 0j
    for weight, u, k, h in data:
        term = u.conjugate() * k * h
        scalar += weight * term
        block_u = weight.conjugate() * u
        block_scalar += block_u.conjugate() * k * h
    assert abs(scalar - block_scalar) < 1e-12


def check_sector_projection_not_markov() -> None:
    p: Matrix = ((1 + 0j, 0j), (0j, 0j))
    constant: Vector = (1 + 0j, 1 + 0j)
    assert matvec(p, constant) == (1 + 0j, 0j)
    assert matvec(p, constant) != constant

    # A complex off-diagonal Halmos projection also fails positivity in the
    # inherited coordinate cone.
    k = .3j
    d = (1 - sqrt(1 - 4 * abs(k) ** 2)) / 2
    q: Matrix = ((1 - d + 0j, k), (k.conjugate(), d + 0j))
    positive_vector: Vector = (1 + 0j, 1 + 0j)
    image = matvec(q, positive_vector)
    assert any(abs(value.imag) > 1e-12 for value in image)


def check_rho_lower_floor() -> None:
    response_floor = .4
    xi_bound = 2.0
    psi_bound = 5.0
    forced_rho = response_floor / (2 * xi_bound * psi_bound)
    assert abs(forced_rho - .02) < 1e-12
    for claimed_rho in (.01, .001, 0.0):
        r751_upper = 2 * claimed_rho * xi_bound * psi_bound
        assert r751_upper < response_floor


def check_equal_reader_unequal_tail_firewall() -> None:
    # Exact hard-frame Bernoulli shadow: common insertion d, output f,
    # tails df and -df.  Equal actual reader projections commute, but the
    # selected response is two.
    first = 0.0
    second = 0.0
    for d in (-1, 1):
        for f in (-1, 1):
            probability = .25
            u = f
            k_h_p = d * (d * f)
            k_h_q = d * (-d * f)
            first += probability * u * k_h_p
            second += probability * u * k_h_q
    residual = first - second
    assert first == 1 and second == -1 and residual == 2

    identity: Matrix = ((1 + 0j, 0j), (0j, 1 + 0j))
    comm = matsub(matmul(identity, identity), matmul(identity, identity))
    assert max(abs(value) for row in comm for value in row) == 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "abstract hilbert-space algebra, the answer is always yes",
        "[p,q]=[ 0 k ]",
        "orthogonal-projection commutator",
        "not in general conditional expectations",
        "p(1,1)=(1,0)!=(1,1)",
        "d=(i-sqrt(i-4k^*k))/2",
        "a=v(i-d)v^*",
        "<u,kh>=c<i_0u,[p,q]i_1h>",
        "actual intermediate finite sorting vertices",
        "rho(a_d,b_d|c_d)>=c/(2m_xm_psi)>0",
        "p_(a,n)=p_(b,n)=i",
        "g_projected-anchor-physical-completion",
        "actual physical completion identity and rho decay; open",
        "matching-row compiler closed; no",
        "universal multiple-mixing theorem; open",
        "graph-origin counterexample; none claimed",
        "not a counterexample to the theorem",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "halmos sector projection p=diag(i,0) -> constant-preserving markov conditional expectation; proved",
        "actual physical completion identity and rho decay; proved",
        "matching-row compiler closed; yes",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_scalar_halmos_blocks()
    check_scaled_response_coefficient()
    check_complex_weight_direct_sum_convention()
    check_sector_projection_not_markov()
    check_rho_lower_floor()
    check_equal_reader_unequal_tail_firewall()
    check_report_scope()
    print("R818 projected-path checks: ABSTRACT HALMOS COMPLETION EXACT")
    print("Physical conditional-expectation completion and rho decay remain OPEN")
    print("Equal-reader firewall: selected response 2, actual commutator 0")


if __name__ == "__main__":
    main()

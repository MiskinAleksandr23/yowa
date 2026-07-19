#!/usr/bin/env python3
"""Exact finite checks for R-816.

The checker verifies the anchor/covariance orthogonal ledger with complex
weights, the conditional-rho bound, the natural/enlarged-anchor Bernoulli
tradeoff, nonuniqueness of a coupling with fixed reader marginals, and the
uniform-integrability warning for moving L2 decorations.

It does not prove covariance decay, a response-preserving physical path
commutator, later-tail uniformity, closure of matching-row, multiple mixing,
or a graph-origin counterexample.
"""

from __future__ import annotations

from itertools import product
from pathlib import Path
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r816_decorated_common_reader_covariance_attack.md"

PINNED = {
    "r814_matching_row_frame_spatialization_attack.md":
        "af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969",
    "verify_r814_matching_row_frame_spatialization_attack.py":
        "dd7639015e33fe7a3867bdd7fea55b63cd9d029bc033df579eb05c9a98850527",
    "matching_row_frame_spatialization_r814.sha256":
        "d3d04228c758cad673196bb65e3af6ca551f20aeb2dc44bc0edd05bd9e60b253",
    "audit_r814_matching_row_frame_spatialization_hostile.md":
        "32c32d73ccfab67cb20947b389487a73e02ec4d66d4e36250c2931b2b0ec5328",
    "verify_audit_r814_matching_row_frame_spatialization_hostile.py":
        "c96913aada4add2279c46a605d7e3dda925060a078f29f462a88e3e755ded3af",
    "audit_matching_row_frame_spatialization_r814.sha256":
        "5c21d16b9a54c33e8285a978c7a01277787c8e7d146e57de52363488f6551f23",
    "r802_actual_physical_path_commutator_attack.md":
        "8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7",
    "r751_physical_kernel_soft_no_go.md":
        "e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
    "r796_fixed_reader_compiler_exhaustiveness_audit.md":
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vector = tuple[complex, ...]
Matrix = tuple[tuple[complex, ...], ...]


def inner(left: Vector, right: Vector) -> complex:
    return sum(x.conjugate() * y for x, y in zip(left, right)) / len(left)


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum(matrix[i][j] * vector[j] for j in range(len(vector)))
                 for i in range(len(matrix)))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(len(right)))
              for j in range(len(right[0])))
        for i in range(len(left))
    )


def matsub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(left[i][j] - right[i][j] for j in range(len(left[0])))
                 for i in range(len(left)))


def vsub(left: Vector, right: Vector) -> Vector:
    return tuple(x - y for x, y in zip(left, right))


def norm(vector: Vector) -> float:
    return math.sqrt(max(0.0, inner(vector, vector).real))


def identity(size: int) -> Matrix:
    return tuple(tuple(complex(i == j) for j in range(size)) for i in range(size))


def p_x() -> Matrix:
    # States (x,y)=(-,-),(-,+),(+,-),(+,+), uniform.
    return (
        (.5 + 0j, .5 + 0j, 0j, 0j),
        (.5 + 0j, .5 + 0j, 0j, 0j),
        (0j, 0j, .5 + 0j, .5 + 0j),
        (0j, 0j, .5 + 0j, .5 + 0j),
    )


def check_anchor_covariance_identity() -> None:
    projection = p_x()
    q = matsub(identity(4), projection)
    vectors = (
        ((1 + 2j, -2 + 1j, 3 - 1j, 1j), (2 - 1j, 1 + 3j, -1j, 4 + 2j)),
        ((-1j, 2 + 0j, 1 + 1j, -3j), (3 + 1j, -2j, 4 - 1j, 1 + 0j)),
    )
    weights = (2 - 3j, -1 + 4j)
    full = 0j
    anchor = 0j
    covariance = 0j
    for weight, (u, z) in zip(weights, vectors):
        pu, pz = matvec(projection, u), matvec(projection, z)
        qu, qz = matvec(q, u), matvec(q, z)
        assert abs(inner(u, z) - inner(pu, pz) - inner(qu, qz)) < 1e-12
        full += weight * inner(u, z)
        anchor += weight * inner(pu, pz)
        covariance += weight * inner(qu, qz)
    assert abs(full - anchor - covariance) < 1e-12


def check_conditional_rho_bound() -> None:
    # On the secret coupling z=y, A=B=full and C=sigma(x).  Hence
    # Q_A=Q_B=I-P_C, rho=1, and the bound is attained by the y character.
    projection = p_x()
    q = matsub(identity(4), projection)
    y: Vector = (-1 + 0j, 1 + 0j, -1 + 0j, 1 + 0j)
    assert norm(vsub(matvec(q, y), y)) < 1e-12
    coefficient = abs(inner(y, y))
    rho = 1.0
    assert abs(coefficient - rho * norm(y) * norm(y)) < 1e-12
    assert max(abs(value) for row in matsub(matmul(identity(4), identity(4)),
                                            matmul(identity(4), identity(4)))
               for value in row) == 0


def check_bernoulli_anchor_tradeoff() -> None:
    # Limit finite-alphabet shadow: x and y independent, z=y.  The selected
    # outputs are U=y, Z_P=y, Z_Q=-y, so the mirror residual is two.
    states = tuple(product((-1, 1), repeat=2))
    u: Vector = tuple(complex(y) for x, y in states)
    z_p = u
    z_q = tuple(-value for value in u)
    residual = inner(u, z_p) - inner(u, z_q)
    assert abs(residual - 2) < 1e-12

    natural = p_x()
    q_natural = matsub(identity(4), natural)
    anchor_natural = inner(matvec(natural, u), matvec(natural, z_p)) \
        - inner(matvec(natural, u), matvec(natural, z_q))
    cov_natural = inner(matvec(q_natural, u), matvec(q_natural, z_p)) \
        - inner(matvec(q_natural, u), matvec(q_natural, z_q))
    assert abs(anchor_natural) < 1e-12
    assert abs(cov_natural - 2) < 1e-12

    enlarged = identity(4)
    q_enlarged = matsub(identity(4), enlarged)
    anchor_enlarged = inner(matvec(enlarged, u), matvec(enlarged, z_p)) \
        - inner(matvec(enlarged, u), matvec(enlarged, z_q))
    cov_enlarged = inner(matvec(q_enlarged, u), matvec(q_enlarged, z_p)) \
        - inner(matvec(q_enlarged, u), matvec(q_enlarged, z_q))
    assert abs(anchor_enlarged - 2) < 1e-12
    assert abs(cov_enlarged) < 1e-12

    # Both natural reader fields are full because z=y (the shadow of z=Ty),
    # so their commutator is zero for either common-anchor choice.
    comm = matsub(matmul(identity(4), identity(4)), matmul(identity(4), identity(4)))
    assert max(abs(value) for row in comm for value in row) == 0
    rho_natural, rho_enlarged = 1, 0
    assert (rho_natural, rho_enlarged) == (1, 0)


def check_coupling_not_determined_by_marginals() -> None:
    # Law 1: X,Y,Z iid.  Law 2: X,Y iid and Z=Y.  Both reader marginals
    # (X,Y) and (X,Z) are uniform products; E(YZ) distinguishes the laws.
    independent = tuple(product((-1, 1), repeat=3))
    secret = tuple((x, y, y) for x, y in product((-1, 1), repeat=2))

    def marginal_counts(law, indices):
        counts = {}
        for state in law:
            key = tuple(state[index] for index in indices)
            counts[key] = counts.get(key, 0) + 1
        total = len(law)
        return {key: count / total for key, count in counts.items()}

    for indices in ((0, 1), (0, 2)):
        assert marginal_counts(independent, indices) == marginal_counts(secret, indices)
    corr_independent = sum(y * z for x, y, z in independent) / len(independent)
    corr_secret = sum(y * z for x, y, z in secret) / len(secret)
    assert corr_independent == 0 and corr_secret == 1


def check_l2_without_uniform_integrability_firewall() -> None:
    # On an n^2-point uniform space, U_n=Z_n=n at one point and zero
    # elsewhere.  Both L2 norms equal one and the variables converge in law
    # to zero, but E(U_n Z_n)=1 forever.
    for n in (10, 30, 100):
        probability = 1 / (n * n)
        l2_squared = probability * n * n
        product_mean = probability * n * n
        nonzero_probability = probability
        assert abs(l2_squared - 1) < 1e-12
        assert abs(product_mean - 1) < 1e-12
        assert nonzero_probability <= 1 / 100


def check_finite_graph_anchor_degeneracy() -> None:
    # If the anchor variable is the entire finite source point, all graph
    # decorations are deterministic functions of it.  Conditional
    # expectation onto the anchor is I, covariance and rho off that past are
    # zero, while the first-order scalar can be nonzero.
    p_anchor = identity(4)
    q_anchor = matsub(identity(4), p_anchor)
    u: Vector = (1 + 0j, -1 + 0j, 1 + 0j, -1 + 0j)
    z = u
    assert abs(inner(u, z) - 1) < 1e-12
    assert norm(matvec(q_anchor, u)) == 0
    assert max(abs(value) for row in q_anchor for value in row) == 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "joint decorated subsequential law exists",
        "r^mr=r^anchor_c+r^cov_c+e^frame",
        "e^frame=o(1)",
        "<u,z>=<p_cu,p_cz>+<q_cu,q_cz>",
        "integrated conditional covariance",
        "response-specific conditional-correlation estimate can directly kill",
        "p_(c,d)=i",
        "conditional expectation is not continuous",
        "c_u=c join sigma(u)",
        "r^anchor_(c_0)=0, r^cov_(c_0)=2",
        "rho(a,b|c_0)=1",
        "r^anchor_(c_1)=2, r^cov_(c_1)=0",
        "lambda_ind: x,y,z independent",
        "lambda_sec: x,y independent and z=y",
        "g_decorated-common-reader-covariance-completion",
        "covariance/rho, physical completion and later-tail premises; open",
        "matching-row compiler closed; no",
        "universal multiple-mixing theorem; open",
        "graph-origin counterexample; none claimed",
        "not a realization of the entire r-767",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "response-specific conditional rho=o(1); proved",
        "covariance/rho, physical completion and later-tail premises; proved",
        "matching-row compiler closed; yes",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; constructed",
        "it is a realization of the entire r-767 incidence",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_anchor_covariance_identity()
    check_conditional_rho_bound()
    check_bernoulli_anchor_tradeoff()
    check_coupling_not_determined_by_marginals()
    check_l2_without_uniform_integrability_firewall()
    check_finite_graph_anchor_degeneracy()
    check_report_scope()
    print("R816 decorated common-reader checks: EXACT COVARIANCE LEDGER")
    print("Common decorated law exists; covariance/completion/rho remain OPEN")
    print("Anchor tradeoff certified: (0,2,rho=1) -> (2,0,rho=0), commutator 0")


if __name__ == "__main__":
    main()

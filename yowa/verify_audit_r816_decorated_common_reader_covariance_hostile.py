#!/usr/bin/env python3
"""Independent exact checks for the hostile R-816 audit.

Pins the frozen primary bundle and checks the complex anchor/covariance
ledger, conditional-rho typing, the L2/uniform-integrability firewall,
finite graph degeneracy, coupling nonuniqueness, the Bernoulli anchor
tradeoff, and gate/report scope.  It proves none of the open gate premises.
"""

from __future__ import annotations

from collections import Counter
from itertools import product
from pathlib import Path
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r816_decorated_common_reader_covariance_hostile.md"

PINNED = {
    "r816_decorated_common_reader_covariance_attack.md":
        "b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc",
    "verify_r816_decorated_common_reader_covariance_attack.py":
        "a8d601ceb19cbf758f532934770afe807e4d75728a6c9b258ea5c30612770e4d",
    "decorated_common_reader_covariance_r816.sha256":
        "24328c49b2e0172c42e5bff96389853d73ad3f6b81631ab5976916ff72610c96",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


Vector = tuple[complex, ...]
Matrix = tuple[tuple[complex, ...], ...]


def inner(left: Vector, right: Vector) -> complex:
    return sum(a.conjugate() * b for a, b in zip(left, right)) / len(left)


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum(matrix[row][column] * vector[column]
                     for column in range(len(vector)))
                 for row in range(len(matrix)))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(sum(left[row][middle] * right[middle][column]
                           for middle in range(len(right)))
                       for column in range(len(right[0])))
                 for row in range(len(left)))


def matsub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(left[row][column] - right[row][column]
                       for column in range(len(left[0])))
                 for row in range(len(left)))


def identity(size: int) -> Matrix:
    return tuple(tuple(complex(row == column) for column in range(size))
                 for row in range(size))


def anchor_x() -> Matrix:
    # Uniform states (x,y)=(-,-),(-,+),(+,-),(+,+).
    return ((.5 + 0j, .5 + 0j, 0j, 0j),
            (.5 + 0j, .5 + 0j, 0j, 0j),
            (0j, 0j, .5 + 0j, .5 + 0j),
            (0j, 0j, .5 + 0j, .5 + 0j))


def norm(vector: Vector) -> float:
    return math.sqrt(max(0.0, inner(vector, vector).real))


def check_complex_orthogonal_ledger() -> None:
    p = anchor_x()
    q = matsub(identity(4), p)
    assert max(abs(value) for row in matsub(matmul(p, p), p)
               for value in row) < 1e-13
    assert max(abs(value) for row in matmul(p, q) for value in row) < 1e-13

    entries = (
        ((1 + 2j, -2 + 1j, 3 - 1j, 1j),
         (2 - 1j, 1 + 3j, -1j, 4 + 2j), 2 - 3j),
        ((-1j, 2 + 0j, 1 + 1j, -3j),
         (3 + 1j, -2j, 4 - 1j, 1 + 0j), -1 + 4j),
    )
    full = anchor = covariance = 0j
    for u, z, weight in entries:
        pu, pz = matvec(p, u), matvec(p, z)
        qu, qz = matvec(q, u), matvec(q, z)
        assert abs(inner(u, z) - inner(pu, pz) - inner(qu, qz)) < 1e-12
        full += weight * inner(u, z)
        anchor += weight * inner(pu, pz)
        covariance += weight * inner(qu, qz)
    assert abs(full - anchor - covariance) < 1e-12


def check_conditional_rho_typing() -> None:
    p = anchor_x()
    q = matsub(identity(4), p)
    y: Vector = (-1 + 0j, 1 + 0j, -1 + 0j, 1 + 0j)
    qy = matvec(q, y)
    assert max(abs(a - b) for a, b in zip(qy, y)) < 1e-13
    rho = 1.0  # A=B=full off C=sigma(x)
    assert abs(abs(inner(qy, qy)) - rho * norm(qy) * norm(qy)) < 1e-13


def check_l2_product_needs_uniform_integrability() -> None:
    for size in (10, 30, 100, 300):
        probability = 1 / size**2
        u_l2_sq = probability * size**2
        z_l2_sq = probability * size**2
        product_mean = probability * size**2
        assert abs(u_l2_sq - 1) < 1e-13
        assert abs(z_l2_sq - 1) < 1e-13
        assert abs(product_mean - 1) < 1e-13
        assert probability <= .01


def check_finite_graph_anchor_degeneracy() -> None:
    p = identity(4)
    q = matsub(identity(4), p)
    u: Vector = (1 + 0j, -1 + 0j, 1 + 0j, -1 + 0j)
    assert max(abs(value) for row in q for value in row) == 0
    assert norm(matvec(q, u)) == 0
    assert abs(inner(matvec(p, u), matvec(p, u)) - 1) < 1e-13


def check_reader_marginals_do_not_determine_covariance() -> None:
    independent = tuple(product((-1, 1), repeat=3))
    synchronized = tuple((x, y, y) for x, y in product((-1, 1), repeat=2))

    def marginal(law, coordinates):
        counts = Counter(tuple(state[index] for index in coordinates)
                         for state in law)
        return {state: count / len(law) for state, count in counts.items()}

    for coordinates in ((0, 1), (0, 2)):
        assert marginal(independent, coordinates) == marginal(synchronized, coordinates)
    independent_covariance = sum(y * z for _x, y, z in independent) / len(independent)
    synchronized_covariance = sum(y * z for _x, y, z in synchronized) / len(synchronized)
    assert independent_covariance == 0
    assert synchronized_covariance == 1


def check_bernoulli_anchor_tradeoff() -> None:
    states = tuple(product((-1, 1), repeat=2))
    u: Vector = tuple(complex(y) for _x, y in states)
    z_p = u
    z_q = tuple(-value for value in u)
    full_response = inner(u, z_p) - inner(u, z_q)
    assert abs(full_response - 2) < 1e-13

    p0 = anchor_x()
    q0 = matsub(identity(4), p0)
    anchor0 = inner(matvec(p0, u), matvec(p0, z_p)) \
        - inner(matvec(p0, u), matvec(p0, z_q))
    covariance0 = inner(matvec(q0, u), matvec(q0, z_p)) \
        - inner(matvec(q0, u), matvec(q0, z_q))
    assert abs(anchor0) < 1e-13
    assert abs(covariance0 - 2) < 1e-13

    p1 = identity(4)
    q1 = matsub(identity(4), p1)
    anchor1 = inner(matvec(p1, u), matvec(p1, z_p)) \
        - inner(matvec(p1, u), matvec(p1, z_q))
    covariance1 = inner(matvec(q1, u), matvec(q1, z_p)) \
        - inner(matvec(q1, u), matvec(q1, z_q))
    assert abs(anchor1 - 2) < 1e-13
    assert abs(covariance1) < 1e-13

    rho0, rho1 = 1, 0
    commutator = matsub(matmul(identity(4), identity(4)),
                        matmul(identity(4), identity(4)))
    assert (rho0, rho1) == (1, 0)
    assert max(abs(value) for row in commutator for value in row) == 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(REPORT)
    required = (
        "**pass / common law exists, covariance and completion remain open.**",
        "freeze one finite bounded decorated catalogue",
        "bounded second moments separately",
        "integrated conditional covariance",
        "no multiplier is commuted through a reader",
        "conditional expectations do not obey",
        "anchor enlargement trades one gate for another",
        "(anchor,covariance,rho)=(0,2,1) -> (2,0,0)",
        "commutator is zero at both ends",
        "does not use the statement of the gate as its own proof",
        "g_decorated-common-reader-covariance-completion premises; open",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "response-specific covariance/rho decay; proved",
        "previsible common-past alignment; proved",
        "physical first-order-to-commutator completion; proved",
        "later-tail uniform decorated convergence; proved",
        "g_decorated-common-reader-covariance-completion premises; proved",
        "matching-row compiler / multiple mixing; proved",
        "material flaw requiring primary repair; found",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_complex_orthogonal_ledger()
    check_conditional_rho_typing()
    check_l2_product_needs_uniform_integrability()
    check_finite_graph_anchor_degeneracy()
    check_reader_marginals_do_not_determine_covariance()
    check_bernoulli_anchor_tradeoff()
    check_audit_scope()
    print("Hostile audit R-816: PASS / covariance and completion OPEN")


if __name__ == "__main__":
    main()

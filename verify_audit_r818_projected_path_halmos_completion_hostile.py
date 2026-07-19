#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-818 Halmos completion.

This audit checker adds a genuinely rectangular rank-deficient polar block,
tests kernel/final-complement behavior, rechecks scaling and complex phase
placement, and reproduces the conditional-rho floor and Bernoulli response
2 versus physical commutator 0.

It does not turn the Halmos projections into conditional expectations,
construct omitted physical sorting vertices, prove rho decay, close the
matching-row compiler, prove multiple mixing, or construct a graph-origin
counterexample.
"""

from __future__ import annotations

from cmath import exp
from math import pi, sqrt
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r818_projected_path_halmos_completion_hostile.md"

PINNED = {
    "r818_projected_path_halmos_completion_attack.md":
        "6cc44c3bc1497df6c5e6a7e484a619fbefcf98b672d9832ce66aba436e69f371",
    "verify_r818_projected_path_halmos_completion_attack.py":
        "fbe6d7d81d049ece336417fb0172f3863e30230bdbee9b2ba875d48b3b8568d1",
    "projected_path_halmos_completion_r818.sha256":
        "469ed8035dac36ac1a276e3293f18ecfc1840a4c485bd6aa3a744e9598336b86",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Matrix = tuple[tuple[complex, ...], ...]
Vector = tuple[complex, ...]


def shape(matrix: Matrix) -> tuple[int, int]:
    return len(matrix), len(matrix[0])


def zeros(rows: int, columns: int) -> Matrix:
    return tuple(tuple(0j for _ in range(columns)) for _ in range(rows))


def eye(size: int) -> Matrix:
    return tuple(tuple(1 + 0j if i == j else 0j for j in range(size))
                 for i in range(size))


def diagonal(values: tuple[complex, ...]) -> Matrix:
    return tuple(tuple(value if i == j else 0j
                       for j, value in enumerate(values))
                 for i, _ in enumerate(values))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    left_rows, shared = shape(left)
    right_rows, right_columns = shape(right)
    assert shared == right_rows
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(shared))
              for j in range(right_columns))
        for i in range(left_rows)
    )


def adjoint(matrix: Matrix) -> Matrix:
    rows, columns = shape(matrix)
    return tuple(tuple(matrix[i][j].conjugate() for i in range(rows))
                 for j in range(columns))


def matsub(left: Matrix, right: Matrix) -> Matrix:
    assert shape(left) == shape(right)
    rows, columns = shape(left)
    return tuple(tuple(left[i][j] - right[i][j] for j in range(columns))
                 for i in range(rows))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    rows, columns = shape(matrix)
    assert columns == len(vector)
    return tuple(sum(matrix[i][j] * vector[j] for j in range(columns))
                 for i in range(rows))


def block_2x2(a: Matrix, b: Matrix, c: Matrix, d: Matrix) -> Matrix:
    ar, ac = shape(a)
    br, bc = shape(b)
    cr, cc = shape(c)
    dr, dc = shape(d)
    assert ar == br and cr == dr and ac == cc and bc == dc
    top = tuple(a[i] + b[i] for i in range(ar))
    bottom = tuple(c[i] + d[i] for i in range(cr))
    return top + bottom


def inner(left: Vector, right: Vector) -> complex:
    return sum(x.conjugate() * y for x, y in zip(left, right))


def max_error(left: Matrix, right: Matrix) -> float:
    assert shape(left) == shape(right)
    rows, columns = shape(left)
    return max(abs(left[i][j] - right[i][j])
               for i in range(rows) for j in range(columns))


def check_rectangular_polar_support() -> None:
    # V:C^3->C^4 has two orthonormal polar columns, a one-dimensional
    # initial kernel, and a one-dimensional unused final complement.
    root2 = sqrt(2)
    phase = exp(1j * .37)
    v: Matrix = (
        (phase / root2, 0j, 0j),
        (1j * phase / root2, 0j, 0j),
        (0j, 1 + 0j, 0j),
        (0j, 0j, 0j),
    )
    for singular_values in ((.17, .43, 0.), (.5, .31, 0.)):
        abs_k = diagonal(tuple(complex(value) for value in singular_values))
        k = matmul(v, abs_k)
        d_values = tuple(
            (1 - sqrt(max(0., 1 - 4 * value * value))) / 2
            for value in singular_values
        )
        d = diagonal(tuple(complex(value) for value in d_values))
        one_minus_d = diagonal(tuple(complex(1 - value)
                                     for value in d_values))
        a = matmul(matmul(v, one_minus_d), adjoint(v))
        q = block_2x2(a, k, adjoint(k), d)
        p = block_2x2(eye(4), zeros(4, 3), zeros(3, 4), zeros(3, 3))
        assert max_error(matmul(q, q), q) < 2e-12
        assert max_error(adjoint(q), q) < 2e-12

        comm = matsub(matmul(p, q), matmul(q, p))
        expected = block_2x2(
            zeros(4, 4), k,
            tuple(tuple(-value for value in row) for row in adjoint(k)),
            zeros(3, 3),
        )
        assert max_error(comm, expected) < 2e-12

        # Bottom kernel coordinate and top final-complement coordinate are
        # both killed by the chosen smaller-root completion.
        bottom_kernel = (0j, 0j, 0j, 0j, 0j, 0j, 1 + 0j)
        top_complement = (0j, 0j, 0j, 1 + 0j, 0j, 0j, 0j)
        assert max(abs(value) for value in matvec(q, bottom_kernel)) < 2e-12
        assert max(abs(value) for value in matvec(q, top_complement)) < 2e-12


def check_scaling_and_phases() -> None:
    # Two rectangular scalar arms with the primary's domain/output order.
    k_q = 2.3 * exp(.21j)
    k_p = .7 * exp(-.63j)
    omega_q = 1.2 - .4j
    omega_p = -.8 + .9j
    u_q = .3 + 1.1j
    u_p = -1.4 + .2j
    h_q = .7 - .5j
    h_p = -1.2 + 1.3j

    # K=[0 KQ; KP 0], H=(hQ,hP).
    k: Matrix = ((0j, k_q), (k_p, 0j))
    h: Vector = (h_q, h_p)
    u: Vector = (omega_q.conjugate() * u_q,
                 -omega_p.conjugate() * u_p)
    response = inner(u, matvec(k, h))
    explicit = (omega_q * u_q.conjugate() * k_q * h_p
                - omega_p * u_p.conjugate() * k_p * h_q)
    assert abs(response - explicit) < 1e-12

    # Verify scaling on each singular scalar block.  A generic 2x2 K would
    # require an SVD; the coefficient identity itself uses only L=K/c.
    norm_upper = abs(k_q) + abs(k_p)
    c = max(1., 2 * norm_upper)
    ell: Matrix = tuple(tuple(value / c for value in row) for row in k)
    assert max(sum(abs(value) for value in row) for row in ell) <= .5 + 1e-12
    assert abs(c * inner(u, matvec(ell, h)) - response) < 1e-12


def check_nonmarkov_caveat() -> None:
    p = block_2x2(eye(2), zeros(2, 2), zeros(2, 2), zeros(2, 2))
    # Both positive-mass components of an inherited probability direct sum
    # contribute a nonzero constant coordinate.
    constant: Vector = (sqrt(.4), sqrt(.4), sqrt(.6), sqrt(.6))
    assert matvec(p, constant) != constant

    # A complex scalar Halmos block fails the inherited real positive cone.
    k = .3j
    d = (1 - sqrt(1 - 4 * abs(k) ** 2)) / 2
    q: Matrix = ((1 - d + 0j, k), (k.conjugate(), d + 0j))
    image = matvec(q, (1 + 0j, 1 + 0j))
    assert any(abs(value.imag) > 1e-12 for value in image)


def check_rho_floor() -> None:
    response = .37
    xi_bound = 1.7
    psi_bound = 2.4
    floor = response / (2 * xi_bound * psi_bound)
    assert floor > 0
    for rho in (floor / 2, floor / 10, 0.):
        assert 2 * rho * xi_bound * psi_bound < response


def check_shifted_bernoulli_firewall() -> None:
    # The exact inverse shift is a chronology tag.  Algebraically, after
    # applying U^(n+1) to -U^(-1)(df), both arms reduce to +/-U^n(df).
    first = 0.
    second = 0.
    for d in (-1, 1):
        for f in (-1, 1):
            probability = .25
            u_n = f
            p_arm = d * (d * f)
            q_arm_after_shift_cancellation = d * (-d * f)
            first += probability * u_n * p_arm
            second += probability * u_n * q_arm_after_shift_cancellation
    assert first == 1.
    assert second == -1.
    assert first - second == 2.

    identity = eye(3)
    comm = matsub(matmul(identity, identity), matmul(identity, identity))
    assert max(abs(value) for row in comm for value in row) == 0.


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    required = (
        "pass, with one scope emphasis and no mathematical correction",
        "rectangular, noninjective and nonsurjective polar-support case",
        "`d=0` on `ker k`",
        "the threshold `1/2` is sharp",
        "the phase convention in the primary is therefore exact",
        "harmless **algebraically**",
        "not the omitted finite sorting vertices",
        "rho(a,b|c)>=c/(2m_xm_psi)",
        "h^q=-u^(-1)(df)",
        "selected first-order response =1-(-1)=2",
        "actual reader projections =i,i",
        "not a counterexample to multiple mixing",
        "matching-row compiler / universal theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "physical path completion; pass",
        "matching-row compiler / universal theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_rectangular_polar_support()
    check_scaling_and_phases()
    check_nonmarkov_caveat()
    check_rho_floor()
    check_shifted_bernoulli_firewall()
    check_audit_scope()
    print("R818 hostile audit: PASS")
    print("Rectangular Halmos block exact; physical CE completion remains OPEN")
    print("Bernoulli firewall retained inverse-shift tail: response 2, commutator 0")


if __name__ == "__main__":
    main()

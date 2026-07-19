#!/usr/bin/env python3
"""Checks for the R-800 author self-audit.

This verifies the repaired primary/dependent hashes, a genuinely rectangular
four-space grading construction, weighted residual and Gram identities,
the genuine three-point conditional-expectation stress, and the explicit
self-audit/independent-audit scope.

It is not an independent audit and does not prove the physical R-800 gate,
multiple mixing, or a dynamical counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "self_audit_r800_six_sector_block_gram_completion.md"

PINNED = {
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
    "verify_r800_six_sector_block_gram_completion_attack.py":
        "a419dc2ea99fd65913e3b95676e8b371048394cc899b6e91a0861eddf6051ceb",
    "six_sector_block_gram_completion_r800.sha256":
        "4b1e6402b3542f5ed5b978e11b2956659489c7d054a5ed1e6ed532087d64c7eb",
    "r802_actual_physical_path_commutator_attack.md":
        "8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7",
    "verify_r802_actual_physical_path_commutator_attack.py":
        "3b27a1295c4f71cf46542272ea4e95c5184563d6a426b27cd0bb8aff5809eb19",
    "actual_physical_path_commutator_r802.sha256":
        "ec81a1851c982ceadeaaef85de33c93f6c6910753f6205595b1000b51c7e2f60",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Matrix = tuple[tuple[Fraction, ...], ...]
Vector = tuple[Fraction, ...]


def zeros(rows: int, cols: int) -> list[list[Fraction]]:
    return [[Fraction(0) for _ in range(cols)] for _ in range(rows)]


def freeze(a: list[list[Fraction]]) -> Matrix:
    return tuple(tuple(row) for row in a)


def matmul(a: Matrix, b: Matrix) -> Matrix:
    assert len(a[0]) == len(b)
    return tuple(
        tuple(
            sum((a[i][k] * b[k][j] for k in range(len(b))), Fraction(0))
            for j in range(len(b[0]))
        )
        for i in range(len(a))
    )


def matvec(a: Matrix, x: Vector) -> Vector:
    assert len(a[0]) == len(x)
    return tuple(
        sum((a[i][j] * x[j] for j in range(len(x))), Fraction(0))
        for i in range(len(a))
    )


def matsub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] - b[i][j] for j in range(len(a[0]))) for i in range(len(a)))


def matscale(c: Fraction, a: Matrix) -> Matrix:
    return tuple(tuple(c * value for value in row) for row in a)


def transpose(a: Matrix) -> Matrix:
    return tuple(tuple(a[j][i] for j in range(len(a))) for i in range(len(a[0])))


def dot(x: Vector, y: Vector) -> Fraction:
    assert len(x) == len(y)
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def add(x: Vector, y: Vector, sign: int = 1) -> Vector:
    return tuple(a + sign * b for a, b in zip(x, y))


def check_rectangular_four_space_repair() -> None:
    # Deliberately incompatible sizes for the old 2x2 endomorphism:
    # KQ: DP(3)->OQ(2), KP:DQ(4)->OP(3).
    oq, op, dq, dp = 2, 3, 4, 3
    assert (oq, op) != (dq, dp)
    kq: Matrix = (
        (Fraction(1), Fraction(2), Fraction(-1)),
        (Fraction(0), Fraction(3), Fraction(2)),
    )
    kp: Matrix = (
        (Fraction(2), Fraction(-1), Fraction(0), Fraction(1)),
        (Fraction(1), Fraction(1), Fraction(2), Fraction(0)),
        (Fraction(-2), Fraction(0), Fraction(1), Fraction(3)),
    )
    assert len(kq) == oq and len(kq[0]) == dp
    assert len(kp) == op and len(kp[0]) == dq
    assert oq != dq and op == dp  # one mismatch already kills old pairing

    n = oq + op + dq + dp
    off_oq, off_op, off_dq, off_dp = 0, oq, oq + op, oq + op + dq
    k_mut = zeros(n, n)
    for i in range(oq):
        for j in range(dp):
            k_mut[off_oq + i][off_dp + j] = kq[i][j]
    for i in range(op):
        for j in range(dq):
            k_mut[off_op + i][off_dq + j] = kp[i][j]
    k = freeze(k_mut)

    gamma_mut = zeros(n, n)
    for i in range(n):
        gamma_mut[i][i] = Fraction(1 if i < oq + op else -1)
    gamma = freeze(gamma_mut)
    gamma_k = matmul(gamma, k)
    k_gamma = matmul(k, gamma)
    assert gamma_k == k
    assert k_gamma == matscale(Fraction(-1), k)
    comm = matsub(gamma_k, k_gamma)
    assert comm == matscale(Fraction(2), k)

    wq, wp = Fraction(5, 2), Fraction(-3, 2)
    uq: Vector = (Fraction(2), Fraction(-1))
    up: Vector = (Fraction(1), Fraction(3), Fraction(-2))
    hq: Vector = (Fraction(2), Fraction(0), Fraction(-1), Fraction(1))
    hp: Vector = (Fraction(-1), Fraction(2), Fraction(3))
    u: Vector = tuple(wq * x for x in uq) + tuple(-wp * x for x in up) + (Fraction(0),) * (dq + dp)
    tail: Vector = (Fraction(0),) * (oq + op) + hq + hp

    kqhp = matvec(kq, hp)
    kphq = matvec(kp, hq)
    lhs = wq * dot(uq, kqhp) - wp * dot(up, kphq)
    y = tuple(value / 2 for value in matvec(comm, tail))
    rhs = dot(u, y)
    assert y == kqhp + kphq + (Fraction(0),) * (dq + dp)
    assert lhs == rhs

    # Exact real Gram polarization on the repaired total space.
    gram = (dot(add(u, y), add(u, y)) - dot(add(u, y, -1), add(u, y, -1))) / 4
    assert gram == lhs


def check_genuine_conditional_expectations() -> None:
    z, o, h = Fraction(0), Fraction(1), Fraction(1, 2)
    pa: Matrix = ((h, h, z), (h, h, z), (z, z, o))
    pb: Matrix = ((o, z, z), (z, h, h), (z, h, h))
    pr: Matrix = tuple(tuple(Fraction(1, 3) for _ in range(3)) for _ in range(3))
    for p in (pa, pb, pr):
        assert p == transpose(p)
        assert matmul(p, p) == p
    assert matmul(pa, pr) == pr == matmul(pr, pa)
    assert matmul(pb, pr) == pr == matmul(pr, pb)

    comm = matsub(matmul(pa, pb), matmul(pb, pa))
    assert comm[0][1] == -Fraction(1, 4)
    raw_uniform_l2_coefficient = comm[0][1] / 3
    normalized_atom_coefficient = 3 * raw_uniform_l2_coefficient
    assert raw_uniform_l2_coefficient == -Fraction(1, 12)
    assert normalized_atom_coefficient == -Fraction(1, 4)
    ctc = matmul(transpose(comm), comm)
    v: Vector = (o, -o, z)
    assert matvec(ctc, v) == tuple(Fraction(3, 16) * x for x in v)

    qa, qb = matsub(pa, pr), matsub(pb, pr)
    qaqb = matmul(qa, qb)
    frobenius_sq = sum((value * value for row in qaqb for value in row), Fraction(0))
    assert frobenius_sq == Fraction(1, 4)  # rank-one norm gives rho=1/2


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "two material defects",
        "may be rectangular",
        "was not justified",
        "four-space output/tail block",
        "genuine uniform three-point conditional-expectation example",
        "self-audit pass after material repair",
        "independent cross-audit pending",
        "this is an author self-audit, not an independent cross-audit",
        "[gamma,mathcal k]=2mathcal k",
        "old r2 projections",
        "genuine conditional-expectation stress; invalid",
        "abstract polarized squares -> completed r788 fixed-reader blocks; closed no",
        "premises of that physical gate; open",
        "universal multiple-mixing theorem; open",
        "dynamical counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "independent cross-audit; pass",
        "independent pass",
        "premises of that physical gate; proved",
        "universal multiple-mixing theorem; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_rectangular_four_space_repair()
    check_genuine_conditional_expectations()
    check_report_scope()
    print("R800 author self-audit checks: PASS AFTER MATERIAL REPAIR")
    print("Scope: independent cross-audit remains PENDING")


if __name__ == "__main__":
    main()

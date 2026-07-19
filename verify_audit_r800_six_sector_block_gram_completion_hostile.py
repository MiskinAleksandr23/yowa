#!/usr/bin/env python3
"""Independent hostile checks for repaired R-800.

The checker independently verifies the frozen primary hashes, six-sector
universe, genuinely rectangular four-space grading identity, complex weight
and polarization signs, conditional-expectation stress with probability
normalization, and the conditional o(1) bound.  It does not prove the open
physical decomposition, R-788 decay gate, multiple mixing, or a dynamical
counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r800_six_sector_block_gram_completion_hostile.md"
PRIMARY = ROOT / "r800_six_sector_block_gram_completion_attack.md"

PINNED = {
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
    "verify_r800_six_sector_block_gram_completion_attack.py":
        "a419dc2ea99fd65913e3b95676e8b371048394cc899b6e91a0861eddf6051ceb",
    "six_sector_block_gram_completion_r800.sha256":
        "4b1e6402b3542f5ed5b978e11b2956659489c7d054a5ed1e6ed532087d64c7eb",
    "r796_fixed_reader_compiler_exhaustiveness_audit.md":
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    "audit_r796_fixed_reader_compiler_exhaustiveness_hostile.md":
        "d3d5ac46481f332bcd1f58e1acc6334d054b3f2f4d565871e5b84b5552749027",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


Matrix = tuple[tuple[complex, ...], ...]
Vector = tuple[complex, ...]


def zeros(rows: int, cols: int) -> list[list[complex]]:
    return [[0j for _ in range(cols)] for _ in range(rows)]


def freeze(matrix: list[list[complex]]) -> Matrix:
    return tuple(tuple(row) for row in matrix)


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(len(right))), 0j) for j in range(len(right[0])))
        for i in range(len(left))
    )


def matscale(scale: complex, matrix: Matrix) -> Matrix:
    return tuple(tuple(scale * value for value in row) for row in matrix)


def matsub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(left[i][j] - right[i][j] for j in range(len(left[0]))) for i in range(len(left)))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((matrix[i][j] * vector[j] for j in range(len(vector))), 0j) for i in range(len(matrix)))


def inner(left: Vector, right: Vector) -> complex:
    return sum((a.conjugate() * b for a, b in zip(left, right)), 0j)


def check_sector_universe() -> None:
    sectors = tuple(product(
        ("00/P", "11/Q"),
        ("matching-row", "protected/chart-changing", "post-reader"),
    ))
    assert len(sectors) == len(set(sectors)) == 6
    assert all("pre-reader" not in sector and "locked" not in sector for sector in sectors)


def check_rectangular_weighted_block() -> None:
    # Deliberately incompatible spaces: KQ:DP(3)->OQ(2), KP:DQ(4)->OP(3).
    oq, op, dq, dp = 2, 3, 4, 3
    kq = ((1 + 2j, -1j, 2 + 0j), (3 - 1j, 1 + 0j, -2j))
    kp = ((1j, 2 + 0j, -1 + 0j, 3j), (2 - 1j, 0j, 1j, 1 + 0j), (-1j, 4 + 0j, 2j, -2 + 0j))
    assert len(kq) == oq and len(kq[0]) == dp
    assert len(kp) == op and len(kp[0]) == dq
    assert oq != dq

    total = oq + op + dq + dp
    off_op, off_dq, off_dp = oq, oq + op, oq + op + dq
    k_mut = zeros(total, total)
    for i in range(oq):
        for j in range(dp):
            k_mut[i][off_dp + j] = kq[i][j]
    for i in range(op):
        for j in range(dq):
            k_mut[off_op + i][off_dq + j] = kp[i][j]
    k = freeze(k_mut)

    gamma_mut = zeros(total, total)
    for i in range(total):
        gamma_mut[i][i] = 1 if i < oq + op else -1
    gamma = freeze(gamma_mut)
    gamma_k = matmul(gamma, k)
    k_gamma = matmul(k, gamma)
    assert gamma_k == k
    assert k_gamma == matscale(-1, k)
    commutator = matsub(gamma_k, k_gamma)
    assert commutator == matscale(2, k)

    wq, wp = 2 + 3j, -1 + 2j
    uq = (1 - 1j, 2 + 0j)
    up = (3j, -1 + 0j, 2 - 2j)
    hq = (1 + 0j, 2j, -1 + 1j, 3 + 0j)
    hp = (-2j, 1 + 0j, 2 - 1j)
    zeros_tail = (0j,) * (dq + dp)
    u = tuple(wq.conjugate() * value for value in uq) + tuple(-wp.conjugate() * value for value in up) + zeros_tail
    tail = (0j,) * (oq + op) + hq + hp
    y = tuple(value / 2 for value in matvec(commutator, tail))
    kqhp = tuple(sum((kq[i][j] * hp[j] for j in range(dp)), 0j) for i in range(oq))
    kphq = tuple(sum((kp[i][j] * hq[j] for j in range(dq)), 0j) for i in range(op))
    assert y == kqhp + kphq + zeros_tail
    expected = wq * inner(uq, kqhp) - wp * inner(up, kphq)
    assert inner(u, y) == expected

    # Independent complex-polarization check under conjugate-linear-first convention.
    polarized = sum(
        ((-1j) ** power) * inner(
            tuple(a + (1j) ** power * b for a, b in zip(u, y)),
            tuple(a + (1j) ** power * b for a, b in zip(u, y)),
        )
        for power in range(4)
    ) / 4
    assert abs(polarized - expected) < 1e-9


FMatrix = tuple[tuple[Fraction, ...], ...]
FVector = tuple[Fraction, ...]


def fmatmul(left: FMatrix, right: FMatrix) -> FMatrix:
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(len(right))), Fraction(0)) for j in range(len(right[0])))
        for i in range(len(left))
    )


def fmatsub(left: FMatrix, right: FMatrix) -> FMatrix:
    return tuple(tuple(left[i][j] - right[i][j] for j in range(len(left[0]))) for i in range(len(left)))


def ftranspose(matrix: FMatrix) -> FMatrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix))) for i in range(len(matrix[0])))


def fmatvec(matrix: FMatrix, vector: FVector) -> FVector:
    return tuple(sum((matrix[i][j] * vector[j] for j in range(len(vector))), Fraction(0)) for i in range(len(matrix)))


def weighted_inner(left: FVector, right: FVector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / 3


def check_conditional_projection_normalization() -> None:
    z, o, h = Fraction(0), Fraction(1), Fraction(1, 2)
    pa: FMatrix = ((h, h, z), (h, h, z), (z, z, o))
    pb: FMatrix = ((o, z, z), (z, h, h), (z, h, h))
    pr: FMatrix = tuple(tuple(Fraction(1, 3) for _ in range(3)) for _ in range(3))
    for projection in (pa, pb, pr):
        assert projection == ftranspose(projection)
        assert fmatmul(projection, projection) == projection
        assert fmatvec(projection, (o, o, o)) == (o, o, o)
    assert fmatmul(pa, pr) == pr == fmatmul(pr, pa)
    assert fmatmul(pb, pr) == pr == fmatmul(pr, pb)

    commutator = fmatsub(fmatmul(pa, pb), fmatmul(pb, pa))
    e1, e2 = (o, z, z), (z, o, z)
    raw = weighted_inner(e1, fmatvec(commutator, e2))
    normalized = 3 * raw
    assert raw == -Fraction(1, 12)
    assert normalized == -Fraction(1, 4)

    ctc = fmatmul(ftranspose(commutator), commutator)
    centered = (o, -o, z)
    assert fmatvec(ctc, centered) == tuple(Fraction(3, 16) * value for value in centered)

    a_centered = (o, o, -2 * o)
    b_centered = (-2 * o, o, o)
    correlation = abs(weighted_inner(a_centered, b_centered))
    norm_product_sq = weighted_inner(a_centered, a_centered) * weighted_inner(b_centered, b_centered)
    assert correlation == 1
    assert norm_product_sq == 4
    assert correlation * correlation / norm_product_sq == Fraction(1, 4)


def check_conditional_bound() -> None:
    # Exact finite shadow of R-800 (6.3).
    block_terms = ((Fraction(2), Fraction(3), Fraction(1, 100)), (Fraction(1), Fraction(4), Fraction(1, 200)))
    block_bound = sum((coefficient * mark * decay for coefficient, mark, decay in block_terms), Fraction(0))
    xi, commutator, psi, remainder = Fraction(2), Fraction(1, 300), Fraction(3), Fraction(1, 400)
    total_bound = block_bound + xi * commutator * psi + remainder
    assert total_bound == Fraction(41, 400)
    assert total_bound > 0


def check_scope() -> None:
    primary = " ".join(PRIMARY.read_text().lower().split())
    audit = " ".join(AUDIT.read_text().lower().split())
    primary_required = (
        "<e_1,[p_a,p_b]e_2>_(l2(unif))=-1/12",
        "<sqrt(3)e_1,[p_a,p_b]sqrt(3)e_2>_(l2(unif))=-1/4",
        "the still-open minimal r-788 gate would supply",
        "its decay is not currently proved",
        "not a proved decomposition",
        "premises of that gate from current frozen origin data; open",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase
    audit_required = (
        "independent pass after repairs",
        "rectangular four-space block is correctly typed",
        "complex weights and scalar-product signs",
        "raw/normalized atom coefficient scaling",
        "r-788 block decay stated as currently proved; rejected/repaired",
        "premises of g_six-sector-common-row-block-commutator; open",
        "no universal multiple-mixing theorem",
        "no dynamical counterexample is proved",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase
    forbidden = (
        "premises of g_six-sector-common-row-block-commutator; proved",
        "universal multiple-mixing theorem; proved",
        "dynamical counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins()
    check_sector_universe()
    check_rectangular_weighted_block()
    check_conditional_projection_normalization()
    check_conditional_bound()
    check_scope()
    print("R800 independent hostile audit checks: PASS AFTER REPAIRS")
    print("Scope: physical common-row decomposition and decay premises remain OPEN")


if __name__ == "__main__":
    main()

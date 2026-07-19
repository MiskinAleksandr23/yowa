#!/usr/bin/env python3
"""Exact finite/type checks for R-800.

This checker verifies the six-sector enumeration, the exact chart-grading
block commutator identity, its anticommutation/no-smallness property, real
and complex Gram polarization, the equal-reader/unequal-tail stress, the
order-one projection commutator, the quantitative o(1) ledger, report
scope, and frozen provenance.

It does not certify that the abstract polarized squares are completed
R-788 blocks, construct a common-row physical path factorization, prove
decay of its commutator, prove multiple mixing, or construct a dynamical
counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r800_six_sector_block_gram_completion_attack.md"

PINNED = {
    "r796_fixed_reader_compiler_exhaustiveness_audit.md":
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    "verify_r796_fixed_reader_compiler_exhaustiveness_audit.py":
        "a04b0eddb050dc1505ed9b971228676113b204f4463579e7a863e065b8be8c9c",
    "fixed_reader_compiler_exhaustiveness_r796.sha256":
        "ec0ba85a66071573da1a8c38d7fc628d7babc92a04d660ff63345f81fd78ba6e",
    "audit_r796_fixed_reader_compiler_exhaustiveness_hostile.md":
        "d3d5ac46481f332bcd1f58e1acc6334d054b3f2f4d565871e5b84b5552749027",
    "verify_audit_r796_fixed_reader_compiler_exhaustiveness_hostile.py":
        "872c7dba8f06149fb868fa75cb80bc2e19ea3ecedc96ca5e4e6206400cd4ac0e",
    "audit_fixed_reader_compiler_exhaustiveness_r796.sha256":
        "23c3175fbb51b435533ae97771a10c8dd3eade20d1684ec7cf6997fbf4dbe7c4",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
    "r751_physical_kernel_soft_no_go.md":
        "e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def inner(x: tuple[complex, ...], y: tuple[complex, ...]) -> complex:
    """Scalar product conjugate-linear in x and linear in y."""
    assert len(x) == len(y)
    return sum((a.conjugate() * b for a, b in zip(x, y)), 0j)


def norm_sq(x: tuple[complex, ...]) -> float:
    value = inner(x, x)
    assert value.imag == 0
    return value.real


def add_scaled(
    x: tuple[complex, ...], scalar: complex, y: tuple[complex, ...]
) -> tuple[complex, ...]:
    return tuple(a + scalar * b for a, b in zip(x, y))


def check_six_sector_universe() -> None:
    orientations = ("00/P", "11/Q")
    chronology = (
        "matching_row",
        "protected_chart_changing",
        "post_reader",
    )
    sectors = tuple(product(orientations, chronology))
    assert len(sectors) == 6
    assert len(set(sectors)) == 6
    assert {sector[0] for sector in sectors} == set(orientations)
    assert {sector[1] for sector in sectors} == set(chronology)
    # Pre-reader and locked are deliberately outside this attack.
    assert all(sector[1] not in {"pre_reader", "no_free_locked"} for sector in sectors)


def one_block(
    wq: complex,
    wp: complex,
    uq: complex,
    up: complex,
    kq: complex,
    kp: complex,
    hq: complex,
    hp: complex,
) -> tuple[complex, tuple[complex, ...], tuple[complex, ...]]:
    lhs = wq * uq.conjugate() * kq * hp - wp * up.conjugate() * kp * hq
    # Typed order: OQ, OP, DQ, DP.  No reader codomain is identified
    # with an opposite-tail domain.
    u = (wq.conjugate() * uq, -wp.conjugate() * up, 0j, 0j)
    # (1/2)[Gamma,K](0,0,hq,hp)=(Kq hp,Kp hq,0,0).
    y = (kq * hp, kp * hq, 0j, 0j)
    rhs = inner(u, y)
    assert lhs == rhs
    return lhs, u, y


def check_exact_block_commutator() -> None:
    data = (
        (1 + 2j, -2 + 1j, 3 - 1j, 2 + 2j, -1 + 3j, 2 - 1j, 1 - 2j, -3 + 1j),
        (-3 + 1j, 2 - 2j, 1 + 4j, -2 + 1j, 3 + 0j, 1 + 2j, 2 + 1j, 1 - 3j),
        (2 - 1j, 1 + 3j, -1 + 2j, 4 - 1j, 2 + 2j, -3 + 1j, 1 + 0j, 2 - 2j),
    )
    lhs = 0j
    x_parts: list[complex] = []
    y_parts: list[complex] = []
    for entry in data:
        scalar, x, y = one_block(*entry)
        lhs += scalar
        x_parts.extend(x)
        y_parts.extend(y)
    x_all = tuple(x_parts)
    y_all = tuple(y_parts)
    assert lhs == inner(x_all, y_all)

    # Exact four-square complex polarization for the direct sum.
    polarized = sum(
        ((-1j) ** k) * norm_sq(add_scaled(x_all, (1j) ** k, y_all))
        for k in range(4)
    ) / 4
    assert polarized == lhs

    # Exact two-square formula for the real part.
    real_polarized = (
        norm_sq(add_scaled(x_all, 1, y_all))
        - norm_sq(add_scaled(x_all, -1, y_all))
    ) / 4
    assert real_polarized == lhs.real


def matmul(a: tuple[tuple[complex, ...], ...],
           b: tuple[tuple[complex, ...], ...]) -> tuple[tuple[complex, ...], ...]:
    assert len(a[0]) == len(b)
    return tuple(
        tuple(sum((a[i][k] * b[k][j] for k in range(len(b))), 0j) for j in range(len(b[0])))
        for i in range(len(a))
    )


def matsub(a: tuple[tuple[complex, ...], ...],
           b: tuple[tuple[complex, ...], ...]) -> tuple[tuple[complex, ...], ...]:
    return tuple(
        tuple(a[i][j] - b[i][j] for j in range(len(a[0])))
        for i in range(len(a))
    )


def matscale(s: complex,
             a: tuple[tuple[complex, ...], ...]) -> tuple[tuple[complex, ...], ...]:
    return tuple(
        tuple(s * value for value in row)
        for row in a
    )


def check_anticommutation_no_smallness() -> None:
    gamma = (
        (1 + 0j, 0j, 0j, 0j),
        (0j, 1 + 0j, 0j, 0j),
        (0j, 0j, -1 + 0j, 0j),
        (0j, 0j, 0j, -1 + 0j),
    )
    for kq, kp in ((1 + 0j, 1 + 0j), (2 - 3j, -1 + 4j), (0j, 5 + 0j)):
        k = (
            (0j, 0j, 0j, kq),
            (0j, 0j, kp, 0j),
            (0j, 0j, 0j, 0j),
            (0j, 0j, 0j, 0j),
        )
        gamma_k = matmul(gamma, k)
        k_gamma = matmul(k, gamma)
        assert gamma_k == k
        assert k_gamma == matscale(-1, k)
        assert gamma_k == matscale(-1, k_gamma)
        comm = matsub(gamma_k, k_gamma)
        assert comm == matscale(2, gamma_k)
        # The rectangular input/output blocks have singular norms |kq|
        # and |kp| on orthogonal summands, so the commutator norm doubles.
        norm_k = max(abs(kq), abs(kp))
        norm_comm = 2 * max(abs(kq), abs(kp))
        assert norm_comm == 2 * norm_k


def check_equal_reader_unequal_tail_stress() -> None:
    scalar, u, y = one_block(1, 1, 1, 1, 1, 1, -1, 1)
    assert scalar == 2
    assert u == (1, -1, 0j, 0j)
    assert y == (1, -1, 0j, 0j)
    assert norm_sq(add_scaled(u, 1, y)) == 8
    assert norm_sq(add_scaled(u, -1, y)) == 0
    assert (8 - 0) / 4 == 2


FMatrix = tuple[tuple[Fraction, ...], ...]


def fmatmul(a: FMatrix, b: FMatrix) -> FMatrix:
    assert len(a[0]) == len(b)
    return tuple(
        tuple(
            sum((a[i][k] * b[k][j] for k in range(len(b))), Fraction(0))
            for j in range(len(b[0]))
        )
        for i in range(len(a))
    )


def fmatsub(a: FMatrix, b: FMatrix) -> FMatrix:
    return tuple(
        tuple(a[i][j] - b[i][j] for j in range(len(a[0])))
        for i in range(len(a))
    )


def ftranspose(a: FMatrix) -> FMatrix:
    return tuple(tuple(a[j][i] for j in range(len(a))) for i in range(len(a[0])))


def check_projection_commutator_stress() -> None:
    zero = Fraction(0)
    one = Fraction(1)
    half = Fraction(1, 2)
    a: FMatrix = ((half, half, zero), (half, half, zero), (zero, zero, one))
    b: FMatrix = ((one, zero, zero), (zero, half, half), (zero, half, half))
    r: FMatrix = tuple(tuple(Fraction(1, 3) for _ in range(3)) for _ in range(3))
    assert ftranspose(a) == a and fmatmul(a, a) == a
    assert ftranspose(b) == b and fmatmul(b, b) == b
    assert ftranspose(r) == r and fmatmul(r, r) == r
    assert fmatmul(a, r) == r == fmatmul(r, a)
    assert fmatmul(b, r) == r == fmatmul(r, b)
    comm = fmatsub(fmatmul(a, b), fmatmul(b, a))
    assert comm == (
        (zero, -Fraction(1, 4), Fraction(1, 4)),
        (Fraction(1, 4), zero, -Fraction(1, 4)),
        (-Fraction(1, 4), Fraction(1, 4), zero),
    )
    assert comm[0][1] == -Fraction(1, 4)
    raw_uniform_l2_coefficient = comm[0][1] / 3
    normalized_atom_coefficient = 3 * raw_uniform_l2_coefficient
    assert raw_uniform_l2_coefficient == -Fraction(1, 12)
    assert normalized_atom_coefficient == -Fraction(1, 4)
    # C*C has eigenvalue 3/16 on the centered plane, so the commutator
    # norm is sqrt(3)/4.  The conditional maximal correlation is 1/2.
    comm_t_comm = fmatmul(ftranspose(comm), comm)
    centered = (Fraction(1), Fraction(-1), zero)
    image = tuple(
        sum((comm_t_comm[i][j] * centered[j] for j in range(3)), Fraction(0))
        for i in range(3)
    )
    assert image == tuple(Fraction(3, 16) * x for x in centered)

    qa, qb = fmatsub(a, r), fmatsub(b, r)
    qaqb = fmatmul(qa, qb)
    # QA QB has rank one and Frobenius norm 1/2, hence rho=1/2.
    frobenius_sq = sum((value * value for row in qaqb for value in row), Fraction(0))
    assert frobenius_sq == Fraction(1, 4)


def check_o1_ledger() -> None:
    coefficient_mark_sum = Fraction(7, 3)
    vector_product_bound = Fraction(5, 2)
    for depth in (10, 100, 1000, 10_000):
        beta = Fraction(1, depth)
        gamma = Fraction(2, depth)
        epsilon = Fraction(3, depth)
        rhs = (
            coefficient_mark_sum * beta
            + vector_product_bound * gamma
            + epsilon
        )
        assert rhs == Fraction(31, 3 * depth)
        assert rhs <= Fraction(31, 3 * 10)
    assert Fraction(31, 3 * 10_000) < Fraction(1, 900)


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "exactly as one matrix coefficient of one finite block commutator",
        "both facts are purely algebraic",
        "no smallness is gained",
        "they are not the completed fixed-reader conditional squares of r-788",
        "s={mr,pc,pr}",
        "pre-reader members are killed by the r-773 reader-last/bessel release",
        "r_d^(6)=(1/2)<u_d,[gamma_d,k_d]h_d^tail>",
        "k^q_e:d^p_e->o^q_e",
        "no identification with either remote-tail domain is assumed",
        "remain separate rectangular blocks",
        "[gamma_e,k_e]=2gamma_ek_e",
        "abstract four-square completion",
        "-/-> finite sum of completed r-788 p/q squares",
        "the full finite sorting zero-loop",
        "even equal readers do not cancel unequal tails",
        "conditional projections can have an order-one commutator",
        "<e_1,[p_a,p_b]e_2>_(l2(unif))=-1/12",
        "<sqrt(3)e_1,[p_a,p_b]sqrt(3)e_2>_(l2(unif))=-1/4",
        "g_six-sector-common-row-block-commutator",
        "not a proved decomposition",
        "not claimed to be absolutely minimal",
        "the still-open minimal r-788 gate would supply the first line",
        "its decay is not currently proved",
        "universal multiple-mixing theorem; open",
        "dynamical counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "the six sectors are closed",
        "g_six-sector-common-row-block-commutator; proved",
        "abstract gram squares -> completed fixed-reader r788 p/q blocks; proved",
        "universal multiple-mixing theorem; proved",
        "r-788 supplies the first line",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_six_sector_universe()
    check_exact_block_commutator()
    check_anticommutation_no_smallness()
    check_equal_reader_unequal_tail_stress()
    check_projection_commutator_stress()
    check_o1_ledger()
    check_report_scope()
    print("R800 joint six-sector block/Gram completion checks: PASS")
    print("Scope: physical common-row completion and commutator decay remain OPEN")


if __name__ == "__main__":
    main()

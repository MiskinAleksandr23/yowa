#!/usr/bin/env python3
"""Exact finite/type checks for R-802.

The checker verifies the finite sorting zero-loop versus selected residual,
non-idempotence of a Markov reader and frozen-weight atom frame, the exact
multiplier-commutator expansion, a genuine three-point conditional-
expectation commutator and the R-751 bound, the Bernoulli post-reader
maximal-correlation order stress, sector scope, provenance, and wording.

It does not construct an actual common-past P/Q response spatialization,
prove an R-751 representation for any complete remaining sector, prove
conditional maximal-correlation decay, prove multiple mixing, or construct
a dynamical counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r802_actual_physical_path_commutator_attack.md"

PINNED = {
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
    "verify_r800_six_sector_block_gram_completion_attack.py":
        "a419dc2ea99fd65913e3b95676e8b371048394cc899b6e91a0861eddf6051ceb",
    "six_sector_block_gram_completion_r800.sha256":
        "4b1e6402b3542f5ed5b978e11b2956659489c7d054a5ed1e6ed532087d64c7eb",
    "r751_physical_kernel_soft_no_go.md":
        "e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052",
    "r764_first_swap_hs_pairing_attack.md":
        "21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0",
    "r765_first_swap_joint_tensor_attack.md":
        "55e10ad739a3a5bfc12ef72f0a70de6181baa6539559703ff5537a2af44dcaf8",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "r796_fixed_reader_compiler_exhaustiveness_audit.md":
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_sector_scope() -> None:
    orientations = ("00/P", "11/Q")
    sectors = ("matching_row", "protected_chart_changing", "post_reader")
    six = set(product(orientations, sectors))
    assert len(six) == 6
    status = {
        "matching_row": ("conditional_not_established", "decay_open"),
        "protected_chart_changing": ("extra_commutators", "no_current_arrow"),
        "post_reader": ("fixed_test_conditional_only", "uniform_decay_open"),
    }
    assert set(status) == set(sectors)
    assert all(factorization != "proved" and decay != "proved" for factorization, decay in status.values())


def check_finite_sorting_zero_loop() -> None:
    t0, t1, n0, n1 = map(Fraction, (1, 5, 3, 3))
    d = n0 - t0
    assert d == t1 - n1 == 2
    path_a = (n0 - t0) * t1 + n0 * (n1 - t1)
    path_b = t0 * (n1 - t1) + (n0 - t0) * n1
    complete = n0 * n1 - t0 * t1
    selected_a = -d * t1 + n0 * d
    selected_b = t0 * d - d * n1
    assert path_a == path_b == complete == 4
    assert path_a - path_b == 0
    assert selected_a == selected_b == -4
    assert selected_a != 0


Matrix = tuple[tuple[Fraction, ...], ...]


def eye(n: int) -> Matrix:
    return tuple(tuple(Fraction(int(i == j)) for j in range(n)) for i in range(n))


def transpose(a: Matrix) -> Matrix:
    return tuple(tuple(a[j][i] for j in range(len(a))) for i in range(len(a[0])))


def matmul(a: Matrix, b: Matrix) -> Matrix:
    assert len(a[0]) == len(b)
    return tuple(
        tuple(
            sum((a[i][k] * b[k][j] for k in range(len(b))), Fraction(0))
            for j in range(len(b[0]))
        )
        for i in range(len(a))
    )


def matadd(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] + b[i][j] for j in range(len(a[0]))) for i in range(len(a)))


def matsub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] - b[i][j] for j in range(len(a[0]))) for i in range(len(a)))


def matscale(c: Fraction, a: Matrix) -> Matrix:
    return tuple(tuple(c * value for value in row) for row in a)


def matvec(a: Matrix, x: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(sum((a[i][j] * x[j] for j in range(len(x))), Fraction(0)) for i in range(len(a)))


def frobenius_sq(a: Matrix) -> Fraction:
    return sum((value * value for row in a for value in row), Fraction(0))


def check_markov_not_projection() -> None:
    q: Matrix = (
        (Fraction(3, 4), Fraction(1, 4)),
        (Fraction(1, 4), Fraction(3, 4)),
    )
    assert all(sum(row, Fraction(0)) == 1 for row in q)
    assert q == transpose(q)
    assert all(value >= 0 for row in q for value in row)
    q2 = matmul(q, q)
    assert q2 == (
        (Fraction(5, 8), Fraction(3, 8)),
        (Fraction(3, 8), Fraction(5, 8)),
    )
    assert q2 != q


def check_frozen_frame_not_projection() -> None:
    frozen = (Fraction(1, 2), Fraction(1, 2))
    current = (Fraction(3, 4), Fraction(1, 4))
    eigenvalues = tuple(q / p for p, q in zip(frozen, current))
    assert eigenvalues == (Fraction(3, 2), Fraction(1, 2))
    assert any(lam * lam != lam for lam in eigenvalues)
    # Equality of current and frozen masses is exactly the positive-atom
    # idempotence condition for this orthogonal indicator frame.
    for p, q in zip(frozen, current):
        lam = q / p
        assert (lam * lam == lam) == (q == p)


def check_multiplier_commutator_identity() -> None:
    a: Matrix = (
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    b: Matrix = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
    )
    m: Matrix = (
        (Fraction(2), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(3)),
    )
    lhs = matsub(matmul(matmul(a, m), b), matmul(matmul(b, m), a))
    comm_ab = matsub(matmul(a, b), matmul(b, a))
    comm_am = matsub(matmul(a, m), matmul(m, a))
    comm_bm = matsub(matmul(b, m), matmul(m, b))
    rhs = matadd(
        matmul(m, comm_ab),
        matsub(matmul(comm_am, b), matmul(comm_bm, a)),
    )
    assert lhs == rhs
    assert comm_am != tuple(tuple(Fraction(0) for _ in range(3)) for _ in range(3))
    assert comm_bm != tuple(tuple(Fraction(0) for _ in range(3)) for _ in range(3))

    # A common-past scalar multiplier commutes and removes both defects.
    scalar_m = matscale(Fraction(7, 3), eye(3))
    assert matmul(a, scalar_m) == matmul(scalar_m, a)
    assert matmul(b, scalar_m) == matmul(scalar_m, b)


def all_two_by_two_minors_zero(a: Matrix) -> bool:
    rows = range(len(a))
    cols = range(len(a[0]))
    return all(
        a[i][k] * a[j][ell] - a[i][ell] * a[j][k] == 0
        for i, j in combinations(rows, 2)
        for k, ell in combinations(cols, 2)
    )


def check_conditional_projection_r751_stress() -> None:
    a: Matrix = (
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    b: Matrix = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
    )
    r: Matrix = tuple(tuple(Fraction(1, 3) for _ in range(3)) for _ in range(3))
    for projection in (a, b, r):
        assert projection == transpose(projection)
        assert matmul(projection, projection) == projection
    assert matmul(a, r) == r == matmul(r, a)
    assert matmul(b, r) == r == matmul(r, b)

    qa, qb = matsub(a, r), matsub(b, r)
    qaqb = matmul(qa, qb)
    assert all_two_by_two_minors_zero(qaqb)
    # Rank one makes its operator norm equal its Frobenius norm.
    assert frobenius_sq(qaqb) == Fraction(1, 4)
    rho = Fraction(1, 2)

    comm = matsub(matmul(a, b), matmul(b, a))
    assert comm == (
        (Fraction(0), Fraction(-1, 4), Fraction(1, 4)),
        (Fraction(1, 4), Fraction(0), Fraction(-1, 4)),
        (Fraction(-1, 4), Fraction(1, 4), Fraction(0)),
    )
    ctc = matmul(transpose(comm), comm)
    centered = (Fraction(1), Fraction(-1), Fraction(0))
    assert matvec(ctc, centered) == tuple(Fraction(3, 16) * x for x in centered)
    # The matrix entry is -1/4.  Uniform L2 contributes mass 1/3, so raw
    # indicators give -1/12; normalized sqrt(3) indicators give -1/4.
    raw_uniform_l2_coefficient = comm[0][1] / 3
    normalized_atom_coefficient = 3 * raw_uniform_l2_coefficient
    assert raw_uniform_l2_coefficient == -Fraction(1, 12)
    assert normalized_atom_coefficient == -Fraction(1, 4)
    assert abs(normalized_atom_coefficient) <= 2 * rho


def check_post_reader_rho_halfgraph() -> None:
    def rho(matching_row: int, future_cut: int) -> int:
        # A_m=sigma(X_m), B_t=sigma(X_1,...,X_t) on a Bernoulli source.
        # If m<=t the centered A_m subspace lies in B_t; otherwise the
        # two fields are independent.
        return int(matching_row <= future_cut)

    for future_cut in range(1, 30):
        assert all(rho(m, future_cut) == 0 for m in range(future_cut + 1, future_cut + 20))
    for matching_row in range(1, 30):
        assert all(rho(matching_row, t) == 1 for t in range(matching_row, matching_row + 20))

    # Finite iterated-limit approximants already show the two orders.
    for cutoff in (10, 100, 1000):
        fixed_t_then_late_m = rho(cutoff + 1, cutoff)
        fixed_m_then_late_t = rho(cutoff, cutoff + 1)
        assert fixed_t_then_late_m == 0
        assert fixed_m_then_late_t == 1
    assert max(rho(100, t) for t in range(100, 1000)) == 1


def check_weighted_r751_ledger() -> None:
    weights = (Fraction(1, 2), Fraction(3, 2), Fraction(2))
    multiplier_bounds = (Fraction(1), Fraction(2), Fraction(1, 3))
    xi_norms = (Fraction(2), Fraction(1), Fraction(3))
    psi_norms = (Fraction(1), Fraction(4), Fraction(2))
    for depth in (10, 100, 1000):
        rhos = tuple(Fraction(j, depth) for j in (1, 2, 3))
        r751_part = 2 * sum(
            (w * m * rho * x * y for w, m, rho, x, y in zip(
                weights, multiplier_bounds, rhos, xi_norms, psi_norms
            )),
            Fraction(0),
        )
        defects = Fraction(1, depth)
        total_bound = r751_part + defects
        assert total_bound == Fraction(75, depth)
    assert Fraction(75, 1000) < Fraction(1, 10)


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "neither has both required properties",
        "matching-row factorization: conditional / not established",
        "protected single-commutator factorization: not typed",
        "post-reader target-order factorization/decay",
        "none of the six sector blocks currently has both an actual r-751 factorization",
        "s_0s_1=s_1s_0",
        "legal finite sorting commutator =0",
        "-/-> selected coupled residual =0",
        "q=j_x^*j_r",
        "q^2!=q",
        "q_gamma(a,b)/p_gamma^g",
        "p_a m p_b-p_b m p_a",
        "m[p_a,p_b]+[p_a,m]p_b-[p_b,m]p_a",
        "rho(a_m,b_t|r)=1_(m<=t)",
        "g_actual-six-sector-r751-path",
        "not claimed to be necessary or absolutely minimal",
        "premises of that gate for any complete one of the six current sectors; open",
        "universal multiple-mixing theorem; open",
        "dynamical counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "matching-row factorization: proved",
        "protected single-commutator factorization: proved",
        "post-reader target-order factorization/decay: proved",
        "g_actual-six-sector-r751-path; proved",
        "universal multiple-mixing theorem; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_sector_scope()
    check_finite_sorting_zero_loop()
    check_markov_not_projection()
    check_frozen_frame_not_projection()
    check_multiplier_commutator_identity()
    check_conditional_projection_r751_stress()
    check_post_reader_rho_halfgraph()
    check_weighted_r751_ledger()
    check_report_scope()
    print("R802 actual physical path commutator checks: PASS")
    print("Scope: complete common-past P/Q typing and target-order rho decay remain OPEN")


if __name__ == "__main__":
    main()

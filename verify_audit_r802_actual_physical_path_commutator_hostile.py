#!/usr/bin/env python3
"""Independent hostile checks for R-802.

The checker pins the audited primary bundle and the preceding R-800 audit,
then independently tests the finite sorting zero-loop, the selected response,
one-reader and frozen-frame projection obstructions, the multiplier
commutator identity, a genuine conditional-expectation stress, the
post-reader half-graph limit-order firewall, and the conditional weighted
R-751 gate.

It does not construct the missing response-preserving common joining, prove
target-order conditional-correlation decay, prove multiple mixing, or
construct a dynamical counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r802_actual_physical_path_commutator_hostile.md"
PRIMARY = ROOT / "r802_actual_physical_path_commutator_attack.md"

PINNED = {
    "r802_actual_physical_path_commutator_attack.md":
        "8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7",
    "verify_r802_actual_physical_path_commutator_attack.py":
        "3b27a1295c4f71cf46542272ea4e95c5184563d6a426b27cd0bb8aff5809eb19",
    "actual_physical_path_commutator_r802.sha256":
        "ec81a1851c982ceadeaaef85de33c93f6c6910753f6205595b1000b51c7e2f60",
    "audit_r800_six_sector_block_gram_completion_hostile.md":
        "66ab9e1d59c927f7679197344bba3ab4fa5e3d3308c0f75156d6c24c38d2127b",
    "verify_audit_r800_six_sector_block_gram_completion_hostile.py":
        "8de64d6792088746e012ad2b82ddb5852262f8ad411eaf2bf1a492283b2ca4ec",
    "audit_six_sector_block_gram_completion_r800.sha256":
        "aeb3b329b12200156097640cdd13c5a3a7e8b0d295f96e99252f6a6f1e6fb02e",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Matrix = tuple[tuple[Fraction, ...], ...]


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
    return tuple(tuple(x + y for x, y in zip(arow, brow)) for arow, brow in zip(a, b))


def matsub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x - y for x, y in zip(arow, brow)) for arow, brow in zip(a, b))


def matscale(c: Fraction, a: Matrix) -> Matrix:
    return tuple(tuple(c * x for x in row) for row in a)


def matvec(a: Matrix, x: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(
        sum((entry * value for entry, value in zip(row, x)), Fraction(0))
        for row in a
    )


def zero(n: int) -> Matrix:
    return tuple(tuple(Fraction(0) for _ in range(n)) for _ in range(n))


def check_six_sector_scope() -> None:
    orientations = ("00/P", "11/Q")
    buckets = ("matching-row", "protected/chart-changing", "post-reader")
    sectors = tuple(product(orientations, buckets))
    assert len(sectors) == len(set(sectors)) == 6
    status = {
        "matching-row": ("factorization open", "decay open"),
        "protected/chart-changing": ("extra defects", "no R-751 arrow"),
        "post-reader": ("fixed-test only", "cofinal decay open"),
    }
    assert set(status) == set(buckets)
    assert all("proved" not in item for pair in status.values() for item in pair)


def check_sorting_zero_loop_vs_selected_response() -> None:
    # Both full telescopes are identically the same polynomial.  The concrete
    # stress makes the retained mirror bracket nonzero at the same time.
    t0, t1, n0, n1 = map(Fraction, (1, 5, 3, 3))
    first_then_second = (n0 - t0) * t1 + n0 * (n1 - t1)
    second_then_first = t0 * (n1 - t1) + (n0 - t0) * n1
    full_difference = n0 * n1 - t0 * t1
    assert first_then_second == second_then_first == full_difference == 4
    assert first_then_second - second_then_first == 0

    d = n0 - t0
    assert d == t1 - n1 == 2
    retained_left = -d * t1 + n0 * d
    retained_right = t0 * d - d * n1
    assert retained_left == retained_right == -4
    assert retained_left != first_then_second - second_then_first


def check_reader_and_frame_are_not_projections() -> None:
    markov: Matrix = (
        (Fraction(3, 4), Fraction(1, 4)),
        (Fraction(1, 4), Fraction(3, 4)),
    )
    assert markov == transpose(markov)
    assert all(x >= 0 for row in markov for x in row)
    assert all(sum(row, Fraction(0)) == 1 for row in markov)
    assert matmul(markov, markov) == (
        (Fraction(5, 8), Fraction(3, 8)),
        (Fraction(3, 8), Fraction(5, 8)),
    )
    assert matmul(markov, markov) != markov

    frozen = (Fraction(1, 2), Fraction(1, 2))
    current = (Fraction(3, 4), Fraction(1, 4))
    frame_eigenvalues = tuple(q / p for p, q in zip(frozen, current))
    assert frame_eigenvalues == (Fraction(3, 2), Fraction(1, 2))
    assert any(lam * lam != lam for lam in frame_eigenvalues)
    for p, q in zip(frozen, current):
        lam = q / p
        assert (lam * lam == lam) == (q == p)


def conditional_projection_pair() -> tuple[Matrix, Matrix, Matrix]:
    pa: Matrix = (
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    pb: Matrix = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(1, 2), Fraction(1, 2)),
    )
    pr: Matrix = tuple(tuple(Fraction(1, 3) for _ in range(3)) for _ in range(3))
    return pa, pb, pr


def check_multiplier_commutator_identity() -> None:
    pa, pb, _ = conditional_projection_pair()
    multiplier: Matrix = (
        (Fraction(2), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(-1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(3)),
    )
    lhs = matsub(matmul(matmul(pa, multiplier), pb), matmul(matmul(pb, multiplier), pa))
    comm_ab = matsub(matmul(pa, pb), matmul(pb, pa))
    comm_am = matsub(matmul(pa, multiplier), matmul(multiplier, pa))
    comm_bm = matsub(matmul(pb, multiplier), matmul(multiplier, pb))
    rhs = matadd(
        matmul(multiplier, comm_ab),
        matsub(matmul(comm_am, pb), matmul(comm_bm, pa)),
    )
    assert lhs == rhs
    assert comm_am != zero(3)
    assert comm_bm != zero(3)

    common_scalar = tuple(
        tuple(Fraction(7, 3) if i == j else Fraction(0) for j in range(3))
        for i in range(3)
    )
    assert matmul(pa, common_scalar) == matmul(common_scalar, pa)
    assert matmul(pb, common_scalar) == matmul(common_scalar, pb)


def all_two_by_two_minors_zero(a: Matrix) -> bool:
    return all(
        a[i][k] * a[j][ell] == a[i][ell] * a[j][k]
        for i, j in combinations(range(len(a)), 2)
        for k, ell in combinations(range(len(a[0])), 2)
    )


def check_conditional_projection_stress() -> None:
    pa, pb, pr = conditional_projection_pair()
    for projection in (pa, pb, pr):
        assert projection == transpose(projection)
        assert matmul(projection, projection) == projection
        assert matvec(projection, (Fraction(1),) * 3) == (Fraction(1),) * 3
    assert matmul(pa, pr) == pr == matmul(pr, pa)
    assert matmul(pb, pr) == pr == matmul(pr, pb)

    qa, qb = matsub(pa, pr), matsub(pb, pr)
    product_ab = matmul(qa, qb)
    assert all_two_by_two_minors_zero(product_ab)
    frobenius_sq = sum((x * x for row in product_ab for x in row), Fraction(0))
    # Rank one, hence its operator norm is the Frobenius norm: rho=1/2.
    assert frobenius_sq == Fraction(1, 4)
    rho = Fraction(1, 2)

    commutator = matsub(matmul(pa, pb), matmul(pb, pa))
    assert commutator[0][1] == -Fraction(1, 4)
    raw_uniform_atom = commutator[0][1] / 3
    normalized_atom = 3 * raw_uniform_atom
    assert raw_uniform_atom == -Fraction(1, 12)
    assert normalized_atom == -Fraction(1, 4)

    ctc = matmul(transpose(commutator), commutator)
    centered = (Fraction(1), Fraction(-1), Fraction(0))
    assert matvec(ctc, centered) == tuple(Fraction(3, 16) * x for x in centered)
    assert abs(normalized_atom) <= 2 * rho


def check_post_reader_limit_order_firewall() -> None:
    def rho(matching_row: int, future_cut: int) -> int:
        return int(matching_row <= future_cut)

    for future_cut in range(1, 40):
        assert all(rho(m, future_cut) == 0 for m in range(future_cut + 1, future_cut + 15))
    for matching_row in range(1, 40):
        assert all(rho(matching_row, t) == 1 for t in range(matching_row, matching_row + 15))
    for cutoff in (10, 100, 1000):
        assert rho(cutoff + 1, cutoff) == 0
        assert rho(cutoff, cutoff + 1) == 1
    assert max(rho(100, t) for t in range(100, 1000)) == 1


def check_conditional_weighted_gate() -> None:
    weights = (Fraction(1, 2), Fraction(3, 2), Fraction(2))
    multiplier_bounds = (Fraction(1), Fraction(2), Fraction(1, 3))
    source_norms = (Fraction(2), Fraction(1), Fraction(3))
    test_norms = (Fraction(1), Fraction(4), Fraction(2))
    for depth in (10, 100, 1000):
        correlations = tuple(Fraction(j, depth) for j in (1, 2, 3))
        commutator_bound = 2 * sum(
            (
                weight * multiplier * correlation * source * test
                for weight, multiplier, correlation, source, test in zip(
                    weights, multiplier_bounds, correlations, source_norms, test_norms
                )
            ),
            Fraction(0),
        )
        retained_defects = Fraction(1, depth)
        assert commutator_bound + retained_defects == Fraction(75, depth)
    assert Fraction(75, 1000) < Fraction(1, 10)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope_wording() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    primary_required = (
        "neither has both required properties",
        "none of the six sector blocks currently has both an actual r-751 factorization",
        "matching-row factorization: conditional / not established",
        "protected single-commutator factorization: not typed",
        "post-reader target-order factorization/decay",
        "g_actual-six-sector-r751-path",
        "premises of that gate for any complete one of the six current sectors; open",
        "universal multiple-mixing theorem; open",
        "dynamical counterexample; none claimed",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "passes independent hostile audit without a further primary repair",
        "finite physical sorting commutator: exactly zero",
        "useful r-751 projection commutator: not yet constructed",
        "factorization not established; decay open",
        "single-commutator typing false without new releases",
        "target-order/cofinal decay is open",
        "raw atom indicators give `-1/12`, whereas normalized atoms",
        "the gate does not call the tautological r-800 grading block a physical projection commutator",
        "premises of that gate for a complete current sector; open",
        "universal multiple-mixing theorem; open",
        "dynamical counterexample; none claimed",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    forbidden = (
        "matching-row common-past factorization; proved",
        "post-reader pointwise bounds imply target-order decay; pass",
        "premises of that gate for a complete current sector; pass",
        "universal multiple-mixing theorem; pass",
        "dynamical counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins()
    check_six_sector_scope()
    check_sorting_zero_loop_vs_selected_response()
    check_reader_and_frame_are_not_projections()
    check_multiplier_commutator_identity()
    check_conditional_projection_stress()
    check_post_reader_limit_order_firewall()
    check_conditional_weighted_gate()
    check_scope_wording()
    print("R802 independent hostile audit checks: PASS")
    print("Scope: physical factorization and target-order rho decay remain OPEN")


if __name__ == "__main__":
    main()

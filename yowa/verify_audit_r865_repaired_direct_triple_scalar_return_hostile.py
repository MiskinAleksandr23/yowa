#!/usr/bin/env python3
"""Independent checks for R-872, the re-audit of repaired R-865.

This checker does not import the primary or R-869 checker.  It pins the
repaired provenance, verifies an asymmetric Bernoulli centeredness firewall,
the direct strict weak-component model, the exact three-row Schur residual,
and the P/Q tree only as an algebraic diagnostic.  It also audits equation
numbering and the unchanged order-three/open-scope ledger.

It does not prove the zero-entropy same-one-T strict-component exclusion,
threefold mixing, the arbitrary-arity bridge, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r865_direct_triple_scalar_return_reduction.md"
PRIMARY_CHECKER = ROOT / "verify_r865_direct_triple_scalar_return_reduction.py"
AUDIT = ROOT / "audit_r865_repaired_direct_triple_scalar_return_hostile.md"

PINNED = {
    "direct_triple_scalar_return_reduction_repaired_r865.sha256":
        "4330ebc892ba032dbbcfc89e293383c8cce4a0bcfd134cca21a2c1dd6a2233f1",
    "r865_direct_triple_scalar_return_reduction.md":
        "25d6bea0a6f6cea79727ae97401b1f135c66033c03c93315275fde84fb08bfac",
    "verify_r865_direct_triple_scalar_return_reduction.py":
        "78a040e760d2486d97d0b6ba6cec23587af3ec52cbfb843f3b49721c5d19dc72",
    "audit_direct_triple_scalar_return_r869.sha256":
        "420a09e3e9c9633711e4ae3bcad415e33002123e76e10162573f4b92fe83deba",
    "minimal_threefold_graph_origin_audited_r819.sha256":
        "8c755768b8c791a4d946a2169f3679920b012707e10d86452d900fc7c33821c0",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "audit_infinite_rank_scalar_return_r864.sha256":
        "7b5756e1d6d2cb57b8d58b484433224e57449ea58e6b766b76f8be6a60563be2",
    "theorem_wide_dependency_audit_r850.sha256":
        "1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba",
}


Vector = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = sha256(ROOT / name)
        assert actual == expected, (name, actual, expected)


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(row == column)) for column in range(size))
                 for row in range(size))


def outer(left: Vector, right: Vector) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0))
                 for row in matrix)


def subtract(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(lrow, rrow))
                 for lrow, rrow in zip(left, right))


def projection(unit: Vector) -> Matrix:
    assert dot(unit, unit) == 1
    return outer(unit, unit)


def ideal_vectors(count: int) -> tuple[Vector, ...]:
    # A different Pythagorean parameter from the primary and R-869:
    # common=8/17, private=15/17, theta=64/289.
    common = F(8, 17)
    private = F(15, 17)
    vectors = []
    for index in range(count):
        vector = [F(0)] * (count + 1)
        vector[0] = common
        vector[index + 1] = private
        vectors.append(tuple(vector))
    return tuple(vectors)


def check_direct_strict_component_model() -> None:
    vectors = ideal_vectors(24)
    theta = F(64, 289)
    eta = tuple([F(8, 17)] + [F(0)] * 24)
    assert 0 < dot(eta, eta) == theta < 1
    for index, vector in enumerate(vectors):
        assert dot(vector, vector) == 1
        assert dot(vector, eta) == theta
        for later in range(index + 1, len(vectors)):
            assert dot(vector, vectors[later]) == theta

    # The private coordinates weakly escape in the infinite model.  This is
    # precisely the strict common component which the open repaired gate must
    # exclude when these vectors are centered zero-entropy literal packets.
    assert dot(eta, eta) not in (F(0), F(1))


def check_three_row_schur_residual() -> None:
    vectors = ideal_vectors(5)
    theta = F(64, 289)
    left, middle, right = vectors[0], vectors[2], vectors[4]
    middle_projection = projection(middle)
    complement = subtract(identity(len(middle)), middle_projection)

    residual = dot(left, matvec(complement, right))
    gram_formula = (dot(left, right)
                    - dot(left, middle) * dot(middle, right)
                    / dot(middle, middle))
    assert residual == gram_formula
    assert residual == theta * (1 - theta)
    assert residual > 0

    # The calculation uses exactly three rows; no growing-block rate or
    # inverse of an ill-conditioned growing matrix appears.
    assert len((left, middle, right)) == 3


def check_pq_is_diagnostic() -> None:
    theta = F(64, 289)
    contraction = theta * theta + (1 - theta) * (1 - theta)
    assert 0 < contraction < 1

    for edge_count in range(2, 9):
        vectors = ideal_vectors(edge_count + 1)
        dimension = len(vectors[0])
        projections = tuple(projection(vector) for vector in vectors)
        complements = tuple(subtract(identity(dimension), operator)
                            for operator in projections)

        coherent = F(0)
        individual = F(0)
        for word in product((0, 1), repeat=edge_count - 1):
            current = vectors[-1]
            for position in reversed(range(1, edge_count)):
                operator = (projections[position]
                            if word[position - 1] else complements[position])
                current = matvec(operator, current)
            amplitude = dot(vectors[0], current)
            p_count = sum(word)
            q_count = len(word) - p_count
            expected = theta ** (p_count + 1) * (1 - theta) ** q_count
            assert amplitude == expected
            coherent += amplitude
            individual += amplitude * amplitude

        expected_individual = theta * theta * contraction ** (edge_count - 1)
        assert coherent == theta
        assert individual == expected_individual
        # Ordered off-diagonal coherence is an exact algebraic identity.
        aggregate_cross = coherent * coherent - individual
        assert aggregate_cross == theta * theta - expected_individual
        assert aggregate_cross > 0

    late_individual = theta * theta * contraction ** 100
    late_cross = theta * theta - late_individual
    assert late_individual < theta * theta / 10**8
    assert late_cross > F(99999999, 100000000) * theta * theta


def expectation(values: dict[int, F], power: int = 1) -> F:
    return sum((value ** power for value in values.values()), F(0)) / 2


def check_asymmetric_uncentered_bernoulli_firewall() -> None:
    # X is a fair sign.  Use readers different from the primary's 1+X.
    phi = {-1: F(1), 1: F(3)}       # 2+X
    psi = {-1: F(2), 1: F(4)}       # 3+X
    mean_phi = expectation(phi)
    mean_psi = expectation(psi)
    norm_phi_sq = expectation(phi, 2)
    norm_psi_sq = expectation(psi, 2)
    assert (mean_phi, mean_psi, norm_phi_sq, norm_psi_sq) == (
        F(2), F(3), F(5), F(10)
    )

    denominator_sq = norm_phi_sq * norm_psi_sq
    row_norm_sq = F(0)
    crossed_gram = F(0)
    for x1, x2, x3, x4 in product((-1, 1), repeat=4):
        weight = F(1, 16)
        left = phi[x1] * psi[x2]
        right = phi[x3] * psi[x4]
        row_norm_sq += weight * left * left / denominator_sq
        crossed_gram += weight * left * right / denominator_sq
    # The norm repeats four times in the loop because x3,x4 are irrelevant;
    # the probability weight already averages all four signs.
    theta = F(18, 25)
    assert row_norm_sq == 1
    assert crossed_gram == theta
    assert 0 < theta < 1

    # Centered fair-sign readers have no constant common component on
    # independent rows.
    centered_cross = sum(
        (F(x1 * x2 * x3 * x4, 16)
         for x1, x2, x3, x4 in product((-1, 1), repeat=4)),
        F(0),
    )
    assert centered_cross == 0


def check_unchanged_simple_exposure_shadow() -> None:
    # Columns represent bounded basis-simple top tensors.  A nonzero channel
    # image exposes at least one individual simple tensor.
    channel_columns = (
        (F(0), F(0), F(0)),
        (F(2, 7), F(0), F(-1, 5)),
        (F(0), F(3, 11), F(0)),
        (F(0), F(0), F(0)),
        (F(5, 13), F(1, 17), F(0)),
        (F(0), F(0), F(0)),
    )
    assert any(any(column) for column in channel_columns)
    assert sum(1 for column in channel_columns if any(column)) == 3


def check_theta_one_edge_shadow() -> None:
    # Rational unit vectors approach the unit weak limit e_0, so norm-one
    # weak convergence upgrades to strong convergence.
    previous = None
    for n in range(4, 70):
        first = F(n * n - 9, n * n + 9)
        second = F(6 * n, n * n + 9)
        vector = (first, second)
        assert dot(vector, vector) == 1
        distance_sq = (first - 1) ** 2 + second * second
        assert distance_sq == F(36, n * n + 9)
        if previous is not None:
            assert distance_sq < previous
        previous = distance_sq


def check_gate_wording_numbering_and_scope() -> None:
    primary = PRIMARY.read_text()
    primary_checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()

    gate = primary.split("### 5.1 Exact remaining gate", 1)[1].split(
        "The endpoint", 1
    )[0]
    required_gate = (
        "invertible mixing transformation with `h_mu(T)=0`",
        "phi,psi in L_infinity(mu) intersect L2_0(mu)",
        "fixed and nonzero",
        "fully separated signed packet selector",
        "xi_j ->eta",
        "||xi_j||_2^2 ->1",
        "||eta||_2^2 notin (0,1)",
    )
    gate_flat = " ".join(gate.split())
    for phrase in required_gate:
        assert phrase in gate_flat, phrase

    required_primary = (
        "Centering is essential",
        "->theta(1-theta)>0.                               (5.10)",
        "The growing tree gives an equivalent diagnostic",
        "sufficient contradiction certificate, not an independent",
        "Each `P_j` is a global Hilbert projection, not a physical event",
        "(a'_j,b'_j)=(b_j-a_j,-a_j),                              (5.12)",
        "-b'_j=a_j,              -(b'_j-a'_j)=b_j.                (5.13)",
        "centered zero-entropy literal graph origin",
        "threefold mixing from presently proved inputs;                OPEN",
        "arbitrary-arity compiler/terminal C5;                         OPEN",
        "universal multiple mixing;                                    OPEN",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    # The primary checker itself must retain the explicit Bernoulli firewall.
    checker_phrases = (
        "check_noncentered_bernoulli_scope_firewall",
        "phi=psi=1+X",
        "assert crossed == F(1, 4)",
    )
    for phrase in checker_phrases:
        assert phrase in primary_checker, phrase

    # Equation declarations occur in their intended order, and all four
    # repaired labels are present.
    declarations = (
        "(5.10)",
        "(5.11)",
        "(5.12)",
        "(5.13)",
    )
    positions = []
    for label in declarations:
        position = primary.find(label, primary.find("### 5.1 Exact remaining gate"))
        assert position >= 0, label
        positions.append(position)
    assert positions == sorted(positions)

    required_audit = (
        "PASS / R-869 SCOPE REPAIR COMPLETE",
        "theta(1-theta)>0",
        "P/Q` tree is now only a diagnostic",
        "zero-entropy centered graph gate open",
    )
    audit_lower = audit.lower()
    for phrase in required_audit:
        assert phrase.lower() in audit_lower, phrase

    forbidden = (
        "graph origin forces the aggregate cross coherence",
        "threefold mixing from presently proved inputs;                PROVED",
        "arbitrary-arity compiler/terminal C5;                         PROVED",
        "universal multiple mixing;                                    PROVED",
        "ordinary twofold mixing proves (5.10)",
        "lambda is weakly mixing by R-813",
    )
    for phrase in forbidden:
        assert phrase not in primary, phrase


def main() -> None:
    check_provenance()
    check_direct_strict_component_model()
    check_three_row_schur_residual()
    check_pq_is_diagnostic()
    check_asymmetric_uncentered_bernoulli_firewall()
    check_unchanged_simple_exposure_shadow()
    check_theta_one_edge_shadow()
    check_gate_wording_numbering_and_scope()
    print("R-872 re-audit of repaired R-865: PASS (strict graph gate open)")


if __name__ == "__main__":
    main()

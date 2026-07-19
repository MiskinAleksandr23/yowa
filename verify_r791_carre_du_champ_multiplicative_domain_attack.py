#!/usr/bin/env python3
"""Exact checks for the R-791 carre-du-champ audit.

The checker certifies the noisy Z/3Z proper-face kernel, top-channel norm
witness, conditional-variance identities, the complete averaged Cantor
decomposition, the nonzero-barycenter/nonnorm-one stress, and the
diagonal-versus-offdiagonal replica formula.  It does not certify the open
cofinal graph variance release or a multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r791_carre_du_champ_multiplicative_domain_attack.md"

PINNED = {
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "verify_r789_same_sequence_full_top_equivalence_audit.py":
        "e9dd35856d127d32a770b70ff8f021e3c47851c0443f55dc18a1cb1702d70f17",
    "same_sequence_full_top_equivalence_r789.sha256":
        "4c89fadea7316ab487c9ac02818f6bb8dd900fea2ca7485d45baebdce508e449",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


Z3 = range(3)
RHO = Fraction(1, 2)
Table = tuple[tuple[Fraction, ...], ...]
Vector = tuple[Fraction, ...]


def joint_weight(z: int, a: int, b: int) -> Fraction:
    product_part = (1 - RHO) * Fraction(1, 27)
    secret_part = RHO * Fraction(int(z == (a + b) % 3), 9)
    return product_part + secret_part


def check_proper_marginals() -> None:
    total = sum((joint_weight(z, a, b) for z, a, b in product(Z3, repeat=3)), Fraction(0))
    assert total == 1
    for fixed_roles in ((0, 1), (0, 2), (1, 2)):
        counts = {}
        for left, right in product(Z3, repeat=2):
            subtotal = Fraction(0)
            for z, a, b in product(Z3, repeat=3):
                values = (z, a, b)
                if values[fixed_roles[0]] == left and values[fixed_roles[1]] == right:
                    subtotal += joint_weight(z, a, b)
            counts[(left, right)] = subtotal
        assert set(counts.values()) == {Fraction(1, 9)}


def mean_table(table: Table) -> Fraction:
    return sum((table[a][b] for a, b in product(Z3, repeat=2)), Fraction(0)) / 9


def q(table: Table) -> Vector:
    # Divide the joint numerator by P(Z=z)=1/3.
    return tuple(
        3 * sum((joint_weight(z, a, b) * table[a][b] for a, b in product(Z3, repeat=2)), Fraction(0))
        for z in Z3
    )


def square_table(table: Table) -> Table:
    return tuple(tuple(value * value for value in row) for row in table)


def mean_vector(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / 3


def center(vector: Vector) -> Vector:
    average = mean_vector(vector)
    return tuple(value - average for value in vector)


def pointwise(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def subtract(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def scale(scalar: Fraction, vector: Vector) -> Vector:
    return tuple(scalar * value for value in vector)


def norm2_squared(vector: Vector) -> Fraction:
    return mean_vector(pointwise(vector, vector))


def hoeffding_top(table: Table) -> Table:
    overall = mean_table(table)
    rows = [sum(table[a], Fraction(0)) / 3 for a in Z3]
    cols = [sum((table[a][b] for a in Z3), Fraction(0)) / 3 for b in Z3]
    return tuple(
        tuple(table[a][b] - rows[a] - cols[b] + overall for b in Z3)
        for a in Z3
    )


def gamma(table: Table) -> Vector:
    q_table = q(table)
    return subtract(q(square_table(table)), pointwise(q_table, q_table))


def check_kadison_and_top_stress() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    table = tuple(tuple(h[(a + b) % 3] for b in Z3) for a in Z3)
    assert hoeffding_top(table) == table
    assert mean_table(table) == 0

    q_table = q(table)
    assert q_table == scale(RHO, h)
    assert norm2_squared(q_table) == RHO**2 * 2

    # Exact report formulas (4.9)--(4.11).
    q_square = q(square_table(table))
    expected_q_square = tuple(2 * (1 - RHO) + RHO * value * value for value in h)
    assert q_square == expected_q_square
    defect = gamma(table)
    expected_defect = tuple((1 - RHO) * (2 + RHO * value * value) for value in h)
    assert defect == expected_defect
    assert all(value > 0 for value in defect)
    assert mean_vector(defect) == 2 * (1 - RHO**2)

    centered_output_square = center(pointwise(q_table, q_table))
    assert centered_output_square == scale(RHO**2, h)
    assert center(q_square) == scale(RHO, h)
    assert center(defect) == scale(RHO * (1 - RHO), h)
    assert centered_output_square == subtract(center(q_square), center(defect))
    assert norm2_squared(centered_output_square) == 2 * RHO**4

    # Conditional expectation is a contraction, and this top witness has
    # exact norm ratio rho.  The analytic report proves the upper bound rho
    # on the whole top subspace.
    input_norm = mean_table(square_table(table))
    assert input_norm == 2
    assert norm2_squared(q_table) == RHO**2 * input_norm
    assert RHO < 1


def check_averaged_identity() -> None:
    raw_tables = (
        tuple(tuple(Fraction((2 * a + 3 * b + a * b + 1) % 7 - 3) for b in Z3) for a in Z3),
        tuple(tuple(Fraction((5 * a + b + 2 * a * b + 4) % 9 - 4) for b in Z3) for a in Z3),
        tuple(tuple(Fraction((a + 4 * b + 3 * a * b + 2) % 8 - 3) for b in Z3) for a in Z3),
    )
    constants = (Fraction(1, 3), Fraction(-2, 5), Fraction(7, 6))
    top_tables = tuple(hoeffding_top(table) for table in raw_tables)
    leaf_tables = tuple(
        tuple(tuple(constants[i] + top_tables[i][a][b] for b in Z3) for a in Z3)
        for i in range(len(top_tables))
    )

    direct_leaves = []
    linear_terms = []
    q_input_squares = []
    defects = []
    for constant, top, leaf in zip(constants, top_tables, leaf_tables):
        response = q(top)
        q_leaf = q(leaf)
        assert q_leaf == tuple(constant + value for value in response)
        direct_leaves.append(center(pointwise(q_leaf, q_leaf)))
        linear_terms.append(scale(2 * constant, response))
        q_input_squares.append(q(square_table(top)))
        defects.append(gamma(top))

    def average(vectors: list[Vector]) -> Vector:
        return tuple(
            sum((vector[i] for vector in vectors), Fraction(0)) / len(vectors)
            for i in Z3
        )

    direct_barycenter = average(direct_leaves)
    rhs = add(
        average(linear_terms),
        subtract(center(average(q_input_squares)), center(average(defects))),
    )
    assert direct_barycenter == rhs

    # Pair-covariance average equals barycenter norm squared.
    cov_average = sum(
        (mean_vector(pointwise(left, right)) for left in direct_leaves for right in direct_leaves),
        Fraction(0),
    ) / len(direct_leaves) ** 2
    assert cov_average == norm2_squared(direct_barycenter)


def check_graph_diagonal_offdiagonal_identity() -> None:
    # In a conditional kernel, the one-replica second moment minus the
    # product of two conditionally independent replica means is Gamma.
    table = tuple(
        tuple(Fraction((4 * a + 5 * b + a * b + 3) % 10 - 4) for b in Z3)
        for a in Z3
    )
    one_row = q(square_table(table))
    two_distinct_rows = pointwise(q(table), q(table))
    assert subtract(one_row, two_distinct_rows) == gamma(table)
    assert all(value >= 0 for value in gamma(table))


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "b_d=L_d+S(QG_d)-S(D_d)",
        "diagonal one-row limit - separated two-row limit",
        "quantitative nonzero lower bound",
        "small **absolute average** norm defect",
        "small absolute average defect alone does not give a normalized",
        "||Q_rho P_top||=rho",
        "rho^2h(Z)=rho h(Z)-rho(1-rho)h(Z)",
        "G_same-sequence-diagonal/offdiagonal-variance-release",
        "index diagonal is illegal",
        "gate is open",
        "No norm-one mode",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "nonzero barycenter proves average Gamma decay",
        "R-791 proves multiple mixing",
        "no cofinal graph-origin theorem remains",
    )
    for phrase in forbidden:
        assert phrase not in text


def main() -> None:
    check_pins()
    check_proper_marginals()
    check_kadison_and_top_stress()
    check_averaged_identity()
    check_graph_diagonal_offdiagonal_identity()
    check_report_scope()
    print("R791 carre-du-champ / multiplicative-domain checks: PASS")
    print("Scope: nonzero top norm only; norm-one cofinal graph mode remains OPEN")


if __name__ == "__main__":
    main()

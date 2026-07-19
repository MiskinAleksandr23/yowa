#!/usr/bin/env python3
"""Independent hostile checks for the corrected R-791 bundle.

The checker pins the repaired primary, recomputes the complete averaged
carre-du-champ identity for complex exact data, checks the 6B bound, audits
the diagonal/two-row variance loss in a Bernoulli shadow, and verifies the
noisy Z/3Z stress for several rational rho.  It does not prove the open
cofinal diagonal/off-diagonal release or any multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r791_carre_du_champ_multiplicative_domain_attack.md"
AUDIT = ROOT / "audit_r791_carre_du_champ_multiplicative_domain_hostile.md"

PINNED = {
    "r791_carre_du_champ_multiplicative_domain_attack.md":
        "d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e",
    "verify_r791_carre_du_champ_multiplicative_domain_attack.py":
        "0ca7c300300702a2e761da9f2bc9cd01e6eeddfe89365cf618722303ad042e8c",
    "carre_du_champ_multiplicative_domain_r791.sha256":
        "d0af81159ac3f74eb12f073ec0646ac4bcee863fc1260a56dbcaa0f7d8f1c870",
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
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Gaussian = tuple[Fraction, Fraction]
GTable = tuple[tuple[Gaussian, ...], ...]
RTable = tuple[tuple[Fraction, ...], ...]
GVector = tuple[Gaussian, ...]
RVector = tuple[Fraction, ...]
ZERO: Gaussian = (Fraction(0), Fraction(0))
Z3 = range(3)


def gadd(left: Gaussian, right: Gaussian) -> Gaussian:
    return (left[0] + right[0], left[1] + right[1])


def gsub(left: Gaussian, right: Gaussian) -> Gaussian:
    return (left[0] - right[0], left[1] - right[1])


def gmul(left: Gaussian, right: Gaussian) -> Gaussian:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def gconj(value: Gaussian) -> Gaussian:
    return (value[0], -value[1])


def gscale(weight: Fraction, value: Gaussian) -> Gaussian:
    return (weight * value[0], weight * value[1])


def gabs2(value: Gaussian) -> Fraction:
    return value[0] ** 2 + value[1] ** 2


def gsum(values) -> Gaussian:
    total = ZERO
    for value in values:
        total = gadd(total, value)
    return total


def mean_gtable(table: GTable) -> Gaussian:
    return gscale(Fraction(1, 9), gsum(table[a][b] for a, b in product(Z3, repeat=2)))


def mean_rtable(table: RTable) -> Fraction:
    return sum((table[a][b] for a, b in product(Z3, repeat=2)), Fraction(0)) / 9


def mean_rvector(vector: RVector) -> Fraction:
    return sum(vector, Fraction(0)) / 3


def top_gtable(table: GTable) -> GTable:
    overall = mean_gtable(table)
    rows = tuple(gscale(Fraction(1, 3), gsum(table[a][b] for b in Z3)) for a in Z3)
    cols = tuple(gscale(Fraction(1, 3), gsum(table[a][b] for a in Z3)) for b in Z3)
    return tuple(
        tuple(gadd(gsub(gsub(table[a][b], rows[a]), cols[b]), overall) for b in Z3)
        for a in Z3
    )


def top_rtable(table: RTable) -> RTable:
    overall = mean_rtable(table)
    rows = tuple(sum(table[a], Fraction(0)) / 3 for a in Z3)
    cols = tuple(sum((table[a][b] for a in Z3), Fraction(0)) / 3 for b in Z3)
    return tuple(
        tuple(table[a][b] - rows[a] - cols[b] + overall for b in Z3)
        for a in Z3
    )


def secret_g(table: GTable, z: int) -> Gaussian:
    return gscale(
        Fraction(1, 3),
        gsum(table[a][(z - a) % 3] for a in Z3),
    )


def secret_r(table: RTable, z: int) -> Fraction:
    return sum((table[a][(z - a) % 3] for a in Z3), Fraction(0)) / 3


def q_g(table: GTable, rho: Fraction) -> GVector:
    overall = mean_gtable(table)
    return tuple(
        gadd(gscale(1 - rho, overall), gscale(rho, secret_g(table, z)))
        for z in Z3
    )


def q_r(table: RTable, rho: Fraction) -> RVector:
    overall = mean_rtable(table)
    return tuple((1 - rho) * overall + rho * secret_r(table, z) for z in Z3)


def abs2_table(table: GTable) -> RTable:
    return tuple(tuple(gabs2(table[a][b]) for b in Z3) for a in Z3)


def abs2_vector(vector: GVector) -> RVector:
    return tuple(gabs2(value) for value in vector)


def center_rvector(vector: RVector) -> RVector:
    mean = mean_rvector(vector)
    return tuple(value - mean for value in vector)


def add_rvectors(left: RVector, right: RVector) -> RVector:
    return tuple(a + b for a, b in zip(left, right))


def sub_rvectors(left: RVector, right: RVector) -> RVector:
    return tuple(a - b for a, b in zip(left, right))


def scale_rvector(weight: Fraction, vector: RVector) -> RVector:
    return tuple(weight * value for value in vector)


def average_rvectors(vectors: list[RVector]) -> RVector:
    return tuple(
        sum((vector[z] for vector in vectors), Fraction(0)) / len(vectors)
        for z in Z3
    )


def norm2_gtable(table: GTable) -> Fraction:
    return mean_rtable(abs2_table(table))


def norm2_gvector(vector: GVector) -> Fraction:
    return mean_rvector(abs2_vector(vector))


def norm2_rvector(vector: RVector) -> Fraction:
    return mean_rvector(tuple(value * value for value in vector))


def gamma(table: GTable, rho: Fraction) -> RVector:
    return sub_rvectors(q_r(abs2_table(table), rho), abs2_vector(q_g(table, rho)))


def check_complex_averaged_identity_and_6b() -> None:
    rho = Fraction(2, 5)
    constants: tuple[Gaussian, ...] = (
        (Fraction(1, 3), Fraction(2, 5)),
        (Fraction(-3, 4), Fraction(1, 2)),
        (Fraction(5, 6), Fraction(-2, 3)),
        (Fraction(-1, 5), Fraction(-7, 8)),
    )
    raw_tables: tuple[GTable, ...] = tuple(
        tuple(
            tuple(
                (
                    Fraction((5 * a + 7 * b + 3 * a * b + 2 * leaf) % 17 - 8),
                    Fraction((4 * a + 2 * b + 5 * a * b + 3 * leaf + 1) % 19 - 9),
                )
                for b in Z3
            )
            for a in Z3
        )
        for leaf in range(len(constants))
    )
    tops = tuple(top_gtable(table) for table in raw_tables)
    for table in tops:
        assert mean_gtable(table) == ZERO
        assert all(gsum(table[a][b] for b in Z3) == ZERO for a in Z3)
        assert all(gsum(table[a][b] for a in Z3) == ZERO for b in Z3)

    direct_leaves: list[RVector] = []
    linear_terms: list[RVector] = []
    input_squares: list[RTable] = []
    defects: list[RVector] = []
    responses: list[GVector] = []
    bound = Fraction(20)

    for constant, top in zip(constants, tops):
        leaf: GTable = tuple(
            tuple(gadd(constant, top[a][b]) for b in Z3) for a in Z3
        )
        assert all(gabs2(leaf[a][b]) <= bound**2 for a, b in product(Z3, repeat=2))
        response = q_g(top, rho)
        q_leaf = q_g(leaf, rho)
        assert q_leaf == tuple(gadd(constant, value) for value in response)
        direct = center_rvector(abs2_vector(q_leaf))
        direct_leaves.append(direct)
        responses.append(response)
        linear_terms.append(
            tuple(2 * gmul(gconj(constant), value)[0] for value in response)
        )
        input_square = abs2_table(top)
        input_squares.append(input_square)
        defect = gamma(top, rho)
        assert all(value >= 0 for value in defect)
        defects.append(defect)

        # Exact single-leaf identity and both the claimed 6B and sharper 4B bounds.
        quadratic = center_rvector(abs2_vector(response))
        assert direct == add_rvectors(linear_terms[-1], quadratic)
        direct_norm2 = norm2_rvector(direct)
        response_norm2 = norm2_gvector(response)
        assert direct_norm2 <= (6 * bound) ** 2 * response_norm2
        assert direct_norm2 <= (4 * bound) ** 2 * response_norm2

    direct_barycenter = average_rvectors(direct_leaves)
    average_linear = average_rvectors(linear_terms)
    average_input_square: RTable = tuple(
        tuple(
            sum((table[a][b] for table in input_squares), Fraction(0)) / len(input_squares)
            for b in Z3
        )
        for a in Z3
    )
    average_defect = average_rvectors(defects)
    rhs = add_rvectors(
        average_linear,
        sub_rvectors(center_rvector(q_r(average_input_square, rho)), center_rvector(average_defect)),
    )
    assert direct_barycenter == rhs

    # Integrated D identity (0.5).
    mean_defect = mean_rvector(average_defect)
    norm_loss = sum(
        (norm2_gtable(top) - norm2_gvector(response) for top, response in zip(tops, responses)),
        Fraction(0),
    ) / len(tops)
    assert mean_defect == norm_loss


def joint_weight(rho: Fraction, z: int, a: int, b: int) -> Fraction:
    return (1 - rho) * Fraction(1, 27) + rho * Fraction(int(z == (a + b) % 3), 9)


def check_noisy_z3_for_many_rho() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    top: GTable = tuple(
        tuple((h[(a + b) % 3], Fraction(0)) for b in Z3)
        for a in Z3
    )
    assert top_gtable(top) == top
    input_norm2 = norm2_gtable(top)
    assert input_norm2 == 2

    for rho in (Fraction(1, 7), Fraction(2, 5), Fraction(1, 2), Fraction(4, 5), Fraction(9, 10)):
        total = sum(
            (joint_weight(rho, z, a, b) for z, a, b in product(Z3, repeat=3)),
            Fraction(0),
        )
        assert total == 1
        for left_role, right_role in ((0, 1), (0, 2), (1, 2)):
            marginals = {}
            for left, right in product(Z3, repeat=2):
                subtotal = Fraction(0)
                for z, a, b in product(Z3, repeat=3):
                    state = (z, a, b)
                    if state[left_role] == left and state[right_role] == right:
                        subtotal += joint_weight(rho, z, a, b)
                marginals[(left, right)] = subtotal
            assert set(marginals.values()) == {Fraction(1, 9)}

        output = q_g(top, rho)
        assert output == tuple((rho * value, Fraction(0)) for value in h)
        assert norm2_gvector(output) == rho**2 * input_norm2

        # A norm-rho witness and the contraction upper-bound identity.
        for centered_u in (
            (Fraction(1), Fraction(-1), Fraction(0)),
            (Fraction(2), Fraction(-1), Fraction(-1)),
            (Fraction(3), Fraction(1), Fraction(-4)),
        ):
            assert sum(centered_u, Fraction(0)) == 0
            lifted: GTable = tuple(
                tuple((centered_u[(a + b) % 3], Fraction(0)) for b in Z3)
                for a in Z3
            )
            assert top_gtable(lifted) == lifted
            lifted_output = q_g(lifted, rho)
            assert lifted_output == tuple((rho * value, Fraction(0)) for value in centered_u)
            assert norm2_gvector(lifted_output) == rho**2 * norm2_gtable(lifted)

        defect = gamma(top, rho)
        expected_defect = tuple((1 - rho) * (2 + rho * value**2) for value in h)
        assert defect == expected_defect
        assert mean_rvector(defect) == 2 * (1 - rho**2)
        output_square = center_rvector(abs2_vector(output))
        assert output_square == tuple(rho**2 * value for value in h)
        q_input_square = q_r(abs2_table(top), rho)
        assert center_rvector(q_input_square) == tuple(rho * value for value in h)
        assert center_rvector(defect) == tuple(rho * (1 - rho) * value for value in h)
        assert output_square == sub_rvectors(center_rvector(q_input_square), center_rvector(defect))
        assert norm2_rvector(output_square) == 2 * rho**4
        assert rho < 1


def check_diagonal_versus_two_rows() -> None:
    # Three distinct coordinates of one Bernoulli sequence: anchor, row 1,
    # row 2.  Repeating row 1 gives the diagonal law; using row 2 gives the
    # independent two-row law.
    alphabet = range(4)
    phi = (Fraction(2), Fraction(-1), Fraction(3), Fraction(0))
    h: tuple[Gaussian, ...] = (
        (Fraction(1), Fraction(2)),
        (Fraction(-3), Fraction(1)),
        (Fraction(2), Fraction(-1)),
        (Fraction(0), Fraction(4)),
    )
    diagonal = Fraction(0)
    off_diagonal: Gaussian = ZERO
    for anchor, row1, row2 in product(alphabet, repeat=3):
        weight = Fraction(1, 4**3)
        diagonal += weight * phi[anchor] * gabs2(h[row1])
        off_diagonal = gadd(
            off_diagonal,
            gscale(weight * phi[anchor], gmul(h[row1], gconj(h[row2]))),
        )

    mean_phi = sum(phi, Fraction(0)) / 4
    mean_h = gscale(Fraction(1, 4), gsum(h))
    second_h = sum((gabs2(value) for value in h), Fraction(0)) / 4
    assert diagonal == mean_phi * second_h
    assert off_diagonal == gscale(mean_phi, (gabs2(mean_h), Fraction(0)))
    variance = second_h - gabs2(mean_h)
    assert diagonal - off_diagonal[0] == mean_phi * variance
    assert off_diagonal[1] == 0
    assert variance > 0


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    primary_required = (
        "b_d=L_d+S(QG_d)-S(D_d)",
        "small **absolute average** norm defect",
        "small absolute average defect alone does not give a normalized",
        "||Y_(d,x)||_2<=6B||Rh_(d,x)||_2",
        "diagonal one-row limit - separated two-row limit",
        "||Q_rho P_top||=rho",
        "G_same-sequence-diagonal/offdiagonal-variance-release",
        "gate is open",
        "No norm-one mode",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "PASS after one precision repair",
        "Exact carre-du-champ identities",
        "The `6B` estimate and what it forces",
        "Diagonal graph row versus two distinct rows",
        "Noisy `Z/3Z` stress and the exact top norm",
        "FALSE",
        "OPEN.",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "small average D_d alone produces normalized",
        "R-791 proves multiple mixing",
        "G_same-sequence-diagonal/offdiagonal-variance-release;      PROVED",
        "the diagonal substitution is licensed",
    )
    for marker in forbidden:
        assert marker not in primary
        assert marker not in audit


def main() -> None:
    check_pins()
    check_complex_averaged_identity_and_6b()
    check_noisy_z3_for_many_rho()
    check_diagonal_versus_two_rows()
    check_scope_contract()
    print("R-791 hostile audit checks: PASS")
    print("Certified: complex averaged identities, 6B samples, diagonal/two-row variance, noisy Z3 for multiple rho")
    print("Scope: nonzero top norm only; cofinal diagonal/off-diagonal release remains OPEN")


if __name__ == "__main__":
    main()


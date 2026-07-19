#!/usr/bin/env python3
"""Independent exact checks for the hostile R-855 audit.

The checker does not import the primary checker.  It verifies exact rational
shadows of

* moving, nonisometric range projections with the literal G_j^{-1};
* the ordered P/Q path expansion and coherent recombination;
* individual Hilbert--Schmidt energy versus off-diagonal coherence;
* coefficient-weighted binomial Q counts;
* the N-range inverse and Schur residual;
* a fixed-P unitary extension of the common/private dilation; and
* the ordered accumulated-carrier identity, including a noncommuting test.

Finite matrix checks do not prove graph-origin decoherence or any
multiple-mixing theorem.  Those remain explicitly open in R-855 and in the
accompanying audit report.
"""

from __future__ import annotations

from fractions import Fraction as Q
from itertools import product
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r855_multirow_wanderer_return_attack.md"
AUDIT = ROOT / "audit_r855_multirow_wanderer_return_hostile.md"

PINNED = {
    "multirow_wanderer_return_r855.sha256":
        "6a4882515fb5142180cf1efa2122b8bb33d38cb2970c451bfd950f11e182ae78",
    "r855_multirow_wanderer_return_attack.md":
        "69e850a4cde9fd326f3253fdf8957639f060c2f877c7d029d0ed79632e88508d",
    "verify_r855_multirow_wanderer_return_attack.py":
        "c4008ee50242f480483a52b3a126f2a1ce733398e1ff262f77275af3146c03e1",
    "lacunary_entropy_wanderer_release_audited_r847.sha256":
        "b21e8d665558a684898c439d0c2f53b026fdfb6c87eb8318f8fd490134eb72e1",
}


Matrix = tuple[tuple[Q, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def shape(matrix: Matrix) -> tuple[int, int]:
    return len(matrix), len(matrix[0]) if matrix else 0


def zero(rows: int, columns: int) -> Matrix:
    return tuple(tuple(Q(0) for _ in range(columns)) for _ in range(rows))


def identity(size: int) -> Matrix:
    return tuple(tuple(Q(int(i == j)) for j in range(size))
                 for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    rows, columns = shape(matrix)
    return tuple(tuple(matrix[i][j] for i in range(rows))
                 for j in range(columns))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    left_rows, inner = shape(left)
    right_rows, right_columns = shape(right)
    assert inner == right_rows
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(inner)), Q(0))
              for j in range(right_columns))
        for i in range(left_rows)
    )


def add(left: Matrix, right: Matrix) -> Matrix:
    assert shape(left) == shape(right)
    return tuple(tuple(a + b for a, b in zip(left_row, right_row))
                 for left_row, right_row in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    assert shape(left) == shape(right)
    return tuple(tuple(a - b for a, b in zip(left_row, right_row))
                 for left_row, right_row in zip(left, right))


def scale(number: Q, matrix: Matrix) -> Matrix:
    return tuple(tuple(number * entry for entry in row) for row in matrix)


def diagonal(values: tuple[Q, ...]) -> Matrix:
    return tuple(tuple(values[i] if i == j else Q(0)
                       for j in range(len(values)))
                 for i in range(len(values)))


def power(matrix: Matrix, exponent: int) -> Matrix:
    rows, columns = shape(matrix)
    assert rows == columns
    answer = identity(rows)
    for _ in range(exponent):
        answer = matmul(answer, matrix)
    return answer


def inverse(matrix: Matrix) -> Matrix:
    rows, columns = shape(matrix)
    assert rows == columns
    work = [list(matrix[i]) + list(identity(rows)[i]) for i in range(rows)]
    for column in range(rows):
        pivot = next((i for i in range(column, rows) if work[i][column]), None)
        assert pivot is not None
        work[column], work[pivot] = work[pivot], work[column]
        pivot_value = work[column][column]
        work[column] = [entry / pivot_value for entry in work[column]]
        for i in range(rows):
            if i == column:
                continue
            multiplier = work[i][column]
            work[i] = [a - multiplier * b
                       for a, b in zip(work[i], work[column])]
    return tuple(tuple(row[rows:]) for row in work)


def hs_square(matrix: Matrix) -> Q:
    return sum((entry * entry for row in matrix for entry in row), Q(0))


def max_abs(matrix: Matrix) -> Q:
    return max((abs(entry) for row in matrix for entry in row), default=Q(0))


def outer(left: tuple[Q, ...], right: tuple[Q, ...]) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def binomial(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    answer = 1
    for index in range(1, k + 1):
        answer = answer * (n - k + index) // index
    return answer


THETA_VALUES = (Q(9, 25), Q(16, 25))
THETA = diagonal(THETA_VALUES)
COMPLEMENT = sub(identity(2), THETA)


def common_private(row_count: int, include_domain: bool = False) -> tuple[Matrix, ...]:
    """Rational common/private isometries with cross Gram THETA."""
    rank = 2
    offset = rank if include_domain else 0
    dimension = offset + rank + row_count * rank
    common_coefficients = (Q(3, 5), Q(4, 5))
    private_coefficients = (Q(4, 5), Q(3, 5))
    rows = []
    for name in range(row_count):
        matrix = [[Q(0) for _ in range(rank)] for _ in range(dimension)]
        for r in range(rank):
            matrix[offset + r][r] = common_coefficients[r]
            matrix[offset + rank + name * rank + r][r] = private_coefficients[r]
        rows.append(tuple(tuple(entry for entry in row) for row in matrix))
    return tuple(rows)


def projection(row: Matrix) -> Matrix:
    gram = matmul(transpose(row), row)
    return matmul(matmul(row, inverse(gram)), transpose(row))


def path(row_matrices: tuple[Matrix, ...], choices: tuple[int, ...]) -> Matrix:
    ambient = shape(row_matrices[0])[0]
    operator = identity(ambient)
    for middle_name, choice in enumerate(choices, start=1):
        p_middle = projection(row_matrices[middle_name])
        operator = matmul(operator,
                          p_middle if choice else sub(identity(ambient), p_middle))
    return matmul(matmul(transpose(row_matrices[0]), operator), row_matrices[-1])


def distort(row: Matrix, name: int, denominator: int) -> Matrix:
    perturbation = (
        (Q(name + 1, denominator), Q(2 * name + 1, denominator)),
        (Q(name % 2, denominator), -Q(name + 2, denominator)),
    )
    right = add(identity(2), perturbation)
    return matmul(row, right)


def check_nonisometric_projection_paths() -> None:
    ideal_rows = common_private(6)
    ambient = shape(ideal_rows[0])[0]

    for row in ideal_rows:
        assert matmul(transpose(row), row) == identity(2)
    for i in range(len(ideal_rows)):
        for j in range(len(ideal_rows)):
            expected = identity(2) if i == j else THETA
            assert matmul(transpose(ideal_rows[i]), ideal_rows[j]) == expected

    # The ideal ledger realizes every P/Q path exactly, not just in a limit.
    coherent = zero(2, 2)
    square_sum = Q(0)
    for choices in product((0, 1), repeat=4):
        actual = path(ideal_rows, choices)
        p_count = sum(choices)
        q_count = len(choices) - p_count
        expected = matmul(power(THETA, p_count + 1),
                          power(COMPLEMENT, q_count))
        assert actual == expected
        coherent = add(coherent, actual)
        square_sum += hs_square(actual)
    assert coherent == THETA
    expected_square_sum = sum(
        (theta * theta * (theta * theta + (1 - theta) * (1 - theta)) ** 4
         for theta in THETA_VALUES),
        Q(0),
    )
    assert square_sum == expected_square_sum

    # Right distortions make G_j nonidentity.  The exact range formula with
    # G_j^{-1} still gives symmetric idempotent projections and the exact
    # ordered retained-projection formula.
    errors = []
    for denominator in (40, 400, 4000):
        rows = tuple(distort(row, name, denominator)
                     for name, row in enumerate(ideal_rows))
        projections = tuple(projection(row) for row in rows)
        for p_middle in projections:
            assert transpose(p_middle) == p_middle
            assert matmul(p_middle, p_middle) == p_middle

        # A nontrivial P/Q word and exact coherent recombination.
        choices = (1, 0, 1, 0)
        direct = path(rows, choices)
        coherent = zero(2, 2)
        for word in product((0, 1), repeat=4):
            coherent = add(coherent, path(rows, word))
        assert coherent == matmul(transpose(rows[0]), rows[-1])

        # Expand Q=I-P and compare each retained projection subset with
        # C G^{-1} C ... G^{-1} C.
        p_positions = {1, 3}
        q_positions = (2, 4)
        expanded = zero(2, 2)
        for q_mask in product((0, 1), repeat=len(q_positions)):
            retained = set(p_positions)
            sign = Q(1)
            for position, retain in zip(q_positions, q_mask):
                if retain:
                    retained.add(position)
                    sign = -sign

            operator = identity(ambient)
            for position in sorted(retained):
                operator = matmul(operator, projections[position])
            direct_retained = matmul(matmul(transpose(rows[0]), operator), rows[-1])

            names = (0,) + tuple(sorted(retained)) + (len(rows) - 1,)
            formula = matmul(transpose(rows[names[0]]), rows[names[1]])
            for index in range(1, len(names) - 1):
                middle = names[index]
                next_name = names[index + 1]
                gram_inverse = inverse(matmul(transpose(rows[middle]), rows[middle]))
                formula = matmul(formula, gram_inverse)
                formula = matmul(formula,
                                  matmul(transpose(rows[middle]), rows[next_name]))
            assert direct_retained == formula
            expanded = add(expanded, scale(sign, formula))
        assert expanded == direct

        ideal_word = matmul(power(THETA, 3), power(COMPLEMENT, 2))
        errors.append(max_abs(sub(direct, ideal_word)))

    assert errors[2] < errors[1] < errors[0]


def check_hs_coherence_and_binomial_counts() -> None:
    purity = sum((theta * theta for theta in THETA_VALUES), Q(0))
    previous_energy = None
    for n in range(1, 15):
        individual_energy = sum(
            (theta * theta
             * (theta * theta + (1 - theta) * (1 - theta)) ** n
             for theta in THETA_VALUES),
            Q(0),
        )
        assert 0 < individual_energy < purity
        if previous_energy is not None:
            assert individual_energy < previous_energy
        previous_energy = individual_energy
        coherence = purity - individual_energy
        assert coherence > 0

    # Coefficient weights, rather than squared path energies, give exactly
    # theta times Bin(n,1-theta).  Check normalization, mean and variance.
    for theta in THETA_VALUES:
        for n in (8, 17, 31):
            weights = tuple(
                Q(binomial(n, q)) * theta ** (n - q + 1) * (1 - theta) ** q
                for q in range(n + 1)
            )
            assert sum(weights, Q(0)) == theta
            mean = sum((Q(q) * weight for q, weight in enumerate(weights)), Q(0)) / theta
            assert mean == n * (1 - theta)
            variance = sum(
                ((Q(q) - mean) ** 2 * weight for q, weight in enumerate(weights)),
                Q(0),
            ) / theta
            assert variance == n * theta * (1 - theta)

        fixed_q_mass = []
        for n in (20, 40, 80):
            mass = sum(
                (Q(binomial(n, q)) * theta ** (n - q + 1) * (1 - theta) ** q
                 for q in range(4)),
                Q(0),
            )
            fixed_q_mass.append(mass)
        assert fixed_q_mass[2] < fixed_q_mass[1] < fixed_q_mass[0]

        # An exact finite Chebyshev shadow of the typical linear Q count.
        epsilon = Q(1, 5)
        for n in (40, 80):
            outside = sum(
                (Q(binomial(n, q)) * theta ** (n - q + 1) * (1 - theta) ** q
                 for q in range(n + 1)
                 if abs(Q(q, n) - (1 - theta)) >= epsilon),
                Q(0),
            )
            assert outside / theta <= theta * (1 - theta) / (n * epsilon * epsilon)


def check_n_range_schur() -> None:
    for theta in THETA_VALUES:
        for row_count in range(1, 13):
            ones = tuple(Q(1) for _ in range(row_count))
            gram = add(scale(1 - theta, identity(row_count)),
                       scale(theta, outer(ones, ones)))
            gram_inverse = scale(
                1 / (1 - theta),
                sub(identity(row_count),
                    scale(theta / (1 + (row_count - 1) * theta),
                          outer(ones, ones))),
            )
            assert matmul(gram, gram_inverse) == identity(row_count)

            cross = (tuple(theta for _ in range(row_count)),)
            captured = matmul(matmul(cross, gram_inverse), transpose(cross))[0][0]
            expected = row_count * theta * theta / (1 + (row_count - 1) * theta)
            assert captured == expected
            residual = 1 - captured
            assert residual == ((1 - theta) * (1 + row_count * theta)
                                / (1 + (row_count - 1) * theta))
            assert residual > 1 - theta

        # The two limits are visible without any false finite-N exhaustion.
        assert abs(Q(200) * theta * theta / (1 + Q(199) * theta) - theta) < Q(1, 100)
        residual_200 = 1 - Q(200) * theta * theta / (1 + Q(199) * theta)
        assert abs(residual_200 - (1 - theta)) < Q(1, 100)


def fixed_domain_projection(dimension: int, rank: int) -> Matrix:
    answer = [[Q(0) for _ in range(dimension)] for _ in range(dimension)]
    for r in range(rank):
        answer[r][r] = Q(1)
    return tuple(tuple(entry for entry in row) for row in answer)


def unitary_extensions(row_count: int) -> tuple[tuple[Matrix, ...], tuple[Matrix, ...], Matrix]:
    """Exact rational orthogonal V_j with V_j|_E=J_j."""
    rank = 2
    rows = common_private(row_count, include_domain=True)
    dimension = shape(rows[0])[0]
    unitaries = []
    for row in rows:
        unitary = [list(line) for line in identity(dimension)]
        for r in range(rank):
            e = tuple(Q(int(i == r)) for i in range(dimension))
            target = tuple(row[i][r] for i in range(dimension))
            correction = add(
                add(scale(-1, outer(e, e)), scale(-1, outer(target, target))),
                sub(outer(target, e), outer(e, target)),
            )
            unitary = [
                [unitary[i][j] + correction[i][j] for j in range(dimension)]
                for i in range(dimension)
            ]
        unitaries.append(tuple(tuple(entry for entry in line) for line in unitary))
    return tuple(rows), tuple(unitaries), fixed_domain_projection(dimension, rank)


def check_fixed_projection_unitary_firewall() -> None:
    rows, unitaries, fixed_p = unitary_extensions(5)
    dimension = shape(fixed_p)[0]
    fixed_q = sub(identity(dimension), fixed_p)
    inclusion = tuple(tuple(Q(int(i == r)) for r in range(2))
                      for i in range(dimension))

    for row, unitary in zip(rows, unitaries):
        assert matmul(transpose(unitary), unitary) == identity(dimension)
        assert matmul(unitary, inclusion) == row
        assert projection(row) == matmul(matmul(unitary, fixed_p), transpose(unitary))

    for i in range(len(unitaries)):
        for j in range(len(unitaries)):
            for k in range(len(unitaries)):
                r_ij = matmul(transpose(unitaries[i]), unitaries[j])
                r_jk = matmul(transpose(unitaries[j]), unitaries[k])
                r_ik = matmul(transpose(unitaries[i]), unitaries[k])
                assert matmul(r_ij, r_jk) == r_ik

    # Moving range projections and their fixed P/Pperp conjugation agree
    # word by word.
    for choices in product((0, 1), repeat=3):
        moving = path(rows, choices)
        fixed_operator = fixed_p
        for position, choice in enumerate(choices, start=1):
            relative = matmul(transpose(unitaries[position - 1]),
                              unitaries[position])
            fixed_operator = matmul(fixed_operator, relative)
            fixed_operator = matmul(fixed_operator, fixed_p if choice else fixed_q)
        final_relative = matmul(transpose(unitaries[-2]), unitaries[-1])
        fixed_operator = matmul(fixed_operator, final_relative)
        fixed_operator = matmul(fixed_operator, fixed_p)
        compressed = matmul(matmul(transpose(inclusion), fixed_operator), inclusion)
        assert moving == compressed


def check_ordered_accumulated_carriers() -> None:
    # Deliberately nonnormal matrices make D_1 and D_2 noncommuting, so a
    # reversed carrier order cannot accidentally pass.
    matrices: tuple[Matrix, ...] = (
        ((Q(1), Q(2), Q(0)), (Q(0), Q(1), Q(1)), (Q(1), Q(0), Q(1))),
        ((Q(2), Q(0), Q(1)), (Q(1), Q(1), Q(0)), (Q(0), Q(3), Q(1))),
        ((Q(1), Q(1), Q(2)), (Q(0), Q(2), Q(1)), (Q(2), Q(0), Q(1))),
        ((Q(3), Q(1), Q(0)), (Q(1), Q(0), Q(2)), (Q(0), Q(1), Q(1))),
        ((Q(1), Q(0), Q(3)), (Q(2), Q(1), Q(0)), (Q(1), Q(2), Q(1))),
    )
    left = identity(3)
    for i in range(len(matrices) - 1):
        left = matmul(left, matmul(transpose(matrices[i]), matrices[i + 1]))

    carriers = tuple(matmul(matrix, transpose(matrix)) for matrix in matrices[1:-1])
    assert matmul(carriers[0], carriers[1]) != matmul(carriers[1], carriers[0])
    middle = identity(3)
    for carrier in carriers:
        middle = matmul(middle, carrier)
    right = matmul(matmul(transpose(matrices[0]), middle), matrices[-1])
    assert left == right


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope_and_sufficient_inequality() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    required_primary = (
        "triangular selector, not a uniform mixing rate",
        "aggregate off-diagonal path coherence tends to `p_s`",
        "g_graph-origin-multirow-return-decoherence",
        "r-855 proves neither statement",
        "not a same-one-`t` counterexample",
        "threefold or all-orders mixing theorem; open",
    )
    required_audit = (
        "accepted unchanged",
        "moving nonisometric",
        "coefficient weights",
        "ordered carrier",
        "subexponential",
        "does not prove threefold mixing",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    for phrase in required_audit:
        assert phrase in audit, phrase

    beta = max(theta * theta + (1 - theta) * (1 - theta)
               for theta in THETA_VALUES)
    assert 0 < beta < 1
    # Polynomial K_m is a concrete subexponential shadow of (0.14).
    values = [Q(m ** 4) * beta ** (m - 1) for m in (100, 200, 400)]
    assert values[2] < values[1] < values[0]
    assert values[-1] < Q(1, 10 ** 20)


def main() -> None:
    check_pins()
    check_nonisometric_projection_paths()
    check_hs_coherence_and_binomial_counts()
    check_n_range_schur()
    check_fixed_projection_unitary_firewall()
    check_ordered_accumulated_carriers()
    check_scope_and_sufficient_inequality()
    print("R-858 hostile audit of R-855 exact ledgers: PASS")
    print("R-858 moving nonisometric P/Q and N-range checks: PASS")
    print("R-858 unitary/cocycle and ordered-carrier firewalls: PASS")
    print("R-858 graph-origin multirow decoherence: OPEN")


if __name__ == "__main__":
    main()

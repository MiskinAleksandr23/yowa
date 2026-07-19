#!/usr/bin/env python3
"""Deterministic checks for R-859.

The checker verifies the empirical spectral identities, response-minimal
near-kernel and scalar-strict firewalls, the operator-valued P/Q path and
strict-branch Schur formulas, the attainment/strict endpoint dichotomy,
common/private Gram positivity, and the finite noisy-parity mark model.

It does not prove fixed-payload graph spectral-edge release, C3 saturation,
or the universal multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r859_response_minimal_strict_spectrum_attack.md"

PINNED = {
    "marked_average_gamma_saturation_audited_r824.sha256":
        "11b971d4c38604d6e91b052d6c0b938188555126d448e11f83c372967e0106b6",
    "response_minimal_masked_common_root_audited_r826.sha256":
        "7d225ba36cca8d7879f31f93ed798620cf695e0c6fb7aa968c5ea60b80e9f087",
    "multirow_wanderer_return_r855.sha256":
        "6a4882515fb5142180cf1efa2122b8bb33d38cb2970c451bfd950f11e182ae78",
    "graph_origin_equality_algebraic_exposure_r857.sha256":
        "8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe",
}


Matrix = tuple[tuple[F, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size))
                 for i in range(size))


def zero(rows: int, columns: int) -> Matrix:
    return tuple(tuple(F(0) for _ in range(columns)) for _ in range(rows))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    columns = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), F(0))
              for column in columns)
        for row in left
    )


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def scale(value: F, matrix: Matrix) -> Matrix:
    return tuple(tuple(value * entry for entry in row) for row in matrix)


def diagonal(values: tuple[F, ...]) -> Matrix:
    return tuple(tuple(values[i] if i == j else F(0)
                       for j in range(len(values)))
                 for i in range(len(values)))


def matrix_power(matrix: Matrix, exponent: int) -> Matrix:
    answer = identity(len(matrix))
    for _ in range(exponent):
        answer = matmul(answer, matrix)
    return answer


def trace(matrix: Matrix) -> F:
    return sum((matrix[i][i] for i in range(len(matrix))), F(0))


def trace_product(left: Matrix, right: Matrix) -> F:
    return trace(matmul(left, right))


def quadratic(matrix: Matrix, vector: tuple[F, ...]) -> F:
    return sum((vector[i] * matrix[i][j] * vector[j]
                for i in range(len(vector)) for j in range(len(vector))), F(0))


def outer(left: tuple[F, ...], right: tuple[F, ...]) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def binomial(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    answer = 1
    for index in range(1, k + 1):
        answer = answer * (n - k + index) // index
    return answer


def check_empirical_spectral_normal_form() -> None:
    values = (F(1, 5), F(1, 2), F(4, 5))
    response_square = diagonal(values)

    # A positive covariance which does not commute with S.
    columns = (
        (F(1), F(1, 2), F(0)),
        (F(0), F(2, 3), F(1)),
        (F(1, 3), F(0), F(1, 4)),
    )
    b = transpose(columns)
    covariance = matmul(b, transpose(b))
    assert all(quadratic(covariance, tuple(F((seed + 2 * i) % 7 - 3)
                                            for i in range(3))) >= 0
               for seed in range(31))

    total = trace(covariance)
    output = trace_product(response_square, covariance)
    defect = trace_product(sub(identity(3), response_square), covariance)
    weights = tuple(covariance[i][i] for i in range(3))

    assert total == sum(weights, F(0))
    assert output == sum((value * weight
                          for value, weight in zip(values, weights)), F(0))
    assert defect == sum(((1 - value) * weight
                          for value, weight in zip(values, weights)), F(0))
    assert total == output + defect

    # Output measure d omega=t d nu and the inverse-penalty formula.
    omega = tuple(value * weight for value, weight in zip(values, weights))
    assert output == sum(omega, F(0))
    assert defect == sum(((1 - value) / value * mass
                          for value, mass in zip(values, omega)), F(0))

    # Both directions of edge tightness at epsilon=1/4.
    epsilon = F(1, 4)
    below_mass = sum((weight for value, weight in zip(values, weights)
                      if value <=1 - epsilon), F(0))
    assert epsilon * below_mass <= defect
    assert defect <=below_mass + epsilon * total


def check_near_kernel_and_scalar_strict_firewalls() -> None:
    rho_square = F(4, 9)
    previous_defect = None
    for index in range(1, 12):
        epsilon = F(1, (index + 2) ** 2)
        output = rho_square + epsilon
        defect = (1 - rho_square) + (1 - epsilon)
        assert output >rho_square
        assert defect >1 - rho_square
        if previous_defect is not None:
            assert defect >previous_defect
        previous_defect = defect

    # Scalar strict response: defect/output ratio is exactly rho^-2-1.
    for energy in (F(1, 7), F(3, 5), F(11, 4)):
        output = rho_square * energy
        defect = (1 - rho_square) * energy
        assert defect == (1 / rho_square - 1) * output


def check_operator_valued_path_tree() -> None:
    values = (F(1, 5), F(1, 2), F(4, 5))
    response_square = diagonal(values)
    complement = sub(identity(3), response_square)
    covariance = (
        (F(2), F(1, 3), F(1, 5)),
        (F(1, 3), F(3, 2), F(1, 7)),
        (F(1, 5), F(1, 7), F(5, 4)),
    )

    for edge_count in range(2, 10):
        path_sum = zero(3, 3)
        individual_energy = F(0)
        for word in product((0, 1), repeat=edge_count - 1):
            p_count = sum(word)
            q_count = len(word) - p_count
            path = matmul(matrix_power(response_square, p_count + 1),
                          matrix_power(complement, q_count))
            path_sum = add(path_sum, path)
            individual_energy +=trace_product(covariance,
                                               matmul(path, path))

        assert path_sum ==response_square
        formula = sum(
            (covariance[index][index] * value * value
             * (value * value + (1 - value) * (1 - value))
             ** (edge_count - 1)
             for index, value in enumerate(values)),
            F(0),
        )
        assert individual_energy ==formula
        coherent_energy = trace_product(
            covariance, matmul(response_square, response_square)
        )
        assert coherent_energy >=individual_energy

    # The strict individual-path energy decreases toward zero for this
    # spectrum, whereas coherent energy is fixed and positive.
    late_formula = sum(
        (covariance[index][index] * value * value
         * (value * value + (1 - value) * (1 - value)) ** 30
         for index, value in enumerate(values)),
        F(0),
    )
    coherent = trace_product(covariance,
                             matmul(response_square, response_square))
    assert 1000 * late_formula <coherent


def check_n_range_schur_residual() -> None:
    # These values are strictly below one.  The formula is intentionally
    # not asserted at an eigenvalue-one endpoint, where Moore--Penrose
    # passage from pairwise Gram limits is discontinuous.
    values = (F(1, 5), F(1, 2), F(4, 5))
    weights = (F(2), F(3, 2), F(5, 4))
    defect = sum(((1 - value) * weight
                  for value, weight in zip(values, weights)), F(0))

    previous_residual = None
    for row_count in range(1, 40):
        captured_values = tuple(
            row_count * value * value / (1 + (row_count - 1) * value)
            for value in values
        )
        residual_values = tuple(1 - captured for captured in captured_values)
        formula_residual = tuple(
            (1 - value) * (1 + row_count * value)
            / (1 + (row_count - 1) * value)
            for value in values
        )
        assert residual_values ==formula_residual
        weighted_residual = sum((weight * residual
                                 for weight, residual
                                 in zip(weights, residual_values)), F(0))
        assert weighted_residual >defect
        if previous_residual is not None:
            assert weighted_residual <previous_residual
        previous_residual = weighted_residual

    assert previous_residual - defect <F(1, 10)


def check_attainment_or_strict_gap() -> None:
    # A finite compression eigenvalue one has zero positive defect and is
    # therefore already a global equality direction.  Otherwise a fixed
    # finite spectrum has a positive upper gap, the hypothesis used by the
    # ordinary Schur inverse calculation.
    strict_values = (F(1, 7), F(2, 5), F(9, 10))
    assert max(strict_values) <1
    assert min(1 - value for value in strict_values) ==F(1, 10)

    endpoint_values = (F(1, 3), F(1))
    endpoint_defects = tuple(1 - value for value in endpoint_values)
    assert endpoint_defects[-1] ==0


def block_matrix(blocks: tuple[tuple[Matrix, ...], ...]) -> Matrix:
    block_size = len(blocks[0][0])
    return tuple(
        tuple(blocks[block_row][block_column][entry_row][entry_column]
              for block_column in range(len(blocks[block_row]))
              for entry_column in range(block_size))
        for block_row in range(len(blocks))
        for entry_row in range(block_size)
    )


def check_common_private_gram_positivity() -> None:
    response_square = diagonal((F(1, 5), F(1, 2), F(4, 5)))
    same = identity(3)
    blocks = tuple(tuple(same if row ==column else response_square
                         for column in range(6))
                   for row in range(6))
    gram = block_matrix(blocks)

    for seed in range(301):
        vector = tuple(F(((seed + 5) * (index + 3) ** 2
                          + 11 * index + seed * seed) % 17 - 8)
                       for index in range(18))
        direct = quadratic(gram, vector)
        rows = tuple(vector[3 * row:3 * row + 3] for row in range(6))
        private = sum(
            ((1 - response_square[coordinate][coordinate])
             * rows[row][coordinate] ** 2
             for row in range(6) for coordinate in range(3)),
            F(0),
        )
        common = sum(
            (response_square[coordinate][coordinate]
             * sum(rows[row][coordinate] for row in range(6)) ** 2
             for coordinate in range(3)),
            F(0),
        )
        assert direct ==private + common >=0


def check_noisy_parity_mark_model() -> None:
    share_count = 3
    rho = F(1, 2)
    states = tuple(product((-1, 1), repeat=share_count + 1))

    probabilities: dict[tuple[int, ...], F] = {}
    for state in states:
        source = state[0]
        parity = 1
        for share in state[1:]:
            parity *=share
        probabilities[state] =F(1, 2 ** (share_count + 1)) * (
            1 + rho * source * parity
        )
    assert sum(probabilities.values(), F(0)) ==1
    assert all(value >0 for value in probabilities.values())

    # Every proper role marginal is uniform product.
    role_count = share_count + 1
    for retained_count in range(role_count):
        for retained in combinations(range(role_count), retained_count):
            counts: dict[tuple[int, ...], F] = {}
            for state, probability in probabilities.items():
                key = tuple(state[index] for index in retained)
                counts[key] = counts.get(key, F(0)) + probability
            assert set(counts.values()) =={F(1, 2 ** retained_count)}

    # E[H|X=x]=rho*x and the centered square of 1+rho X is 2rho X.
    for source in (-1, 1):
        source_mass = sum((probability for state, probability
                           in probabilities.items() if state[0] ==source), F(0))
        conditional_h = F(0)
        for state, probability in probabilities.items():
            if state[0] !=source:
                continue
            parity = 1
            for share in state[1:]:
                parity *=share
            conditional_h +=probability * parity / source_mass
        assert conditional_h ==rho * source

        square = (1 + rho * source) ** 2
        centered_square = square - (1 + rho * rho)
        assert centered_square ==2 * rho * source

    assert 1 - rho * rho >0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "exact empirical spectral normal form",
        "nu_d({0})=0",
        "nu_d([0,1-epsilon])->0",
        "approximate-null escape",
        "visible strict escape",
        "s_d^(p+1)(i-s_d)^q",
        "tr[k_d r_n(s_d)] ->delta_d",
        "if `s_d` has eigenvalue one",
        "`max spec(s_d)<1`",
        "must not extend this statement by moore--penrose continuity",
        "r-863 gives an exact two-dimensional rational counterexample",
        "common-plus-private isometries",
        "positive compact commutant vanishes",
        "g_fixed-payload-graph-spectral-edge-release",
        "no single already-proved spectral escape lemma",
        "r-857's later secret core",
        "response-minimal saturation c3; open",
        "universal multiple mixing theorem; open",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_empirical_spectral_normal_form()
    check_near_kernel_and_scalar_strict_firewalls()
    check_operator_valued_path_tree()
    check_n_range_schur_residual()
    check_attainment_or_strict_gap()
    check_common_private_gram_positivity()
    check_noisy_parity_mark_model()
    check_report_scope()
    print("R-859 empirical strict-spectrum and near-kernel ledgers: PASS")
    print("R-859 operator-valued path/Schur/common-private firewall: PASS")
    print("R-859 fixed-payload graph spectral-edge release / C3: OPEN")


if __name__ == "__main__":
    main()

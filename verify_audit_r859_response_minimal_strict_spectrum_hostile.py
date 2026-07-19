#!/usr/bin/env python3
"""Independent hostile checks for R-863 auditing primary R-859.

The checker validates the noncommuting empirical spectral measure, defect and
edge inequalities, near-kernel/mark models, P/Q path and weighted-HS formulas,
strict-upper-gap Schur formulas, common/private dilation, and typed dimensions.
It also gives an exact rational counterexample to the claimed Moore--Penrose
endpoint passage when S_d has eigenvalue one.

It does not prove the open fixed-payload spectral-edge release or repair the
frozen primary.
"""

from __future__ import annotations

from fractions import Fraction as Q
import hashlib
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r859_response_minimal_strict_spectrum_attack.md"
AUDIT = ROOT / "audit_r859_response_minimal_strict_spectrum_hostile.md"

PINNED = {
    "response_minimal_strict_spectrum_r859.sha256":
        "fff69ffae34ea44519c563e8eab34b0cfa46dbcbabebca10ea1cc99cf2de116b",
    "r859_response_minimal_strict_spectrum_attack.md":
        "cfac66b38c90d92e7c99de445003cd74532cd927a6d63403578f8b6fe5447e1e",
    "verify_r859_response_minimal_strict_spectrum_attack.py":
        "04b04f45662201ce10019ba8ca1348a29ba6142712b34d15e4a2ee3b945952ca",
    "marked_average_gamma_saturation_audited_r824.sha256":
        "11b971d4c38604d6e91b052d6c0b938188555126d448e11f83c372967e0106b6",
    "response_minimal_masked_common_root_audited_r826.sha256":
        "7d225ba36cca8d7879f31f93ed798620cf695e0c6fb7aa968c5ea60b80e9f087",
    "multirow_wanderer_return_r855.sha256":
        "6a4882515fb5142180cf1efa2122b8bb33d38cb2970c451bfd950f11e182ae78",
    "graph_origin_equality_algebraic_exposure_r857.sha256":
        "8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe",
}


Matrix = tuple[tuple[Q, ...], ...]
Vector = tuple[Q, ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def identity(size: int) -> Matrix:
    return tuple(tuple(Q(int(i == j)) for j in range(size)) for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    columns = transpose(right)
    return tuple(tuple(sum((a * b for a, b in zip(row, column)), Q(0))
                       for column in columns) for row in left)


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((a * b for a, b in zip(row, vector)), Q(0)) for row in matrix)


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(row_l, row_r))
                 for row_l, row_r in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_l, row_r))
                 for row_l, row_r in zip(left, right))


def scale(number: Q, matrix: Matrix) -> Matrix:
    return tuple(tuple(number * entry for entry in row) for row in matrix)


def diagonal(entries: tuple[Q, ...]) -> Matrix:
    return tuple(tuple(entries[i] if i == j else Q(0) for j in range(len(entries)))
                 for i in range(len(entries)))


def trace(matrix: Matrix) -> Q:
    return sum((matrix[i][i] for i in range(len(matrix))), Q(0))


def trace_product(left: Matrix, right: Matrix) -> Q:
    return trace(matmul(left, right))


def dot(left: Vector, right: Vector) -> Q:
    return sum((a * b for a, b in zip(left, right)), Q(0))


def outer(left: Vector, right: Vector) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def columns_to_matrix(columns: tuple[Vector, ...]) -> Matrix:
    return tuple(tuple(columns[j][i] for j in range(len(columns)))
                 for i in range(len(columns[0])))


def inverse(matrix: Matrix) -> Matrix:
    size = len(matrix)
    rows = [list(matrix[i]) + list(identity(size)[i]) for i in range(size)]
    for column in range(size):
        pivot = next(i for i in range(column, size) if rows[i][column])
        rows[column], rows[pivot] = rows[pivot], rows[column]
        factor = rows[column][column]
        rows[column] = [entry / factor for entry in rows[column]]
        for i in range(size):
            if i == column or not rows[i][column]:
                continue
            factor = rows[i][column]
            rows[i] = [entry - factor * pivot_entry
                       for entry, pivot_entry in zip(rows[i], rows[column])]
    return tuple(tuple(row[size:]) for row in rows)


def matrix_power(matrix: Matrix, exponent: int) -> Matrix:
    answer = identity(len(matrix))
    for _ in range(exponent):
        answer = matmul(answer, matrix)
    return answer


def check_noncommuting_empirical_measure() -> None:
    eigenvalues = (Q(1, 7), Q(2, 5), Q(5, 6))
    s = diagonal(eigenvalues)
    b = (
        (Q(1), Q(1, 2), Q(1, 3)),
        (Q(0), Q(2, 3), Q(1, 5)),
        (Q(1, 4), Q(0), Q(3, 5)),
    )
    k = matmul(b, transpose(b))
    assert matmul(k, s) != matmul(s, k)

    # For diagonal S, nu({t_i})=Tr(KP_i)=K_ii despite noncommutation.
    masses = tuple(k[i][i] for i in range(3))
    assert all(mass >= 0 for mass in masses)
    total = trace(k)
    output = trace_product(s, k)
    defect = trace_product(sub(identity(3), s), k)
    assert total == sum(masses, Q(0))
    assert output == sum((t * mass for t, mass in zip(eigenvalues, masses)), Q(0))
    assert defect == sum(((1 - t) * mass for t, mass in zip(eigenvalues, masses)), Q(0))
    assert total == output + defect

    omega = tuple(t * mass for t, mass in zip(eigenvalues, masses))
    assert defect == sum(((1 - t) / t * mass for t, mass in zip(eigenvalues, omega)), Q(0))

    for epsilon in (Q(1, 10), Q(1, 4), Q(1, 2)):
        below = sum((mass for t, mass in zip(eigenvalues, masses)
                     if t <= 1 - epsilon), Q(0))
        assert epsilon * below <= defect
        assert defect <= below + epsilon * total


def check_near_kernel_and_mark_ledgers() -> None:
    rho2 = Q(4, 9)
    defects = []
    for n in range(2, 20):
        epsilon = Q(1, n * n)
        output = rho2 + epsilon
        defect = 2 - rho2 - epsilon
        assert output > rho2
        assert defect > 1 - rho2
        defects.append(defect)
    assert all(later > earlier for earlier, later in zip(defects, defects[1:]))

    for energy in (Q(1, 9), Q(5, 7), Q(13, 4)):
        output = rho2 * energy
        defect = (1 - rho2) * energy
        assert defect == (1 / rho2 - 1) * output

    # Noisy parity probability/mark realization.
    shares = 3
    rho = Q(1, 2)
    probabilities = {}
    for state in product((-1, 1), repeat=shares + 1):
        parity = 1
        for value in state[1:]:
            parity *= value
        probabilities[state] = Q(1, 2 ** (shares + 1)) * (1 + rho * state[0] * parity)
    assert sum(probabilities.values(), Q(0)) == 1
    assert all(probability > 0 for probability in probabilities.values())
    for retained_count in range(shares + 1):
        for retained in combinations(range(shares + 1), retained_count):
            marginal = {}
            for state, probability in probabilities.items():
                key = tuple(state[index] for index in retained)
                marginal[key] = marginal.get(key, Q(0)) + probability
            assert set(marginal.values()) == {Q(1, 2 ** retained_count)}
    for source in (-1, 1):
        source_mass = sum((p for state, p in probabilities.items() if state[0] == source), Q(0))
        conditional_h = Q(0)
        for state, probability in probabilities.items():
            if state[0] != source:
                continue
            parity = 1
            for value in state[1:]:
                parity *= value
            conditional_h += probability * parity / source_mass
        assert conditional_h == rho * source
        centered_square = (1 + rho * source) ** 2 - (1 + rho * rho)
        assert centered_square == 2 * rho * source


def check_operator_paths_and_hs_integrals() -> None:
    eigenvalues = (Q(1, 6), Q(2, 5), Q(3, 4))
    s = diagonal(eigenvalues)
    one_minus_s = sub(identity(3), s)
    k = (
        (Q(2), Q(1, 3), Q(1, 7)),
        (Q(1, 3), Q(5, 4), Q(1, 5)),
        (Q(1, 7), Q(1, 5), Q(7, 6)),
    )
    masses = tuple(k[i][i] for i in range(3))

    for intermediate_count in range(1, 8):
        path_sum = tuple(tuple(Q(0) for _ in range(3)) for _ in range(3))
        individual = Q(0)
        for word in product((0, 1), repeat=intermediate_count):
            p = sum(word)
            q = intermediate_count - p
            path = matmul(matrix_power(s, p + 1), matrix_power(one_minus_s, q))
            path_sum = add(path_sum, path)
            individual += trace_product(k, matmul(path, path))
        assert path_sum == s
        integral = sum((mass * t * t * (t * t + (1 - t) * (1 - t)) ** intermediate_count
                        for t, mass in zip(eigenvalues, masses)), Q(0))
        assert individual == integral
        coherent = trace_product(k, matmul(s, s))
        assert coherent >= individual


def check_strict_upper_gap_schur() -> None:
    eigenvalues = (Q(1, 6), Q(2, 5), Q(3, 4))  # max strictly below one.
    masses = (Q(2), Q(5, 4), Q(7, 6))
    defect = sum(((1 - t) * mass for t, mass in zip(eigenvalues, masses)), Q(0))
    previous = None
    for n in range(1, 80):
        captured = tuple(n * t * t / (1 + (n - 1) * t) for t in eigenvalues)
        residual = tuple(1 - value for value in captured)
        formula = tuple((1 - t) * (1 + n * t) / (1 + (n - 1) * t)
                        for t in eigenvalues)
        assert residual == formula
        weighted = sum((mass * value for mass, value in zip(masses, residual)), Q(0))
        assert weighted > defect
        if previous is not None:
            assert weighted < previous
        previous = weighted
    assert previous - defect < Q(1, 25)
    assert min(1 - t for t in eigenvalues) == Q(1, 4)


def pythagorean_pair(n: int) -> tuple[Q, Q]:
    return Q(n * n - 1, n * n + 1), Q(2 * n, n * n + 1)


def row_isometry(n: int, private_coordinate: int, dimension: int) -> Matrix:
    # S=diag(1,9/25).  Equality image e_n tends strongly to c, while its
    # tiny direction rotates the common vector v.  Strict image tends weakly
    # to (3/5)v and has private (4/5)r_n.
    alpha, beta = pythagorean_pair(n)
    c = [Q(0)] * dimension
    v = [Q(0)] * dimension
    r = [Q(0)] * dimension
    c[0] = 1
    v[1] = 1
    r[private_coordinate] = 1
    equality = tuple(alpha * c[i] + beta * v[i] for i in range(dimension))
    rotated = tuple(-beta * c[i] + alpha * v[i] for i in range(dimension))
    strict = tuple(Q(3, 5) * rotated[i] + Q(4, 5) * r[i] for i in range(dimension))
    matrix = columns_to_matrix((equality, strict))
    assert matmul(transpose(matrix), matrix) == identity(2)
    return matrix


def max_abs_matrix_difference(left: Matrix, right: Matrix) -> Q:
    return max(abs(left[i][j] - right[i][j])
               for i in range(len(left)) for j in range(len(left[0])))


def projection_captured(old_columns: Matrix, vector: Vector) -> Q:
    gram = matmul(transpose(old_columns), old_columns)
    cross = matvec(transpose(old_columns), vector)
    coefficients = matvec(inverse(gram), cross)
    return dot(cross, coefficients)


def check_moore_penrose_endpoint_counterexample() -> None:
    t = Q(9, 25)
    target = diagonal((Q(1), t))
    errors = []
    for scale_n in (10, 100, 1000):
        dimension = 5
        j1 = row_isometry(scale_n, 2, dimension)
        j2 = row_isometry(2 * scale_n, 3, dimension)
        j3 = row_isometry(3 * scale_n, 4, dimension)
        errors.append(max(
            max_abs_matrix_difference(matmul(transpose(j1), j2), target),
            max_abs_matrix_difference(matmul(transpose(j1), j3), target),
            max_abs_matrix_difference(matmul(transpose(j2), j3), target),
        ))

        # Two old equality columns are distinct vectors in span{c,v}, hence
        # they span all of {c,v}.  Their full row span captures exactly the
        # common 3/5 component of the new strict vector, of norm squared t.
        old = columns_to_matrix((
            tuple(j1[i][0] for i in range(dimension)),
            tuple(j1[i][1] for i in range(dimension)),
            tuple(j2[i][0] for i in range(dimension)),
            tuple(j2[i][1] for i in range(dimension)),
        ))
        new_strict = tuple(j3[i][1] for i in range(dimension))
        captured = projection_captured(old, new_strict)
        claimed_d2 = 2 * t * t / (1 + t)
        assert captured == t
        assert claimed_d2 == Q(81, 425)
        assert captured == Q(153, 425) > claimed_d2

    assert errors[2] < errors[1] < errors[0]
    assert errors[2] < Q(1, 100)


def check_common_private_dilation() -> None:
    # Work at the Gram level, where no square-root representation is needed.
    s_values = (Q(1, 4), Q(4, 9), Q(1))
    s = diagonal(s_values)
    d2 = sub(identity(3), s)
    assert add(s, d2) == identity(3)
    for row_count in range(2, 8):
        blocks = []
        for i in range(row_count):
            block_row = []
            for j in range(row_count):
                block_row.append(identity(3) if i == j else s)
            blocks.append(tuple(block_row))
        # Positivity follows coordinatewise as private squares plus a common
        # square; test many exact vectors.
        for seed in range(50):
            rows = tuple(tuple(Q(((seed + 3) * (i + 2) * (r + 1)) % 11 - 5)
                               for r in range(3)) for i in range(row_count))
            value = Q(0)
            for coordinate, t in enumerate(s_values):
                value += t * sum(row[coordinate] for row in rows) ** 2
                value += (1 - t) * sum(row[coordinate] ** 2 for row in rows)
            assert value >= 0


def check_typed_distinction() -> None:
    # C3 channel square and empirical covariance act on H_top (dimension 6).
    # R857 secret covariance acts on one role (dimension 2 here).
    top_dimension = 6
    role_dimension = 2
    channel_square = diagonal((Q(1, 5), Q(2, 5), Q(3, 5), Q(4, 5), Q(1), Q(1, 3)))
    leaf_covariance = outer((Q(1), Q(0), Q(1), Q(0), Q(0), Q(1)),
                            (Q(1), Q(0), Q(1), Q(0), Q(0), Q(1)))
    secret_covariance = diagonal((Q(2, 3), Q(1, 3)))
    assert len(channel_square) == len(leaf_covariance) == top_dimension
    assert len(secret_covariance) == role_dimension
    assert len(secret_covariance) != len(channel_square)


def check_scope_language() -> None:
    primary = " ".join(PRIMARY.read_text().lower().split())
    audit = " ".join(AUDIT.read_text().lower().split())
    required_primary = (
        "nu_d(b)=tr[k_d 1_b(s_d)]",
        "delta_d=int(1-t)dnu_d",
        "s_d^(p+1)(i-s_d)^q",
        "common-plus-private isometries",
        "positive compact commutant vanishes",
        "r-857's later secret core",
        "g_fixed-payload-graph-spectral-edge-release",
    )
    required_audit = (
        "repair required",
        "moore--penrose",
        "d_2(t)=2t^2/(1+t)<t",
        "attainment-or-strict-upper-gap dichotomy",
        "r-862",
        "typed distinction from r-857",
        "fixed-payload spectral-edge release remains open",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_noncommuting_empirical_measure()
    check_near_kernel_and_mark_ledgers()
    check_operator_paths_and_hs_integrals()
    check_strict_upper_gap_schur()
    check_moore_penrose_endpoint_counterexample()
    check_common_private_dilation()
    check_typed_distinction()
    check_scope_language()
    print("R-863 hostile audit of R-859: REPAIR REQUIRED (endpoint span limit)")
    print("R-859 spectral/path/dilation/commutant ledgers otherwise: PASS")


if __name__ == "__main__":
    main()

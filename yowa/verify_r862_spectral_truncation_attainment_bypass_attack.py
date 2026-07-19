#!/usr/bin/env python3
"""Deterministic checks for R-862.

The checker verifies the kernel-safe polynomial filter, all scalar spectral
bounds, the strict-scalar phase-escape firewall, the global/compressed
spectral distinction, finite-catalogue recovery of fixed moments, and the
finite noisy-parity model.  It imports R-817 only through its audited
manifest and explicitly does not import the defective simultaneous-span /
Moore--Penrose calculation from R-859 Section 5.

It does not prove visible-strict graph decoherence, C3 saturation,
attainment from the current graph premises, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r862_spectral_truncation_attainment_bypass_attack.md"

PINNED = {
    "graph_origin_norm_attainment_audited_r817.sha256":
        "f4c40e249578a63a7ff39670c46de3ebedb7c321f4c4aee28a07b4ebe9c1cbcf",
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


def zero(size: int) -> Matrix:
    return tuple(tuple(F(0) for _ in range(size)) for _ in range(size))


def add(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a + b for a, b in zip(row_left, row_right))
                 for row_left, row_right in zip(left, right))


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_left, row_right))
                 for row_left, row_right in zip(left, right))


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


def matrix_power(matrix: Matrix, exponent: int) -> Matrix:
    answer = identity(len(matrix))
    for _ in range(exponent):
        answer = matmul(answer, matrix)
    return answer


def trace(matrix: Matrix) -> F:
    return sum((matrix[i][i] for i in range(len(matrix))), F(0))


def trace_product(left: Matrix, right: Matrix) -> F:
    return trace(matmul(left, right))


def principal(matrix: Matrix, size: int) -> Matrix:
    return tuple(tuple(matrix[i][j] for j in range(size))
                 for i in range(size))


def p_value(n: int, value: F) -> F:
    return 1 - (1 - value) ** n


def check_kernel_safe_polynomial_filter() -> None:
    atoms = (
        (F(0), F(5)),
        (F(1, 100), F(4)),
        (F(1, 4), F(3)),
        (F(16, 25), F(2)),
        (F(9, 10), F(2)),
        (F(1), F(1)),
    )
    mass = sum((weight for _, weight in atoms), F(0))
    eta = F(1, 3)
    epsilon = F(1, 5)

    low_output = sum((weight * value for value, weight in atoms
                      if value < eta), F(0))
    assert low_output <= eta * mass
    assert sum((weight * value for value, weight in atoms
                if value == 0), F(0)) == 0

    for n in range(1, 18):
        coefficients = tuple(
            F((-1) ** (j + 1) * comb(n, j)) for j in range(1, n + 1)
        )
        assert sum((abs(value) for value in coefficients), F(0)) == 2 ** n - 1
        for value, _ in atoms:
            expanded = sum((coefficient * value ** j
                            for j, coefficient in enumerate(coefficients, 1)),
                           F(0))
            assert expanded == p_value(n, value)
        assert p_value(n, F(0)) == 0

        output_error = sum(
            (weight * value * (1 - value) ** (2 * n)
             for value, weight in atoms), F(0)
        )
        assert output_error <= mass / (2 * n + 1)

        filtered_defect = sum(
            (weight * (1 - value) * p_value(n, value) ** 2
             for value, weight in atoms), F(0)
        )
        low_defect = sum(
            (weight * (1 - value) * p_value(n, value) ** 2
             for value, weight in atoms if value < eta), F(0)
        )
        high_defect = sum(
            (weight * (1 - value) * p_value(n, value) ** 2
             for value, weight in atoms if value > 1 - epsilon), F(0)
        )
        middle_defect = sum(
            (weight * (1 - value) * p_value(n, value) ** 2
             for value, weight in atoms
             if eta <= value <= 1 - epsilon), F(0)
        )
        assert low_defect <= n * n * eta * eta * mass
        assert high_defect <= epsilon * mass
        assert filtered_defect == low_defect + middle_defect + high_defect

    # The three Cauchy--Schwarz steps behind the marked response estimate.
    weights = (F(1, 4),) * 4
    error_norms = (F(1, 10), F(1, 5), F(0), F(3, 10))
    kept_norms = (F(1), F(1, 2), F(1, 4), F(3, 4))
    error_energy = sum((w * value * value
                        for w, value in zip(weights, error_norms)), F(0))
    kept_energy = sum((w * value * value
                       for w, value in zip(weights, kept_norms)), F(0))
    linear_sum = sum((w * value
                      for w, value in zip(weights, error_norms)), F(0))
    cross_sum = sum((w * a * b for w, a, b
                     in zip(weights, error_norms, kept_norms)), F(0))
    assert linear_sum * linear_sum <= error_energy
    assert cross_sum * cross_sum <= error_energy * kept_energy


def check_high_power_saturation() -> None:
    atoms = (
        (F(0), F(5)),
        (F(1, 100), F(4)),
        (F(1, 4), F(3)),
        (F(16, 25), F(2)),
        (F(9, 10), F(2)),
        (F(1), F(1)),
    )
    mass = sum((weight for _, weight in atoms), F(0))
    previous = None
    for k in range(1, 45):
        defect = sum((weight * (1 - value) * value ** (2 * k)
                      for value, weight in atoms), F(0))
        assert defect <= mass / (2 * k + 1)
        if previous is not None:
            assert defect <= previous
        previous = defect


def check_scalar_strict_phase_escape() -> None:
    rho = F(2, 3)
    rho_square = rho * rho
    limit_defect = 1 - rho_square

    previous_phase = F(0)
    for n in range(1, 30):
        coefficient = p_value(n, rho_square)
        phase = 2 * rho * coefficient
        defect = limit_defect * coefficient * coefficient
        assert phase > previous_phase
        assert 0 < defect < limit_defect
        previous_phase = phase
    assert 2 * rho - previous_phase < F(1, 10**6)
    assert limit_defect - defect < F(1, 10**6)

    previous_phase = None
    previous_defect = None
    for k in range(0, 20):
        phase = 2 * rho ** (2 * k + 1)
        defect = limit_defect * rho ** (4 * k)
        if previous_phase is not None:
            assert phase < previous_phase
            assert defect < previous_defect
        previous_phase = phase
        previous_defect = defect
    assert phase < F(1, 10**6)
    assert defect < F(1, 10**6)


def check_noisy_parity_model() -> None:
    role_count = 3
    rho = F(1, 2)
    states: dict[tuple[int, tuple[int, ...]], F] = {}
    for x in (-1, 1):
        for roles in product((-1, 1), repeat=role_count):
            parity = product_int(roles)
            states[(x, roles)] = F(1 + rho * x * parity, 2 ** (role_count + 1))

    assert sum(states.values(), F(0)) == 1
    for roles in product((-1, 1), repeat=role_count):
        assert sum((states[(x, roles)] for x in (-1, 1)), F(0)) == F(1, 8)
    for x in (-1, 1):
        assert sum((probability for (source, _), probability in states.items()
                    if source == x), F(0)) == F(1, 2)

    indices = tuple(range(role_count))
    for size in range(role_count):
        for subset in combinations(indices, size):
            for x in (-1, 1):
                for values in product((-1, 1), repeat=size):
                    marginal = sum(
                        (probability for (source, roles), probability
                         in states.items()
                         if source == x
                         and tuple(roles[index] for index in subset) == values),
                        F(0),
                    )
                    assert marginal == F(1, 2 ** (size + 1))

    for x in (-1, 1):
        numerator = sum(
            (probability * product_int(roles)
             for (source, roles), probability in states.items()
             if source == x), F(0)
        )
        assert numerator / F(1, 2) == rho * x
    for roles in product((-1, 1), repeat=role_count):
        numerator = sum((states[(x, roles)] * x for x in (-1, 1)), F(0))
        assert numerator / F(1, 8) == rho * product_int(roles)


def product_int(values: tuple[int, ...]) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_global_vs_unexpanded_compression() -> None:
    response_square = ((F(0), F(0)), (F(0), F(1)))
    projection = ((F(1, 2), F(1, 2)), (F(1, 2), F(1, 2)))
    compressed = matmul(matmul(projection, response_square), projection)

    global_first = trace_product(projection, response_square)
    compressed_first = trace_product(projection, compressed)
    global_second = trace_product(projection,
                                  matrix_power(response_square, 2))
    compressed_second = trace_product(projection,
                                      matrix_power(compressed, 2))
    assert global_first == compressed_first == F(1, 2)
    assert global_second == F(1, 2)
    assert compressed_second == F(1, 4)
    assert global_second != compressed_second


def check_finite_catalogue_exhaustion_and_paths() -> None:
    size = 7
    response_square = tuple(
        tuple(F(1, 2) if i == j else
              F(1, 4) if abs(i - j) == 1 else F(0)
              for j in range(size))
        for i in range(size)
    )

    # A power j starting at the first basis vector cannot leave the first
    # j+1 coordinates.  Hence a finite compression already recovers that
    # fixed global moment exactly once the catalogue is large enough.
    for exponent in range(0, 6):
        global_moment = matrix_power(response_square, exponent)[0][0]
        catalogue_size = exponent + 1
        compressed = principal(response_square, catalogue_size)
        compressed_moment = matrix_power(compressed, exponent)[0][0]
        assert compressed_moment == global_moment

    n = 2
    global_complement = sub(identity(size), response_square)
    global_filter = sub(identity(size), matrix_power(global_complement, n))
    global_q = matmul(global_complement, matmul(global_filter, global_filter))
    degree_sufficient_size = 2 * n + 2
    compressed = principal(response_square, degree_sufficient_size)
    compressed_complement = sub(identity(degree_sufficient_size), compressed)
    compressed_filter = sub(identity(degree_sufficient_size),
                            matrix_power(compressed_complement, n))
    compressed_q = matmul(compressed_complement,
                          matmul(compressed_filter, compressed_filter))
    assert compressed_q[0][0] == global_q[0][0]
    one_dimensional = principal(response_square, 1)
    one_complement = sub(identity(1), one_dimensional)
    one_filter = sub(identity(1), matrix_power(one_complement, n))
    one_q = matmul(one_complement, matmul(one_filter, one_filter))
    assert one_q[0][0] != global_q[0][0]

    # The independent P/(I-P) word expansion used in the legal path
    # calculus sums back to S for every fixed finite compression.
    path_operator = principal(response_square, 4)
    complement = sub(identity(4), path_operator)
    for edge_count in range(2, 8):
        path_sum = zero(4)
        for word in product((0, 1), repeat=edge_count - 1):
            p_count = sum(word)
            q_count = len(word) - p_count
            term = matmul(matrix_power(path_operator, p_count + 1),
                          matrix_power(complement, q_count))
            path_sum = add(path_sum, term)
        assert path_sum == path_operator


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "No response-minimality, kernel projection or fixed-payload interpolation",
        "p_N(0)=0",
        "tilde(nu)_d(B)=Tr[K_d 1_B(S)]",
        "not the finite-compression measure",
        "S_(d,R)^j h ->S^jh",
        "does not use the Moore--Penrose/simultaneous-span formulas",
        "G_visible-strict-graph-decoherence-release",
        "C2 kernel removal / fixed-payload interpolation on marked route; BYPASSED",
        "visible-strict graph decoherence/cancellation release;          OPEN",
        "universal multiple mixing theorem;                             OPEN.",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "R-862 proves C3",
        "R-862 proves the universal multiple-mixing theorem",
        "P_0=1_(0,1](S)",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_kernel_safe_polynomial_filter()
    check_high_power_saturation()
    check_scalar_strict_phase_escape()
    check_noisy_parity_model()
    check_global_vs_unexpanded_compression()
    check_finite_catalogue_exhaustion_and_paths()
    check_scope()
    print("R-862 spectral truncation / attainment bypass checks: PASS")


if __name__ == "__main__":
    main()

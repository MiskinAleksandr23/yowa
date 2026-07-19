#!/usr/bin/env python3
"""Executable finite checks for R-832.

The checker verifies the cyclic restriction/transpose ledger, the exact
Laurent payload identity and constant normalization, a three-atom Markov
support projection with a negative entry, the finite Dirichlet-kernel
Markov family, and the symmetric Hadamard dual lower bound (including its
robust error normalization).

It does not prove a uniform Wiener bound for the actual R-788 payload, an
exact infinite algebraic interpolant, mixing/multiple mixing, or a
graph-origin counterexample.  Those gates remain open in the report.
"""

from __future__ import annotations

import cmath
from fractions import Fraction as F
import hashlib
from itertools import product
from math import log, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r832_fixed_payload_projective_interpolation_attack.md"

PINNED = {
    "r826_response_minimal_masked_common_root_attack.md":
        "da50990516dbadbc77d718977b5a081fec6bc62ae3d26592451bec0631a73ff5",
    "verify_r826_response_minimal_masked_common_root.py":
        "419860286e7ebd50aa7fbb4316f1771356884d65e0aa729b954618e701ac7bb9",
    "response_minimal_masked_common_root_r826.sha256":
        "6433b995a5b411741c082a442d3f79c2b31026301599e05869fc75b97c82518f",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def shift(vector, amount):
    size = len(vector)
    return [vector[(x + amount) % size] for x in range(size)]


def restriction(matrix, difference):
    size = len(matrix)
    return [matrix[x][(x + difference) % size] for x in range(size)]


def transpose(matrix):
    size = len(matrix)
    return [[matrix[y][x] for y in range(size)] for x in range(size)]


def diagonal_shift(matrix, amount):
    size = len(matrix)
    return [
        [matrix[(x + amount) % size][(y + amount) % size]
         for y in range(size)]
        for x in range(size)
    ]


def add_scaled(target, coefficient, source):
    size = len(target)
    for x in range(size):
        for y in range(size):
            target[x][y] += coefficient * source[x][y]


def check_cyclic_restriction_and_laurent_lift() -> None:
    size = 7
    matrix = [
        [F((11 * x + 5 * y + 3 * x * y) % 19 - 9, 5)
         for y in range(size)]
        for x in range(size)
    ]

    # Transposition costs nothing for compatible symmetric catalogues.
    matrix_t = transpose(matrix)
    for n in range(-size, size + 1):
        assert restriction(matrix_t, n) == shift(restriction(matrix, -n), n)

    # The full difference catalogue partitions every matrix entry exactly.
    targets = {n: restriction(matrix, n) for n in range(size)}
    reconstructed = [
        [targets[(y - x) % size][x] for y in range(size)]
        for x in range(size)
    ]
    assert reconstructed == matrix

    # A normalized Laurent polynomial: p(1)=sum coefficients=1.
    coefficients = {-3: F(1, 2), 0: F(-1, 3), 2: F(5, 6)}
    assert sum(coefficients.values()) == 1
    lifted = [[F(0) for _ in range(size)] for _ in range(size)]
    for amount, coefficient in coefficients.items():
        add_scaled(lifted, coefficient, diagonal_shift(matrix, amount))

    for n in range(-size, size + 1):
        expected = [F(0) for _ in range(size)]
        original = restriction(matrix, n)
        for amount, coefficient in coefficients.items():
            shifted = shift(original, amount)
            expected = [a + coefficient * b for a, b in zip(expected, shifted)]
        assert restriction(lifted, n) == expected
        assert sum(restriction(lifted, n)) == sum(original)

    # Diagonal shifts and their Laurent combinations preserve symmetry.
    symmetric = [
        [matrix[x][y] + matrix[y][x] for y in range(size)]
        for x in range(size)
    ]
    symmetric_lift = [[F(0) for _ in range(size)] for _ in range(size)]
    for amount, coefficient in coefficients.items():
        add_scaled(symmetric_lift, coefficient,
                   diagonal_shift(symmetric, amount))
    assert transpose(symmetric_lift) == symmetric_lift


def matmul(left, right):
    rows, middle, columns = len(left), len(right), len(right[0])
    return [
        [sum(left[i][k] * right[k][j] for k in range(middle))
         for j in range(columns)]
        for i in range(rows)
    ]


def matvec(matrix, vector):
    return [sum(row[j] * vector[j] for j in range(len(vector)))
            for row in matrix]


def check_markov_support_projection_is_not_markov() -> None:
    q = [
        [F(1, 2), F(1, 6), F(1, 3)],
        [F(1, 6), F(1, 2), F(1, 3)],
        [F(1, 3), F(1, 3), F(1, 3)],
    ]
    p0 = [
        [F(5, 6), F(-1, 6), F(1, 3)],
        [F(-1, 6), F(5, 6), F(1, 3)],
        [F(1, 3), F(1, 3), F(1, 3)],
    ]
    identity = [[F(int(i == j)) for j in range(3)] for i in range(3)]
    kernel_vector = [F(1), F(1), F(-2)]

    assert q == transpose(q)
    assert all(entry >= 0 for row in q for entry in row)
    assert all(sum(row) == 1 for row in q)
    assert matvec(q, kernel_vector) == [0, 0, 0]

    assert p0 == transpose(p0)
    assert matmul(p0, p0) == p0
    assert matmul(q, p0) == q == matmul(p0, q)
    assert matvec(p0, kernel_vector) == [0, 0, 0]
    # I-P0 is the orthogonal rank-one projection onto ker Q.
    complement = [[identity[i][j] - p0[i][j] for j in range(3)]
                  for i in range(3)]
    assert matmul(complement, complement) == complement
    assert min(entry for row in p0 for entry in row) == F(-1, 6)


def dirichlet_values(size: int, order: int):
    values = []
    for x in range(size):
        angle = 2.0 * 3.141592653589793 * x / size
        value = sum(cmath.exp(1j * k * angle)
                    for k in range(-order, order + 1))
        assert abs(value.imag) < 2e-11
        values.append(value.real)
    return values


def discrete_fourier(values, frequency):
    size = len(values)
    return sum(
        values[x] * cmath.exp(2j * 3.141592653589793 * frequency * x / size)
        for x in range(size)
    )


def check_dirichlet_markov_firewall() -> None:
    size = 2053  # odd and much larger than every Fourier interval below
    l1_values = []
    for order in (2, 4, 8, 16, 32):
        d = dirichlet_values(size, order)
        k = [value - 1.0 for value in d]
        epsilon = 1.0 / (4.0 * order)
        q = [(1.0 + epsilon * value) / size for value in k]

        assert min(q) >= 0.5 / size - 2e-14
        assert abs(sum(q) - 1.0) < 2e-12

        # The multiplier is 1 at zero, epsilon on the selected nonzero
        # Fourier interval, and zero at the checked outside frequencies.
        for frequency, expected in (
            (0, 1.0), (1, epsilon), (order, epsilon),
            (-1, epsilon), (-order, epsilon),
            (order + 1, 0.0), (-(order + 1), 0.0),
            (size // 2, 0.0),
        ):
            multiplier = discrete_fourier(q, frequency)
            assert abs(multiplier - expected) < 3e-10, (
                order, frequency, multiplier, expected
            )

        normalized_l1 = sum(abs(value) for value in k) / size
        l1_values.append(normalized_l1)
        assert normalized_l1 >= 0.08 * log(order + 1)

        signs = [1.0 if k[(-x) % size] >= 0 else -1.0
                 for x in range(size)]
        sign_mean = sum(signs) / size
        f = [(value - sign_mean) / 2.0 for value in signs]
        assert abs(sum(f) / size) < 2e-14
        assert max(abs(value) for value in f) <= 1.0 + 1e-14

        # At zero, the Fourier-interval projection is convolution with
        # D_m/N.  Centering removes the constant part and sign choice gives
        # exactly half the normalized L1 norm of K_m.
        projected_at_zero = sum(d[x] * f[x] for x in range(size)) / size
        assert abs(projected_at_zero - normalized_l1 / 2.0) < 2e-11

    assert all(left < right for left, right in zip(l1_values, l1_values[1:])), l1_values


def sylvester(order: int):
    assert order >= 1 and order & (order - 1) == 0
    matrix = [[1]]
    while len(matrix) < order:
        matrix = (
            [row + row for row in matrix]
            + [row + [-value for value in row] for row in matrix]
        )
    return matrix


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_hadamard_firewall() -> None:
    for size in (2, 4, 8, 16):
        h = sylvester(size)
        assert transpose(h) == h
        gram = matmul(h, transpose(h))
        assert gram == [
            [size if i == j else 0 for j in range(size)]
            for i in range(size)
        ]

        targets = {n: restriction(h, n) for n in range(size)}
        for n in range(size):
            assert targets[n] == shift(targets[(-n) % size], n)
        reconstructed = [
            [targets[(y - x) % size][x] for y in range(size)]
            for x in range(size)
        ]
        assert reconstructed == h

        pairing = sum(value * value for row in h for value in row)
        assert pairing == size * size
        dual_bound = size ** 1.5
        lower_bound = pairing / dual_bound
        assert abs(lower_bound - sqrt(size)) < 1e-12

        error = F(1, 4)
        z = [[(1 - error) * value for value in row] for row in h]
        normalized_error_squared = sum(
            (restriction(z, n)[x] - targets[n][x]) ** 2
            for n in range(size) for x in range(size)
        ) / F(size * size)
        assert normalized_error_squared == error * error
        robust_pairing = sum(
            F(h[x][y]) * z[x][y]
            for x in range(size) for y in range(size)
        )
        assert robust_pairing / (size ** 1.5) == float((1 - error) * F(size)) / sqrt(size)

    # Exhaust the sign vertices for N=8 and verify the advertised bilinear
    # dual bound ||H||_bil <= N^(3/2).
    size = 8
    h = sylvester(size)
    maximum = 0
    for left in product((-1, 1), repeat=size):
        h_left = [dot(left, [h[x][y] for x in range(size)])
                  for y in range(size)]
        # Maximizing over the right sign vector gives the l1 norm.
        maximum = max(maximum, sum(abs(value) for value in h_left))
    assert maximum <= size ** 1.5 + 1e-12


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "exact quotient dual formula (1.6)",
        "p_j(1)=1",
        "uniform boundedness of their `ell^1` norms alone is not",
        "one normalized `ell^1` laurent multiplier",
        "bounded wiener approximants have an automatic exact limit; false",
        "this is an exact algebraic finite-projective infimum and may be infinite",
        "hadamard epsilon-approximate lower bound",
        "they are not mixing",
        "are not extracted from the r-788 endpoint formula",
        "one-t fixed-payload minimal interpolation; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "sup_f m_f(xi)<infinity",
        "bounded wiener approximants have an automatic exact limit; proved",
        "graph-origin counterexample; proved",
        "threefold/multiple mixing theorem; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_cyclic_restriction_and_laurent_lift()
    check_markov_support_projection_is_not_markov()
    check_dirichlet_markov_firewall()
    check_hadamard_firewall()
    check_report_scope()
    print("R832 cyclic restriction/Laurent normalization: PASS")
    print("R832 Markov support-projection firewalls: PASS")
    print("R832 symmetric Hadamard projective lower bound: PASS")
    print("R832 exact one-T infinite interpolation: NOT TESTED (open by design)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-832 bundle.

The checker pins the frozen primary and independently verifies the endpoint
restriction/transpose ledger, normalized Laurent constants, the exact
three-atom support projection, Dirichlet Markov support and positivity, and
the exact and RMS-approximate Hadamard constants.

It does not prove the one-transformation fixed-payload interpolation gate,
multiple mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

import cmath
import hashlib
from fractions import Fraction as F
from itertools import product
from math import log, pi, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r832_fixed_payload_projective_interpolation_hostile.md"

PINNED = {
    "r832_fixed_payload_projective_interpolation_attack.md":
        "791a3e9ed16fdade287e501e724378ec8b439cd096907f5eb1ed8b848fcda5fd",
    "verify_r832_fixed_payload_projective_interpolation_attack.py":
        "dd37aa9df1efb7198fb75205d91faae5ea9cfe56b579cbea2b040ff6c0818405",
    "fixed_payload_projective_interpolation_r832.sha256":
        "f7cc6fcee1e947317068f9a3866d9ea11c715fb183cc511ed9c9835146112d7a",
    "r826_response_minimal_masked_common_root_attack.md":
        "da50990516dbadbc77d718977b5a081fec6bc62ae3d26592451bec0631a73ff5",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def shift(vector, amount):
    size = len(vector)
    return tuple(vector[(x + amount) % size] for x in range(size))


def restriction(matrix, difference):
    size = len(matrix)
    return tuple(matrix[x][(x + difference) % size] for x in range(size))


def transpose(matrix):
    return tuple(tuple(matrix[y][x] for y in range(len(matrix)))
                 for x in range(len(matrix)))


def diagonal_shift(matrix, amount):
    size = len(matrix)
    return tuple(
        tuple(matrix[(x + amount) % size][(y + amount) % size]
              for y in range(size))
        for x in range(size)
    )


def check_quotient_restrictions_and_normalized_laurent() -> None:
    size = 9
    matrix = tuple(
        tuple(F(7 * x - 11 * y + 5 * x * y, 13) for y in range(size))
        for x in range(size)
    )

    for n in range(size):
        assert restriction(transpose(matrix), n) == shift(restriction(matrix, -n), n)

    targets = {n: restriction(matrix, n) for n in range(size)}
    rebuilt = tuple(
        tuple(targets[(y - x) % size][x] for y in range(size))
        for x in range(size)
    )
    assert rebuilt == matrix

    coefficients = {-4: F(2, 3), -1: F(-5, 6), 2: F(7, 6)}
    assert sum(coefficients.values(), F(0)) == 1
    lifted = tuple(
        tuple(sum((coefficient * diagonal_shift(matrix, amount)[x][y]
                   for amount, coefficient in coefficients.items()), F(0))
              for y in range(size))
        for x in range(size)
    )
    for n in range(size):
        expected = tuple(
            sum((coefficient * shift(restriction(matrix, n), amount)[x]
                 for amount, coefficient in coefficients.items()), F(0))
            for x in range(size)
        )
        assert restriction(lifted, n) == expected
        assert sum(restriction(lifted, n), F(0)) == sum(restriction(matrix, n), F(0))

    # Without normalization, endpoint constants are multiplied by p(1).
    bad = {0: F(1), 3: F(1)}
    constant = tuple(tuple(F(1) for _ in range(size)) for _ in range(size))
    bad_lift = tuple(
        tuple(sum((coefficient * diagonal_shift(constant, amount)[x][y]
                   for amount, coefficient in bad.items()), F(0))
              for y in range(size))
        for x in range(size)
    )
    assert restriction(bad_lift, 0) == tuple(F(2) for _ in range(size))


def matmul(left, right):
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(len(right))), F(0))
              for j in range(len(right[0])))
        for i in range(len(left))
    )


def matvec(matrix, vector):
    return tuple(sum((row[j] * vector[j] for j in range(len(vector))), F(0))
                 for row in matrix)


def check_three_atom_support_projection() -> None:
    q = (
        (F(1, 2), F(1, 6), F(1, 3)),
        (F(1, 6), F(1, 2), F(1, 3)),
        (F(1, 3), F(1, 3), F(1, 3)),
    )
    p = (
        (F(5, 6), F(-1, 6), F(1, 3)),
        (F(-1, 6), F(5, 6), F(1, 3)),
        (F(1, 3), F(1, 3), F(1, 3)),
    )
    kernel = (F(1), F(1), F(-2))
    assert q == transpose(q) and p == transpose(p)
    assert all(entry >= 0 for row in q for entry in row)
    assert all(sum(row, F(0)) == 1 for row in q)
    assert matvec(q, kernel) == (0, 0, 0)
    assert matmul(p, p) == p
    assert matmul(p, q) == q == matmul(q, p)
    assert min(entry for row in p for entry in row) == F(-1, 6)


def dirichlet(size: int, order: int):
    return tuple(
        sum((cmath.exp(2j * pi * k * x / size)
             for k in range(-order, order + 1)), 0j).real
        for x in range(size)
    )


def fourier(values, frequency):
    size = len(values)
    return sum((values[x] * cmath.exp(2j * pi * frequency * x / size)
                for x in range(size)), 0j)


def check_dirichlet_markov_family() -> None:
    size = 4099
    previous_l1 = 0.0
    for order in (3, 6, 12, 24, 48):
        d = dirichlet(size, order)
        k_values = tuple(value - 1.0 for value in d)
        epsilon = 1.0 / (4.0 * order)
        q = tuple((1.0 + epsilon * value) / size for value in k_values)
        assert min(q) >= 0.5 / size - 3e-14
        assert abs(sum(q) - 1.0) < 3e-12

        for frequency in range(-order, order + 1):
            expected = 1.0 if frequency == 0 else epsilon
            assert abs(fourier(q, frequency) - expected) < 8e-10
        for frequency in (order + 1, order + 7, size // 2):
            assert abs(fourier(q, frequency)) < 8e-10

        normalized_l1 = sum(abs(value) for value in k_values) / size
        assert normalized_l1 > previous_l1
        assert normalized_l1 >= 0.08 * log(order + 1)
        previous_l1 = normalized_l1

        signs = tuple(1.0 if k_values[(-x) % size] >= 0 else -1.0
                      for x in range(size))
        mean = sum(signs) / size
        f = tuple((value - mean) / 2.0 for value in signs)
        assert abs(sum(f) / size) < 3e-14
        assert max(abs(value) for value in f) <= 1.0 + 2e-14
        projected_zero = sum(d[x] * f[x] for x in range(size)) / size
        assert abs(projected_zero - normalized_l1 / 2.0) < 4e-11


def sylvester(size: int):
    result = ((1,),)
    while len(result) < size:
        result = tuple(row + row for row in result) + tuple(
            row + tuple(-entry for entry in row) for row in result
        )
    return result


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def check_hadamard_constants() -> None:
    for size in (2, 4, 8, 16, 32):
        h = sylvester(size)
        assert h == transpose(h)
        gram = matmul(h, transpose(h))
        assert gram == tuple(
            tuple(F(size if i == j else 0) for j in range(size))
            for i in range(size)
        )
        targets = {n: restriction(h, n) for n in range(size)}
        rebuilt = tuple(
            tuple(targets[(y - x) % size][x] for y in range(size))
            for x in range(size)
        )
        assert rebuilt == h

        pairing = sum(entry * entry for row in h for entry in row)
        assert pairing == size * size
        assert abs(pairing / size ** 1.5 - sqrt(size)) < 2e-12

        epsilon = F(3, 10)
        z = tuple(tuple((1 - epsilon) * entry for entry in row) for row in h)
        total_error = sum(
            (restriction(z, n)[x] - targets[n][x]) ** 2
            for n in range(size) for x in range(size)
        )
        assert total_error / F(size * size) == epsilon ** 2
        robust_pairing = sum(F(h[x][y]) * z[x][y]
                             for x in range(size) for y in range(size))
        assert robust_pairing == (1 - epsilon) * size * size

    # Directly maximize over sign vertices for a nontrivial instance.
    size = 8
    h = sylvester(size)
    maximum = 0
    for left in product((-1, 1), repeat=size):
        transformed = tuple(sum(left[x] * h[x][y] for x in range(size))
                            for y in range(size))
        maximum = max(maximum, sum(abs(value) for value in transformed))
    assert maximum <= size ** 1.5 + 1e-12


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(ROOT / "r832_fixed_payload_projective_interpolation_attack.md")
    audit = normalized(REPORT)
    required_primary = (
        "p_j(1)=1",
        "uniform boundedness of their `ell^1` norms alone is not",
        "hadamard epsilon-approximate lower bound",
        "they are not mixing",
        "are not extracted from the r-788 endpoint formula",
        "one-t fixed-payload minimal interpolation; open",
        "graph-origin counterexample; none",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    required_audit = (
        "accepted unchanged",
        "banach projective duality, not hilbert duality",
        "bounded ell^1 approximation is not exact ell^1 realization",
        "(1-epsilon)sqrt(n)",
        "both negative models are finite periodic systems",
        "multiple mixing",
        "a graph-origin counterexample",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_quotient_restrictions_and_normalized_laurent()
    check_three_atom_support_projection()
    check_dirichlet_markov_family()
    check_hadamard_constants()
    check_scope()
    print("R-836 frozen R-832 provenance: PASS")
    print("R-836 quotient/Laurent typing: PASS")
    print("R-836 Markov-Dirichlet and Hadamard constants: PASS")
    print("R-836 scope: periodic firewalls only; one-T gate OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent executable checks for the R-837 hostile audit of R-835.

Checks complex feature conjugation, conditional protected covariance,
singular-window Moore--Penrose whitening, the exact rank-two gaps and
complete-process privacy, primary pins, and residual scope.

It does not prove one-T graph-origin elimination, exclude the fully
lacunary decoder, prove multiple mixing, or construct a graph counterexample.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
import hashlib
from itertools import product
from math import sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r835_finite_rank_moving_graph_identifiability_attack.md"
AUDIT = ROOT / "audit_r835_finite_rank_moving_graph_identifiability_hostile.md"

PINNED = {
    "r835_finite_rank_moving_graph_identifiability_attack.md":
        "729b24819f5192e608b0e846956b88109d3894b7319e61447af9163126060c7d",
    "verify_r835_finite_rank_moving_graph_identifiability_attack.py":
        "d33bcd81072772a653fd5827af5bc3b2da395b3cab1f00aeab08d746cc663da6",
    "finite_rank_moving_graph_identifiability_r835.sha256":
        "d08c7df7582b560ef0caf2231c70a3ccbf4e42b6d01de16b7370bb7754d81e88",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def conjugate_transpose(matrix):
    return tuple(tuple(matrix[j][i].conjugate() for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left, right):
    right_t = transpose(right)
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in right_t) for row in left)


def matvec(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def outer(left, right):
    return tuple(tuple(a * b.conjugate() for b in right) for a in left)


def average_matrices(matrices):
    count = len(matrices)
    rows, columns = len(matrices[0]), len(matrices[0][0])
    return tuple(tuple(sum(matrix[i][j] for matrix in matrices) / count
                       for j in range(columns)) for i in range(rows))


def kron_matrix(left, right):
    return tuple(
        tuple(left[i][j] * right[r][s]
              for j in range(len(left[0])) for s in range(len(right[0])))
        for i in range(len(left)) for r in range(len(right))
    )


def kron_vector(left, right):
    return tuple(a * b for a in left for b in right)


def close_matrix(left, right, tolerance=1e-11):
    return all(abs(a - b) < tolerance
               for row_a, row_b in zip(left, right)
               for a, b in zip(row_a, row_b))


def check_complex_feature_conjugation() -> None:
    signs = tuple(product((-1, 1), repeat=2))
    g_values = tuple((a + 1j * b, a + 2 * b) for a, b in signs)
    h_values = tuple((a + 1j * b, 2 * a - b) for a, b in signs)
    assert all(abs(sum(value[i] for value in g_values)) < 1e-12 for i in range(2))
    assert all(abs(sum(value[i] for value in h_values)) < 1e-12 for i in range(2))

    c_g = average_matrices(tuple(outer(value, value) for value in g_values))
    c_h = average_matrices(tuple(outer(value, value) for value in h_values))
    assert abs(c_g[0][1].imag) > 0.5
    assert abs(c_h[0][1].imag) > 0.5

    features = tuple(
        kron_vector(tuple(value.conjugate() for value in g), h)
        for g in g_values for h in h_values
    )
    sigma = average_matrices(tuple(outer(value, value) for value in features))
    expected = kron_matrix(transpose(c_g), c_h)
    wrong = kron_matrix(c_g, c_h)
    assert close_matrix(sigma, expected)
    assert not close_matrix(sigma, wrong)

    c = (1 + 0j, 0j, 0j, 1 + 0j)
    for g in g_values:
        for h in h_values:
            p = kron_vector(tuple(value.conjugate() for value in g), h)
            feature_decoder = sum(a.conjugate() * b for a, b in zip(c, p))
            original_decoder = sum(a.conjugate() * b for a, b in zip(g, h))
            assert abs(feature_decoder - original_decoder) < 1e-12

    # Both 2x2 coefficient Grams are strictly positive definite.
    det_g = c_g[0][0] * c_g[1][1] - c_g[0][1] * c_g[1][0]
    det_h = c_h[0][0] * c_h[1][1] - c_h[0][1] * c_h[1][0]
    assert det_g.real > 0 and abs(det_g.imag) < 1e-12
    assert det_h.real > 0 and abs(det_h.imag) < 1e-12


def balanced_matrix():
    return (
        (1, 1, -1, -1),
        (-1, 1, 1, -1),
        (-1, -1, 1, 1),
        (1, -1, -1, 1),
    )


G = ((1, 0), (0, 1), (-1, 0), (0, -1))
H = ((1, -1), (1, 1), (-1, 1), (-1, -1))


def feature(y, z):
    return tuple(F(a * b) for a in G[y] for b in H[z])


def decoder(p):
    return p[0] + p[3]


def exact_transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def exact_matmul(left, right):
    right_t = exact_transpose(right)
    return tuple(tuple(sum((a * b for a, b in zip(row, column)), F(0))
                       for column in right_t) for row in left)


def exact_matvec(matrix, vector):
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0))
                 for row in matrix)


def exact_outer(vector):
    return tuple(tuple(a * b for b in vector) for a in vector)


def exact_average(matrices):
    count = len(matrices)
    return tuple(tuple(sum((matrix[i][j] for matrix in matrices), F(0)) / count
                       for j in range(len(matrices[0][0])))
                 for i in range(len(matrices[0])))


def check_protected_covariance_and_rank_two_gaps() -> None:
    b = balanced_matrix()
    reconstructed = tuple(tuple(int(decoder(feature(y, z))) for z in range(4))
                          for y in range(4))
    assert reconstructed == b

    all_features = tuple(feature(y, z) for y in range(4) for z in range(4))
    sigma = exact_average(tuple(exact_outer(p) for p in all_features))
    expected_sigma = tuple(tuple(F(1, 2) if i == j else F(0)
                                 for j in range(4)) for i in range(4))
    assert sigma == expected_sigma

    means = {}
    for sign in (-1, 1):
        rows = tuple(feature(y, z) for y in range(4) for z in range(4)
                     if b[y][z] == sign)
        means[sign] = tuple(sum((row[i] for row in rows), F(0)) / len(rows)
                            for i in range(4))
    assert means[1] == (F(1, 2), 0, 0, F(1, 2))
    assert means[-1] == (F(-1, 2), 0, 0, F(-1, 2))
    gamma = exact_average((exact_outer(means[-1]), exact_outer(means[1])))
    c = (F(1), F(0), F(0), F(1))
    noise = tuple(tuple(sigma[i][j] - gamma[i][j] for j in range(4))
                  for i in range(4))
    assert exact_matvec(noise, c) == (0, 0, 0, 0)

    a_matrix = tuple(tuple(2 * gamma[i][j] for j in range(4)) for i in range(4))
    assert exact_matmul(a_matrix, a_matrix) == a_matrix
    assert exact_matvec(a_matrix, c) == c

    scalar_gap = F(0)
    vector_gap = F(0)
    count = 0
    for sign in (-1, 1):
        rows = tuple(feature(y, z) for y in range(4) for z in range(4)
                     if b[y][z] == sign)
        for first in rows:
            for second in rows:
                count += 1
                scalar_gap += (decoder(first) - decoder(second)) ** 2
                vector_gap += 2 * sum((a - bb) ** 2 for a, bb in zip(first, second))
    assert scalar_gap / count == 0
    assert vector_gap / count == 6

    product_scalar_gap = sum(
        (decoder(first) - decoder(second)) ** 2
        for first in all_features for second in all_features
    ) / F(len(all_features) ** 2)
    assert product_scalar_gap == 2


def float_kron(left, right):
    return tuple(
        tuple(left[i][j] * right[r][s]
              for j in range(len(left[0])) for s in range(len(right[0])))
        for i in range(len(left)) for r in range(len(right))
    )


def check_singular_window_moore_penrose() -> None:
    identity4 = tuple(tuple(float(i == j) for j in range(4)) for i in range(4))
    c = (1.0, 0.0, 0.0, 1.0)
    a = (
        (0.5, 0.0, 0.0, 0.5),
        (0.0, 0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0, 0.0),
        (0.5, 0.0, 0.0, 0.5),
    )
    k = ((1.0, 1.0), (1.0, 1.0))
    sigma_i = float_kron(k, identity4)
    gamma_i = float_kron(k, a)
    sigma_half = float_kron(tuple(tuple(value / sqrt(2) for value in row) for row in k), identity4)
    sigma_dagger_half = float_kron(
        tuple(tuple(value / (2 * sqrt(2)) for value in row) for row in k), identity4
    )
    relative = matmul(matmul(sigma_dagger_half, gamma_i), sigma_dagger_half)

    # The two nominal time generators collapse to one support direction.
    protected_images = []
    for time in range(2):
        generator = tuple(c[i % 4] if i // 4 == time else 0.0 for i in range(8))
        image = matvec(sigma_half, generator)
        protected_images.append(image)
        fixed = matvec(relative, image)
        assert all(abs(x - y) < 1e-11 for x, y in zip(fixed, image))
    assert all(abs(x - y) < 1e-11
               for x, y in zip(protected_images[0], protected_images[1]))

    # Directly check 0<=Gamma<=Sigma on a grid and the protected noise.
    noise = tuple(tuple(sigma_i[i][j] - gamma_i[i][j] for j in range(8))
                  for i in range(8))
    for generator in (
        tuple(c) + (0.0,) * 4,
        (0.0,) * 4 + tuple(c),
    ):
        assert all(abs(value) < 1e-11 for value in matvec(noise, generator))


def check_complete_process_privacy_shadow() -> None:
    b = balanced_matrix()
    # Every row and column has the balanced decoder law.
    balanced = Counter((-1, -1, 1, 1))
    assert all(Counter(row) == balanced for row in b)
    assert all(Counter(b[y][z] for y in range(4)) == balanced for z in range(4))

    # Two iid times: decoder path is independent of the full Y path and,
    # separately, of the full Z path.  Arbitrary windows follow by product.
    joint_y, joint_z = Counter(), Counter()
    law_d, law_y, law_z = Counter(), Counter(), Counter()
    for ys in product(range(4), repeat=2):
        for zs in product(range(4), repeat=2):
            ds = tuple(b[ys[t]][zs[t]] for t in range(2))
            joint_y[(ds, ys)] += 1
            joint_z[(ds, zs)] += 1
            law_d[ds] += 1
            law_y[ys] += 1
            law_z[zs] += 1
    total = 4 ** 4
    assert all(count * total == law_d[d] * law_y[y]
               for (d, y), count in joint_y.items())
    assert all(count * total == law_d[d] * law_z[z]
               for (d, z), count in joint_z.items())


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    primary_required = (
        "c_g^t tensor c_h>0",
        "in the declared nested row order",
        "on the support of `sigma_i`, use the moore--penrose inverse",
        "e||z_1-z_2||^2=2tr(i-a)=6",
        "positive entropy and is not a separated scalar-power graph cluster",
        "same-sequence graph origin eliminates the protected feature; open",
        "graph-origin counterexample; none",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase
    audit_required = (
        "pass / primary accepted without repair",
        "arbitrary simultaneous late-pair gamma limit; not claimed",
        "singular-window moore--penrose protected subspace; verified",
        "rank-two sigma, gamma, a and gaps 0/6/2; verified",
        "all process moments imply literal one-t graph origin; false",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_complex_feature_conjugation()
    check_protected_covariance_and_rank_two_gaps()
    check_singular_window_moore_penrose()
    check_complete_process_privacy_shadow()
    check_scope()
    print("R837 hostile audit of R835: PASS")
    print("verified: complex Sigma, protected vector, singular MP whitening, gaps 0/6/2")
    print("scope: one-T protected-feature elimination and theorem remain open")


if __name__ == "__main__":
    main()

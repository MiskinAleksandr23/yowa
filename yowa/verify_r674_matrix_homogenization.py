#!/usr/bin/env python3
"""Finite checks for the R674 matrix-clock checkpoint."""

from itertools import product
import math

import numpy as np


X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron_all(items):
    out = np.array([[1]], dtype=complex)
    for item in items:
        out = np.kron(out, item)
    return out


def clifford_generators(r):
    n = (r + 1) // 2
    ans = []
    for k in range(n):
        ans.append(kron_all([Z] * k + [X] + [I2] * (n - k - 1)))
        if len(ans) < r:
            ans.append(kron_all([Z] * k + [Y] + [I2] * (n - k - 1)))
    return ans[:r]


def sign_clock(values):
    r = len(values)
    out = np.zeros((r, r), dtype=complex)
    for j, value in enumerate(values):
        out[(j + 1) % r, j] = value
    return out


def reflection(t):
    s = math.sqrt(max(0.0, 1.0 - t * t))
    return np.array([[t, s], [s, -t]], dtype=complex)


def qubit_gate(gate, j, r):
    return kron_all([gate if k == j else I2 for k in range(r)])


def dilated_clock(values):
    r = len(values)
    anc = 2**r
    out = np.zeros((r * anc, r * anc), dtype=complex)
    for j, value in enumerate(values):
        rows = slice(((j + 1) % r) * anc, ((j + 1) % r + 1) * anc)
        cols = slice(j * anc, (j + 1) * anc)
        out[rows, cols] = qubit_gate(reflection(value), j, r)
    return out


def ordered_product(mats):
    out = np.eye(mats[0].shape[0], dtype=complex)
    for mat in mats:
        out = mat @ out
    return out


def check_sign_clock(r):
    rows = [
        [1 if ((3 * k + 5 * j + r) % 4) < 2 else -1 for j in range(r)]
        for k in range(r)
    ]
    mats = [sign_clock(row) for row in rows]
    got = ordered_product(mats)[0, 0]
    want = np.prod([rows[k][k] for k in range(r)])
    assert np.allclose(got, want)

    z = rows[0]
    v = sign_clock(z)
    for j in range(r):
        e = np.eye(r)[:, j]
        got2 = v @ v @ e
        want2 = z[j] * z[(j + 1) % r] * np.eye(r)[:, (j + 2) % r]
        assert np.allclose(got2, want2)
    assert np.allclose(np.linalg.matrix_power(v, r), np.prod(z) * np.eye(r))


def check_dilated_clock(r):
    rows = [
        [math.sin(0.19 + 0.13 * k + 0.17 * j) for j in range(r)]
        for k in range(r)
    ]
    mats = [dilated_clock(row) for row in rows]
    for mat in mats:
        assert np.allclose(mat.conj().T @ mat, np.eye(mat.shape[0]))
    anc = 2**r
    omega = np.zeros(r * anc, dtype=complex)
    omega[0] = 1
    got = np.vdot(omega, ordered_product(mats) @ omega)
    want = np.prod([rows[k][k] for k in range(r)])
    assert np.allclose(got, want)


def check_clifford(r):
    gammas = clifford_generators(r)
    dim = gammas[0].shape[0]
    for i in range(r):
        for j in range(r):
            anti = gammas[i] @ gammas[j] + gammas[j] @ gammas[i]
            want = 2 * np.eye(dim) if i == j else np.zeros((dim, dim))
            assert np.allclose(anti, want)

    blade = ordered_product(gammas)
    scale = r ** (-0.5)
    for signs in product((-1, 1), repeat=r):
        w = scale * sum((signs[j] * gammas[j] for j in range(r)),
                        np.zeros_like(gammas[0]))
        assert np.allclose(w @ w, np.eye(dim))

    rows = [
        [1 if ((7 * k + 3 * j + k * j) % 5) < 3 else -1 for j in range(r)]
        for k in range(r)
    ]
    ws = [
        scale * sum((row[j] * gammas[j] for j in range(r)),
                    np.zeros_like(gammas[0]))
        for row in rows
    ]
    word = ordered_product(ws)
    coefficient = np.trace(blade.conj().T @ word) / dim
    want = (r ** (-r / 2)) * np.linalg.det(np.asarray(rows, dtype=float))
    assert np.allclose(coefficient, want)

    repeated_columns = np.asarray(rows, dtype=float)
    repeated_columns[:, 1] = repeated_columns[:, 0]
    assert abs(np.linalg.det(repeated_columns)) < 1e-9


def check_nonmixing_clock(r):
    omega = np.exp(2j * np.pi / r)
    h = np.array([omega**k for k in range(r)], dtype=complex)
    shift = np.zeros((r, r), dtype=complex)
    for k in range(r):
        shift[(k + 1) % r, k] = 1
    for n in range(1, 2 * r + 1):
        corr = np.vdot(h, np.linalg.matrix_power(shift, n) @ h) / r
        assert np.allclose(abs(corr), 1)


def main():
    for r in range(3, 7):
        check_sign_clock(r)
        check_clifford(r)
        check_nonmixing_clock(r)
    for r in range(3, 5):
        check_dilated_clock(r)
    print("R674 matrix clock, collision, Clifford, and scalar-clock checks: PASS")


if __name__ == "__main__":
    main()

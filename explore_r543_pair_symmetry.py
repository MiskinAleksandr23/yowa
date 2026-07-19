#!/usr/bin/env python3
"""Exploratory physical pair-swap compression of the R-536 digit masks."""

import numpy as np

from r536_degree15_pair_mask_spectra import CASES, small_successor
from r525_pair_mask_spectra import gram_matrix


def bases():
    symmetric = []
    antisymmetric = []
    for i in range(6):
        vector = np.zeros(36)
        vector[6 * i + i] = 1
        symmetric.append(vector)
    for i in range(6):
        for j in range(i + 1, 6):
            plus = np.zeros(36)
            minus = np.zeros(36)
            plus[6 * i + j] = plus[6 * j + i] = 2 ** -0.5
            minus[6 * i + j] = 2 ** -0.5
            minus[6 * j + i] = -(2 ** -0.5)
            symmetric.append(plus)
            antisymmetric.append(minus)
    return np.stack(symmetric, axis=1), np.stack(antisymmetric, axis=1)


def trace_sqrt(matrix):
    eigenvalues = np.linalg.eigvalsh(matrix.astype(float))
    eigenvalues[eigenvalues < 0] = 0
    return float(np.sqrt(eigenvalues).sum())


def main():
    sym, anti = bases()
    normalization = 6 ** 7.5
    for name, profile, targets in CASES:
        gram, _ = gram_matrix(profile, targets, small_successor)
        sym_mass = trace_sqrt(sym.T @ gram @ sym) / normalization
        anti_mass = trace_sqrt(anti.T @ gram @ anti) / normalization
        cross = float(np.linalg.norm(sym.T @ gram @ anti)) / 6 ** 15
        print(name, f"sym={sym_mass:.12f}", f"anti={anti_mass:.12f}",
              f"sum={sym_mass + anti_mass:.12f}", f"cross={cross:.3e}")


if __name__ == "__main__":
    main()

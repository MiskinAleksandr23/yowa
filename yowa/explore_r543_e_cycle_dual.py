#!/usr/bin/env python3
"""Exploratory tensor-dual ratios for the physical E two-cycle in R-536."""

from math import sqrt
import numpy as np

from explore_r543_highload_cuts import gram_general, PROFILES
from r525_pair_mask_spectra import gram_matrix
from r536_degree15_pair_mask_spectra import small_successor


def data(gram):
    eig = np.linalg.eigvalsh(gram.astype(float))
    eig[eig < 0] = 0
    scale = 6 ** 7.5
    return (
        sqrt(float(np.trace(gram))) / scale,
        sqrt(float(eig[-1])) / scale,
        float(np.sqrt(eig).sum()) / scale,
    )


def main():
    profile = PROFILES["E"]
    cases = (
        ("pair-distinct2", (9, 11), None),
        ("triple-same3", None, (3, 0, 0, 0, 0, 0)),
        ("triple-distinct3", None, (1, 1, 1, 0, 0, 0)),
    )
    for name, pair, triple in cases:
        if pair is not None:
            gram, _ = gram_matrix(profile, pair, small_successor)
        else:
            gram, _ = gram_general(profile, triple)
        s2, sinf, s1 = data(gram)
        print(name, "S2", s2, "Sinf", sinf, "S1", s1,
              "A-dual-ratio", s2 * s2 / sinf)


if __name__ == "__main__":
    main()

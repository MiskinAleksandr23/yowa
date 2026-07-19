#!/usr/bin/env python3
"""Search signed C/D/E weights for the physical-E degree-15 cycle (exploratory)."""

from itertools import product
from math import factorial, sqrt

import numpy as np

from r525_pair_mask_spectra import COMPOSITIONS, canonical_pattern
from explore_r543_highload_cuts import PROFILES, target_positions


R = 6
N = 15
NORM = R ** (N / 2)
TYPES = ((5, 2, 2, 2, 2, 2), (4, 3, 2, 2, 2, 2), (3, 3, 3, 2, 2, 2))


def profile_index(counts):
    profile = tuple(sorted((c for c in counts if c), reverse=True))
    try:
        return TYPES.index(profile)
    except ValueError:
        return None


def weighted_gram_entry(profile, targets, left, right, weights):
    blocks = []
    first = 0
    for size in profile:
        indices = [i for i, pos in enumerate(targets) if first <= pos < first + size]
        blocks.append((size, indices))
        first += size
    distribution = {(0,) * R: 1}
    for size, indices in blocks:
        polynomial = []
        for counts, coefficient in COMPOSITIONS[size - len(indices)]:
            if all(len({row[i] for i in indices} | {c for c, n in enumerate(counts) if n}) >= 2
                   for row in (left, right)):
                polynomial.append((counts, coefficient))
        successor = {}
        for old, a in distribution.items():
            for add, b in polynomial:
                new = tuple(old[c] + add[c] for c in range(R))
                successor[new] = successor.get(new, 0) + a * b
        distribution = successor
    lc = [0] * R
    rc = [0] * R
    for color in left:
        lc[color] += 1
    for color in right:
        rc[color] += 1
    answer = 0.0
    for remote, coefficient in distribution.items():
        li = profile_index(tuple(remote[c] + lc[c] for c in range(R)))
        ri = profile_index(tuple(remote[c] + rc[c] for c in range(R)))
        if li is not None and ri is not None:
            answer += coefficient * weights[li] * weights[ri]
    return answer


def weighted_gram(profile, counts, weights):
    targets = target_positions(profile, counts)
    k = len(targets)
    rows = list(product(range(R), repeat=k))
    cache = {}
    gram = np.empty((len(rows), len(rows)))
    for i, left in enumerate(rows):
        for j in range(i + 1):
            right = rows[j]
            pattern = canonical_pattern(left + right)
            if pattern not in cache:
                cache[pattern] = weighted_gram_entry(
                    profile, targets, pattern[:k], pattern[k:], weights
                )
            gram[i, j] = gram[j, i] = cache[pattern]
    return gram


def quadratic_basis(profile, counts):
    diagonal = [weighted_gram(profile, counts, np.eye(3)[i]) for i in range(3)]
    cross = {}
    for i in range(3):
        for j in range(i + 1, 3):
            both = weighted_gram(profile, counts, np.eye(3)[i] + np.eye(3)[j])
            cross[i, j] = (both - diagonal[i] - diagonal[j]) / 2
    return diagonal, cross


def assemble(basis, weights):
    diagonal, cross = basis
    answer = sum(weights[i] ** 2 * diagonal[i] for i in range(3))
    for (i, j), matrix in cross.items():
        answer = answer + 2 * weights[i] * weights[j] * matrix
    return answer


def top_norm(basis, weights):
    gram = assemble(basis, weights)
    top = float(np.linalg.eigvalsh(gram)[-1])
    return sqrt(max(top, 0.0)) / NORM


def top_norm_power(basis, weights, seed):
    gram = assemble(basis, weights)
    rng = np.random.default_rng(seed)
    vector = rng.standard_normal(gram.shape[0])
    vector /= np.linalg.norm(vector)
    for _ in range(45):
        successor = gram @ vector
        norm = np.linalg.norm(successor)
        if norm == 0:
            return 0.0
        vector = successor / norm
    rayleigh = float(vector @ (gram @ vector))
    return sqrt(max(rayleigh, 0.0)) / NORM


def main():
    profile = PROFILES["E"]
    print("precomputing pair")
    pair = quadratic_basis(profile, (0, 0, 0, 1, 1, 0))
    print("precomputing triple")
    triple = quadratic_basis(profile, (3, 0, 0, 0, 0, 0))
    counts = np.array((1172931840, 11067114240, 10358072640), dtype=float)
    probabilities = counts / R ** N

    rng = np.random.default_rng(1729)
    candidates = [np.ones(3)]
    candidates.extend(rng.standard_normal((2500, 3)))
    best = None
    for index, raw in enumerate(candidates):
        mean = float(probabilities @ raw)
        if abs(mean) < 1e-10:
            continue
        weights = raw / mean
        approximate = max(
            top_norm_power(pair, weights, 2 * index + 1),
            top_norm_power(triple, weights, 2 * index + 2),
        )
        if best is None or approximate < best[0]:
            best = (approximate, weights.copy())

    weights = best[1]
    step = 0.25
    while step > 1e-5:
        improved = False
        for coordinate in range(3):
            for sign in (-1, 1):
                trial = weights.copy()
                trial[coordinate] += sign * step
                trial /= float(probabilities @ trial)
                exact = max(top_norm(pair, trial), top_norm(triple, trial))
                current = max(top_norm(pair, weights), top_norm(triple, weights))
                if exact < current:
                    weights = trial
                    improved = True
        if not improved:
            step /= 2
    print("weights", weights)
    print("density", probabilities @ weights)
    print("pair-op", top_norm(pair, weights))
    print("triple-op", top_norm(triple, weights))
    print("ratio", 1 / max(top_norm(pair, weights), top_norm(triple, weights)))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exploratory multi-role target cuts for R-543 (not a certificate)."""

from functools import lru_cache
from itertools import product
from math import sqrt
import argparse

import numpy as np

from r525_pair_mask_spectra import gram_entry, canonical_pattern
from r536_degree15_pair_mask_spectra import small_successor


R = 6
PROFILES = {
    "C": (5, 2, 2, 2, 2, 2),
    "D": (4, 3, 2, 2, 2, 2),
    "E": (3, 3, 3, 2, 2, 2),
}


def contingency_tables(rows, cols):
    rows = tuple(rows)
    cols = tuple(cols)

    def row_vectors(total, caps, index=0, prefix=()):
        if index == len(caps) - 1:
            if 0 <= total <= caps[index]:
                yield prefix + (total,)
            return
        for value in range(min(total, caps[index]) + 1):
            yield from row_vectors(total - value, caps, index + 1, prefix + (value,))

    def visit(i, remaining, prefix):
        if i == len(rows) - 1:
            if sum(remaining) == rows[i] and all(value >= 0 for value in remaining):
                yield prefix + (tuple(remaining),)
            return
        for vector in row_vectors(rows[i], remaining):
            successor = tuple(remaining[j] - vector[j] for j in range(len(cols)))
            yield from visit(i + 1, successor, prefix + (vector,))

    yield from visit(0, cols, ())


def target_positions(profile, counts):
    answer = []
    first = 0
    for size, count in zip(profile, counts):
        answer.extend(range(first, first + count))
        first += size
    return tuple(answer)


def gram_general(profile, counts):
    targets = target_positions(profile, counts)
    k = len(targets)
    rows = list(product(range(R), repeat=k))
    cache = {}
    gram = np.empty((len(rows), len(rows)), dtype=np.float64)
    for i, left in enumerate(rows):
        for j in range(i + 1):
            right = rows[j]
            pattern = canonical_pattern(left + right)
            value = cache.get(pattern)
            if value is None:
                value = gram_entry(
                    profile,
                    targets,
                    pattern[:k],
                    pattern[k:],
                    small_successor,
                )
                cache[pattern] = value
            gram[i, j] = gram[j, i] = value
    return gram, len(cache)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--k", type=int, choices=(3, 4))
    parser.add_argument("--inner", choices=tuple(PROFILES))
    args = parser.parse_args()
    cases = set()
    def capped_compositions(total, caps, index=0, prefix=()):
        if index == len(caps) - 1:
            if 0 <= total <= caps[index]:
                yield prefix + (total,)
            return
        for value in range(min(total, caps[index]) + 1):
            yield from capped_compositions(
                total - value, caps, index + 1, prefix + (value,)
            )

    def canonical_counts(inner_name, counts):
        if inner_name == "C":
            return (counts[0],) + tuple(sorted(counts[1:], reverse=True))
        if inner_name == "D":
            return counts[:2] + tuple(sorted(counts[2:], reverse=True))
        return (
            tuple(sorted(counts[:3], reverse=True))
            + tuple(sorted(counts[3:], reverse=True))
        )

    for inner_name, inner in PROFILES.items():
        for k in (3, 4):
            if args.k is not None and k != args.k:
                continue
            if args.inner is not None and inner_name != args.inner:
                continue
            for row in capped_compositions(k, inner):
                cases.add((inner_name, k, canonical_counts(inner_name, row)))

    print("case_count", len(cases))
    normalization = R ** (15 / 2)
    for inner_name, k, counts in sorted(cases):
        gram, orbit_count = gram_general(PROFILES[inner_name], counts)
        eig = np.linalg.eigvalsh(gram)
        eig[eig < 0] = 0
        s1 = float(np.sqrt(eig).sum() / normalization)
        s2 = float(sqrt(np.trace(gram)) / normalization)
        print(inner_name, k, counts, "orbits", orbit_count,
              "S1", f"{s1:.12f}", "S2", f"{s2:.12f}")


if __name__ == "__main__":
    main()

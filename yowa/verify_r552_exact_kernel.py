#!/usr/bin/env python3
"""Finite sanity checks for the R-552 quotient-injectivity factorization."""

from itertools import product
from math import sqrt


def partitions(n):
    labels = [0] * n

    def visit(i, maximum):
        if i == n:
            yield tuple(labels)
            return
        for value in range(maximum + 2):
            labels[i] = value
            yield from visit(i + 1, max(maximum, value))

    if n == 0:
        yield ()
    else:
        labels[0] = 0
        yield from visit(1, 0)


def block_sets(pi, k):
    blocks = []
    for block in range(max(pi) + 1):
        positions = {i for i, value in enumerate(pi) if value == block}
        blocks.append(positions)
    target = set(range(k))
    remote = set(range(k, len(pi)))
    row_only = [i for i, block in enumerate(blocks) if block & target and not block & remote]
    col_only = [i for i, block in enumerate(blocks) if block & remote and not block & target]
    crossing = [i for i, block in enumerate(blocks) if block & target and block & remote]
    return blocks, row_only, col_only, crossing


def quotient_labels(pi, assignment):
    labels = []
    for block in range(max(pi) + 1):
        values = {assignment[i] for i, value in enumerate(pi) if value == block}
        if len(values) != 1:
            return None
        labels.append(next(iter(values)))
    return labels


def check_factorization(n, k, alphabet):
    checked = 0
    for pi in partitions(n):
        blocks, row_only, col_only, crossing = block_sets(pi, k)
        v = len(blocks)
        assert len(row_only) <= k
        bound = (1 + sqrt(len(col_only))) ** len(row_only)
        assert bound <= (1 + sqrt(v)) ** k + 1e-12
        for assignment in product(range(alphabet), repeat=n):
            qlabels = quotient_labels(pi, assignment)
            if qlabels is None:
                continue
            row_visible = row_only + crossing
            col_visible = col_only + crossing
            row_injective = len({qlabels[i] for i in row_visible}) == len(row_visible)
            col_injective = len({qlabels[i] for i in col_visible}) == len(col_visible)
            cross_avoid = all(
                qlabels[i] != qlabels[j] for i in row_only for j in col_only
            )
            factored = row_injective and col_injective and cross_avoid
            exact = len(set(qlabels)) == len(qlabels)
            assert factored == exact
            if col_injective:
                # The incidence vector in Lemma 2.1 has squared norm c.
                assert len({qlabels[j] for j in col_only}) == len(col_only)
            checked += 1
    return checked


def partition_deficit_counts(n):
    counts = [0] * n
    for pi in partitions(n):
        deficit = n - (max(pi) + 1)
        counts[deficit] += 1
    for q, count in enumerate(counts):
        assert count <= n ** (2 * q)
    return counts


def main():
    total = 0
    for n in range(2, 7):
        for k in range(1, min(3, n - 1) + 1):
            total += check_factorization(n, k, 3)
        print("n", n, "deficit counts", partition_deficit_counts(n))
    print("checked supported assignments", total)
    print("R-552 finite factorization checks: PASS")


if __name__ == "__main__":
    main()

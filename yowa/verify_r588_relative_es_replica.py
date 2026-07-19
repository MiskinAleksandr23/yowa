#!/usr/bin/env python3
"""Exact finite ledgers for R-588."""

from collections import Counter
from itertools import product


def dot(a, x):
    return (a & x).bit_count() & 1


def span(rows):
    out = {0}
    for row in rows:
        out |= {x ^ row for x in tuple(out)}
    return out


def annihilator(rows, dimension):
    return {x for x in range(1 << dimension)
            if all(dot(row, x) == 0 for row in rows)}


def check_conditional_haar_and_characters():
    dimension = 5
    rows = [0b00111, 0b10101]
    w = span(rows)
    h = annihilator(rows, dimension)
    assert len(w) * len(h) == 1 << dimension

    for f in range(1 << dimension):
        char_sum = sum((-1) ** dot(f, x) for x in h)
        assert char_sum == (len(h) if f in w else 0)

    # (x,x') -> (x,x+x') is a bijection of H^2 and both output
    # coordinates are uniformly and independently distributed.
    image = Counter((x, x ^ xp) for x in h for xp in h)
    assert len(image) == len(h) ** 2
    assert set(image.values()) == {1}
    assert set(image) == {(x, z) for x in h for z in h}


def check_random_subgroup_idempotence():
    dimension = 4
    row_families = [[], [0b0011], [0b0101], [0b0011, 0b1100]]
    for rows in row_families:
        h = annihilator(rows, dimension)
        ratio_counts = Counter(x ^ xp for x in h for xp in h)
        assert set(ratio_counts) == h
        assert set(ratio_counts.values()) == {len(h)}


def increment_to_path(y_word, s):
    z = [s]
    for y in y_word:
        z.append(z[-1] * y)
    return tuple(z)


def check_bernoulli_increment_conjugacy():
    for length in range(1, 9):
        images = Counter()
        for y in product((-1, 1), repeat=length):
            for s in (-1, 1):
                images[increment_to_path(y, s)] += 1
        assert len(images) == 2 ** (length + 1)
        assert set(images.values()) == {1}

        for z in images:
            recovered = tuple(z[i] * z[i + 1] for i in range(length))
            assert increment_to_path(recovered, z[0]) == z


def check_relative_invariant():
    for y0, s1, s2 in product((-1, 1), repeat=3):
        before = s1 * s2
        after = (s1 * y0) * (s2 * y0)
        assert before == after


def mat_vec(a_rows, x):
    out = 0
    for i, row in enumerate(a_rows):
        if dot(row, x):
            out |= 1 << i
    return out


def check_affine_cocycle_cancellation():
    # Invertible 3-by-3 binary matrix.
    a = [0b001, 0b011, 0b111]
    assert len({mat_vec(a, x) for x in range(8)}) == 8
    for s1, s2, c in product(range(8), repeat=3):
        out1 = mat_vec(a, s1) ^ c
        out2 = mat_vec(a, s2) ^ c
        assert out1 ^ out2 == mat_vec(a, s1 ^ s2)


def main():
    check_conditional_haar_and_characters()
    check_random_subgroup_idempotence()
    check_bernoulli_increment_conjugacy()
    check_relative_invariant()
    check_affine_cocycle_cancellation()
    print("R-588 relative ES-replica ledgers: PASS")


if __name__ == "__main__":
    main()

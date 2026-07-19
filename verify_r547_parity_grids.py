#!/usr/bin/env python3
"""Exact finite checks for the parity-grid stresses in R-547.

All arithmetic is over F_2.  No floating point computation is used.
"""

from itertools import permutations, product


def rank_f2(rows, ncols):
    rows = [sum((x & 1) << j for j, x in enumerate(row)) for row in rows]
    rank = 0
    for col in range(ncols):
        pivot = next((k for k in range(rank, len(rows)) if (rows[k] >> col) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for k in range(len(rows)):
            if k != rank and ((rows[k] >> col) & 1):
                rows[k] ^= rows[rank]
        rank += 1
    return rank


def parity_code_basis(r):
    """Basis of r x r matrices with every row/column parity zero."""
    basis = []
    for i in range(r - 1):
        for j in range(r - 1):
            v = [0] * (r * r)
            for a, b in ((i, j), (i, r - 1), (r - 1, j), (r - 1, r - 1)):
                v[a * r + b] ^= 1
            basis.append(v)
    assert rank_f2(basis, r * r) == (r - 1) ** 2
    return basis


def projection_rank(basis, coords):
    return rank_f2([[v[c] for c in coords] for v in basis], len(coords))


def check_ordered_grid(r):
    basis = parity_code_basis(r)

    # A row has the full even-parity space, and any r-1 rows are independent.
    row0 = list(range(r))
    assert projection_rank(basis, row0) == r - 1
    first_rows = list(range((r - 1) * r))
    assert projection_rank(basis, first_rows) == (r - 1) ** 2

    # The same assertions hold for columns.
    col0 = [i * r for i in range(r)]
    assert projection_rank(basis, col0) == r - 1
    first_cols = [i * r + j for i in range(r) for j in range(r - 1)]
    assert projection_rank(basis, first_cols) == (r - 1) ** 2

    # Every permutation transversal is fully uniform.
    for pi in permutations(range(r)):
        coords = [i * r + pi[i] for i in range(r)]
        assert projection_rank(basis, coords) == r


def check_synchronized_xor_r3():
    # Additive bits: diagonal (d0,d1,d2) has d2=d0+d1, and z is free.
    # Off-diagonal entries are x01=z, x02=d0+z, x12=d1+z;
    # the matrix is symmetric.  Every row/column and the diagonal has even parity.
    laws = []
    for d0, d1, z in product((0, 1), repeat=3):
        d2 = d0 ^ d1
        x01, x02, x12 = z, d0 ^ z, d1 ^ z
        M = [
            [d0, x01, x02],
            [x01, d1, x12],
            [x02, x12, d2],
        ]
        laws.append(M)
        assert all(sum(row) % 2 == 0 for row in M)
        assert all(sum(M[i][j] for i in range(3)) % 2 == 0 for j in range(3))
        assert sum(M[i][i] for i in range(3)) % 2 == 0

    # Apart from the forced symmetric identifications, distinct coordinates are pairwise fair.
    reps = [(i, j) for i in range(3) for j in range(i, 3)]
    for a in range(len(reps)):
        for b in range(a + 1, len(reps)):
            vals = {(M[reps[a][0]][reps[a][1]], M[reps[b][0]][reps[b][1]]) for M in laws}
            assert vals == set(product((0, 1), repeat=2))


def check_difference_xor_r3():
    # Common diagonal c.  Columns are hard XOR; rows are product.
    laws = []
    for c, a, d, f in product((0, 1), repeat=4):
        M = [
            [c, d, f],
            [a, c, c ^ f],
            [c ^ a, c ^ d, c],
        ]
        laws.append(M)
        assert M[0][0] == M[1][1] == M[2][2]
        assert all(sum(M[i][j] for i in range(3)) % 2 == 0 for j in range(3))

    # Every two genuinely distinct variables among c and the six off-diagonal cells are uniform.
    reps = [(0, 0)] + [(i, j) for i in range(3) for j in range(3) if i != j]
    for a in range(len(reps)):
        for b in range(a + 1, len(reps)):
            counts = {(M[reps[a][0]][reps[a][1]], M[reps[b][0]][reps[b][1]]) for M in laws}
            assert counts == set(product((0, 1), repeat=2))

    # Each row is fully uniform (hence has zero top coefficient).
    for i in range(3):
        assert {tuple(M[i]) for M in laws} == set(product((0, 1), repeat=3))


def main():
    for r in range(3, 8):
        check_ordered_grid(r)
    check_synchronized_xor_r3()
    check_difference_xor_r3()
    print("R-547 exact parity-grid checks passed for r=3,...,7")


if __name__ == "__main__":
    main()

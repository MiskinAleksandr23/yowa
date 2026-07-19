#!/usr/bin/env python3
"""Finite exact stresses for R-541.

The dual tensor-parity code is the span, over GF(p), of the incidence
vectors of all coordinate-axis lines in [r]^d.  The program computes an
exact row basis, enumerates the code when its dimension is small, and
checks the two-line witnesses used in the note.

No finite enumeration is used as a proof of a physical-hierarchy theorem.
"""

from collections import Counter
from itertools import product


def words(r, d):
    return list(product(range(r), repeat=d))


def axis_lines(r, d):
    ws = words(r, d)
    pos = {w: i for i, w in enumerate(ws)}
    out = []
    for direction in range(d):
        other = [j for j in range(d) if j != direction]
        for fixed in product(range(r), repeat=d - 1):
            template = [None] * d
            for j, value in zip(other, fixed):
                template[j] = value
            line = []
            for value in range(r):
                template[direction] = value
                line.append(pos[tuple(template)])
            out.append(tuple(line))
    return ws, out


def rref_basis(vectors, p):
    """Return a row-echelon basis over GF(p)."""
    basis = {}
    for source in vectors:
        v = [x % p for x in source]
        while True:
            pivot = next((i for i, x in enumerate(v) if x), None)
            if pivot is None:
                break
            if pivot in basis:
                factor = v[pivot]
                row = basis[pivot]
                v = [(x - factor * y) % p for x, y in zip(v, row)]
            else:
                inv = pow(v[pivot], -1, p)
                v = [(inv * x) % p for x in v]
                for old_pivot, row in list(basis.items()):
                    if row[pivot]:
                        factor = row[pivot]
                        basis[old_pivot] = [
                            (x - factor * y) % p for x, y in zip(row, v)
                        ]
                basis[pivot] = v
                break
    return [basis[i] for i in sorted(basis)]


def line_vectors(r, d, p):
    ws, lines = axis_lines(r, d)
    vecs = []
    for line in lines:
        v = [0] * len(ws)
        for i in line:
            v[i] = 1 % p
        vecs.append(v)
    return ws, lines, vecs


def enumerate_histogram(r, d, p, limit=3_000_000):
    ws, lines, vecs = line_vectors(r, d, p)
    basis = rref_basis(vecs, p)
    total = p ** len(basis)
    if total > limit:
        return len(ws), len(lines), len(basis), total, None
    hist = Counter()
    n = len(ws)
    for coeffs in product(range(p), repeat=len(basis)):
        v = [0] * n
        for a, row in zip(coeffs, basis):
            if a:
                v = [(x + a * y) % p for x, y in zip(v, row)]
        hist[sum(x != 0 for x in v)] += 1
    return len(ws), len(lines), len(basis), total, hist


def add_lines(n, line_coefficients, p):
    v = [0] * n
    for line, a in line_coefficients:
        for i in line:
            v[i] = (v[i] + a) % p
    return v


def gf2_rank(rows):
    rows = [sum((x & 1) << j for j, x in enumerate(row)) for row in rows]
    rank = 0
    bit = 0
    while rows and bit < max((x.bit_length() for x in rows), default=0):
        pivot = next((i for i in range(rank, len(rows)) if (rows[i] >> bit) & 1), None)
        if pivot is None:
            bit += 1
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for i in range(len(rows)):
            if i != rank and ((rows[i] >> bit) & 1):
                rows[i] ^= rows[rank]
        rank += 1
        bit += 1
    return rank


def pair_bundle_linear_check(r):
    """Check that the GF(2) share array has exactly its 2r-cell relation."""
    pairs = [{a, (a + 1) % r} for a in range(r)]
    # Independent parameters: z_0,...,z_(r-2), then one pad per row,
    # then one filler for every cell outside its designated pair.
    zcols = list(range(r - 1))
    next_col = r - 1
    rcols = list(range(next_col, next_col + r))
    next_col += r
    filler = {}
    for a in range(r):
        for v in range(r):
            if v not in pairs[a]:
                filler[a, v] = next_col
                next_col += 1
    assert next_col == r * r - 1
    output_rows = []
    support = []
    for a in range(r):
        va, wa = a, (a + 1) % r
        for v in range(r):
            row = [0] * next_col
            if v == va:
                row[rcols[a]] = 1
                support.append(len(output_rows))
            elif v == wa:
                row[rcols[a]] = 1
                if a < r - 1:
                    row[zcols[a]] = 1
                else:
                    for j in zcols:  # z_(r-1)=sum_(a<r-1)z_a in GF(2)
                        row[j] = 1
                support.append(len(output_rows))
            else:
                row[filler[a, v]] = 1
            output_rows.append(row)
    assert gf2_rank(output_rows) == r * r - 1
    # The sum of the designated 2r output forms is zero.
    relation = [0] * next_col
    for i in support:
        relation = [x ^ y for x, y in zip(relation, output_rows[i])]
    assert not any(relation)
    assert len(support) == 2 * r
    return len(support), gf2_rank(output_rows)


def witness_checks(r, d, p):
    ws, lines, _ = line_vectors(r, d, p)
    # Intersecting lines: directions 0 and 1 through the all-zero cell.
    l0 = next(L for L in lines if all(ws[i][j] == 0 for i in L for j in range(d) if j != 0))
    l1 = next(L for L in lines if all(ws[i][j] == 0 for i in L for j in range(d) if j != 1))
    # Two parallel, disjoint direction-zero lines.
    l0b = next(
        L for L in lines
        if all(ws[i][1] == 1 for i in L)
        and all(ws[i][j] == 0 for i in L for j in range(2, d))
    )
    same = sum(x != 0 for x in add_lines(len(ws), [(l0, 1), (l1, 1)], p))
    cancel = sum(x != 0 for x in add_lines(len(ws), [(l0, 1), (l1, p - 1)], p))
    parallel = sum(x != 0 for x in add_lines(len(ws), [(l0, 1), (l0b, 1)], p))
    return same, cancel, parallel


def main():
    cases = [(3, 2, 2), (4, 2, 2), (5, 2, 2), (6, 2, 2),
             (3, 3, 2), (3, 2, 3), (4, 2, 3), (5, 2, 3), (6, 2, 3)]
    for r, d, p in cases:
        n, nlines, rank, total, hist = enumerate_histogram(r, d, p)
        predicted_rank = n - (r - 1) ** d
        assert rank == predicted_rank, (r, d, p, rank, predicted_rank)
        if hist is None:
            htext = "not enumerated"
        else:
            first = [(w, hist[w]) for w in sorted(hist) if w][:10]
            htext = str(first)
        print(
            f"GF({p}) r={r} d={d}: n={n}, lines={nlines}, "
            f"rank={rank}, words={total}, first_nonzero={htext}"
        )
        if d >= 2:
            same, cancel, parallel = witness_checks(r, d, p)
            expected_same = 2 * r - 2 if p == 2 else 2 * r - 1
            assert same == expected_same
            assert cancel == 2 * r - 2
            assert parallel == 2 * r
            print(
                f"  two-line weights: same-label intersect={same}, "
                f"opposite-label intersect={cancel}, parallel={parallel}"
            )

    # The K_r obstruction uses every axis line, all of which synthesize to 1
    # in the binary hard-parity hierarchy.
    for r, d in [(4, 2), (6, 2), (6, 3), (6, 5)]:
        number_of_lines = d * r ** (d - 1)
        print(
            f"K_r lower stress r={r} d={d}: ||K_(r,d)||^2 >= "
            f"{number_of_lines}=d*r^(d-1)"
        )

    # The pair-bundle stress in Section 5 uses the cyclic row pairs
    # {a,a+1}.  Its incidence matrix is not in the binary row/column-line
    # span: the indicated 2 by 2 rectangle has odd parity.
    r = 6
    pair_cycle = [{a, (a + 1) % r} for a in range(r)]
    rectangle = [(0, 0), (0, 1), (1, 0), (1, 1)]
    rectangle_parity = sum(v in pair_cycle[a] for a, v in rectangle) % 2
    assert rectangle_parity == 1
    print(
        "pair-bundle r=6 cyclic pairs: odd rectangle certificate=1; "
        "support is not in the binary axis-line span"
    )
    for r in range(4, 11):
        weight, rank = pair_bundle_linear_check(r)
        print(f"pair-bundle GF(2) r={r}: sole dual relation weight={weight}, rank={rank}")


if __name__ == "__main__":
    main()

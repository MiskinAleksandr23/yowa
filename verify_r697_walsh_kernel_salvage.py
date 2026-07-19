#!/usr/bin/env python3
"""Exact ledgers for R-697 (deterministic Walsh-kernel salvage).

Only integer/F_2 arithmetic is used.  The script verifies

* the injective two-all-two-coordinate r=3 R-394 stress;
* equality of its three disjoint pair characters on V_2;
* the hard three-role cochannel relation and proper-role projections;
* nonzero constant cancellation residues in the square marginal V_4;
* face-surjectivity and the relevant forward/reverse affine-fibre counts;
* the r=5 P/Q residual is nonzero and coordinatewise width at most four;
* disjoint pair characters cannot alias on the R-394 code for r>=5 in
  the first nontrivial catalogue (the report proves this at every depth).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations, product


def parity(x: int) -> int:
    return x.bit_count() & 1


def words(r: int, d: int) -> list[tuple[int, ...]]:
    return list(product(range(r), repeat=d))


def even_tensor_basis(r: int, d: int) -> tuple[list[tuple[int, ...]], list[int]]:
    """Pure-tensor basis of W_r^{tensor d}, W_r=even-parity code."""
    ws = words(r, d)
    pos = {w: j for j, w in enumerate(ws)}
    out: list[int] = []
    for pivots in product(range(r - 1), repeat=d):
        mask = 0
        for bits in product((0, 1), repeat=d):
            w = tuple(pivots[q] if bits[q] == 0 else r - 1 for q in range(d))
            mask ^= 1 << pos[w]
        out.append(mask)
    return ws, out


def span(basis: list[int]) -> list[int]:
    vals = [0]
    for b in basis:
        vals += [x ^ b for x in vals]
    assert len(set(vals)) == len(vals)
    return vals


def pair_mask(ws: list[tuple[int, ...]], pair: tuple[tuple[int, ...], tuple[int, ...]]) -> int:
    pos = {w: j for j, w in enumerate(ws)}
    return (1 << pos[pair[0]]) ^ (1 << pos[pair[1]])


def syndrome(mask: int, basis: list[int]) -> tuple[int, ...]:
    return tuple(parity(mask & b) for b in basis)


def tensor_mask(left: int, right: int, nright: int) -> int:
    out = 0
    li = left
    while li:
        lb = li & -li
        i = lb.bit_length() - 1
        rj = right
        while rj:
            rb = rj & -rj
            j = rb.bit_length() - 1
            out ^= 1 << (i * nright + j)
            rj ^= rb
        li ^= lb
    return out


def restrict_matrix_row(mask: int, r: int, row: int) -> int:
    out = 0
    for col in range(r):
        if (mask >> (row * r + col)) & 1:
            out ^= 1 << col
    return out


def verify_r3_stress() -> None:
    r, d = 3, 2
    ws, basis = even_tensor_basis(r, d)
    v2 = span(basis)
    assert len(v2) == 2 ** ((r - 1) ** d) == 16

    pairs = [
        ((0, 0), (1, 1)),
        ((0, 2), (2, 1)),
        ((1, 2), (2, 0)),
    ]
    flat = [w for edge in pairs for w in edge]
    assert len(set(flat)) == 2 * r
    for q in range(d):
        assert Counter(w[q] for w in flat) == Counter({0: 2, 1: 2, 2: 2})

    # The two coordinate fibres are edge-disjoint perfect matchings.
    occurrence = {w: j for j, w in enumerate(flat)}
    matchings = []
    for q in range(d):
        edges = set()
        for label in range(r):
            fibre = sorted(occurrence[w] for w in flat if w[q] == label)
            assert len(fibre) == 2
            edges.add(tuple(fibre))
        matchings.append(edges)
    assert matchings[0].isdisjoint(matchings[1])

    amasks = [pair_mask(ws, edge) for edge in pairs]
    syn = [syndrome(a, basis) for a in amasks]
    assert syn[0] == syn[1] == syn[2]
    assert any(syn[0])

    # Haar V_3, grouped into three V_2 slabs, is x0+x1+x2=0.
    # The syntactically disjoint pair phases obey the hard relation.
    for x0 in v2:
        for x1 in v2:
            x2 = x0 ^ x1
            lhs = parity(amasks[0] & x0) ^ parity(amasks[1] & x1) ^ parity(amasks[2] & x2)
            assert lhs == 0

    # Every proper role assignment has exactly |V_2| extensions.
    for omitted in range(r):
        counts: Counter[tuple[int, int]] = Counter()
        for x0 in v2:
            for x1 in v2:
                triple = (x0, x1, x0 ^ x1)
                kept = tuple(triple[j] for j in range(r) if j != omitted)
                counts[kept] += 1
        assert len(counts) == len(v2) ** 2
        assert set(counts.values()) == {1}

    # Each cancellation residue is nonzero and annihilates V_2 tensor V_2.
    n = len(ws)
    square_basis = [tensor_mask(x, y, n) for x in basis for y in basis]
    for i in (1, 2):
        b = tensor_mask(amasks[0], amasks[i], n) ^ tensor_mask(amasks[i], amasks[0], n)
        assert b != 0 and b.bit_count() == 8
        assert all(parity(b & z) == 0 for z in square_basis)

    # A literal row face V_2 -> V_1 is onto.  Conditional addition commutes
    # with it, and reverse affine fibres have constant cardinality.
    _, v1_basis = even_tensor_basis(r, 1)
    v1 = set(span(v1_basis))
    for row in range(r):
        images = [restrict_matrix_row(x, r, row) for x in v2]
        assert set(images) == v1
        fibre_size = len(v2) // len(v1)
        assert set(Counter(images).values()) == {fibre_size}
        for x1 in v2:
            for x2 in v2:
                assert restrict_matrix_row(x1 ^ x2, r, row) == (
                    restrict_matrix_row(x1, r, row) ^ restrict_matrix_row(x2, r, row)
                )
        for target in v2:
            counts: Counter[tuple[int, int]] = Counter()
            for remote in v2:
                other = target ^ remote
                key = (restrict_matrix_row(remote, r, row), restrict_matrix_row(other, r, row))
                counts[key] += 1
            expected = {
                (u, restrict_matrix_row(target, r, row) ^ u) for u in v1
            }
            assert set(counts) == expected
            assert set(counts.values()) == {fibre_size}


def residual_from_addresses(
    addresses: list[tuple[int, ...]], role0: int, rolei: int
) -> tuple[set[tuple[int, ...]], list[int]]:
    a = {addresses[2 * role0], addresses[2 * role0 + 1]}
    c = {addresses[2 * rolei], addresses[2 * rolei + 1]}
    assert a.isdisjoint(c)
    support = {(0,) + x + y for x in a for y in c}
    support ^= {(0,) + x + y for x in c for y in a}
    # The leading dummy tag is ignored; it simply makes tuple concatenation
    # visually unambiguous in this checker.
    widths = []
    d = len(addresses[0])
    for q in range(2 * d):
        widths.append(len({z[1 + q] for z in support}))
    return support, widths


def verify_r5_thin_residual() -> None:
    addresses = [
        (0, 4), (0, 0), (1, 0), (1, 1), (2, 1),
        (2, 2), (3, 2), (3, 3), (4, 3), (4, 4),
    ]
    assert len(set(addresses)) == 10
    for q in range(2):
        assert Counter(w[q] for w in addresses) == Counter({j: 2 for j in range(5)})
    for i in range(1, 5):
        support, widths = residual_from_addresses(addresses, 0, i)
        assert len(support) == 8
        assert max(widths) <= 4 < 5


def alias_catalogue(r: int, d: int) -> int:
    ws, basis = even_tensor_basis(r, d)
    classes: defaultdict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    for i, j in combinations(range(len(ws)), 2):
        classes[syndrome((1 << i) ^ (1 << j), basis)].append((i, j))
    count = 0
    for edges in classes.values():
        for e, f in combinations(edges, 2):
            if set(e).isdisjoint(f):
                count += 1
    return count


def verify_alias_boundary() -> None:
    counts = {(r, 2): alias_catalogue(r, 2) for r in (3, 4, 5)}
    assert counts[(3, 2)] > 0
    assert counts[(4, 2)] > 0
    assert counts[(5, 2)] == 0
    print("R-394 disjoint pair-alias counts at d=2:", counts)


def main() -> None:
    verify_r3_stress()
    verify_r5_thin_residual()
    verify_alias_boundary()
    print("R-697 Walsh-kernel ledgers: PASS")


if __name__ == "__main__":
    main()

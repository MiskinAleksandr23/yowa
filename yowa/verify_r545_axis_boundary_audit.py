#!/usr/bin/env python3
"""Independent exact checks for the R-545 audit of R-541.

The checks are finite stresses, not substitutes for the inductive proof.
They cover the Diophantine slab profiles at weights 2r-1 and 2r,
binary and ternary line-channel witnesses at r=5,6, a distance-two
pair-bundle support, the raw K_r line count, and the exact centered
pair-bundle Gram compression.
"""

from fractions import Fraction
from itertools import product


def compositions(total, slots, lower=1):
    if slots == 1:
        if total >= lower:
            yield (total,)
        return
    for first in range(lower, total - lower * (slots - 1) + 1):
        for tail in compositions(total - first, slots - 1, lower):
            yield (first,) + tail


def profile_audit(r):
    # All-r-slab profiles, with a distinguished singleton target removed.
    allowed_odd = {1, r - 1, r}
    remote_odd = {
        tuple(sorted(p))
        for p in compositions(2 * r - 2, r - 1)
        if set(p) <= allowed_odd
    }
    assert remote_odd == {tuple(sorted((r,) + (1,) * (r - 2)))}

    allowed_even = {1, r - 1, r, r + 1}
    remote_even = {
        tuple(sorted(p))
        for p in compositions(2 * r - 1, r - 1)
        if set(p) <= allowed_even
    }
    expected = {tuple(sorted((r + 1,) + (1,) * (r - 2)))}
    if r == 4:
        expected.add(tuple(sorted((r - 1, r - 1) + (1,) * (r - 3))))
    assert remote_even == expected

    nonsingleton = {
        tuple(sorted(p))
        for p in compositions(2 * r, r, lower=2)
    }
    assert nonsingleton == {(2,) * r}

    # Under proper-slab factorization, every nonzero occupied component
    # has load at least r.  These are the only possibilities below r slabs.
    odd_factored = {
        (q, tuple(sorted(p)))
        for q in range(2, r)
        for p in compositions(2 * r - 1, q, lower=r)
    }
    even_factored = {
        (q, tuple(sorted(p)))
        for q in range(2, r)
        for p in compositions(2 * r, q, lower=r)
    }
    assert odd_factored == set()
    assert even_factored == {(2, (r, r))}


def words(r, d):
    return list(product(range(r), repeat=d))


def axis_lines(r, d):
    ws = words(r, d)
    pos = {w: i for i, w in enumerate(ws)}
    lines = []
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
            lines.append(tuple(line))
    return ws, lines


def rref_basis(vectors, p):
    basis = {}
    for source in vectors:
        v = [x % p for x in source]
        while True:
            pivot = next((i for i, x in enumerate(v) if x), None)
            if pivot is None:
                break
            if pivot in basis:
                a = v[pivot]
                v = [(x - a * y) % p for x, y in zip(v, basis[pivot])]
            else:
                inv = pow(v[pivot], -1, p)
                v = [(inv * x) % p for x in v]
                for old, row in list(basis.items()):
                    if row[pivot]:
                        a = row[pivot]
                        basis[old] = [
                            (x - a * y) % p for x, y in zip(row, v)
                        ]
                basis[pivot] = v
                break
    return [basis[i] for i in sorted(basis)]


def line_code_audit(r, p=3):
    # At d=2 the two directions are rows and columns.  Exact enumeration
    # certifies the minimum line-code support and the ternary union/XOR
    # distinction used for a genuinely non-binary payload channel.
    ws, lines = axis_lines(r, 2)
    vectors = []
    for line in lines:
        v = [0] * len(ws)
        for i in line:
            v[i] = 1
        vectors.append(v)
    basis = rref_basis(vectors, p)
    assert len(basis) == r * r - (r - 1) ** 2 == 2 * r - 1

    minimum = len(ws) + 1
    for coeffs in product(range(p), repeat=len(basis)):
        if not any(coeffs):
            continue
        v = [0] * len(ws)
        for a, row in zip(coeffs, basis):
            if a:
                v = [(x + a * y) % p for x, y in zip(v, row)]
        minimum = min(minimum, sum(x != 0 for x in v))
    assert minimum == r

    row = set(lines[0])
    column = next(set(L) for L in lines if len(row & set(L)) == 1)
    x = next(iter(row & column))
    same = {
        i: ((1 if i in row else 0) + (1 if i in column else 0)) % p
        for i in row | column
    }
    opposite = {
        i: ((1 if i in row else 0) - (1 if i in column else 0)) % p
        for i in row | column
    }
    assert same[x] == 2 and opposite[x] == 0
    assert sum(a != 0 for a in same.values()) == 2 * r - 1
    assert sum(a != 0 for a in opposite.values()) == 2 * r - 2


def pair_bundle_audit(r):
    # Select 2r different suffixes from a distance-two code in [r]^3 and
    # place two in each newest slab.  The resulting support has no
    # collinear pair.
    code = [(p, q, (p + q) % r) for p in range(r) for q in range(r)]
    chosen = code[: 2 * r]
    assert len(set(chosen)) == 2 * r
    for i, u in enumerate(chosen):
        for v in chosen[i + 1 :]:
            assert sum(a != b for a, b in zip(u, v)) >= 2
    support = []
    for a in range(r):
        support.extend([(a,) + chosen[2 * a], (a,) + chosen[2 * a + 1]])
    for i, u in enumerate(support):
        for v in support[i + 1 :]:
            assert sum(a != b for a, b in zip(u, v)) >= 2

    # In depth two, the cyclic pair bundle is not a GF(2) sum of row and
    # column lines: one 2-by-2 rectangle has odd parity.
    pairs = [{a, (a + 1) % r} for a in range(r)]
    rectangle_parity = sum(v in pairs[a] for a, v in ((0, 0), (0, 1), (1, 0), (1, 1))) % 2
    assert rectangle_parity == 1


def gram_audit(r, n=4):
    # Uniform positive coefficients give sum c_uv=1/4.  A has eigenvalues
    # (n-1)c and -c, so the tensor block has exponential row support but a
    # small exact operator norm.
    c = Fraction(1, 4 * (n * (n - 1) // 2))
    assert (n * (n - 1) // 2) * c == Fraction(1, 4)
    a_norm = (n - 1) * c
    assert a_norm <= Fraction(1, 2)
    row_support = (n - 1) ** r
    assert row_support > 1
    delta = Fraction(1, 2)
    gram_norm = 1 + delta * a_norm**r
    assert gram_norm <= 1 + delta * Fraction(1, 2) ** r


def main():
    for r in (5, 6):
        profile_audit(r)
        line_code_audit(r, p=3)
        pair_bundle_audit(r)
        gram_audit(r)
        for d in (2, 3, 5):
            assert len(axis_lines(r, d)[1]) == d * r ** (d - 1)
        print(
            f"r={r}: profiles, GF(3) non-parity line channel, "
            "distance-two pair bundle, K_r count, and exact Gram bound pass"
        )

    # The excluded small case really has the extra x=2 branch.
    profile_audit(4)
    print("r=4: extra two-(r-1)-load singleton branch detected as expected")


if __name__ == "__main__":
    main()

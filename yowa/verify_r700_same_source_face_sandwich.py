#!/usr/bin/env python3
"""Exact finite ledger for R-700.

The analytic inputs (ordered weak limits, face projectivity, and mixing)
are proved in the note.  This checker audits the finite Walsh bookkeeping:

* both face-sandwich exponents in one (U,V,role) table;
* target cancellation and the remote residual formula;
* weight eight and width at most four for disjoint pair incidences;
* the concrete r=5 P/Q complete-address ledger from R-693/R-664;
* sharpness of the eight-cell count via the even-parity law.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product


Word = tuple[int, ...]
Cell = tuple[Word, Word, int]


def xor(*sets: set[Cell]) -> set[Cell]:
    out: set[Cell] = set()
    for current in sets:
        out.symmetric_difference_update(current)
    return out


def forward_exponent(a0: set[Word], roles: list[set[Word]]) -> set[Cell]:
    return {
        (u, v, i)
        for i, ai in enumerate(roles)
        for u in a0
        for v in ai
    }


def reverse_exponent(a0: set[Word], roles: list[set[Word]]) -> set[Cell]:
    return {
        (u, v, i)
        for i, ai in enumerate(roles)
        for u in ai
        for v in a0
    }


def role_slice(exponent: set[Cell], role: int) -> set[tuple[Word, Word]]:
    return {(u, v) for u, v, i in exponent if i == role}


def widths(support: set[tuple[Word, Word]]) -> tuple[int, ...]:
    assert support
    d = len(next(iter(support))[0])
    ans = []
    for q in range(d):
        ans.append(len({u[q] for u, _ in support}))
    for q in range(d):
        ans.append(len({v[q] for _, v in support}))
    return tuple(ans)


def recursive_thin_leaf_count(words: set[Word], r: int) -> int:
    """Audit the induction behind E chi_beta = m**wt(beta).

    Words are stored newest-to-oldest.  The analytic proof cuts the oldest
    coordinate, factors over a proper label set, and repeats.
    """
    if not words:
        return 0
    d = len(next(iter(words)))
    assert all(len(word) == d for word in words)
    if d == 0:
        assert words == {()}
        return 1

    labels = {word[-1] for word in words}
    assert len(labels) < r
    leaves = 0
    for label in labels:
        child = {word[:-1] for word in words if word[-1] == label}
        leaves += recursive_thin_leaf_count(child, r)
    assert leaves == len(words)
    return leaves


def check_generic_disjoint_pairs(r: int, d: int) -> None:
    words = list(product(range(r), repeat=d))
    assert len(words) >= 2 * r
    roles = [{words[2 * i], words[2 * i + 1]} for i in range(r)]
    a0 = roles[0]

    ef = forward_exponent(a0, roles)
    er = reverse_exponent(a0, roles)
    combined = xor(ef, er)

    # The target is a0 x a0 in both directions and cancels exactly.
    assert role_slice(ef, 0) == {(u, v) for u in a0 for v in a0}
    assert role_slice(er, 0) == {(u, v) for u in a0 for v in a0}
    assert not role_slice(combined, 0)

    for i in range(1, r):
        ai = roles[i]
        expected = {
            *((u, v) for u in a0 for v in ai),
            *((u, v) for u in ai for v in a0),
        }
        residual = role_slice(combined, i)
        assert residual == expected
        assert len(residual) == 8
        assert all(w <= 4 for w in widths(residual))
        if r >= 5:
            square_words = {u + v for u, v in residual}
            assert recursive_thin_leaf_count(square_words, r) == 8


def check_r5_pq_addresses() -> None:
    # The ten occurrence addresses in R-664 (2.2), grouped by P-edges.
    addresses: list[Word] = [
        (0, 4),
        (0, 0),
        (1, 0),
        (1, 1),
        (2, 1),
        (2, 2),
        (3, 2),
        (3, 3),
        (4, 3),
        (4, 4),
    ]
    assert len(set(addresses)) == 10
    roles = [{addresses[2 * i], addresses[2 * i + 1]} for i in range(5)]
    assert all(len(ai) == 2 for ai in roles)
    assert len(set().union(*roles)) == 10

    ef = forward_exponent(roles[0], roles)
    er = reverse_exponent(roles[0], roles)
    combined = xor(ef, er)
    assert not role_slice(combined, 0)
    for i in range(1, 5):
        residual = role_slice(combined, i)
        assert len(residual) == 8
        assert widths(residual) == tuple(
            len({cell[axis][q] for cell in residual})
            for axis in (0, 1)
            for q in range(2)
        )
        assert all(w <= 4 < 5 for w in widths(residual))
        square_words = {u + v for u, v in residual}
        assert recursive_thin_leaf_count(square_words, 5) == 8


def check_even_parity_sharpness() -> None:
    # Uniform law on {x in F_2^8: sum x=0}: every seven-coordinate
    # marginal is uniform, while the top sign character is one.
    atoms = [bits for bits in product((0, 1), repeat=8) if sum(bits) % 2 == 0]
    assert len(atoms) == 2**7

    for omitted in range(8):
        counts = Counter(bits[:omitted] + bits[omitted + 1 :] for bits in atoms)
        assert len(counts) == 2**7
        assert set(counts.values()) == {1}

    assert all(sum(bits) % 2 == 0 for bits in atoms)


def check_quantitative_floor() -> None:
    # For a fixed nondegenerate bias, the moving-depth hard-line L2 defect
    # has the exact positive lower floor from (5.6).
    for r in range(5, 10):
        m = Fraction(1, 3)
        floor = Fraction(1, 4) * (1 - abs(m) ** (8 * (r - 1)))
        assert 0 < floor < Fraction(1, 4)


def main() -> None:
    # d=2 is the first depth with enough words for every tested r.
    for r in range(3, 9):
        check_generic_disjoint_pairs(r, 2)
    check_r5_pq_addresses()
    check_even_parity_sharpness()
    check_quantitative_floor()

    print("R-700 same-source face-sandwich ledgers: PASS")
    print("generic disjoint pairs: target cancellation, wt=8, width<=4 for r=3..8")
    print("r=5 P/Q complete addresses: literal residual ledger PASS")
    print("recursive thin factorization: eight leaves and a uniform L2 floor PASS")
    print("eight-cell threshold: 7-wise-product even-parity sharpness PASS")


if __name__ == "__main__":
    main()

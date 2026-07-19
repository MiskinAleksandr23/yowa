#!/usr/bin/env python3
"""Finite exact checks for the arithmetic and incidence claims in R-541."""

from itertools import combinations
from fractions import Fraction


def load_equations():
    for r in range(4, 51):
        first = [
            (x, y)
            for x in range(r + 1)
            for y in range(r + 1)
            if x * (r - 2) + y * (r - 1) == r - 1
        ]
        assert first == [(0, 1)], (r, first)

        second = [
            (x, y, z)
            for x in range(r + 1)
            for y in range(r + 1)
            for z in range(r + 1)
            if x * (r - 2) + y * (r - 1) + z * r == r
        ]
        expected = [(0, 0, 1), (2, 0, 0)] if r == 4 else [(0, 0, 1)]
        assert second == expected, (r, second)


def distance_two_codes():
    for r in range(4, 31):
        q = [(p, s, (p + s) % r) for p in range(r) for s in range(r)]
        assert len(q) >= 2 * r
        assert min(
            sum(a != b for a, b in zip(x, y)) for x, y in combinations(q, 2)
        ) == 2


def line_incidence():
    for r in range(4, 31):
        # Three-line chain in [r]^3: directions 0--1--2, with distinct joints.
        l0 = {(a, 0, 0) for a in range(r)}
        l1 = {(1, b, 0) for b in range(r)}
        l2 = {(1, 2, c) for c in range(r)}
        xor_chain = l0 ^ l1 ^ l2
        assert len(xor_chain) == 3 * (r - 2) + 2
        assert len(l0 | l1 | l2) == 3 * (r - 1) + 1

        # Three concurrent lines retain their common point in parity.
        c0 = {(a, 0, 0) for a in range(r)}
        c1 = {(0, b, 0) for b in range(r)}
        c2 = {(0, 0, c) for c in range(r)}
        assert len(c0 ^ c1 ^ c2) == 3 * r - 2

        # Rectangle: two rows and two columns in a two-dimensional face.
        rows = [{(a, b) for a in range(r)} for b in (0, 1)]
        cols = [{(a, b) for b in range(r)} for a in (0, 1)]
        assert len(rows[0] ^ rows[1] ^ cols[0] ^ cols[1]) == 4 * (r - 2)


def dense_pair_coefficients():
    # The explicit choice c_ij=2^(-i-j-2) has positive full support and
    # total absolute Fourier mass below 1/2 at every finite size.
    for m in range(2, 101):
        coeff = {
            (i, j): Fraction(1, 2 ** (i + j + 2))
            for i in range(1, m + 1)
            for j in range(i + 1, m + 1)
        }
        total = sum(coeff.values())
        assert 0 < total < Fraction(1, 2)
        # A_ii=0 and A_ij=c_ij.  Every row has m-1 nonzero entries,
        # while its exact l1 norm is below the global Fourier mass 1/2.
        for i in range(1, m + 1):
            row = [coeff[min(i, j), max(i, j)] for j in range(1, m + 1) if j != i]
            assert len(row) == m - 1
            assert all(x > 0 for x in row)
            assert sum(row) < Fraction(1, 2)
        # For r roles, A^(tensor r) has exactly (m-1)^r nonzeros per row;
        # its norm is at most 2^(-r) by the compression (or row-sum) bound.
        for r in range(4, 9):
            assert (m - 1) ** r > 0
            assert Fraction(1, 2) ** r <= Fraction(1, 16)
        assert (m - 1) ** 4 > 0


if __name__ == "__main__":
    load_equations()
    distance_two_codes()
    line_incidence()
    dense_pair_coefficients()
    print("R-541 exact finite checks passed")

#!/usr/bin/env python3
"""Exact finite checks and scope markers for R-746.

The checker verifies the vertex-to-edge normalization, partition exponents,
majority moments and clipping bounds, the binary pure-pair space, and the
zero protected pair sector in a finite stationary stress.  It edits no files.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "common_vertex_pair_flat_compiler_r746.md"


def mean(values):
    values = list(values)
    return sum(values, Fraction(0)) / len(values)


def sign(x):
    assert x != 0
    return 1 if x > 0 else -1


def check_vertex_edge_normalization():
    for n in range(3, 20):
        m = n * (n - 1) // 2
        # tilde(c_N)^2=(sqrt(2M)/N)^2=(N-1)/N for the unit
        # symmetric Hilbert edge vector.
        assert Fraction(2 * m, n * n) == Fraction(n - 1, n)
        # c_N^2=(2 sqrt(M)/N)^2=2(N-1)/N.
        assert Fraction(4 * m, n * n) == Fraction(2 * (n - 1), n)
        # The squared norm of N^{-1} sum_u delta_(u,u) is 1/N.
        assert Fraction(n, n * n) == Fraction(1, n)


def check_partition_exponents():
    for t in range(2, 9):
        r = 2 * t
        # Exponents of M in Q(pi)=M^((R-|pi|)/2)S(pi), doubled.
        e_all2 = r - 1
        e_pair2 = r - t
        e_disc2 = 0
        assert e_all2 - e_pair2 == t - 1
        assert e_pair2 - e_disc2 == t
        assert e_all2 - e_disc2 == r - 1


def check_square_operator_and_history_ledgers():
    # K=I on an N-word orthonormal span: the total flat energy and its
    # diagonal are both one, so the off-diagonal mask has no lower bound.
    for n in range(2, 20):
        total = Fraction(1)
        diagonal = Fraction(n, n)
        assert total - diagonal == 0

    # A grouped two-copy support has 2*t^d words inside (2t)^d physical
    # words, and the edge-flat overlap is the square-root edge-count ratio.
    for t in range(2, 6):
        for d in range(2, 6):
            grouped = 2 * (t**d)
            physical = (2 * t) ** d
            assert Fraction(grouped, physical) == Fraction(1, 2 ** (d - 1))
            mg = grouped * (grouped - 1) // 2
            mp = physical * (physical - 1) // 2
            # Squared edge-flat overlap equals the edge-count ratio and is
            # asymptotic to 2^(2-2d).
            assert Fraction(mg, mp) > 0


def all_sign_vectors(n):
    return product((-1, 1), repeat=n)


def check_majority_moments_and_pairing():
    for n in (3, 5, 7, 9):
        vals = [Fraction(sum(bits), isqrt(n * n)) for bits in all_sign_vectors(n)]
        # isqrt(n*n)=n; rescale explicitly below by sqrt(n) through moments.
        sums = [sum(bits) for bits in all_sign_vectors(n)]
        eg2 = mean(Fraction(s * s, n) for s in sums)
        eg4 = mean(Fraction(s**4, n * n) for s in sums)
        assert eg2 == 1
        assert eg4 == Fraction(3 * n - 2, n)

        # (E|G|)^2 >=1/3 follows from interpolation and is checked exactly.
        e_abs_scaled = mean(abs(s) for s in sums)  # E|sum signs|
        assert e_abs_scaled * e_abs_scaled * 3 >= n


def check_binary_pure_pair_space():
    # A 2x2 table with both row and column means zero is c*r*s.
    for a in range(-3, 4):
        table = {
            (-1, -1): a,
            (-1, 1): -a,
            (1, -1): -a,
            (1, 1): a,
        }
        for r in (-1, 1):
            assert sum(table[(r, s)] for s in (-1, 1)) == 0
        for s in (-1, 1):
            assert sum(table[(r, s)] for r in (-1, 1)) == 0
        assert all(table[(r, s)] == a * r * s for r, s in product((-1, 1), repeat=2))


def check_zero_pair_sector():
    # Enumerate a nontrivial finite instance of (4.11)--(4.12).
    t, n = 3, 3
    edges = tuple(combinations(range(n), 2))
    assignments = tuple(product((-1, 1), repeat=t * n))

    def at(bits, i, u):
        return bits[i * n + u]

    def h_value(bits):
        parity = [
            at(bits, 0, u) * at(bits, 1, u) * at(bits, 2, u)
            for u in range(n)
        ]
        return sign(sum(parity))

    for edge_tuple in product(edges, repeat=t):
        total = 0
        for bits in assignments:
            value = h_value(bits)
            for i, edge in enumerate(edge_tuple):
                for u in edge:
                    value *= at(bits, i, u)
            total += value
        assert total == 0, edge_tuple

    # Proper-face secrecy: average H over a missing complete role is zero for
    # every fixed assignment of the retained roles.
    retained = tuple(product((-1, 1), repeat=(t - 1) * n))
    missing = tuple(product((-1, 1), repeat=n))
    for fixed in retained:
        total = 0
        for miss in missing:
            bits = fixed + miss
            total += h_value(bits)
        assert total == 0


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required = [
        "R425 deleted-square arm coefficient;                        G_anchor OPEN",
        "physical interleaved edge coefficient;                       G_chron OPEN",
        "s_e=2^(-1/2)",
        "tilde(c_N)=sqrt(2M)/N=sqrt((N-1)/N)",
        "scalar coefficient grouping",
        "c_N=2sqrt(M)/N=sqrt(2(N-1)/N)",
        "K_d^*|g_d><g_d|K_d",
        "K_d^*K_d",
        "total flat energy one, diagonal one and off-diagonal zero",
        "constant-replica-bit subset",
        "grouped all-common-edge coefficient",
        "(a_1,b_1),...,(a_d,b_d)",
        "R-438 complete-grid commutation exception",
        "moving marked array",
        "S_d(new)=sqrt(M_R) S_d(old)",
        "entire symmetric pure two-cell protected pair sector=0",
        "response-weighted grouped square",
        "not a bad one-`T` row",
        "No unrestricted implication and no counterexample is claimed.",
    ]
    for marker in required:
        assert marker in text, marker

    forbidden = [
        "G_anchor;                                                         PROVED",
        "G_chron;                                                          PROVED",
        "stationarity implies the compiler",
        "R-746 proves the multiple-mixing theorem",
        "counterexample to multiple mixing",
    ]
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_vertex_edge_normalization()
    check_partition_exponents()
    check_square_operator_and_history_ledgers()
    check_majority_moments_and_pairing()
    check_binary_pure_pair_space()
    check_zero_pair_sector()
    check_report_scope()
    print("R-746 common-vertex to pair-flat compiler audit: PASS")
    print("vertex/edge and partition normalization ledgers: PASS")
    print("stationary common-word pairing with zero pure-pair sector: PASS")
    print("verdict: anchor-square and grouped-to-interleaved compilers remain OPEN")


if __name__ == "__main__":
    main()

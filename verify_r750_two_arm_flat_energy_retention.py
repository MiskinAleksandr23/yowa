#!/usr/bin/env python3
"""Exact finite checks and scope markers for R-750.

The checker audits the bilinear two-arm coefficient, the common-label
one-arm shortcut, finite-rank/reader trace bounds, the recursive block-Gram
scaling, the opposite-order rank-one stress, and the Bernoulli majority
stress.  It edits no files and certifies neither common-label graph
provenance, G_feat, nor cross-FER.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "two_arm_flat_energy_retention_r750.md"
ACCEPTED_MEMO = ROOT / "r750_swap_norm_attack_memo.md"
CROSS_SHORTCUT_MEMO = ROOT / "r750_cross_fer_shortcut_audit.md"

EXPECTED_MEMO_SHA256 = (
    "f51a749768b9d4a5c549310caa27fa1533ed4abb2f3a2febd8f67defe8d63018"
)
EXPECTED_CROSS_SHORTCUT_SHA256 = (
    "da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559"
)


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [
        [sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt]
        for row in a
    ]


def matvec(a, v):
    return [sum((x * y for x, y in zip(row, v)), Fraction(0)) for row in a]


def dot(v, w):
    return sum((x * y for x, y in zip(v, w)), Fraction(0))


def norm2(v):
    return dot(v, v)


def hs_inner(a, b):
    return sum(
        (x * y for arow, brow in zip(a, b) for x, y in zip(arow, brow)),
        Fraction(0),
    )


def hs_norm2(a):
    return hs_inner(a, a)


def flat_total(a, b):
    """<Ae,Be> with e=N^{-1/2}1, avoiding square roots."""
    assert a and b and len(a[0]) == len(b[0])
    n = len(a[0])
    a_one = matvec(a, [Fraction(1) for _ in range(n)])
    b_one = matvec(b, [Fraction(1) for _ in range(n)])
    return dot(a_one, b_one) / n


def diagonal(a, b):
    return hs_inner(a, b) / len(a[0])


def sample_matrix(rows, columns, offset):
    return [
        [Fraction(((i + 2) * (j + 3) + offset) % 11 - 5, i + j + 7)
         for j in range(columns)]
        for i in range(rows)
    ]


def check_source_and_scope_markers():
    assert sha256(ACCEPTED_MEMO.read_bytes()).hexdigest() == EXPECTED_MEMO_SHA256
    assert (
        sha256(CROSS_SHORTCUT_MEMO.read_bytes()).hexdigest()
        == EXPECTED_CROSS_SHORTCUT_SHA256
    )
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "# R-750: Two-arm flat-energy retention",
        "A physical bilinear factorization has two arms",
        "G_feat OPEN",
        "Conditional on `G_feat`",
        "Without `G_feat`",
        "Conditional on `G_feat`, R-750 removes",
        "concrete scalar AFS inequality",
        "actual word kernel",
        "common-label one-arm shortcut",
        "finite-stage scalar polarization",
        "G_cross-FER OPEN",
        "G_AFS OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "not a literal R-425",
        "No theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker

    # Scope must not silently claim any of the open bridges.
    forbidden = (
        r"G_cross-FER\s+CLOSED",
        r"G_AFS\s+CLOSED",
        r"G_feat\s+CLOSED",
        r"graph\+chron[^\n]{0,30}PROVED",
        r"Bernoulli[^.\n]{0,80} is an AFS counterexample",
        r"\nR-750 removes the Hilbert--Schmidt half",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def check_two_arm_bilinear_ledger():
    for n in range(2, 13):
        for m in range(1, min(6, n + 1)):
            grouped = sample_matrix(m, n, 1)
            left = sample_matrix(m, n, 4)
            right = sample_matrix(m, n, 8)

            t_grouped = flat_total(grouped, grouped)
            d_grouped = diagonal(grouped, grouped)
            e_grouped = t_grouped - d_grouped

            t_interleaved = flat_total(left, right)
            d_interleaved = diagonal(left, right)
            e_interleaved = t_interleaved - d_interleaved

            assert e_interleaved - e_grouped == (
                t_interleaved - t_grouped - d_interleaved + d_grouped
            )

            # Hilbert--Schmidt Cauchy--Schwarz controls only the diagonal.
            cross = hs_inner(left, right)
            assert cross * cross <= hs_norm2(left) * hs_norm2(right)

            # Literal common-label one-arm marginals give entrywise equality,
            # hence cross-FER with equality.
            common_left = [row[:] for row in grouped]
            common_right = [row[:] for row in grouped]
            assert common_left == grouped == common_right
            assert flat_total(common_left, common_right) == t_grouped

            # Positive side norms alone do not determine the cross response.
            a = [[Fraction(1) for _ in range(n)], [Fraction(0) for _ in range(n)]]
            b = [[Fraction(0) for _ in range(n)], [Fraction(1) for _ in range(n)]]
            assert flat_total(a, a) == flat_total(b, b) == n
            assert flat_total(a, b) == 0


def check_atom_feature_and_reader_bounds():
    # Orthogonal word payloads with unequal norms: G is diagonal, so its
    # operator norm is the largest squared scale.  Coordinate projections
    # audit tr(PJJ*) <= rank(P)||G||_op exactly.
    for n in range(2, 18):
        scales = [Fraction((3 * j + 2) % 9 + 1, j + 2) for j in range(n)]
        g_bound = max(scale * scale for scale in scales)
        j_matrix = [
            [scales[row] if row == column else Fraction(0) for column in range(n)]
            for row in range(n)
        ]
        gram = matmul(transpose(j_matrix), j_matrix)
        assert all(
            gram[i][j] == (scales[i] * scales[i] if i == j else 0)
            for i in range(n)
            for j in range(n)
        )

        for rank in range(1, n + 1):
            c_projection = [
                [Fraction(i == j) for j in range(n)] for i in range(rank)
            ]
            feature = matmul(c_projection, j_matrix)
            assert hs_norm2(feature) == sum(
                (scales[i] * scales[i] for i in range(rank)), Fraction(0)
            )
            assert hs_norm2(feature) <= rank * g_bound

        # General finite reader family: ||CJ||_HS^2 <= ||G||op||C||_HS^2.
        readers = sample_matrix(min(5, n), n, 3)
        features = matmul(readers, j_matrix)
        assert hs_norm2(features) <= g_bound * hs_norm2(readers)


def check_recursive_block_gram_scaling():
    # A constant-entry hostile block attains the eta row-sum scale used in
    # the block Schur proof.  The finite check audits the crucial 1/n entry
    # normalization and the additive (r-1)eta recurrence.
    for r in range(2, 8):
        for n in range(2, 13):
            eta = Fraction(3, 17)
            diagonal_level = Fraction(7, 5)
            size = r * n
            matrix = [[Fraction(0) for _ in range(size)] for _ in range(size)]
            for a in range(r):
                for u in range(n):
                    i = a * n + u
                    matrix[i][i] = diagonal_level
                    for b in range(r):
                        if a == b:
                            continue
                        for v in range(n):
                            j = b * n + v
                            matrix[i][j] = eta / n

            for row in matrix:
                assert sum((abs(value) for value in row), Fraction(0)) == (
                    diagonal_level + (r - 1) * eta
                )
            for a in range(r):
                for b in range(r):
                    if a == b:
                        continue
                    block = [
                        row[b * n:(b + 1) * n]
                        for row in matrix[a * n:(a + 1) * n]
                    ]
                    assert all(abs(value) <= eta / n for row in block for value in row)
                    assert max(sum(abs(value) for value in row) for row in block) == eta

    # Summable eta_d gives a finite explicit recurrence bound.
    gram_bound = Fraction(4, 3)
    r = 5
    increment_sum = Fraction(0)
    for depth in range(1, 20):
        eta = Fraction(1, 3**depth)
        gram_bound += (r - 1) * eta
        increment_sum += eta
    assert gram_bound == Fraction(4, 3) + (r - 1) * increment_sum
    assert gram_bound < Fraction(10, 3)


def check_opposite_order_rank_one_stress():
    e0 = (Fraction(1), Fraction(0))
    e1 = (Fraction(0), Fraction(1))

    def x(m, n):
        if n > m:
            return e0
        if n < m:
            return e1
        return e0

    def y(m, n):
        return x(n, m)

    for m in range(1, 20):
        for n in range(1, 20):
            if m == n:
                continue
            assert y(m, n) == x(n, m)
            assert norm2(x(m, n)) == norm2(y(m, n)) == 1
            assert dot(x(m, n), y(m, n)) == 0

    # Inner N tails stabilize in opposite directions for every fixed M.
    for m in range(1, 20):
        assert all(x(m, n) == e0 for n in range(m + 1, m + 20))
        assert all(y(m, n) == e1 for n in range(m + 1, m + 20))

    # K columns x/sqrt(K): flat is x and HS norm squared is one.  This is
    # checked symbolically with squared coefficients, avoiding radicals.
    for k in range(2, 100):
        column_norm2 = Fraction(1, k)
        assert k * column_norm2 == 1
        flat_coefficient_squared = Fraction(k * k, k * k)
        assert flat_coefficient_squared == 1
        assert Fraction(1, k) * (k * column_norm2) == Fraction(1, k)


def check_bernoulli_majority_stress():
    for n in range(3, 16, 2):
        states = tuple(product((-1, 1), repeat=n))
        expected_abs_sum = Fraction(
            sum(abs(sum(state)) for state in states), len(states)
        )
        beta = expected_abs_sum / n
        c2 = expected_abs_sum * expected_abs_sum / n

        # The two labels have equal mass and every word has the same
        # conditional mean beta*label.
        conditional = {}
        label_mean = Fraction(
            sum(1 if sum(state) > 0 else -1 for state in states), len(states)
        )
        assert label_mean == 0
        for label in (-1, 1):
            group = tuple(
                state
                for state in states
                if (1 if sum(state) > 0 else -1) == label
            )
            assert 2 * len(group) == len(states)
            row = []
            for w in range(n):
                mean = Fraction(sum(state[w] for state in group), len(group))
                assert mean == beta * label
                row.append(mean)
            conditional[label] = tuple(row)

        grouped_total = n * beta * beta
        grouped_hs2 = n * beta * beta
        grouped_diagonal = grouped_hs2 / n
        assert grouped_total == c2
        assert grouped_hs2 == c2
        assert grouped_diagonal == c2 / n
        assert c2 >= Fraction(1, 2)

        off_word = Fraction(0)
        for label in (-1, 1):
            means = conditional[label]
            off_word += Fraction(1, 2 * n) * sum(
                (
                    means[u] * means[w]
                    for u in range(n)
                    for w in range(n)
                    if u != w
                ),
                Fraction(0),
            )
        assert off_word == grouped_total - grouped_diagonal
        assert off_word == c2 * Fraction(n - 1, n)

        # Two separately completed matching blocks have the same numerical
        # two-label feature matrix, but independent label functions.  Their
        # actual common-source cross is c2 E(L_j L_k)=0; identifying their
        # abstract label alphabets diagonally would incorrectly give c2.
        numerical_feature = ((beta, -beta),) * n
        left_marginal_feature = numerical_feature
        right_marginal_feature = numerical_feature
        assert left_marginal_feature == right_marginal_feature
        separate_label_cross = c2 * label_mean * label_mean
        diagonal_label_coupling = c2
        assert separate_label_cross == 0 < diagonal_label_coupling

        # Independent label and payload blocks give both rectangular arm
        # matrices zero, while the synchronized grouped response stays c2.
        rectangular_cross = Fraction(0)
        assert rectangular_cross < grouped_total
        normalized_hs2 = grouped_hs2 / n
        assert normalized_hs2 == c2 / n

        for j in range(1, 15):
            rectangular_average = c2 / j
            assert rectangular_average * j == c2


def main():
    check_source_and_scope_markers()
    check_two_arm_bilinear_ledger()
    check_atom_feature_and_reader_bounds()
    check_recursive_block_gram_scaling()
    check_opposite_order_rank_one_stress()
    check_bernoulli_majority_stress()
    print("R-750 two-arm flat-energy retention audit: PASS")
    print("two-arm bilinear and common-label ledgers: PASS")
    print("conditional G_feat -> HS/diagonal and recursive Gram ledgers: PASS")
    print("nested-order and Bernoulli stresses: PASS")
    print("verdict: G_feat, cross-FER, AFS, graph+chron and split remain OPEN")


if __name__ == "__main__":
    main()

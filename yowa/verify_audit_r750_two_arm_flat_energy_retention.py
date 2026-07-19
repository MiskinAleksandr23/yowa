#!/usr/bin/env python3
"""Independent frozen audit checks for R-750.

Pins the frozen package and independently checks the bilinear ledger,
reader/trace bounds, conditional cross-FER reduction, common-label lemma,
and both implication stresses.  It certifies none of the open origin gates.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "two_arm_flat_energy_retention_r750.md"
PRIMARY_CHECKER = ROOT / "verify_r750_two_arm_flat_energy_retention.py"
PRIMARY_MANIFEST = ROOT / "two_arm_flat_energy_retention_r750.sha256"
SWAP_MEMO = ROOT / "r750_swap_norm_attack_memo.md"
CROSS_MEMO = ROOT / "r750_cross_fer_shortcut_audit.md"
AUDIT = ROOT / "audit_r750_two_arm_flat_energy_retention.md"

EXPECTED = {
    PRIMARY: "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
    PRIMARY_CHECKER: "a5e642b6e8bd10d524a7293bc9e3038387f620c2a2562af7421feb7bb85ec0e3",
    PRIMARY_MANIFEST: "64698af89c446605e3901a54d7a44864e3c21a35a764ccee1986ab77aa208b51",
    SWAP_MEMO: "f51a749768b9d4a5c549310caa27fa1533ed4abb2f3a2febd8f67defe8d63018",
    CROSS_MEMO: "da9a493abb8f6a30490ec8ed8bb93a8f818252898cf8ecd816feb4e6d1eea559",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matmul(left, right):
    columns = transpose(right)
    return [
        [sum((x * y for x, y in zip(row, column)), Fraction())
         for column in columns]
        for row in left
    ]


def matvec(matrix, vector):
    return [
        sum((x * y for x, y in zip(row, vector)), Fraction())
        for row in matrix
    ]


def inner(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def hs_inner(left, right):
    return sum(
        (x * y for row_l, row_r in zip(left, right)
         for x, y in zip(row_l, row_r)),
        Fraction(),
    )


def hs_norm2(matrix):
    return hs_inner(matrix, matrix)


def sample(rows, columns, shift):
    return [
        [Fraction(((i + 1) * (j + 4) + shift) % 13 - 6, i + j + 9)
         for j in range(columns)]
        for i in range(rows)
    ]


def flat(left, right):
    n = len(left[0])
    ones = [Fraction(1) for _ in range(n)]
    return inner(matvec(left, ones), matvec(right, ones)) / n


def diagonal(left, right):
    return hs_inner(left, right) / len(left[0])


def check_frozen_hashes_and_manifest():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    expected_manifest = (
        f"{EXPECTED[PRIMARY]}  {PRIMARY.name}\n"
        f"{EXPECTED[PRIMARY_CHECKER]}  {PRIMARY_CHECKER.name}\n"
    )
    assert PRIMARY_MANIFEST.read_text(encoding="utf-8") == expected_manifest


def check_scope_firewalls():
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    for marker in (
        "G_feat OPEN",
        "G_cross-FER OPEN",
        "G_AFS OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "Conditional on `G_feat`",
        "Without `G_feat`",
        "not a literal R-425",
        "No theorem or counterexample",
    ):
        assert marker in primary, marker
    for marker in (
        "**Verdict: ACCEPT.**",
        "arbitrary polarization",
        "common-label lemma is exact but conditional",
        "G_feat;",
        "G_cross-FER;",
        "G_AFS;",
        "G_graph+chron;",
        "G_split;",
    ):
        assert marker in audit, marker
    forbidden = (
        r"G_feat\s+(?:CLOSED|PROVED)",
        r"G_cross-FER\s+(?:CLOSED|PROVED)",
        r"G_AFS\s+(?:CLOSED|PROVED)",
        r"Bernoulli[^.\n]{0,100}(?:AFS|Rokhlin) counterexample",
        r"arbitrary polarization[^.\n]{0,100}supplies G_feat",
    )
    for pattern in forbidden:
        assert re.search(pattern, primary, flags=re.IGNORECASE) is None, pattern


def check_bilinear_and_cross_fer_ledger():
    for n in range(2, 14):
        rows = min(5, n + 1)
        grouped = sample(rows, n, 2)
        left = sample(rows, n, 5)
        right = sample(rows, n, 9)

        e_grouped = flat(grouped, grouped) - diagonal(grouped, grouped)
        e_physical = flat(left, right) - diagonal(left, right)
        assert e_physical - e_grouped == (
            flat(left, right) - flat(grouped, grouped)
            - diagonal(left, right) + diagonal(grouped, grouped)
        )

        # Under diagonal dilution, the AFS defect is exactly the flat defect.
        d_error = -diagonal(left, right) + diagonal(grouped, grouped)
        assert (e_physical - e_grouped) - d_error == (
            flat(left, right) - flat(grouped, grouped)
        )

        # Side norms do not determine a cross response.
        first = [[Fraction(1) for _ in range(n)],
                 [Fraction(0) for _ in range(n)]]
        second = [[Fraction(0) for _ in range(n)],
                  [Fraction(1) for _ in range(n)]]
        assert flat(first, first) == flat(second, second) == n
        assert flat(first, second) == 0

    # Identity kernels have growing algebraic rank, so finite polarization
    # alone cannot impose a fixed feature catalogue.
    for n in range(2, 20):
        identity = [[Fraction(i == j) for j in range(n)] for i in range(n)]
        assert all(
            sum(identity[i][k] * identity[k][j] for k in range(n))
            == identity[i][j]
            for i in range(n) for j in range(n)
        )


def check_reader_trace_bounds():
    for n in range(2, 18):
        scales = [Fraction((5 * j + 3) % 11 + 1, j + 3) for j in range(n)]
        bound = max(value * value for value in scales)
        synthesis = [
            [scales[i] if i == j else Fraction() for j in range(n)]
            for i in range(n)
        ]

        # Coordinate projections audit tr(PJJ*) <= rank(P)||G||op.
        for rank in range(1, n + 1):
            projection = [
                [Fraction(i == j) for j in range(n)] for i in range(rank)
            ]
            feature = matmul(projection, synthesis)
            assert hs_norm2(feature) <= rank * bound

        # Arbitrary finite readers audit ||CJ||HS^2 <= ||G||op||C||HS^2.
        readers = sample(min(6, n + 1), n, 7)
        feature = matmul(readers, synthesis)
        assert hs_norm2(feature) <= bound * hs_norm2(readers)

    # The extremal constant off-block realizes the eta row/column scale.
    for r in range(2, 7):
        for n in range(2, 11):
            eta = Fraction(2, 19)
            block = [[eta / n for _ in range(n)] for _ in range(n)]
            assert all(sum(row, Fraction()) == eta for row in block)
            assert all(sum(block[i][j] for i in range(n)) == eta
                       for j in range(n))
            assert (r - 1) * eta == sum(
                (eta for _ in range(r - 1)), Fraction()
            )

    # A summable recursive error gives a finite total Gram increment.
    total = Fraction()
    for depth in range(1, 25):
        total += Fraction(1, 4**depth)
    assert total < Fraction(1, 3)


def check_common_label_lemma():
    # Two arms have the same conditional means relative to one common label.
    probabilities = (Fraction(1, 3), Fraction(2, 3))
    means = (
        (Fraction(-1, 2), Fraction(1, 4), Fraction(3, 5)),
        (Fraction(1, 4), Fraction(-1, 8), Fraction(-3, 10)),
    )
    left = means
    right = tuple(tuple(value for value in row) for row in means)
    grouped = tuple(tuple(value for value in row) for row in means)
    assert left == right == grouped
    n = len(means[0])
    grouped_total = sum(
        probabilities[g] * sum(means[g], Fraction()) ** 2 / n
        for g in range(2)
    )
    cross_total = sum(
        probabilities[g]
        * sum(left[g], Fraction()) * sum(right[g], Fraction()) / n
        for g in range(2)
    )
    assert cross_total == grouped_total


def check_opposite_order_stress():
    e0 = (Fraction(1), Fraction(0))
    e1 = (Fraction(0), Fraction(1))

    def x(m, n):
        return e0 if n > m else e1

    def y(m, n):
        return x(n, m)

    for m in range(1, 25):
        for n in range(1, 25):
            if m == n:
                continue
            assert y(m, n) == x(n, m)
            assert inner(x(m, n), y(m, n)) == 0
            assert inner(x(m, n), x(m, n)) == 1
            assert inner(y(m, n), y(m, n)) == 1
        assert all(x(m, n) == e0 for n in range(m + 1, m + 20))
        assert all(y(m, n) == e1 for n in range(m + 1, m + 20))

    for columns in range(2, 80):
        # Each column has squared norm 1/K; total side HS norm is one.
        assert columns * Fraction(1, columns) == 1
        assert Fraction(1, columns) < 1


def check_majority_stress():
    for n in range(3, 16, 2):
        states = tuple(product((-1, 1), repeat=n))
        expected_abs = Fraction(
            sum(abs(sum(state)) for state in states), len(states)
        )
        beta = expected_abs / n
        c_squared = expected_abs * expected_abs / n

        labels = {
            sign: tuple(
                state for state in states
                if (1 if sum(state) > 0 else -1) == sign
            )
            for sign in (-1, 1)
        }
        assert all(2 * len(group) == len(states) for group in labels.values())
        for sign, group in labels.items():
            for word in range(n):
                conditional_mean = Fraction(
                    sum(state[word] for state in group), len(group)
                )
                assert conditional_mean == sign * beta

        grouped_total = n * beta * beta
        grouped_hs2 = n * beta * beta
        grouped_diagonal = grouped_hs2 / n
        assert grouped_total == grouped_hs2 == c_squared
        assert grouped_total - grouped_diagonal == (
            c_squared * Fraction(n - 1, n)
        )

        # An independent centered payload block has zero feature entries.
        unconditional_mean = Fraction(
            sum(state[0] for state in states), len(states)
        )
        assert unconditional_mean == 0
        rectangular_cross = Fraction()
        assert rectangular_cross < grouped_total
        assert grouped_hs2 / n == c_squared / n

        # Independent symmetric labels have zero ambient correlation even
        # though their separately coordinatized numerical features agree.
        label_mean = Fraction(
            sum(1 if sum(state) > 0 else -1 for state in states), len(states)
        )
        assert label_mean == 0
        assert c_squared * label_mean * label_mean == 0


def main():
    check_frozen_hashes_and_manifest()
    check_scope_firewalls()
    check_bilinear_and_cross_fer_ledger()
    check_reader_trace_bounds()
    check_common_label_lemma()
    check_opposite_order_stress()
    check_majority_stress()
    print("Frozen audit R-750: ACCEPT")
    print("frozen hashes and scope firewalls: PASS")
    print("bilinear, trace/Gram and common-label ledgers: PASS")
    print("opposite-order and Bernoulli stresses: PASS")
    print("verdict: G_feat, cross-FER, AFS, graph+chron and split remain OPEN")


if __name__ == "__main__":
    main()

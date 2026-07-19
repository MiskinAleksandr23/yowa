#!/usr/bin/env python3
"""Exact finite shadows for R-857.

The checker verifies:

* balanced binary pure-top kernels of growing Schmidt rank and trace-one
  covariance;
* the literal relative-packet identity
  Z_i^* Z_k=M_(U^-a_i f) U^(d_i-d_k) M_(U^-a_k f);
* a concrete row family with simultaneous original-time and packet-time
  separation;
* the Bernoulli-Walsh collision firewall
  M_f U^n M_f -> |f><f| on every fixed finite catalogue;
* exact cylinder disjointness showing why an iid joining firewall cannot be
  a separated graph cluster of its Bernoulli marginal.

It does not prove the all-separated trace-class release, turn the collision
firewall into a graph counterexample, or prove threefold/multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r857_graph_origin_equality_algebraic_exposure_attack.md"

PINNED = {
    "minimal_threefold_graph_origin_audited_r819.sha256":
        "8c755768b8c791a4d946a2169f3679920b012707e10d86452d900fc7c33821c0",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "graph_origin_protected_feature_elimination_audited_r838.sha256":
        "31e0b0781f7b314a70e68ea4999f0882819a731be59590ad1465befe937bedbc",
    "abstract_attainment_exposure_audited_r852.sha256":
        "413c8728a9cbccb9cd87b1add5b661cbbccadd10f5e58dc3cfcb21ad4cfe7600",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def matrix_rank(matrix) -> int:
    rows = [list(map(F, row)) for row in matrix]
    if not rows:
        return 0
    row_count = len(rows)
    column_count = len(rows[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(pivot_row, row_count)
             if rows[row][column]),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][column]
        rows[pivot_row] = [entry / scale for entry in rows[pivot_row]]
        for row in range(row_count):
            if row == pivot_row or not rows[row][column]:
                continue
            scale = rows[row][column]
            rows[row] = [
                entry - scale * pivot_entry
                for entry, pivot_entry in zip(rows[row], rows[pivot_row])
            ]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matmul(left, right):
    right_t = transpose(right)
    return [
        [sum(a * b for a, b in zip(row, column)) for column in right_t]
        for row in left
    ]


def half_circle_matrix(size: int):
    assert size % 2 == 0
    return [
        [1 if (left + right) % size < size // 2 else -1
         for right in range(size)]
        for left in range(size)
    ]


def check_infinite_rank_finite_shadows() -> None:
    """Finite circle shadows have growing rank and trace-one A*A."""
    previous_rank = 0
    for size in range(4, 22, 2):
        kernel = half_circle_matrix(size)
        assert all(sum(row) == 0 for row in kernel)
        assert all(
            sum(kernel[row][column] for row in range(size)) == 0
            for column in range(size)
        )
        rank = matrix_rank(kernel)
        assert rank == size // 2
        assert rank > previous_rank
        previous_rank = rank

        # In normalized L2, the operator matrix is kernel/size.
        operator = [
            [F(entry, size) for entry in row]
            for row in transpose(kernel)
        ]
        covariance = matmul(transpose(operator), operator)
        assert covariance == transpose(covariance)
        assert sum(covariance[index][index] for index in range(size)) == 1
        assert matrix_rank(covariance) == rank

        for vector in (
                [F(1) for _ in range(size)],
                [F(index - size // 2) for index in range(size)],
                [F((-1) ** index) for index in range(size)]):
            image = [
                sum(operator[row][column] * vector[column]
                    for column in range(size))
                for row in range(size)
            ]
            quadratic = sum(
                vector[row] * covariance[row][column] * vector[column]
                for row in range(size)
                for column in range(size)
            )
            assert quadratic == sum(entry * entry for entry in image)
            assert quadratic >= 0

        ones = [F(1) for _ in range(size)]
        assert all(
            sum(operator[row][column] * ones[column]
                for column in range(size)) == 0
            for row in range(size)
        )


def shift(array, exponent: int):
    size = len(array)
    return [array[(index + exponent) % size] for index in range(size)]


def multiply(left, right):
    return [a * b for a, b in zip(left, right)]


def z_packet(f, u, a: int, b: int):
    d = b - a
    return multiply(shift(f, -b), shift(u, -d))


def z_adjoint_packet(f, u, a: int, b: int):
    d = b - a
    # Real finite shadow of Y_j=M_(U^-a f)U^d.
    return multiply(shift(f, -a), shift(u, d))


def check_relative_packet_identity() -> None:
    size = 29
    f = [1 if (7 * index + 3) % 11 < 5 else -1 for index in range(size)]
    u = [((index * index + 2 * index + 5) % 13) - 6 for index in range(size)]
    rows = ((3, 11), (-7, 9), (8, -10), (12, 4))
    for a_i, b_i in rows:
        for a_k, b_k in rows:
            d_i = b_i - a_i
            d_k = b_k - a_k
            direct = z_adjoint_packet(
                f,
                z_packet(f, u, a_k, b_k),
                a_i,
                b_i,
            )
            formula = multiply(
                shift(f, -a_i),
                shift(multiply(shift(f, -a_k), u), d_i - d_k),
            )
            assert direct == formula


def minimum_pair_gap(values) -> int:
    return min(
        abs(values[left] - values[right])
        for left in range(len(values))
        for right in range(left + 1, len(values))
    )


def check_all_address_separation() -> None:
    # a_j=10^j, b_j=3*10^j, d_j=2*10^j.
    # Pair row j with row j+1; every original and packet gap grows.
    old_original_gap = 0
    old_packet_gap = 0
    for index in range(2, 9):
        scale = 10 ** index
        next_scale = 10 ** (index + 1)
        a_i, b_i = scale, 3 * scale
        a_k, b_k = next_scale, 3 * next_scale
        d_i, d_k = b_i - a_i, b_k - a_k
        original_gap = minimum_pair_gap((a_i, b_i, a_k, b_k))
        packet_gap = minimum_pair_gap((-b_i, -d_i, -b_k, -d_k))
        assert original_gap > old_original_gap
        assert packet_gap > old_packet_gap
        old_original_gap = original_gap
        old_packet_gap = packet_gap


def symmetric_difference(*sets):
    result = set()
    for current in sets:
        result ^= set(current)
    return frozenset(result)


def translate_set(values, amount: int):
    return frozenset(value + amount for value in values)


def walsh_matrix_coefficient(left, right, n: int) -> int:
    """<chi_left, M_f U^n M_f chi_right>, f=chi_{0}."""
    output_support = symmetric_difference(
        {0},
        translate_set(symmetric_difference({0}, right), n),
    )
    return int(frozenset(left) == output_support)


def rank_one_limit_coefficient(left, right) -> int:
    return int(frozenset(left) == frozenset({0}) and
               frozenset(right) == frozenset({0}))


def check_collision_rank_one_limit() -> None:
    catalogue = (
        frozenset(),
        frozenset({0}),
        frozenset({-2}),
        frozenset({1, 3}),
        frozenset({-3, 0, 2}),
    )
    for n in (20, 31, 47):
        for left in catalogue:
            for right in catalogue:
                assert walsh_matrix_coefficient(left, right, n) == \
                    rank_one_limit_coefficient(left, right)


def check_iid_graph_cylinder_factorization() -> None:
    # A width-four cylinder in three Bernoulli paths.  Pairwise separation
    # of 0,a,b makes all addresses disjoint, hence the moment factors exactly.
    base = frozenset(range(-4, 5))
    for a, b in ((30, 80), (-50, 37), (61, -41), (-70, -20)):
        addresses = (base, translate_set(base, a), translate_set(base, b))
        assert all(
            addresses[left].isdisjoint(addresses[right])
            for left in range(3)
            for right in range(left + 1, 3)
        )


def check_required_language() -> None:
    text = REPORT.read_text()
    required = (
        "G_graph-origin-equality-trace-class-release",
        "Z_(i_l)^* Z_(k_l) ->A^*A in WOT",
        "Tr(A^*A)=s",
        "fixed row displacement forces product",
        "M_f U^n M_f -> |f><f| in WOT",
        "spectral truncation",
        "serial gates",
        "fully lacunary all-separated trace-class release",
        "same-one-T graph-origin counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_infinite_rank_finite_shadows()
    check_relative_packet_identity()
    check_all_address_separation()
    check_collision_rank_one_limit()
    check_iid_graph_cylinder_factorization()
    check_required_language()
    print("R-857 infinite-Schmidt trace-class reduction: PASS")
    print("R-857 relative weighted-packet identity: PASS")
    print("R-857 collision and iid graph-origin firewalls: PASS")
    print("No all-separated trace-class release or multiple-mixing claim: PASS")


if __name__ == "__main__":
    main()

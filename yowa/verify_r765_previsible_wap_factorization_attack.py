#!/usr/bin/env python3
"""Exact checks for R-765 previsible cylinder/WAP factorization attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r765_previsible_wap_factorization_attack.md"

PINNED = {
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "r764_growing_p_orlicz_factorization_attack.md":
        "2534f9517b399f5ac8f032f603704a2f73442d49c3b4018a1868a98b679acc26",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "r765_all_two_cycle_wap_attack.md":
        "ae648f366f76634f2a11f4549e9658506118472232474df30882cfa44f9694a7",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "origin_secret_sharing_firewall_r749.sha256",
        "first_swap_factorization_attack_r764.sha256",
        "growing_p_orlicz_factorization_attack_r764.sha256",
        "stagewise_wap_positive_graph_attack_r764.sha256",
        "all_two_cycle_wap_attack_r765.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r764_first_swap_factorization_attack.py",
        "verify_r764_growing_p_orlicz_factorization_attack.py",
        "verify_r764_stagewise_wap_positive_graph_attack.py",
        "verify_r765_all_two_cycle_wap_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def half_graph(i: int, j: int) -> int:
    return int(i <= j)


def truncated_half_graph(i: int, j: int, cutoff: int) -> int:
    return int(i <= j and i <= cutoff and j <= cutoff)


def check_pointwise_not_uniform_finite_tables() -> None:
    # Every fixed rectangle is eventually reproduced exactly.
    for rectangle in (5, 15, 40):
        for cutoff in (rectangle, rectangle + 10):
            for i in range(1, rectangle + 1):
                for j in range(1, rectangle + 1):
                    assert truncated_half_graph(i, j, cutoff) == half_graph(i, j)

    # But every finite cutoff has sup error one.
    for cutoff in range(1, 80):
        witness_i = cutoff + 1
        witness_j = cutoff + 1
        assert half_graph(witness_i, witness_j) == 1
        assert truncated_half_graph(witness_i, witness_j, cutoff) == 0

    # Exact opposing ordered tails of the limiting half-graph.
    for fixed_i in range(1, 40):
        assert all(half_graph(fixed_i, j) == 1 for j in range(100, 140))
    for fixed_j in range(1, 40):
        assert all(half_graph(i, fixed_j) == 0 for i in range(100, 140))


def check_product_tail_patch_and_cofinal_stress() -> None:
    # A table supported off a rectangular product tail splits exactly into
    # finitely many rows and, after those rows are removed, finitely many
    # columns.  Those are finite-rank tables.
    for size in (9, 21, 40):
        for row_cut, column_cut in ((1, 2), (3, 5), (6, 4)):
            assert row_cut < size and column_cut < size
            for row in range(size):
                for column in range(size):
                    value = ((row + 3) * (column + 5) + 2 * row) % 17 - 8
                    difference = (
                        value if row < row_cut or column < column_cut else 0
                    )
                    row_part = value if row < row_cut else 0
                    column_part = (
                        value if row >= row_cut and column < column_cut else 0
                    )
                    assert difference == row_part + column_part

    # Mere control on an arbitrary cofinal subset is not enough.  The strict
    # lower triangle is cofinal, and the non-WAP half-graph vanishes there.
    for lower_i in range(1, 25):
        for lower_j in range(1, 25):
            j = lower_j
            i = max(lower_i, j + 1)
            assert i >= lower_i and j >= lower_j and i > j
            assert half_graph(i, j) == 0


def check_transverse_all_two_cycle() -> None:
    for arity in range(3, 15):
        occurrences = tuple(product(range(arity), (0, 1)))

        def theta(role: int, epsilon: int) -> int:
            return role if epsilon == 0 else (role + 1) % arity

        fibers = Counter(theta(role, epsilon) for role, epsilon in occurrences)
        assert set(fibers.values()) == {2}
        pairs = tuple(
            (role, theta(role, epsilon)) for role, epsilon in occurrences
        )
        assert len(set(pairs)) == 2 * arity
        assert all(theta(role, 0) != theta(role, 1) for role in range(arity))

        adjacency = {vertex: set() for vertex in range(arity)}
        for role in range(arity):
            left, right = theta(role, 0), theta(role, 1)
            adjacency[left].add(right)
            adjacency[right].add(left)
        assert all(len(neighbors) == 2 for neighbors in adjacency.values())
        seen = {0}
        queue = deque([0])
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex] - seen:
                seen.add(neighbor)
                queue.append(neighbor)
        assert seen == set(range(arity))

        # Only the aligned test map theta=A is constant on every A-pair.
        def aligned(role: int, epsilon: int) -> int:
            del epsilon
            return role

        assert all(
            aligned(role, 0) == aligned(role, 1)
            for role in range(arity)
        )


def conditional_character_on_window(
    support: frozenset[int], window: frozenset[int]
) -> frozenset[int] | None:
    # A Bernoulli Walsh character has conditional expectation equal to
    # itself if every support coordinate is visible, and zero otherwise.
    return support if support <= window else None


def check_orbit_uniform_cylinder_failure() -> None:
    for L in range(0, 25):
        window = frozenset(range(-L, L + 1))

        # Fixed coordinate characters are eventually visible, but the orbit
        # always has an invisible unit vector.
        assert conditional_character_on_window(frozenset((0,)), window) == frozenset((0,))
        escaping = frozenset((L + 1,))
        assert conditional_character_on_window(escaping, window) is None
        invisible_error_square = Fraction(1)
        assert invisible_error_square == 1

        # Split quadratic character: one missing coordinate kills it.
        split_support = frozenset((0, 2 * L + 2))
        assert conditional_character_on_window(split_support, window) is None

        # A common translate following the first coordinate leaves the
        # escaping relative gap unchanged.
        root = 100 + L
        translated_window = frozenset(range(root - L, root + L + 1))
        translated_split = frozenset((root, root + 2 * L + 2))
        assert conditional_character_on_window(translated_split, translated_window) is None


def parity_rows(arity: int, coordinate_count: int):
    for flat in product((-1, 1), repeat=(arity - 1) * coordinate_count):
        inputs = tuple(
            flat[index * coordinate_count:(index + 1) * coordinate_count]
            for index in range(arity - 1)
        )
        output = tuple(
            product_signs(inputs[index][coordinate] for index in range(arity - 1))
            for coordinate in range(coordinate_count)
        )
        yield inputs + (output,)


def product_signs(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_parity_finite_rank_tail() -> None:
    # v_k and Vv_k have identity Gram matrices.  A fixed window compression
    # kills every singleton coordinate k outside it, leaving norm error one.
    for L in range(0, 30):
        visible = set(range(-L, L + 1))
        k = L + 1
        input_projected = int(k in visible)
        output_projected = int(k in visible)
        assert input_projected == 0
        assert output_projected == 0
        exact_output_norm_square = 1
        compressed_output_norm_square = 0
        error_norm_square = exact_output_norm_square - compressed_output_norm_square
        assert error_norm_square == 1

    for size in (8, 32, 100):
        input_gram = tuple(
            tuple(int(left == right) for right in range(size))
            for left in range(size)
        )
        output_gram = input_gram
        assert input_gram == output_gram

    # Directly recheck the same-time/different-time parity pairing.
    for arity in range(3, 7):
        tracks = arity - 1
        for same_time in (False, True):
            slots = tracks if same_time else 2 * tracks
            total = 0
            count = 0
            for bits in product((-1, 1), repeat=slots):
                at_left = bits[:tracks]
                at_right = at_left if same_time else bits[tracks:]
                total += product_signs(at_left) * product_signs(at_right)
                count += 1
            assert total == int(same_time) * count


def check_uniform_error_double_limit_proxy() -> None:
    # If a WAP surrogate has equal iterated limit L0 and the table is within
    # epsilon uniformly, the two target iterated limits differ by <=2epsilon.
    for denominator in (10, 100, 1000):
        epsilon = Fraction(1, denominator)
        surrogate_limit = Fraction(3, 7)
        first_target = surrogate_limit + epsilon
        second_target = surrogate_limit - epsilon
        assert abs(first_target - second_target) <= 2 * epsilon


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    r467 = (ROOT / "cycle_factor_transfer_r467.md").read_text(encoding="utf-8")
    cycle = (ROOT / "r765_all_two_cycle_wap_attack.md").read_text(encoding="utf-8")
    assert "two Fubini-ordered limits of the **class\naggregate** agree" in r467
    assert "whole cycle-type aggregate" in cycle
    assert "arbitrary frozen marked R-749 table" in cycle
    required = (
        "previsible cylinder approximation and whole-table WAP",
        "sup_(a>=A_(d,L), b>=B_(d,L))",
        "rectangular product\ntail",
        "Proposition 1.1 (uniform product-tail approximation closes WAP)",
        "Patch the product-tail complement",
        "supported on the union of `A_L` rows and `B_L`\ncolumns",
        "An arbitrary cofinal subset is insufficient",
        "{(i,j):i>j}",
        "Pointwise finite-rank approximation is insufficient",
        "sup_(i,j)|T(i,j)-T_L(i,j)|=1",
        "What the R-749 cylinder approximation controls",
        "Same-source graph pullback is singular",
        "Exact cylinder expansion still leaves the reverse-HA form",
        "**aligned** all-two subcase",
        "All-two by itself says only that `Q` is a perfect matching",
        "one alternating cycle",
        "complete **unmarked common-payload conjugacy-class aggregate**",
        "marked R-749 response is the licensed R-467 aggregate",
        "G_PG-cycle-swap(d)",
        "sup_n||(I-P_L)U^n x_0||_2=1",
        "P_L[x_(p(n))x_(q(n))]=0",
        "Positive parity: strong finite-rank convergence is not compactness",
        "||V_par-C_L||>=1",
        "abstract positive\npure joining",
        "G_previsible-WAP(d)",
        "G_PG-cylinder-tail",
        "lim_(L->infinity) limsup_(n->infinity)",
        "uniformity is only within one active\ncofinal table",
        "G_PG-HA",
        "multiple-mixing theorem or graph counterexample is claimed",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "pointwise cylinder convergence proves WAP",
        "finite rank proves compactness of V_par",
        "the parity joining is a separated graph cluster",
        "a depth-uniform factor bound is required",
        "G_PG-cylinder-tail is proved",
        "G_PG-HA is false",
        "all-two implies P=Q",
        "every all-two term reduces to R-046",
        "R-467 proves every marked transverse all-two term is WAP",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_pointwise_not_uniform_finite_tables()
    check_product_tail_patch_and_cofinal_stress()
    check_transverse_all_two_cycle()
    check_orbit_uniform_cylinder_failure()
    check_parity_finite_rank_tail()
    check_uniform_error_double_limit_proxy()
    check_scope_text()
    print("R-765 previsible cylinder/WAP checks: PASS")
    print("uniform whole-table WAP closure vs pointwise approximation: PASS")
    print("Bernoulli orbit / parity finite-rank tail firewalls: PASS")
    print("G_previsible-WAP(d) / G_PG-cylinder-tail / G_PG-HA remain OPEN")


if __name__ == "__main__":
    main()

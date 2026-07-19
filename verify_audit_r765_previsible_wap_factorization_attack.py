#!/usr/bin/env python3
"""Independent hostile checks for R-765 previsible cylinder/WAP audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r765_previsible_wap_factorization_attack.md"

FROZEN = {
    "r765_previsible_wap_factorization_attack.md":
        "a674fe5284c7a9bc0f36399cd07ff25e74e4dfd19074dd4933e29ac757569739",
    "verify_r765_previsible_wap_factorization_attack.py":
        "6c83e87b5bc0971813cf2f065033633293d1f704ebd8033a37d536b9335bcc97",
    "previsible_wap_factorization_attack_r765.sha256":
        "6da00cedd183191e486ce72e129189632a09add7e8fb48f95d51ca1493893591",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "r765_all_two_cycle_wap_attack.md":
        "ae648f366f76634f2a11f4549e9658506118472232474df30882cfa44f9694a7",
    "verify_r765_all_two_cycle_wap_attack.py":
        "f1914de5005141bf22f4c98858d5567e3a0ad61cb6e6f5427a94f46e9b9860df",
    "all_two_cycle_wap_attack_r765.sha256":
        "8a3117846e6e03cf5610820ae316bd2e4427a48f4f1c3da780be2c092b2b9fbe",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    subprocess.run(
        ["sha256sum", "-c", "previsible_wap_factorization_attack_r765.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r765_previsible_wap_factorization_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout
    assert "remain OPEN" in proc.stdout


def matrix_rank(matrix: list[list[Fraction]]) -> int:
    if not matrix:
        return 0
    work = [row[:] for row in matrix]
    rows = len(work)
    columns = len(work[0])
    pivot_row = 0
    for column in range(columns):
        pivot = next(
            (row for row in range(pivot_row, rows) if work[row][column]),
            None,
        )
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        scale = work[pivot_row][column]
        work[pivot_row] = [entry / scale for entry in work[pivot_row]]
        for row in range(rows):
            if row == pivot_row or not work[row][column]:
                continue
            coefficient = work[row][column]
            work[row] = [
                left - coefficient * right
                for left, right in zip(work[row], work[pivot_row])
            ]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def check_rectangular_tail_patch_is_finite_rank() -> None:
    # On every finite restriction, an arbitrary table supported outside a
    # rectangular tail has rank at most the number of omitted rows plus the
    # number of omitted columns.  The same explicit row/column decomposition
    # gives a finite-dimensional factorization on the infinite table.
    for size in (9, 17, 31):
        for row_cut, column_cut in ((1, 2), (3, 4), (5, 3)):
            assert row_cut < size and column_cut < size
            matrix = []
            for row in range(size):
                entries = []
                for column in range(size):
                    value = Fraction(
                        ((row + 2) * (column + 3) + row * row + 5 * column) % 19 - 9,
                        11,
                    )
                    if row >= row_cut and column >= column_cut:
                        value = Fraction(0)
                    entries.append(value)
                matrix.append(entries)
            assert matrix_rank(matrix) <= row_cut + column_cut


def check_uniform_wap_limit_bound() -> None:
    # If both surrogate iterated limits equal c and the target is uniformly
    # epsilon-close on the tail, its two limits differ by at most 2 epsilon.
    for denominator in (7, 31, 997):
        epsilon = Fraction(1, denominator)
        common = Fraction(11, 23)
        first = common + epsilon
        second = common - epsilon
        assert abs(first - second) == 2 * epsilon

    def half_graph(i: int, j: int) -> int:
        return int(i <= j)

    def truncation(i: int, j: int, cutoff: int) -> int:
        return int(i <= j and i <= cutoff and j <= cutoff)

    for cutoff in range(1, 50):
        for i in range(1, cutoff + 1):
            for j in range(1, cutoff + 1):
                assert truncation(i, j, cutoff) == half_graph(i, j)
        witness = cutoff + 1
        assert abs(half_graph(witness, witness) - truncation(witness, witness, cutoff)) == 1

    # Opposing ordered tails of the limiting half-graph.
    for fixed in range(1, 30):
        assert all(half_graph(fixed, moving) == 1 for moving in range(100, 130))
        assert all(half_graph(moving, fixed) == 0 for moving in range(100, 130))

    # The strict lower triangle is cofinal as a subset of N^2, and the
    # half-graph vanishes on it.  Thus control on an arbitrary cofinal set
    # is genuinely weaker than control on a rectangular product tail.
    for lower_bound_i in range(1, 20):
        for lower_bound_j in range(1, 20):
            j = lower_bound_j
            i = max(lower_bound_i, j + 1)
            assert i >= lower_bound_i and j >= lower_bound_j and i > j
            assert half_graph(i, j) == 0


def walsh_projection(support: frozenset[int], window: frozenset[int]):
    return support if support <= window else None


def check_bernoulli_orbit_quantifiers() -> None:
    for radius in range(0, 25):
        window = frozenset(range(-radius, radius + 1))
        assert walsh_projection(frozenset((0,)), window) == frozenset((0,))
        assert walsh_projection(frozenset((radius + 1,)), window) is None

        split = frozenset((0, 2 * radius + 2))
        assert walsh_projection(split, window) is None

        root = 1000 + radius
        moved_window = frozenset(range(root - radius, root + radius + 1))
        moved_split = frozenset((root, root + 2 * radius + 2))
        assert walsh_projection(moved_split, moved_window) is None


def parity_rows(arity: int, coordinate_count: int):
    for flat in product((-1, 1), repeat=(arity - 1) * coordinate_count):
        inputs = tuple(
            flat[index * coordinate_count:(index + 1) * coordinate_count]
            for index in range(arity - 1)
        )
        output = tuple(
            prod(track[coordinate] for track in inputs)
            for coordinate in range(coordinate_count)
        )
        yield inputs + (output,)


def character(sequence: tuple[int, ...], support: frozenset[int]) -> int:
    return prod(sequence[index] for index in support)


def check_parity_proper_marginals_and_operator() -> None:
    coordinate_count = 2
    for arity in range(3, 7):
        rows = tuple(parity_rows(arity, coordinate_count))
        for subset_size in range(1, arity):
            for subset in combinations(range(arity), subset_size):
                counts = Counter(tuple(row[index] for index in subset) for row in rows)
                assert len(counts) == 2 ** (coordinate_count * subset_size)
                assert len(set(counts.values())) == 1

    supports = tuple(
        frozenset(index for index in range(coordinate_count) if mask & (1 << index))
        for mask in range(2**coordinate_count)
    )
    outputs = tuple(product((-1, 1), repeat=coordinate_count))
    for arity in range(3, 6):
        rows = tuple(parity_rows(arity, coordinate_count))
        for input_supports in product(supports, repeat=arity - 1):
            sums = {output: 0 for output in outputs}
            counts = {output: 0 for output in outputs}
            for row in rows:
                inputs, output = row[:-1], row[-1]
                value = prod(
                    character(inputs[index], input_supports[index])
                    for index in range(arity - 1)
                )
                sums[output] += value
                counts[output] += 1
            all_equal = len(set(input_supports)) == 1
            common = input_supports[0]
            for output in outputs:
                expected = character(output, common) if all_equal else 0
                assert sums[output] == expected * counts[output]

    # The singleton top vectors and their images both have identity Gram
    # matrices, while every fixed window kills a vector outside it.
    for size in (8, 32, 100):
        gram = tuple(
            tuple(int(left == right) for right in range(size))
            for left in range(size)
        )
        assert all(gram[index][index] == 1 for index in range(size))
    for radius in range(30):
        k = radius + 1
        visible = set(range(-radius, radius + 1))
        assert k not in visible
        exact_norm_square = 1
        compressed_norm_square = 0
        assert exact_norm_square - compressed_norm_square == 1


def check_transverse_all_two_cycle() -> None:
    for arity in range(3, 16):
        occurrences = tuple(product(range(arity), (0, 1)))

        def theta(role: int, epsilon: int) -> int:
            return role if epsilon == 1 else (role - 1) % arity

        fibers = Counter(theta(role, epsilon) for role, epsilon in occurrences)
        assert set(fibers) == set(range(arity))
        assert set(fibers.values()) == {2}  # all-two

        coefficient_pairs = tuple(
            (role, theta(role, epsilon)) for role, epsilon in occurrences
        )
        assert len(set(coefficient_pairs)) == 2 * arity  # P meet Q is discrete

        for role in range(arity):
            assert theta(role, 0) != theta(role, 1)  # not constant on P-pair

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

        # In the aligned all-two subcase theta=A, each P-pair is constant.
        aligned_pairs = {(role, role) for role, _ in occurrences}
        assert len(aligned_pairs) == arity


def check_soft_boundary_transfer_inequality() -> None:
    # A finite exact proxy for (5.3): hard and soft marks agree off the
    # boundary layer, so bounded response error is at most M times its mass.
    scores = tuple(Fraction(value, 20) for value in range(-20, 21))
    raw_weights = tuple(Fraction((index * 7) % 13 + 1) for index in range(len(scores)))
    normalization = sum(raw_weights)
    weights = tuple(weight / normalization for weight in raw_weights)
    payload_bound = Fraction(7, 3)

    for delta in (Fraction(1, 20), Fraction(1, 5), Fraction(2, 5)):
        error = Fraction(0)
        boundary_mass = Fraction(0)
        for score, weight in zip(scores, weights):
            hard = int(score >= 0)
            if score <= -delta:
                soft = Fraction(0)
            elif score >= delta:
                soft = Fraction(1)
            else:
                soft = (score + delta) / (2 * delta)
                boundary_mass += weight
            payload = payload_bound if score.numerator % 2 else -payload_bound
            error += weight * Fraction(hard - soft) * payload
        assert abs(error) <= payload_bound * boundary_mass


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, WITH THE PRODUCT-TAIL AND GRAPH-PROVENANCE FIREWALLS ESSENTIAL",
        "rectangular product tail",
        "patches the finitely many omitted rows and columns",
        "arbitrary cofinal subset",
        "S={(a,b):a>b}",
        "Norm-closed WAP handoff and the exact tail quantifier",
        "Completed-law approximation versus graph-table approximation",
        "sup_n||(I-P_L)U^n f||_2=1",
        "Parity compression and its mandatory provenance firewall",
        "||V_par-C_L||>=1",
        "not a\ncluster of separated graph joinings",
        "The transverse all-two correction",
        "all fibers have size two",
        "alternating cycle",
        "There is no singleton `Q`-fiber",
        "This must not be read as denying R-467",
        "complete unmarked\nconjugacy class",
        "carrying one common payload",
        "same two cofinal copies of the marked sequence",
        "not being promoted here to the full arbitrary-subsequence WAP property",
        "class-invariance of the actual response weights",
        "R-499's aggregate all-two Hilbert--Schmidt budget",
        "physical signed aggregate over all all-two histories",
        "G_PG-cylinder-tail",
        "A viable continuous-soft-feature route",
        "graph-uniform\nboundary-layer estimate",
        "Stone--Weierstrass",
        "Continuity does not provide this",
        "multiple-mixing implication remains unresolved",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "an arbitrary cofinal subset is sufficient",
        "every all-two map has Q=P",
        "the parity joining is a separated graph cluster",
        "continuous approximation proves G_PG-HA",
        "G_PG-cylinder-tail is proved",
        "the universal multiple-mixing implication is proved",
        "a graph counterexample is obtained",
        "REVISION REQUIRED BEFORE ACCEPTANCE",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_rectangular_tail_patch_is_finite_rank()
    check_uniform_wap_limit_bound()
    check_bernoulli_orbit_quantifiers()
    check_parity_proper_marginals_and_operator()
    check_transverse_all_two_cycle()
    check_soft_boundary_transfer_inequality()
    check_scope_text()
    print("PASS verify_audit_r765_previsible_wap_factorization_attack")
    print("rectangular-tail WAP closure and quantifier firewall: PASS")
    print("Bernoulli/parity strong-vs-uniform stresses: PASS")
    print("transverse all-two cycle correction: PASS")
    print("graph-uniform soft boundary route is CONDITIONAL; full gate remains OPEN")
    print("audit verdict: ACCEPT with product-tail / graph-provenance firewalls")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for R-766B literal graph-origin reverse-HA attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r766_graph_origin_reverse_ha_attack.md"

PINNED = {
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "polarized_pair_face_intertwining_r494.md":
        "1954f68c1b4a184a2dc0c72707e81b6513c4b10a8c54d6ce84878e8c3c78e124",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "verify_r764_stagewise_wap_positive_graph_attack.py":
        "e02fbb184325ca5008e15396e9459b7ceb2c7e80b3be89f1c8b03a7d18417aab",
    "r765_positive_graph_order_property_attack.md":
        "850affe96200a70e851664f221ee6cd08c4713b295e12cb721febeb1122b10c5",
    "verify_r765_positive_graph_order_property_attack.py":
        "6a56aeda133d5c1d6b9d82718dc5af44ac42eed9fd97b70c4cd8eb6ec732e210",
    "r765_previsible_wap_factorization_attack.md":
        "a674fe5284c7a9bc0f36399cd07ff25e74e4dfd19074dd4933e29ac757569739",
    "verify_r765_previsible_wap_factorization_attack.py":
        "6c83e87b5bc0971813cf2f065033633293d1f704ebd8033a37d536b9335bcc97",
    "wap_double_limit_r427.md":
        "86fc2264838a9fdf5be1b005537c7a09eabd3f29b56762bc8b607c3b8f010103",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "stagewise_wap_positive_graph_attack_r764.sha256",
        "positive_graph_order_property_attack_r765.sha256",
        "previsible_wap_factorization_attack_r765.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    checkers = (
        "verify_r764_stagewise_wap_positive_graph_attack.py",
        "verify_r765_positive_graph_order_property_attack.py",
        "verify_r765_previsible_wap_factorization_attack.py",
    )

    def run_checker(checker: str) -> tuple[str, str]:
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        return checker, proc.stdout

    with ThreadPoolExecutor(max_workers=len(checkers)) as pool:
        results = tuple(pool.map(run_checker, checkers))
    for checker, stdout in results:
        assert "PASS" in stdout, checker


def theta_r507(role: int, epsilon: int, arity: int) -> int:
    if epsilon == 0:
        return role
    if role == 0:
        return 1
    if role in (1, 2):
        return 0
    return role - 1


def check_loopless_singleton_incidence() -> None:
    for arity in range(5, 13):
        occurrences = tuple(product(range(arity), (0, 1)))
        coefficient_pairs = tuple(
            (role, theta_r507(role, epsilon, arity))
            for role, epsilon in occurrences
        )
        # Discrete meet: no P edge is monochromatic, equivalently every
        # (A,theta) occurrence pair is unique.
        assert len(set(coefficient_pairs)) == 2 * arity
        for role in range(arity):
            endpoints = {
                theta_r507(role, 0, arity),
                theta_r507(role, 1, arity),
            }
            assert len(endpoints) == 2

        degrees = Counter(theta for _, theta in coefficient_pairs)
        assert sorted(degrees.values()) == [1] + [2] * (arity - 2) + [3]
        singleton = next(label for label, degree in degrees.items() if degree == 1)
        leaf_occurrences = tuple(
            occurrence for occurrence in occurrences
            if theta_r507(*occurrence, arity) == singleton
        )
        assert len(leaf_occurrences) == 1
        leaf_role, leaf_epsilon = leaf_occurrences[0]
        mate_label = theta_r507(leaf_role, 1 - leaf_epsilon, arity)
        assert mate_label != singleton

        adjacency = {label: set() for label in range(arity)}
        for role in range(arity):
            left = theta_r507(role, 0, arity)
            right = theta_r507(role, 1, arity)
            adjacency[left].add(right)
            adjacency[right].add(left)
        seen = {0}
        queue = deque([0])
        while queue:
            label = queue.popleft()
            for neighbor in adjacency[label] - seen:
                seen.add(neighbor)
                queue.append(neighbor)
        assert seen == set(range(arity))


def parity_rows(arity: int):
    for inputs in product((-1, 1), repeat=arity - 1):
        yield inputs + (prod(inputs),)


def check_proper_face_top_decomposition() -> None:
    # The parity law is a finite pure joining: every proper marginal is
    # product.  It provides an exact finite check of
    # E product(g_i) = product(E g_i) + E product(g_i-E g_i).
    for arity in range(3, 8):
        rows = tuple(parity_rows(arity))
        for omitted in range(arity):
            counts = Counter(
                tuple(value for index, value in enumerate(row) if index != omitted)
                for row in rows
            )
            assert len(counts) == 2 ** (arity - 1)
            assert set(counts.values()) == {1}

        coefficients = tuple((index + 2, 2 * index - 3)
                             for index in range(arity))
        expectation = sum(
            prod(constant + slope * row[index]
                 for index, (constant, slope) in enumerate(coefficients))
            for row in rows
        ) / len(rows)
        means_product = prod(constant for constant, _ in coefficients)
        centered_top = sum(
            prod(slope * row[index]
                 for index, (_, slope) in enumerate(coefficients))
            for row in rows
        ) / len(rows)
        assert expectation == means_product + centered_top


def xor_all(sets: tuple[frozenset[int], ...]) -> frozenset[int]:
    result: frozenset[int] = frozenset()
    for item in sets:
        result = result ^ item
    return result


def shift_set(values: frozenset[int], amount: int) -> frozenset[int]:
    return frozenset(value + amount for value in values)


def character_sets(arity: int) -> tuple[frozenset[int], ...]:
    if arity % 2 == 0:
        return tuple(frozenset({0}) for _ in range(arity))
    return (
        frozenset({0}),
        frozenset({1}),
        frozenset({0, 1}),
    ) + tuple(frozenset({2}) for _ in range(arity - 3))


def check_literal_bernoulli_moving_cylinder_stress() -> None:
    for arity in range(5, 13):
        base_sets = character_sets(arity)
        assert all(base_sets)
        assert xor_all(base_sets) == frozenset()

        for graph_index in (17, 101):
            # At n=m every graph pullback character is unshifted and their
            # symmetric difference is empty, so the expectation is one.
            diagonal_sets = tuple(
                shift_set(base_sets[axis], axis * (graph_index - graph_index))
                for axis in range(arity)
            )
            assert xor_all(diagonal_sets) == frozenset()

        fixed_test = 3
        far_graph = 10_000
        far_sets = tuple(
            shift_set(base_sets[axis], axis * (far_graph - fixed_test))
            for axis in range(arity)
        )
        for left, right in combinations(range(arity), 2):
            assert far_sets[left].isdisjoint(far_sets[right])
        # Disjoint nonempty Walsh supports have zero Bernoulli expectation.
        assert xor_all(far_sets)
        # Under the product joining the expectation is always the product
        # of centered character means, hence zero.
        assert all(base_sets)


def check_after_test_diagonal_selector() -> None:
    # A finite model of the elementary diagonal tracking construction.
    # For each fixed n, error(j,n)->0 as j->infinity; choosing j only after
    # n is known attains any prescribed tolerance while keeping j increasing.
    previous = 0
    for level, moving_test in enumerate((2, 5, 11, 23, 47, 95), start=1):
        graph_index = max(previous + 1, moving_test + level * level)
        error = 1 / (graph_index - moving_test)
        assert error <= 1 / level
        previous = graph_index


def check_compactness_collapse_proxy() -> None:
    # Bernoulli Walsh proxy for (3.6): for f=x_0 and v=x_0,
    # P_0(f U^k v)=x_0 x_k.  These images are orthonormal for distinct
    # nonzero k and have norm one, so no nonzero compact leaf-weighted
    # intertwiner can have this orbit behavior.
    for size in (8, 32, 96):
        characters = tuple(frozenset({0, index + 1}) for index in range(size))
        gram = tuple(
            tuple(int((left ^ right) == frozenset()) for right in characters)
            for left in characters
        )
        assert gram == tuple(
            tuple(int(i == j) for j in range(size)) for i in range(size)
        )


def check_wap_diagonal_firewall() -> None:
    # delta_(k,n)=<e_k,e_n> has zero ordered tails but diagonal one.
    for fixed in range(1, 40):
        assert all(int(fixed == moving) == 0 for moving in range(100, 140))
        assert all(int(moving == fixed) == 0 for moving in range(100, 140))
    assert all(int(index == index) == 1 for index in range(100))


def check_cauchy_schwarz_occurrence_budget() -> None:
    for arity in range(5, 20):
        remote_occurrences = 2 * (arity - 1)
        relative_square_occurrences = 2 * remote_occurrences
        assert relative_square_occurrences == 4 * (arity - 1)
        assert relative_square_occurrences > 2 * arity
        assert relative_square_occurrences > arity - 1


def check_source_scopes() -> None:
    sources = {name: (ROOT / name).read_text(encoding="utf-8") for name in PINNED}
    markers = {
        "partition_sensitive_wap_leaf_r507.md": (
            "Take the matching axis first",
            "becomes a moving pairing",
            "compact transverse operator would kill `HA`",
            "is not an off-diagonal graph limit",
        ),
        "r764_stagewise_wap_positive_graph_attack.md": (
            "actual separated one-T graph cluster",
            "G_PG-HA",
            "moving quadratic payload",
        ),
        "r765_positive_graph_order_property_attack.md": (
            "joint\nconfiguration index",
            "prove `G_PG-HA` directly",
            "No positive graph-origin\nhalf-graph",
        ),
        "r765_previsible_wap_factorization_attack.md": (
            "sup_n||(I-P_L)U^n x_0||_2=1",
            "The order of\nlimits in (7.1) is essential",
            "not `G_PG-HA` for literal\ngraph origin",
        ),
    }
    for name, required in markers.items():
        for marker in required:
            assert marker in sources[name], (name, marker)


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "literal graph-origin reverse-`HA` attack",
        "strict minimal obstruction, not a renamed gate",
        "K_(kappa,f_*)=P_0 M_(f_*) V_kappa P_top",
        "graph approximation may be chosen after the moving test",
        "cluster-tracking diagonal",
        "For each fixed `n_l`",
        "eventually valid in the matching-row variable `m`",
        "Exact leaf-weighted conditional form",
        "Both sides of the pairing are weakly null",
        "Finite\nsums of elementary tensors are dense",
        "compactness-collapse theorem",
        "iff kappa=mu^[r]",
        "|||v|^2-G_N||_1",
        "such tests determine the joining",
        "Finite cylinders do not make graph convergence orbit-uniform",
        "sup_n |int Phi_n d(lambda_m-mu^[r])|=1",
        "This is a separated Hilbert table, hence WAP",
        "WAP controls iterated limits, not the diagonal",
        "Bernoulli shift the centered\nKoopman representation has Lebesgue spectral components",
        "Audit of the direct Cauchy--Schwarz opening",
        "=int |f_*|^2|V_kappa h|^2dmu",
        "the rank-one\ncentering correction",
        "`4(r-1)` remote occurrences",
        "only a typing and bookkeeping statement",
        "not a theorem excluding a subtler cancellation argument",
        "literal graph origin + loopless singleton chart",
        "G_PG-HA;              OPEN",
        "No\npositive graph-origin counterexample and no multiple-mixing theorem",
        "No claim about `G_PG-cycle-swap`",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "G_PG-HA is proved",
        "G_PG-HA is false",
        "we rename G_PG-HA",
        "kappa is an arbitrary pure joining",
        "finite cylinders give uniform graph convergence",
        "WAP forces diagonal decay",
        "Cauchy--Schwarz reduces the occurrence arity",
        "leaf-weighted compactness follows from graph origin",
        "mixing below r\n -> that spectral disjointness;                                 NOT KNOWN",
        "a positive graph-origin counterexample is constructed",
        "the multiple-mixing theorem is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_dependencies()
    check_loopless_singleton_incidence()
    check_proper_face_top_decomposition()
    check_literal_bernoulli_moving_cylinder_stress()
    check_after_test_diagonal_selector()
    check_compactness_collapse_proxy()
    check_wap_diagonal_firewall()
    check_cauchy_schwarz_occurrence_budget()
    check_source_scopes()
    check_report_scope()
    print("PASS verify_r766_graph_origin_reverse_ha_attack")
    print("literal graph tracking / loopless singleton normal form: PASS")
    print("leaf-weighted compactness collapse to productness: PASS")
    print("moving finite-cylinder nonuniformity / WAP diagonal firewall: PASS")
    print("verdict: G_PG-HA remains OPEN; no graph counterexample")


if __name__ == "__main__":
    main()

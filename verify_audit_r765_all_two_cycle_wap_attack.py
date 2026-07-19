#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-765C all-two cycle audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from decimal import Decimal, getcontext
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r765_all_two_cycle_wap_attack.md"

FROZEN = {
    "r765_all_two_cycle_wap_attack.md":
        "ae648f366f76634f2a11f4549e9658506118472232474df30882cfa44f9694a7",
    "verify_r765_all_two_cycle_wap_attack.py":
        "f1914de5005141bf22f4c98858d5567e3a0ad61cb6e6f5427a94f46e9b9860df",
    "all_two_cycle_wap_attack_r765.sha256":
        "8a3117846e6e03cf5610820ae316bd2e4427a48f4f1c3da780be2c092b2b9fbe",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "polarized_pair_face_intertwining_r494.md":
        "1954f68c1b4a184a2dc0c72707e81b6513c4b10a8c54d6ce84878e8c3c78e124",
    "hilbert_schmidt_alltwo_decay_r499.md":
        "978f4fd7962e78f56bb46843f98f4666ee07b1706ab5e20c8aaa328501964ffa",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "rematching_lyapunov_r664.md":
        "593e6e316f97883ea728318136afc77eeaf0023518b220aed593b47f371dca23",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "all_two_cycle_wap_attack_r765.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r765_all_two_cycle_wap_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout
    assert "remains OPEN" in proc.stdout


def perfect_matchings(vertices: tuple[int, ...]):
    if not vertices:
        yield frozenset()
        return
    first = vertices[0]
    for index in range(1, len(vertices)):
        second = vertices[index]
        remainder = vertices[1:index] + vertices[index + 1:]
        edge = tuple(sorted((first, second)))
        for tail in perfect_matchings(remainder):
            yield tail | {edge}


def integer_partitions(total: int, minimum: int = 1):
    if total == 0:
        yield ()
        return
    for first in range(minimum, total + 1):
        for tail in integer_partitions(total - first, first):
            yield (first,) + tail


def double_factorial_odd(number: int) -> int:
    if number <= 0:
        return 1
    return prod(range(1, number + 1, 2))


def matching_cycle_type(
    matching_p: frozenset[tuple[int, int]],
    matching_q: frozenset[tuple[int, int]],
) -> tuple[int, ...]:
    vertices = {vertex for edge in matching_p | matching_q for vertex in edge}
    adjacency: dict[int, list[tuple[int, int]]] = {vertex: [] for vertex in vertices}
    for color, matching in ((0, matching_p), (1, matching_q)):
        for left, right in matching:
            adjacency[left].append((right, color))
            adjacency[right].append((left, color))
    assert all(
        sorted(color for _, color in neighbors) == [0, 1]
        for neighbors in adjacency.values()
    )

    unseen = set(vertices)
    half_lengths = []
    while unseen:
        seed = next(iter(unseen))
        component = {seed}
        queue = deque([seed])
        while queue:
            vertex = queue.popleft()
            for neighbor, _ in adjacency[vertex]:
                if neighbor not in component:
                    component.add(neighbor)
                    queue.append(neighbor)
        unseen -= component
        assert len(component) >= 2 and len(component) % 2 == 0
        half_lengths.append(len(component) // 2)
    return tuple(sorted(half_lengths))


def cycle_type_count_formula(arity: int, cycle_type: tuple[int, ...]) -> int:
    multiplicities = Counter(cycle_type)
    component_count = len(cycle_type)
    z_lambda = prod(
        length ** count * factorial(count)
        for length, count in multiplicities.items()
    )
    numerator = 2 ** (arity - component_count) * factorial(arity)
    assert numerator % z_lambda == 0
    return numerator // z_lambda


def check_general_matching_enumeration() -> None:
    for arity in range(2, 8):
        vertices = tuple(range(2 * arity))
        matching_p = frozenset(
            (2 * index, 2 * index + 1) for index in range(arity)
        )
        observed = Counter()
        aligned = 0
        shared_nonaligned = 0
        transverse = 0

        for matching_q in perfect_matchings(vertices):
            cycle_type = matching_cycle_type(matching_p, matching_q)
            observed[cycle_type] += 1
            has_common_edge = bool(matching_p & matching_q)
            assert has_common_edge == (1 in cycle_type)
            assert sum(cycle_type) == arity

            if matching_q == matching_p:
                aligned += 1
                assert cycle_type == (1,) * arity
            elif has_common_edge:
                shared_nonaligned += 1
            else:
                transverse += 1
                assert all(length >= 2 for length in cycle_type)

        expected_total = double_factorial_odd(2 * arity - 1)
        assert sum(observed.values()) == expected_total
        expected = {
            partition: cycle_type_count_formula(arity, partition)
            for partition in integer_partitions(arity)
        }
        assert observed == expected
        assert aligned == 1
        assert aligned + shared_nonaligned + transverse == expected_total

        if arity == 5:
            assert expected_total == 945
            assert shared_nonaligned == 400
            assert transverse == 544
            assert observed[(5,)] == 384
            assert observed[(2, 3)] == 160
            assert expected_total * factorial(arity) == 113400


def canonical_block_labels(matching: frozenset[tuple[int, int]]) -> dict[int, int]:
    blocks = sorted(tuple(sorted(edge)) for edge in matching)
    return {
        vertex: label
        for label, edge in enumerate(blocks)
        for vertex in edge
    }


def check_r046_r494_r507_partition_typing() -> None:
    for arity in range(3, 7):
        vertices = tuple(range(2 * arity))
        matching_p = frozenset(
            (2 * index, 2 * index + 1) for index in range(arity)
        )
        p_role = {
            vertex: role
            for role, edge in enumerate(sorted(matching_p))
            for vertex in edge
        }
        for matching_q in perfect_matchings(vertices):
            theta = canonical_block_labels(matching_q)
            assert Counter(theta.values()) == {label: 2 for label in range(arity)}
            monochromatic_p_edges = tuple(
                edge for edge in matching_p if theta[edge[0]] == theta[edge[1]]
            )
            coefficient_pairs = tuple(
                (p_role[vertex], theta[vertex]) for vertex in vertices
            )

            if matching_q == matching_p:
                assert len(monochromatic_p_edges) == arity
                assert len(set(coefficient_pairs)) == arity
            elif matching_p & matching_q:
                # R-494 hypotheses: at least one monochromatic P edge and a
                # nonconstant (indeed surjective) theta.
                assert monochromatic_p_edges
                assert len(set(theta.values())) == arity > 1
            else:
                assert not monochromatic_p_edges
                assert len(set(coefficient_pairs)) == 2 * arity

            # All-two in both orientations: no singleton fiber for R-507.
            assert set(Counter(theta.values()).values()) == {2}
            assert all(len(edge) == 2 for edge in matching_p)


def permutation_cycle_type(permutation: tuple[int, ...]) -> tuple[int, ...]:
    unseen = set(range(len(permutation)))
    lengths = []
    while unseen:
        start = next(iter(unseen))
        current = start
        length = 0
        while current in unseen:
            unseen.remove(current)
            length += 1
            current = permutation[current]
        lengths.append(length)
    return tuple(sorted(lengths))


def inverse_permutation(permutation: tuple[int, ...]) -> tuple[int, ...]:
    inverse = [0] * len(permutation)
    for index, image in enumerate(permutation):
        inverse[image] = index
    return tuple(inverse)


def compose(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(left[right[index]] for index in range(len(left)))


def check_r467_class_inversion_scope() -> None:
    for arity in range(2, 7):
        group = tuple(permutations(range(arity)))
        classes: dict[tuple[int, ...], set[tuple[int, ...]]] = {}
        for permutation in group:
            classes.setdefault(permutation_cycle_type(permutation), set()).add(permutation)
        for cycle_type, conjugacy_class in classes.items():
            assert {
                inverse_permutation(permutation) for permutation in conjugacy_class
            } == conjugacy_class
            representative = next(iter(conjugacy_class))
            conjugates = {
                compose(compose(g, representative), inverse_permutation(g))
                for g in group
            }
            assert conjugates == conjugacy_class
            assert len(conjugacy_class) == factorial(arity) // prod(
                length ** count * factorial(count)
                for length, count in Counter(cycle_type).items()
            )


def check_r499_numerical_scope() -> None:
    getcontext().prec = 100
    for arity in range(5, 51):
        n_r = factorial(2 * arity) // (2**arity)
        beta = Decimal(n_r).sqrt() / (Decimal(arity) ** (arity - 1))
        a_r = Decimal(arity) ** (1 - arity)
        assert beta < 1
        assert a_r + beta < 1
    # The first relevant value agrees with the registered count.
    assert factorial(10) // 2**5 == 113400


def parity_rows(arity: int):
    for inputs in product((-1, 1), repeat=arity - 1):
        yield inputs + (prod(inputs),)


def check_disconnected_cycle_no_factorization() -> None:
    for arity in range(5, 9):
        rows = tuple(parity_rows(arity))

        # Every proper marginal is the uniform product law.
        for subset_size in range(1, arity):
            for subset in combinations(range(arity), subset_size):
                counts = Counter(tuple(row[index] for index in subset) for row in rows)
                assert len(counts) == 2**subset_size
                assert len(set(counts.values())) == 1

        first_component = tuple(range(2))
        second_component = tuple(range(2, arity))
        first_moment = sum(prod(row[index] for index in first_component) for row in rows)
        second_moment = sum(prod(row[index] for index in second_component) for row in rows)
        full_moment = sum(prod(row) for row in rows)
        assert first_moment == 0
        assert second_moment == 0
        assert full_moment == len(rows)


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    source_markers = {
        "r765_all_two_cycle_wap_attack.md": (
            "exactly `544` of the\n`945=9!!` matchings",
            "G_PG-cycle-swap(d)",
            "Proving only the connected case\ndoes not automatically settle disconnected cycle unions",
        ),
        "polarized_pair_face_intertwining_r494.md": (
            "Proposition 2.1 (monochromatic-pair deletion)",
            "physical top form",
        ),
        "cycle_factor_transfer_r467.md": (
            "cycle-class Gram trace",
            "two Fubini-ordered limits of the **class\naggregate** agree",
        ),
        "hilbert_schmidt_alltwo_decay_r499.md": (
            "bound on the signed aggregate",
            "no termwise cancellation",
        ),
        "partition_sensitive_wap_leaf_r507.md": (
            "surjective non-all-two `theta` has a singleton fiber",
            "prove the reverse `HA` order",
        ),
    }
    for filename, markers in source_markers.items():
        source = (ROOT / filename).read_text(encoding="utf-8")
        for marker in markers:
            assert marker in source, (filename, marker)

    required = (
        "ACCEPT, WITH THE PHYSICAL-R494 AND AGGREGATE-SCOPE FIREWALLS",
        "N_lambda=2^(r-c(lambda)) r!/z_lambda",
        "1 aligned + 400 shared but nonaligned + 544 transverse =945",
        "945*120=113400",
        "R-046: only the aligned matching",
        "R-494: physical monochromatic-pair deletion",
        "R-507: no singleton in the all-two corner",
        "complete class aggregate",
        "same-sequence\nclass symmetry is not being promoted",
        "R-499",
        "depth-asymptotic signed aggregate statement",
        "joint spectral radius one",
        "Why disconnected cycles do not automatically factor",
        "E product_(i=1)^5 z_i=1",
        "not a separated graph cluster",
        "G_PG-cycle-swap(d)",
        "Final audit verdict: ACCEPT",
        "multiple-mixing implication\nremains unresolved",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "every all-two term is covered by R-046",
        "R-494 follows from partition incidence alone",
        "R-467 proves an arbitrary marked term is WAP",
        "R-499 is a fixed-depth WAP theorem",
        "disconnected cycles factor automatically",
        "the parity joining is a graph-origin counterexample",
        "G_PG-cycle-swap(d) is proved",
        "the universal multiple-mixing implication is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_general_matching_enumeration()
    check_r046_r494_r507_partition_typing()
    check_r467_class_inversion_scope()
    check_r499_numerical_scope()
    check_disconnected_cycle_no_factorization()
    check_scope_text()
    print("PASS verify_audit_r765_all_two_cycle_wap_attack")
    print("general matching formula / r=5 counts: PASS")
    print("R046 / physical R494 / R507 typing: PASS")
    print("R467 class scope / R499 depth aggregate scope: PASS")
    print("disconnected-cycle parity no-factorization stress: PASS")
    print("audit verdict: ACCEPT; G_PG-cycle-swap(d) remains OPEN")


if __name__ == "__main__":
    main()

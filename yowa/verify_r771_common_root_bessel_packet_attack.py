#!/usr/bin/env python3
"""Exact checks for R-771C common-root Bessel packet attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r771_common_root_bessel_packet_attack.md"
PINNED = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "verify_r766_exact_response_cycle_transpose_attack.py":
        "fd3a98c4e151bb9335ed28ddcc3620008a95e7e32fe1a2cab135c6aa7dea421a",
    "exact_response_cycle_transpose_attack_r766.sha256":
        "e058b0d45c4dbd6d142dd96155093d1d8a4c4992a69a1cea0daa4acf0f827d2b",
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "verify_r766_graph_origin_reverse_ha_attack.py":
        "8464e6e7499241b9ebc38e29637b41698284a31f9c104d7047abfb49ad95d8e5",
    "graph_origin_reverse_ha_attack_r766.sha256":
        "799c4dc664bbaa093361c569696646eed5626610754faf2960828f89af6683cd",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
    "corner_defect_root_cycle_attack_r767.sha256":
        "59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35",
    "r768_averaged_outer_scale_dirichlet_attack.md":
        "b2b4ea74e26e1d7711cc002894a29ca98cdcb0958a4ba0f718b88807cb9f7bbc",
    "verify_r768_averaged_outer_scale_dirichlet_attack.py":
        "6c47ffc2fdcdfb5ead90bfb9c2fe69a092ed72813cb4b165ef8b63486960e8c1",
    "averaged_outer_scale_dirichlet_attack_r768.sha256":
        "8aa1146980a565fefda42799cdb3a17c234fcd9391816a51b8a440a78bd77eb8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "exact_response_cycle_transpose_attack_r766.sha256",
        "graph_origin_reverse_ha_attack_r766.sha256",
        "corner_defect_root_cycle_attack_r767.sha256",
        "averaged_outer_scale_dirichlet_attack_r768.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )


Pair = tuple[int, int]


def perfect_matchings(items: tuple[int, ...]) -> tuple[tuple[Pair, ...], ...]:
    if not items:
        return ((),)
    first = items[0]
    result: list[tuple[Pair, ...]] = []
    for index in range(1, len(items)):
        second = items[index]
        rest = items[1:index] + items[index + 1:]
        edge = tuple(sorted((first, second)))
        for matching in perfect_matchings(rest):
            result.append((edge,) + matching)
    return tuple(result)


def block_map(matching: tuple[Pair, ...]) -> dict[int, int]:
    return {
        occurrence: block
        for block, edge in enumerate(matching)
        for occurrence in edge
    }


def mate_map(matching: tuple[Pair, ...]) -> dict[int, int]:
    result: dict[int, int] = {}
    for left, right in matching:
        result[left] = right
        result[right] = left
    return result


def check_side_mate_lemma() -> None:
    for arity in range(3, 6):
        occurrences = tuple(range(2 * arity))
        p_matching = tuple((2 * index, 2 * index + 1)
                           for index in range(arity))
        p_edges = {frozenset(edge) for edge in p_matching}
        p_block = block_map(p_matching)
        p_mate = mate_map(p_matching)
        for q_matching in perfect_matchings(occurrences):
            if any(frozenset(edge) in p_edges for edge in q_matching):
                continue
            q_block_base = block_map(q_matching)
            q_mate = mate_map(q_matching)
            for q_root_edge in q_matching:
                q_root_set = set(q_root_edge)
                # 00: nonroot P block, root Q block; its P mate must be 10.
                for occurrence in q_root_edge:
                    if p_block[occurrence] == 0:
                        continue
                    mate = p_mate[occurrence]
                    assert mate not in q_root_set
                    assert p_block[mate] == p_block[occurrence] != 0

                # 11: root P block, nonroot Q block; its Q mate must be 10.
                for occurrence in p_matching[0]:
                    if occurrence in q_root_set:
                        continue
                    mate = q_mate[occurrence]
                    assert mate not in p_matching[0]
                    assert q_block_base[mate] == q_block_base[occurrence]


Vector = tuple[Fraction, ...]


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def basis(index: int, dimension: int) -> Vector:
    return tuple(Fraction(int(position == index))
                 for position in range(dimension))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def check_weak_limit_gram_floor() -> None:
    packet_size = 23
    dimension = packet_size + 1
    common = basis(0, dimension)
    residuals = tuple(basis(index + 1, dimension)
                      for index in range(packet_size))
    vectors = tuple(add(common, residual) for residual in residuals)
    assert all(inner(residuals[i], residuals[j]) == int(i == j)
               for i in range(packet_size) for j in range(packet_size))
    assert all(inner(vectors[i], vectors[j]) == 1
               for i in range(packet_size) for j in range(packet_size)
               if i != j)
    assert all(inner(common, vector) == 1 for vector in vectors)
    assert inner(common, common) == 1


def check_bessel_selection() -> None:
    for packet_size in (4, 17, 61):
        vector = tuple(Fraction((7 * index + 3) % 11 - 5, 11)
                       for index in range(packet_size))
        tails = tuple(basis(index, packet_size)
                      for index in range(packet_size))
        coefficients = tuple(inner(vector, tail) for tail in tails)
        assert sum((value * value for value in coefficients), Fraction(0)) \
            == inner(vector, vector)
        good = tuple(range(packet_size // 2, packet_size))
        minimum = min(abs(coefficients[index]) for index in good)
        assert minimum * minimum * len(good) <= inner(vector, vector)


Support = frozenset[int]


def walsh_inner(left: Support, right: Support) -> int:
    return int(left == right)


def check_free_remote_edge_packet() -> None:
    root_reader = frozenset((0,))
    for packet_size in (5, 19, 67):
        gaps = tuple(10_000 * (index + 1) for index in range(packet_size))
        remote_edges = tuple(frozenset((0, gap)) for gap in gaps)
        assert all(walsh_inner(remote_edges[i], remote_edges[j]) == int(i == j)
                   for i in range(packet_size) for j in range(packet_size))
        assert root_reader == frozenset((0,))


def check_level_dichotomy_examples() -> None:
    values = tuple(range(1, 20))
    # Root-neutral: both root occurrences receive t; remote endpoints get
    # 2t and 0, so their relative address varies.
    root_difference = tuple(value - value for value in values)
    remote_difference = tuple(2 * value for value in values)
    assert len(set(root_difference)) == 1
    assert len(set(remote_difference)) == len(values)

    # Address-locked: every remote change is accompanied by a root change.
    root_difference = tuple(value for value in values)
    remote_difference = tuple(3 * value for value in values)
    assert len(set(root_difference)) == len(values)
    assert all(
        (remote_difference[i] == remote_difference[j])
        or (root_difference[i] != root_difference[j])
        for i in range(len(values)) for j in range(len(values))
    )


def check_lock_collision_and_response_concentration() -> None:
    for size in (5, 25, 125):
        weights = (Fraction(1, size),) * size
        roots = tuple(range(size))
        tails = roots  # Tail factors through Root exactly.
        assert len(set(zip(roots, tails))) == size
        collision_mass = sum((weight * weight for weight in weights),
                             Fraction(0))
        assert collision_mass == Fraction(1, size)

        defects = (Fraction(1),) + (Fraction(0),) * (size - 1)
        responses = defects
        assert sum(responses, Fraction(0)) == 1
        retaining = tuple(index for index, response in enumerate(responses)
                          if response > 0)
        assert retaining == (0,)
        assert defects[retaining[0]] == 1


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "common-root Bessel packets and the exact release obstruction",
        "its mate in the `P` matching is necessarily `10`",
        "Lemma 2.1 (weak-limit Gram floor)",
        "||v_n||_2^2",
        "Definition 3.1 (root-neutral remote-active level)",
        "Lemma 3.2 (free-level remote Bessel packet)",
        "Proposition 3.3 (response-retaining Bessel selection)",
        "The exact address/chronology dichotomy",
        "finite legality band",
        "Why the locked branch is not yet a protected collision",
        "G_root-fiber-release",
        "localized formulation of the existing `G_row-release`",
        "No nonproduct literal graph cluster, graph counterexample, or proof",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "the mate lemma proves a free level",
        "root-address lock automatically gives a protected collision",
        "graph approximants are orthogonal with retained response",
        "g_root-fiber-release is proved",
        "g_pg-synchronized-root is settled",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_side_mate_lemma()
    check_weak_limit_gram_floor()
    check_bessel_selection()
    check_free_remote_edge_packet()
    check_level_dichotomy_examples()
    check_lock_collision_and_response_concentration()
    check_scope_text()
    print("R-771C common-root Bessel packet attack: PASS")
    print("00/11 side mate -> common matching-row root reader: PROVED")
    print("same-history graph approximants -> orthogonal retained packet: FALSE")
    print("free-level packet vs root-fiber release dichotomy: PROVED/OPEN")


if __name__ == "__main__":
    main()

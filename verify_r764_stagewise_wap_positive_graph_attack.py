#!/usr/bin/env python3
"""Exact checks for the R-764W stagewise positive graph-WAP audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r764_stagewise_wap_positive_graph_attack.md"

PINNED = {
    "wap_double_limit_notes.md":
        "e65758698f6dbd81a89b73325e288833896468be81fb06059869e37357f7f00f",
    "wap_double_limit_r427.md":
        "86fc2264838a9fdf5be1b005537c7a09eabd3f29b56762bc8b607c3b8f010103",
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "polarized_pair_face_intertwining_r494.md":
        "1954f68c1b4a184a2dc0c72707e81b6513c4b10a8c54d6ce84878e8c3c78e124",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "two_arm_flat_energy_retention_r750.md":
        "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
    "r763_legal_band_chronology_attack.md":
        "41e15077f38004d067d259f5dedddb7325be7e9b825913d39834efdf68f54175",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "hilbert_schmidt_alltwo_decay_r499.md":
        "978f4fd7962e78f56bb46843f98f4666ee07b1706ab5e20c8aaa328501964ffa",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename

    for manifest in (
        "moving_local_payload_uniformity_r733.sha256",
        "origin_secret_sharing_firewall_r749.sha256",
        "two_arm_flat_energy_retention_r750.sha256",
        "legal_band_chronology_attack_r763.sha256",
        "first_swap_factorization_attack_r764.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r749_origin_secret_sharing_firewall.py",
        "verify_r750_two_arm_flat_energy_retention.py",
        "verify_r763_legal_band_chronology_attack.py",
        "verify_r764_first_swap_factorization_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def theta_r507(role: int, epsilon: int, arity: int) -> int:
    if epsilon == 0:
        return role
    if role == 0:
        return 1
    if role in (1, 2):
        return 0
    return role - 1


def check_fully_split_partition_chart() -> None:
    for arity in range(5, 13):
        occurrences = tuple(product(range(arity), (0, 1)))
        coefficient_pairs = tuple(
            (role, theta_r507(role, epsilon, arity))
            for role, epsilon in occurrences
        )

        # P meet Q is discrete iff every (A,theta) pair is unique.
        assert len(set(coefficient_pairs)) == 2 * arity

        degrees = Counter(theta for _, theta in coefficient_pairs)
        assert sorted(degrees.values()) == [1] + [2] * (arity - 2) + [3]

        # The incidence graph on theta blocks is connected.
        adjacency = {vertex: set() for vertex in range(arity)}
        for role in range(arity):
            left = theta_r507(role, 0, arity)
            right = theta_r507(role, 1, arity)
            assert left != right
            adjacency[left].add(right)
            adjacency[right].add(left)
        seen = {0}
        queue = deque([0])
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex] - seen:
                seen.add(neighbor)
                queue.append(neighbor)
        assert seen == set(range(arity))

        # In the aligned all-two chart theta=A, each A pair moves as one
        # coordinate.  This is only one all-two chart, not the definition.
        aligned_pairs = {(role, role) for role, _ in occurrences}
        assert len(aligned_pairs) == arity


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


def alternating_half_cycle_type(
    left: frozenset[tuple[int, int]],
    right: frozenset[tuple[int, int]],
) -> tuple[int, ...]:
    assert left.isdisjoint(right)
    vertices = {vertex for edge in left | right for vertex in edge}
    adjacency = {vertex: [] for vertex in vertices}
    for color, matching in ((0, left), (1, right)):
        for first, second in matching:
            adjacency[first].append((second, color))
            adjacency[second].append((first, color))
    assert all(sorted(color for _, color in edges) == [0, 1]
               for edges in adjacency.values())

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
        assert len(component) >= 4 and len(component) % 2 == 0
        half_lengths.append(len(component) // 2)
    return tuple(sorted(half_lengths))


def check_all_two_matching_cycles() -> None:
    arity = 5
    vertices = tuple(range(2 * arity))
    matchings = tuple(perfect_matchings(vertices))
    assert len(matchings) == 945
    matching_p = frozenset((2 * index, 2 * index + 1)
                           for index in range(arity))
    assert matching_p in matchings

    # All-two means precisely that Q is another perfect matching.  It may
    # be aligned, share only some P edges, or be completely transverse.
    aligned = [matching_q for matching_q in matchings if matching_q == matching_p]
    shared_nonaligned = [
        matching_q for matching_q in matchings
        if matching_q != matching_p and matching_q & matching_p
    ]
    transverse = [matching_q for matching_q in matchings
                  if matching_q.isdisjoint(matching_p)]
    assert len(aligned) == 1
    assert shared_nonaligned
    assert len(transverse) == 544

    cycle_counts = Counter(
        alternating_half_cycle_type(matching_p, matching_q)
        for matching_q in transverse
    )
    assert cycle_counts == {(5,): 384, (2, 3): 160}

    connected_q = frozenset(
        tuple(sorted((2 * index + 1, (2 * index + 2) % (2 * arity))))
        for index in range(arity)
    )
    assert connected_q in transverse
    assert alternating_half_cycle_type(matching_p, connected_q) == (5,)


def parity_distribution(arity: int) -> tuple[tuple[int, ...], ...]:
    rows = []
    for inputs in product((-1, 1), repeat=arity - 1):
        output = 1
        for value in inputs:
            output *= value
        rows.append(inputs + (output,))
    return tuple(rows)


def check_parity_proper_marginals() -> None:
    for arity in range(3, 9):
        rows = parity_distribution(arity)
        for size in range(1, arity):
            for subset in combinations(range(arity), size):
                counts = Counter(tuple(row[index] for index in subset) for row in rows)
                assert len(counts) == 2**size
                assert set(counts.values()) == {2 ** (arity - 1 - size)}


def check_parity_moving_pairing() -> None:
    # Two independent time coordinates for each of r-1 input tracks.
    for arity in range(3, 9):
        track_count = arity - 1
        for same_time in (False, True):
            total = 0
            sample_count = 0
            coordinate_count = track_count if same_time else 2 * track_count
            for bits in product((-1, 1), repeat=coordinate_count):
                if same_time:
                    at_m = bits
                    at_n = bits
                else:
                    at_m = bits[:track_count]
                    at_n = bits[track_count:]
                output_m = 1
                input_n = 1
                for value in at_m:
                    output_m *= value
                for value in at_n:
                    input_n *= value
                total += output_m * input_n
                sample_count += 1
            expectation = total / sample_count
            assert expectation == int(same_time)


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    sources = {
        filename: (ROOT / filename).read_text(encoding="utf-8")
        for filename in PINNED
    }
    source_markers = {
        "wap_double_limit_notes.md": (
            "the full function `C` on `G` **is WAP**",
            "pure joining is killed by every escaping configuration",
        ),
        "wap_double_limit_r427.md": (
            "full WAP at a least order",
            "pullback along `D:S->G` preserves WAP",
        ),
        "conditional_square_arity_lift_r425.md": (
            "conditional two-star has ordinary one-orbit origin",
            "This proof is an ordered weak-operator calculation",
        ),
        "polarized_pair_face_intertwining_r494.md": (
            "fully transverse compression",
            "monochromatic-pair deletion",
        ),
        "partition_sensitive_wap_leaf_r507.md": (
            "prove the reverse `HA` order",
            "compact transverse operator would kill `HA`",
        ),
        "moving_local_payload_uniformity_r733.md": (
            "bounded finite-complexity cell-local",
            "No growing rank",
        ),
        "origin_secret_sharing_firewall_r749.md": (
            "The first missing exchange is exactly `b_1 <-> a_2`",
            "averaged finite-window swap",
        ),
        "two_arm_flat_energy_retention_r750.md": (
            "The two readers have distinct histories",
            "common-label one-arm shortcut",
        ),
        "r763_legal_band_chronology_attack.md": (
            "The first mark-sensitive inversion is `b_1<->a_2`",
            "simultaneous response-weighted band realization",
        ),
        "r764_first_swap_factorization_attack.md": (
            "per-depth bounded separated factorization closes the first swap",
            "No uniformity in `d` is required",
        ),
        "cycle_factor_transfer_r467.md": (
            "Every pattern is a disjoint union of alternating even cycles",
            "Transpose symmetry is asserted for a conjugacy-class sum",
        ),
        "hilbert_schmidt_alltwo_decay_r499.md": (
            "bound on the signed aggregate",
            "no termwise cancellation",
        ),
    }
    for filename, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[filename], (filename, marker)

    required = (
        "stagewise WAP and the positive graph-state boundary",
        "`2r`-occurrence form",
        "G_PG-HA",
        "G_PG-cycle-swap",
        "all-two map does **not** mean",
        "disjoint union of alternating cycles",
        "connected subcase is\none alternating cycle",
        "R-467 proves transpose symmetry only for a whole cycle-type aggregate",
        "R-499 proves Hilbert--Schmidt decay\nonly for the physical signed aggregate",
        "fixed-stage R-749 response as a top form",
        "F_(A,theta,f)(a,b)",
        "R-046 moves one joining coordinate as a whole",
        "P meet Q=hat 0",
        "reverse-`HA` boundary",
        "positive parity joining has an isometric top corner",
        "=1_(m=n)",
        "is not a separated off-diagonal\ngraph cluster",
        "Minimal positive graph-state lemma",
        "G_first-stage-WAP(d)",
        "no uniform-in-depth estimate",
        "No multiple-mixing theorem and no graph counterexample is claimed",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "R-046 proves G_first-stage-WAP",
        "positivity proves G_PG-HA",
        "kappa_par is a separated off-diagonal graph cluster",
        "the R-507 half-graph is positive",
        "a uniform-in-depth constant is required",
        "mixing of all orders is false",
        "All-two components reduce to the whole-coordinate R-046 theorem",
        "all-two means P=Q",
    )
    lowered = report.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_dependencies()
    check_fully_split_partition_chart()
    check_all_two_matching_cycles()
    check_parity_proper_marginals()
    check_parity_moving_pairing()
    check_scope_text()
    print("PASS verify_r764_stagewise_wap_positive_graph_attack")
    print("R046 type audit: fully split chart has 2r occurrence lines: PASS")
    print("all-two audit: aligned P=Q separated from transverse cycles: PASS")
    print("positive parity Markov top corner is noncompact; delta matrix: PASS")
    print("verdict: G_PG-HA and G_PG-cycle-swap remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for the R-765C transverse all-two cycle WAP audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, deque
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r765_all_two_cycle_wap_attack.md"

PINNED = {
    "wap_double_limit_notes.md":
        "e65758698f6dbd81a89b73325e288833896468be81fb06059869e37357f7f00f",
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
    "verify_r764_stagewise_wap_positive_graph_attack.py":
        "e02fbb184325ca5008e15396e9459b7ceb2c7e80b3be89f1c8b03a7d18417aab",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename

    for manifest in (
        "origin_secret_sharing_firewall_r749.sha256",
        "stagewise_wap_positive_graph_attack_r764.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_stagewise_wap_positive_graph_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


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


def half_cycle_type(
    matching_p: frozenset[tuple[int, int]],
    matching_q: frozenset[tuple[int, int]],
) -> tuple[int, ...]:
    assert matching_p.isdisjoint(matching_q)
    vertices = {vertex for edge in matching_p | matching_q for vertex in edge}
    adjacency = {vertex: [] for vertex in vertices}
    for color, matching in ((0, matching_p), (1, matching_q)):
        for first, second in matching:
            adjacency[first].append((second, color))
            adjacency[second].append((first, color))
    assert all(sorted(color for _, color in neighbors) == [0, 1]
               for neighbors in adjacency.values())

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
        assert len(component) >= 4
        assert len(component) % 2 == 0
        half_lengths.append(len(component) // 2)
    return tuple(sorted(half_lengths))


def check_r5_matching_taxonomy() -> None:
    r = 5
    vertices = tuple(range(2 * r))
    matchings = tuple(perfect_matchings(vertices))
    assert len(matchings) == 945
    assert len(matchings) * 120 == 113400  # labeled all-two maps.

    matching_p = frozenset((2 * index, 2 * index + 1) for index in range(r))
    aligned = []
    shared_nonaligned = []
    transverse = []
    for matching_q in matchings:
        assert len(matching_q) == r
        assert {vertex for edge in matching_q for vertex in edge} == set(vertices)
        if matching_q == matching_p:
            aligned.append(matching_q)
        elif matching_q & matching_p:
            shared_nonaligned.append(matching_q)
        else:
            transverse.append(matching_q)

    assert len(aligned) == 1
    assert shared_nonaligned
    assert len(transverse) == 544

    types = Counter(half_cycle_type(matching_p, matching_q)
                    for matching_q in transverse)
    assert types == {(5,): 384, (2, 3): 160}

    matching_q = frozenset(
        tuple(sorted((2 * index + 1, (2 * index + 2) % (2 * r))))
        for index in range(r)
    )
    assert matching_q in transverse
    assert half_cycle_type(matching_p, matching_q) == (5,)

    # P meet Q is discrete: every P edge and Q edge meet in at most one
    # occurrence.  P join Q is indiscrete: the union graph is connected.
    assert all(len(edge_p_set & set(edge_q)) <= 1
               for edge_p in matching_p
               for edge_p_set in (set(edge_p),)
               for edge_q in matching_q)
    assert half_cycle_type(matching_p, matching_q) == (r,)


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
        "cycle_factor_transfer_r467.md": (
            "Every pattern is a disjoint union of alternating even cycles",
            "Transpose symmetry is asserted for a conjugacy-class sum",
        ),
        "polarized_pair_face_intertwining_r494.md": (
            "monochromatic-pair deletion",
            "fully transverse compression",
        ),
        "hilbert_schmidt_alltwo_decay_r499.md": (
            "bound on the signed aggregate",
            "no termwise cancellation",
        ),
        "partition_sensitive_wap_leaf_r507.md": (
            "surjective non-all-two `theta` has a singleton fiber",
            "compact transverse operator would kill `HA`",
        ),
        "rematching_lyapunov_r664.md": (
            "A licensed transverse two-cycle",
            "joint spectral radius",
        ),
        "origin_secret_sharing_firewall_r749.md": (
            "The first missing exchange is exactly `b_1 <-> a_2`",
            "fixed finite-label marked coefficient",
        ),
        "r764_stagewise_wap_positive_graph_attack.md": (
            "G_PG-cycle-swap",
            "all-two map does **not** mean",
        ),
        "verify_r764_stagewise_wap_positive_graph_attack.py": (
            "check_all_two_matching_cycles",
            "G_PG-HA and G_PG-cycle-swap remain OPEN",
        ),
    }
    for filename, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[filename], (filename, marker)

    required = (
        "transverse all-two cycle WAP audit",
        "all-two does **not** imply `P=Q`",
        "disjoint union of alternating cycles",
        "one alternating cycle through all\n   `2r` occurrences",
        "G_PG-cycle-swap(d)",
        "whole cycle-type aggregate",
        "physical signed\n  aggregate over all all-two histories at a depth",
        "The singleton leaf is absent in both orders",
        "class trace, not a marked term",
        "one-cochannel aggregate, not WAP of one table",
        "No hidden individual-cycle Schatten theorem",
        "smallest irreducible test",
        "G_PG-cycle-swap(d) + G_PG-HA(d)",
        "R-499 cannot replace it termwise",
        "No multiple-mixing conclusion and no\ngraph-origin counterexample",
    )
    for marker in required:
        assert marker in report, marker

    forbidden = (
        "`all-two` implies `P=Q`",
        "R-499 proves termwise WAP",
        "R-467 proves every marked cycle table is symmetric",
        "disconnected cycles factor automatically",
        "G_PG-cycle-swap(d) is proved",
        "the R-664 tensor is a graph-origin counterexample",
    )
    lowered = report.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_dependencies()
    check_r5_matching_taxonomy()
    check_scope_text()
    print("PASS verify_r765_all_two_cycle_wap_attack")
    print("all-two taxonomy and r=5 cycle counts: PASS")
    print("R467 class aggregate / R499 HS aggregate scope: PASS")
    print("verdict: G_PG-cycle-swap remains OPEN")


if __name__ == "__main__":
    main()

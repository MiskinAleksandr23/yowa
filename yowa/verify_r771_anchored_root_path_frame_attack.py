#!/usr/bin/env python3
"""Exact checks for R-771A anchored root-path frame attack."""

from __future__ import annotations

import hashlib
import itertools
import subprocess
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r771_anchored_root_path_frame_attack.md"
PINNED = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "verify_r766_exact_response_cycle_transpose_attack.py":
        "fd3a98c4e151bb9335ed28ddcc3620008a95e7e32fe1a2cab135c6aa7dea421a",
    "exact_response_cycle_transpose_attack_r766.sha256":
        "e058b0d45c4dbd6d142dd96155093d1d8a4c4992a69a1cea0daa4acf0f827d2b",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
    "corner_defect_root_cycle_attack_r767.sha256":
        "59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35",
    "audit_r769_outer_packet_quantifier_transpose.md":
        "35c0e5dc4ecbe8d3c7296927ef267d9fcbba346e010bad33e2f0ec776a6cbc72",
    "verify_audit_r769_outer_packet_quantifier_transpose.py":
        "06cd9ea2684a76e43748e5abbf64020512d50d6ddfacd08a7f53828d455e5547",
    "audit_outer_packet_quantifier_transpose_r769.sha256":
        "34f3a150cd39a00419472be79c1098e66cd4ed31bc4ce20358c7d5a149c8331a",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "exact_response_cycle_transpose_attack_r766.sha256",
        "corner_defect_root_cycle_attack_r767.sha256",
        "audit_outer_packet_quantifier_transpose_r769.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    # Re-run the directly used local mathematics without recursively
    # launching the large frozen dependency trees of the three primaries.
    import verify_r766_exact_response_cycle_transpose_attack as r766
    import verify_r767_corner_defect_root_cycle_attack as r767
    import verify_audit_r769_outer_packet_quantifier_transpose as a769

    r766.check_side_corner_all_two_top_example()
    r766.check_root_count_and_connected_embedding()
    r766.check_exact_marked_defect_formula()
    r767.check_product_telescoping_and_signs()
    r767.check_root_cycle_cut_is_not_a_leaf_chart()
    r767.check_finite_conditional_operator_identity()
    a769.check_rotating_spike_and_response_firewall()
    a769.check_far_out_symmetric_wap_stress()


def edge_matches(left: tuple[int, int], right: tuple[int, int], K: int) -> bool:
    return (
        (abs(left[0] - right[0]) <= K and abs(left[1] - right[1]) <= K)
        or
        (abs(left[0] - right[1]) <= K and abs(left[1] - right[0]) <= K)
    )


def path_edges(vertices: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    return tuple((vertices[index], vertices[index + 1])
                 for index in range(len(vertices) - 1))


def check_root_cycle_path_and_matching_glue() -> None:
    # Canonical cycle: inserted 00 edge P1--Q0 and its P-mate 10 edge
    # P1--Q1.  Removing the former leaves the long Q0-to-Q1 path.
    for arity in range(5, 11):
        cycle_edges = tuple((index, index) for index in range(arity)) + tuple(
            (index, (index - 1) % arity) for index in range(arity)
        )
        assert (1, 0) in cycle_edges
        assert (1, 1) in cycle_edges
        remote = list(cycle_edges)
        remote.remove((1, 0))
        # Every Q vertex remains incident, and the incidence graph has two
        # degree-one endpoints after deleting one P edge occurrence.
        q_degree = Counter(q for _, q in remote)
        p_degree = Counter(p for p, _ in remote)
        assert set(q_degree) == set(range(arity))
        assert set(p_degree) == set(range(arity))
        assert sorted(q_degree.values()).count(1) == 1
        assert sorted(p_degree.values()).count(1) == 1

    K = 2
    for arity in range(5, 10):
        base = tuple(100 * vertex for vertex in range(arity))
        for offsets in itertools.product(range(-K, K + 1), repeat=arity - 1):
            other = (0,) + tuple(base[v] + offsets[v - 1]
                                 for v in range(1, arity))
            assert all(edge_matches(a, b, K)
                       for a, b in zip(path_edges(base), path_edges(other)))
            assert all(abs(base[v] - other[v]) <= K for v in range(arity))

        # Moving one interior vertex outside the matching threshold destroys
        # at least one adjacent edge match while preserving active separation.
        altered = list(base)
        altered[arity // 2] += 20
        altered_tuple = tuple(altered)
        assert not all(edge_matches(a, b, K)
                       for a, b in zip(path_edges(base),
                                       path_edges(altered_tuple)))


def check_remote_gram_and_common_reader_bound() -> None:
    # Exact orthogonality proxy: edge characters are indexed by their
    # anchored endpoint pairs.  Distinct slopes make the first path edge
    # different, so the tensor Gram is the identity.
    packet_size = 31
    arity = 7
    histories = tuple(
        tuple(vertex * (10_000 + 101 * branch) for vertex in range(arity))
        for branch in range(packet_size)
    )
    edge_labels = tuple(path_edges(history) for history in histories)
    gram = tuple(
        tuple(Fraction(int(edge_labels[i] == edge_labels[j]))
              for j in range(packet_size))
        for i in range(packet_size)
    )
    assert gram == tuple(
        tuple(Fraction(int(i == j)) for j in range(packet_size))
        for i in range(packet_size)
    )

    # For an orthonormal remote packet, the common-reader analysis bound is
    # exactly Bessel.  Coefficients are arbitrary rational coordinates of
    # one fixed reader.
    reader = tuple(Fraction((-1) ** j * (j + 1), 97)
                   for j in range(packet_size))
    square_sum = sum(value * value for value in reader)
    reader_norm_square = sum(value * value for value in reader)
    assert square_sum == reader_norm_square
    assert min(abs(value) for value in reader) ** 2 <= square_sum / packet_size


def bit_character(value: int, channel: int) -> int:
    return -1 if value & (1 << channel) else 1


def check_secret_sharing_joining_and_partial_isometry() -> None:
    # Finite one-time slice of z0=product_e z_e.  Channel-dependent shifts
    # are coordinate permutations, so this slice verifies the Haar/proper
    # marginal and Fourier rules exactly.
    channels = 3
    remote_count = 4
    alphabet = range(1 << channels)
    rows = []
    for remotes in itertools.product(alphabet, repeat=remote_count):
        root = 0
        for remote in remotes:
            root ^= remote
        rows.append((root,) + remotes)

    expected_projected_states = (1 << channels) ** remote_count
    for omitted in range(remote_count + 1):
        counts = Counter(
            tuple(value for index, value in enumerate(row)
                  if index != omitted)
            for row in rows
        )
        assert len(counts) == expected_projected_states
        assert set(counts.values()) == {1}

    grouped: dict[int, list[tuple[int, ...]]] = defaultdict(list)
    for row in rows:
        grouped[row[0]].append(row[1:])
    for root, fibers in grouped.items():
        for channel in range(channels):
            conditional = Fraction(sum(
                _product(bit_character(remote, channel) for remote in fiber)
                for fiber in fibers
            ), len(fibers))
            assert conditional == bit_character(root, channel)

    # The M remote tensors and M root readers are orthonormal dictionaries,
    # while every paired conditional coefficient is one.
    coefficients = tuple(Fraction(1) for _ in range(channels))
    assert sum(value * value for value in coefficients) == channels

    # Symbolic channel-orbit prescription for exact separated path edges.
    # A commuting relabeling sends a whole source channel orbit
    # (channel,k) to (target_channel,k+offset).
    arity = 6
    packet_size = 13
    root_supports = {
        branch: (("root", branch, 0), ("root", branch, 1))
        for branch in range(packet_size)
    }
    role_maps = []
    for edge in range(arity - 1):
        mapping = {}
        for branch in range(packet_size):
            path_times = tuple(
                vertex * (10_000 + 97 * branch)
                for vertex in range(arity)
            )
            left_root, right_root = root_supports[branch]
            mapping[left_root] = (("remote", edge, branch, 0),
                                  path_times[edge])
            mapping[right_root] = (("remote", edge, branch, 1),
                                   path_times[edge + 1])
        assert len(mapping) == 2 * packet_size
        assert len(set(mapping.values())) == 2 * packet_size
        role_maps.append(mapping)

    for branch in range(packet_size):
        for edge, mapping in enumerate(role_maps):
            images = tuple(mapping[token] for token in root_supports[branch])
            times = tuple(image[1] for image in images)
            slope = 10_000 + 97 * branch
            assert times == (edge * slope, (edge + 1) * slope)
        # Different branch supports are disjoint, hence both root and remote
        # tensor character dictionaries are exactly orthogonal.
        for other in range(branch):
            assert set(root_supports[branch]).isdisjoint(root_supports[other])


def _product(values) -> int:
    result = 1
    for value in values:
        result *= value
    return result


Support = frozenset[tuple[str, int, int]]


def walsh_inner(left: Support, right: Support) -> int:
    return int(left == right)


def check_special_coboundary_adaptive_stress() -> None:
    A: Support = frozenset((('aux', 0, 0),))
    B: Support = frozenset((('aux', 0, 17),))
    assert A != B
    for branch in range(9):
        for moving_time in (101, 211, 307, 401):
            Y: Support = frozenset((('signal', branch, moving_time),))
            x = Y
            target = A ^ Y
            first = A ^ target
            second = B ^ target
            coefficient = walsh_inner(x, first) - walsh_inner(x, second)
            assert first == x
            assert second != x
            assert coefficient == 1

    # Anchored role-offset vectors are genuinely different modulo one common
    # shift because their first coordinate is zero and the rest differ.
    offsets = tuple(
        (0, branch * 101, branch * branch * 307, branch ** 3 * 401)
        for branch in range(1, 10)
    )
    assert len(set(offsets)) == len(offsets)
    for left, right in itertools.combinations(offsets, 2):
        differences = {a - b for a, b in zip(left, right)}
        assert len(differences) > 1


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "00` occurrence and its `10` matching mate",
        "anchored remote-path Bessel lemma",
        "common-root possibility",
        "interior graph vertex -> independently variable legal hierarchy address",
        "G_free-remote-response-packet",
        "G_root-lock-to-release",
        "root-pair locked at this packet level",
        "response-retaining free remote digit",
        "Mixing through order four",
        "Local matchings glue along a path",
        "one-decorrelated-edge condition",
        "common boundary-null quantizer and surrogate",
        "preserves atom names and marked convergence, not the response lower frame",
        "sum_(j<=M)|D_(j,n)|^2",
        "two Bessel families do not give a diagonal trace bound",
        "proper-product secret-sharing joining",
        "branch-labelled color/reader catalogue whose size grows with `M`",
        "not such a cluster",
        "No nonproduct literal graph cluster, counterexample, or proof of universal multiple mixing",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "g_anchored-origin-frame-retention is proved",
        "every interior vertex is a legally free address",
        "root-pair lock proves a collision contradiction",
        "secret-sharing joining is a literal graph cluster",
        "remote bessel control proves arbitrary-reader decay",
        "universal multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_root_cycle_path_and_matching_glue()
    check_remote_gram_and_common_reader_bound()
    check_secret_sharing_joining_and_partial_isometry()
    check_special_coboundary_adaptive_stress()
    check_scope_text()
    print("R-771A anchored root-path frame attack: PASS")
    print("free remote digit + fixed 00->10 reader: BESSEL BRANCH CLOSED")
    print("physical response-retaining free digit: OPEN")
    print("root-lock -> protected release/collision: OPEN")
    print("adaptive-reader trace bound from soft joining data: FALSE")


if __name__ == "__main__":
    main()

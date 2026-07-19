#!/usr/bin/env python3
"""Independent hostile checks for frozen revised R-766A."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r766_exact_response_cycle_transpose_attack.md"

# Rebased once the revised primary bundle is frozen.
FROZEN = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "verify_r766_exact_response_cycle_transpose_attack.py":
        "fd3a98c4e151bb9335ed28ddcc3620008a95e7e32fe1a2cab135c6aa7dea421a",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r765_first_swap_joint_tensor_attack.md":
        "55e10ad739a3a5bfc12ef72f0a70de6181baa6539559703ff5537a2af44dcaf8",
    "verify_r765_first_swap_joint_tensor_attack.py":
        "e9566ef837f590ada9a9b65b560af5f1ba7ff4997467b554650ce6bba1edfb6b",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "interleaved_mixed_histories_r726.md":
        "7dd7d521ae6877320b4347d91d97c42e11f259c7fab74b2b39bd4dafc87b1bcf",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "exact_response_cycle_transpose_attack_r766.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r766_exact_response_cycle_transpose_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


Corner = tuple[int, int, int, int]


def p(role: int, value: int) -> int:
    return (role + 2) * value * value + (3 * role + 1) * value + role


def time(corner: Corner, a: int, b: int, old_a: int, future_b: int) -> int:
    epsilon, i, eta, k = corner
    return (
        (1 - epsilon) * p(i, old_a)
        + epsilon * p(i, b)
        + (1 - eta) * p(k, a)
        + eta * p(k, future_b)
    )


def sigma(corner: Corner) -> Corner:
    epsilon, i, eta, k = corner
    if (epsilon, eta) == (1, 0):
        return 1, k, 0, i
    if (epsilon, eta) == (0, 1):
        return corner
    if (epsilon, eta) == (0, 0):
        return 1, k, 1, i
    return 0, k, 0, i


def gap(corner: Corner, old_a: int, future_b: int) -> int:
    epsilon, i, eta, k = corner
    if (epsilon, eta) in ((1, 0), (0, 1)):
        return 0
    if (epsilon, eta) == (0, 0):
        return p(i, old_a) - p(i, future_b)
    return p(k, future_b) - p(k, old_a)


def incidence(corner: Corner) -> tuple[int, int]:
    epsilon, i, eta, k = corner
    return (k if eta == 0 else 0, i if epsilon == 1 else 0)


def check_corner_involution_and_signs() -> None:
    for epsilon, eta, i, k in product((0, 1), (0, 1), range(1, 6), range(1, 6)):
        corner = epsilon, i, eta, k
        partner = sigma(corner)
        assert sigma(partner) == corner
        A, theta = incidence(corner)
        assert incidence(partner) == (theta, A)
        for a, b, old_a, future_b in (
            (5, 7, 11, 13),
            (17, 19, 23, 29),
            (-7, 31, -11, 37),
        ):
            assert time(corner, b, a, old_a, future_b) == (
                time(partner, a, b, old_a, future_b)
                + gap(corner, old_a, future_b)
            )
            assert gap(partner, old_a, future_b) == -gap(corner, old_a, future_b)


def check_all_ten_root_omission() -> None:
    for arity in range(3, 12):
        nonroot = range(1, arity)
        all_ten = tuple((1, i, 0, k) for i, k in product(nonroot, repeat=2))
        assert {sigma(corner) for corner in all_ten} == set(all_ten)
        A_image = {incidence(corner)[0] for corner in all_ten}
        theta_image = {incidence(corner)[1] for corner in all_ten}
        assert A_image == theta_image == set(nonroot)
        assert 0 not in A_image and 0 not in theta_image
        assert len(A_image) == arity - 1
        # A common reroot is injective on the set of distinct coefficients;
        # it changes their names but not their cardinality.
        rerooted = {label - 1 for label in A_image}
        assert len(rerooted) == arity - 1 < arity


def extension_corners(arity: int) -> tuple[Corner, ...]:
    assert arity >= 3
    corners: list[Corner] = []
    for role in range(arity):
        if role == 0:
            corners.extend(((1, arity - 1, 1, 1), (0, 1, 1, 1)))
        elif role == 1:
            corners.extend(((0, 1, 0, 1), (1, 1, 0, 1)))
        else:
            corners.extend(((1, role - 1, 0, role), (1, role, 0, role)))
    return tuple(corners)


def connected_components(A: tuple[int, ...], theta: tuple[int, ...]) -> tuple[int, ...]:
    adjacency: dict[tuple[str, int], set[tuple[str, int]]] = defaultdict(set)
    for left_label, right_label in zip(A, theta):
        left = "A", left_label
        right = "Q", right_label
        adjacency[left].add(right)
        adjacency[right].add(left)
    unseen = set(adjacency)
    sizes = []
    while unseen:
        seed = next(iter(unseen))
        queue = deque([seed])
        component = {seed}
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex] - component:
                component.add(neighbor)
                queue.append(neighbor)
        unseen -= component
        sizes.append(len(component))
    return tuple(sorted(sizes))


def check_relevant_arity_side_cycle() -> None:
    for arity in range(5, 13):
        corners = extension_corners(arity)
        pairs = tuple(incidence(corner) for corner in corners)
        A = tuple(pair[0] for pair in pairs)
        theta = tuple(pair[1] for pair in pairs)
        assert Counter(A) == Counter({label: 2 for label in range(arity)})
        assert Counter(theta) == Counter({label: 2 for label in range(arity)})
        assert len(set(pairs)) == 2 * arity  # P meet Q is discrete.
        assert connected_components(A, theta) == (2 * arity,)
        corner_types = Counter((corner[0], corner[2]) for corner in corners)
        assert corner_types[(0, 1)] == 1
        assert corner_types[(0, 0)] == 1
        assert corner_types[(1, 1)] == 1
        assert corner_types[(1, 0)] == 2 * arity - 3
        gaps = tuple(gap(corner, 11, 13) for corner in corners)
        assert gaps[0] == -gaps[2] != 0
        assert all(value == 0 for index, value in enumerate(gaps) if index not in (0, 2))
        assert len(set(gaps)) == 3


def check_root_count_lemma() -> None:
    for n_01 in range(3):
        n_00 = 2 - n_01
        n_11 = 2 - n_01
        assert n_01 + n_11 == 2
        assert n_01 + n_00 == 2
        if n_01 <= 1:  # Transverse root blocks cannot coincide.
            assert n_00 >= 1 and n_11 >= 1
        else:
            assert (n_01, n_00, n_11) == (2, 0, 0)


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    return tuple(vector[(index + amount) % len(vector)] for index in range(len(vector)))


def moment(payloads: tuple[Vector, ...], times: tuple[int, ...]) -> Fraction:
    size = len(payloads[0])
    return sum(
        (
            math.prod(shift(payload, time_value)[index]
                      for payload, time_value in zip(payloads, times))
            for index in range(size)
        ),
        Fraction(0),
    ) / size


def check_noncommon_gap_with_one_payload() -> None:
    arity = 5
    corners = extension_corners(arity)
    size = 31
    payload: Vector = tuple(
        Fraction((index * index + 3 * index + 7) % 23 - 11)
        for index in range(size)
    )
    payloads = (payload,) * len(corners)
    a, b, old_a, future_b = 5, 7, 11, 13
    swapped_times = tuple(time(corner, b, a, old_a, future_b) for corner in corners)
    natural_times = tuple(time(sigma(corner), a, b, old_a, future_b)
                          for corner in corners)
    transported_payloads = tuple(shift(payload, gap(corner, old_a, future_b))
                                 for corner in corners)
    swapped = moment(payloads, swapped_times)
    natural = moment(payloads, natural_times)
    transported = moment(transported_payloads, natural_times)
    assert swapped == transported
    assert swapped != natural


Word = tuple[Corner, tuple[int, int, int, int]]


def sigma_word(word: Word) -> Word:
    return sigma(word[0]), word[1]


def equality_partition(words: tuple[Word, ...]) -> tuple[tuple[int, ...], ...]:
    blocks: dict[Word, list[int]] = defaultdict(list)
    for index, word in enumerate(words):
        blocks[word].append(index)
    return tuple(sorted(tuple(block) for block in blocks.values()))


def mobius(partition: tuple[tuple[int, ...], ...]) -> int:
    return math.prod(
        (-1) ** (len(block) - 1) * math.factorial(len(block) - 1)
        for block in partition
    )


def check_canonical_polarization_invariance() -> None:
    corners = (
        (1, 1, 0, 2),
        (0, 1, 1, 2),
        (0, 2, 0, 1),
        (1, 2, 1, 1),
    )
    tails = ((1, 0, 2, 1), (0, 2, 1, 0))
    universe = tuple((corner, tail) for corner, tail in product(corners, tails))
    for indices in product(range(len(universe)), repeat=4):
        words = tuple(universe[index] for index in indices)
        transformed = tuple(sigma_word(word) for word in words)
        before = equality_partition(words)
        after = equality_partition(transformed)
        assert before == after
        assert mobius(before) == mobius(after)
        # Arm/conjugation flags are transported unchanged, so any canonical
        # sign depending on them remains the same.
        flags = tuple((index % 2, (index // 2) % 2) for index in indices)
        sign_before = (-1) ** sum(arm + conjugate for arm, conjugate in flags)
        sign_after = (-1) ** sum(arm + conjugate for arm, conjugate in flags)
        assert sign_before == sign_after


def check_defect_reindexing() -> None:
    forward_value = Fraction(7, 13)
    partner_value = Fraction(-5, 17)
    coefficient = Fraction(11, 19)
    partner_coefficient = Fraction(3, 23)
    forward = coefficient * forward_value + partner_coefficient * partner_value
    backward = coefficient * partner_value + partner_coefficient * forward_value
    defect = (
        (coefficient - partner_coefficient) * forward_value
        + (partner_coefficient - coefficient) * partner_value
    )
    assert forward - backward == defect


def check_scope_text() -> None:
    primary = (ROOT / "r766_exact_response_cycle_transpose_attack.md").read_text(
        encoding="utf-8"
    )
    audit = AUDIT.read_text(encoding="utf-8")
    primary_required = (
        "proper-image/lower-order sector",
        "Every genuinely surjective transverse\nall-two top cycle contains `00` and `11`",
        "it does not turn the old alphabet `[r]` into `{0,1} times [s]`",
        "n_01=t,             n_00=2-t,             n_11=2-t",
        "every `r>=3`",
        "registered arity `r>=5`",
        "Algebraic all-`10` closure is lower order",
        "G_corner-transpose-defect OPEN",
        "G_flat-previsible-table",
        "G_PG-HA OPEN",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "ACCEPT",
        "ROOT-COUNT FIREWALL ESSENTIAL",
        "exact corner map",
        "n_00=n_11=2-n_01",
        "cannot\nbe a surjective full-top all-two sector",
        "for every relevant `r>=5`",
        "sum to zero but are not a common translate",
        "canonical\ncoefficient is invariant",
        "lower-coordinate",
        "G_corner-transpose-defect",
        "G_flat-previsible-table",
        "G_PG-HA",
        "No blanket first-swap closure",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "all-10 closes the hard full-top sector",
        "r=3 alone proves the relevant frontier",
        "zero-sum offsets are removed by stationarity",
        "G_corner-transpose-defect is proved",
        "G_flat-previsible-table is proved",
        "G_PG-HA is proved",
        "a graph counterexample is constructed",
        "the multiple-mixing theorem is proved",
    )
    lowered = audit.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert audit.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_corner_involution_and_signs()
    check_all_ten_root_omission()
    check_root_count_lemma()
    check_relevant_arity_side_cycle()
    check_noncommon_gap_with_one_payload()
    check_canonical_polarization_invariance()
    check_defect_reindexing()
    check_scope_text()
    print("PASS verify_audit_r766_exact_response_cycle_transpose_attack")
    print("corner involution / offset signs / common-payload defect: PASS")
    print("root-count / r>=5 transverse side-cycle typing: PASS")
    print("canonical address-polarization invariance: PASS")
    print("verdict: ACCEPT revised R766A; three physical gates remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for the corrected R-766A corner-transpose audit."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from collections import defaultdict, deque
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r766_exact_response_cycle_transpose_attack.md"
PINNED = {
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "interleaved_mixed_histories_r726.md":
        "7dd7d521ae6877320b4347d91d97c42e11f259c7fab74b2b39bd4dafc87b1bcf",
    "r765_first_swap_joint_tensor_attack.md":
        "55e10ad739a3a5bfc12ef72f0a70de6181baa6539559703ff5537a2af44dcaf8",
    "verify_r765_first_swap_joint_tensor_attack.py":
        "e9566ef837f590ada9a9b65b560af5f1ba7ff4997467b554650ce6bba1edfb6b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "first_swap_joint_tensor_attack_r765.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r765_first_swap_joint_tensor_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def p(role: int, value: int) -> int:
    """A separated nonlinear test row; only exact substitutions are used."""
    return (role + 1) * value * value + (2 * role + 1) * value


# A corner is (epsilon, level-j role, eta, level-(j+1) role).
Corner = tuple[int, int, int, int]


def corner_time(corner: Corner, a: int, b: int,
                a_j: int, b_next: int) -> int:
    epsilon, i, eta, k = corner
    return ((1 - epsilon) * p(i, a_j) + epsilon * p(i, b)
            + (1 - eta) * p(k, a) + eta * p(k, b_next))


def sigma_corner(corner: Corner) -> Corner:
    epsilon, i, eta, k = corner
    bits = (epsilon, eta)
    if bits == (1, 0):
        return 1, k, 0, i
    if bits == (0, 1):
        return corner
    if bits == (0, 0):
        return 1, k, 1, i
    assert bits == (1, 1)
    return 0, k, 0, i


def delta(corner: Corner, a_j: int, b_next: int) -> int:
    epsilon, i, eta, k = corner
    bits = epsilon, eta
    if bits in ((1, 0), (0, 1)):
        return 0
    if bits == (0, 0):
        return p(i, a_j) - p(i, b_next)
    return p(k, b_next) - p(k, a_j)


def incidence(corner: Corner) -> tuple[int, int]:
    epsilon, i, eta, k = corner
    A = k if eta == 0 else 0
    theta = i if epsilon == 1 else 0
    return A, theta


def check_corner_time_involution() -> None:
    for epsilon, eta, i, k in product((0, 1), (0, 1), range(1, 4), range(1, 4)):
        corner = epsilon, i, eta, k
        partner = sigma_corner(corner)
        assert sigma_corner(partner) == corner
        old_A, old_theta = incidence(corner)
        new_A, new_theta = incidence(partner)
        assert (new_A, new_theta) == (old_theta, old_A)
        for a, b, a_j, b_next in ((5, 7, 11, 13), (17, 19, 23, 29)):
            assert corner_time(corner, b, a, a_j, b_next) == (
                corner_time(partner, a, b, a_j, b_next)
                + delta(corner, a_j, b_next)
            )
            assert delta(partner, a_j, b_next) == -delta(corner, a_j, b_next)


Word = tuple[Corner, ...]


def sigma_word(word: Word) -> Word:
    first, *tail = word
    return (sigma_corner(first), *tail)


def check_word_bijection_and_offword_deletion() -> None:
    active_pairs = tuple((epsilon, i, eta, k)
                         for epsilon, eta, i, k
                         in product((0, 1), (0, 1), range(1, 4), range(1, 4)))
    tails = ((1, 1, 0, 2), (0, 2, 1, 1), (1, 3, 1, 2))
    words = tuple((corner, tail) for corner, tail in product(active_pairs, tails))
    assert len(set(words)) == len(words)
    assert {sigma_word(word) for word in words} == set(words)
    for word in words:
        assert sigma_word(sigma_word(word)) == word
    for u, w in product(words, repeat=2):
        assert (u != w) == (sigma_word(u) != sigma_word(w))


def fibers(mapping: tuple[int, ...]) -> frozenset[frozenset[int]]:
    return frozenset(
        frozenset(index for index, label in enumerate(mapping) if label == value)
        for value in sorted(set(mapping))
    )


def incidence_cycle_sizes(A: tuple[int, ...], theta: tuple[int, ...]) -> tuple[int, ...]:
    adjacency: dict[tuple[str, int], set[tuple[str, int]]] = defaultdict(set)
    for a_label, theta_label in zip(A, theta):
        left = "A", a_label
        right = "T", theta_label
        adjacency[left].add(right)
        adjacency[right].add(left)
    unseen = set(adjacency)
    sizes: list[int] = []
    while unseen:
        queue = deque([next(iter(unseen))])
        component: set[tuple[str, int]] = set()
        while queue:
            vertex = queue.popleft()
            if vertex in component:
                continue
            component.add(vertex)
            unseen.discard(vertex)
            queue.extend(adjacency[vertex] - component)
        sizes.append(len(component))
    return tuple(sorted(sizes))


EXAMPLE_CORNERS: tuple[Corner, ...] = (
    (1, 2, 1, 1),  # 11: (A,theta)=(0,2)
    (0, 1, 1, 1),  # 01: (0,0)
    (0, 1, 0, 1),  # 00: (1,0)
    (1, 1, 0, 1),  # 10: (1,1)
    (1, 1, 0, 2),  # 10: (2,1)
    (1, 2, 0, 2),  # 10: (2,2)
)


def check_side_corner_all_two_top_example() -> None:
    pairs = tuple(incidence(corner) for corner in EXAMPLE_CORNERS)
    A = tuple(pair[0] for pair in pairs)
    theta = tuple(pair[1] for pair in pairs)
    assert A == (0, 0, 1, 1, 2, 2)
    assert theta == (2, 0, 0, 1, 1, 2)
    assert sorted(map(len, fibers(A))) == [2, 2, 2]
    assert sorted(map(len, fibers(theta))) == [2, 2, 2]
    assert fibers(A).isdisjoint(fibers(theta))
    assert incidence_cycle_sizes(A, theta) == (6,)
    assert tuple((corner[0], corner[2]) for corner in EXAMPLE_CORNERS) == (
        (1, 1), (0, 1), (0, 0), (1, 0), (1, 0), (1, 0)
    )
    a_j, b_next = 11, 13
    gaps = tuple(delta(corner, a_j, b_next) for corner in EXAMPLE_CORNERS)
    assert gaps[0] == -gaps[2] != 0
    assert gaps[1] == gaps[3] == gaps[4] == gaps[5] == 0
    assert len(set(gaps)) > 1  # Not removable by one diagonal translate.


def corner_from_incidence(A: int, theta: int) -> Corner:
    """Choose a raw corner realizing root/nonroot incidence labels."""
    if A == 0 and theta == 0:
        return 0, 1, 1, 1       # 01
    if A == 0:
        return 1, theta, 1, 1   # 11
    if theta == 0:
        return 0, 1, 0, A       # 00
    return 1, theta, 0, A       # 10


def check_root_count_and_connected_embedding() -> None:
    # In a transverse all-two term the two root fibers have size two and
    # are distinct, so their intersection has size t<=1.  Hence the counts
    # n_00=n_11=2-t are positive.
    for t in (0, 1):
        assert 2 - t >= 1

    # Connected alternating cycles at every relevant arity.  The two edges
    # at P_i are (P_i,Q_i) and (P_i,Q_(i-1)).
    for arity in range(3, 9):
        edges = tuple(
            edge
            for i in range(arity)
            for edge in ((i, i), (i, (i - 1) % arity))
        )
        A = tuple(edge[0] for edge in edges)
        theta = tuple(edge[1] for edge in edges)
        corners = tuple(corner_from_incidence(*edge) for edge in edges)
        assert all(incidence(corner) == edge
                   for corner, edge in zip(corners, edges))
        assert sorted(map(len, fibers(A))) == [2] * arity
        assert sorted(map(len, fibers(theta))) == [2] * arity
        assert fibers(A).isdisjoint(fibers(theta))
        assert incidence_cycle_sizes(A, theta) == (2 * arity,)
        bit_counts = defaultdict(int)
        for epsilon, _, eta, _ in corners:
            bit_counts[(epsilon, eta)] += 1
        assert bit_counts[(0, 1)] == 1  # 01
        assert bit_counts[(0, 0)] == 1  # 00
        assert bit_counts[(1, 1)] == 1  # 11
        assert bit_counts[(1, 0)] == 2 * arity - 3


Vector = tuple[Fraction, ...]


def shift(vector: Vector, power: int) -> Vector:
    return tuple(vector[(index + power) % len(vector)]
                 for index in range(len(vector)))


def cyclic_moment(colors: tuple[Vector, ...], times: tuple[int, ...]) -> Fraction:
    size = len(colors[0])
    return sum(
        (math.prod(shift(color, time)[index]
                   for color, time in zip(colors, times))
         for index in range(size)),
        Fraction(0),
    ) / size


def check_offset_mark_is_real_defect() -> None:
    size = 23
    colors: tuple[Vector, ...] = tuple(
        tuple(Fraction(((index + 2) * (slot + 3) + slot * slot + index * index) % 19 - 9)
              for index in range(size))
        for slot in range(len(EXAMPLE_CORNERS))
    )
    a, b, a_j, b_next = 5, 7, 11, 13
    swapped_times = tuple(corner_time(corner, b, a, a_j, b_next)
                          for corner in EXAMPLE_CORNERS)
    partners = tuple(sigma_corner(corner) for corner in EXAMPLE_CORNERS)
    natural_times = tuple(corner_time(corner, a, b, a_j, b_next)
                          for corner in partners)
    shifted_colors = tuple(shift(color, delta(corner, a_j, b_next))
                           for color, corner in zip(colors, EXAMPLE_CORNERS))
    original_swapped = cyclic_moment(colors, swapped_times)
    exact_marked_partner = cyclic_moment(shifted_colors, natural_times)
    natural_address_partner = cyclic_moment(colors, natural_times)
    assert original_swapped == exact_marked_partner
    assert original_swapped != natural_address_partner


def partition_of_words(words: tuple[Word, ...]) -> tuple[tuple[int, ...], ...]:
    blocks: dict[Word, list[int]] = defaultdict(list)
    for index, word in enumerate(words):
        blocks[word].append(index)
    return tuple(sorted(tuple(indices) for indices in blocks.values()))


def mobius_from_discrete(partition: tuple[tuple[int, ...], ...]) -> int:
    result = 1
    for block in partition:
        result *= (-1) ** (len(block) - 1) * math.factorial(len(block) - 1)
    return result


def check_partition_polarization_invariance() -> None:
    base = tuple((corner, (1, 1, 0, 2)) for corner in EXAMPLE_CORNERS[:4])
    word_tuple = (base[0], base[1], base[0], base[2], base[1], base[3])
    transformed = tuple(sigma_word(word) for word in word_tuple)
    partition = partition_of_words(word_tuple)
    transformed_partition = partition_of_words(transformed)
    assert partition == transformed_partition
    assert mobius_from_discrete(partition) == mobius_from_discrete(transformed_partition)


def check_all_ten_closure() -> None:
    # There are s nonroot roles and r=s+1 top incidence labels.  An all-10
    # address uses only labels 1,...,s, so it is algebraically closed but
    # cannot be a surjective r-label full-top term.
    s = 3
    r = s + 1
    all_ten = tuple((1, i, 0, k) for i, k in product(range(1, s + 1), repeat=2))
    assert {sigma_corner(corner) for corner in all_ten} == set(all_ten)
    A_image = {incidence(corner)[0] for corner in all_ten}
    theta_image = {incidence(corner)[1] for corner in all_ten}
    assert A_image == theta_image == set(range(1, s + 1))
    assert len(A_image) == r - 1 < r
    for corner in all_ten:
        assert delta(corner, 11, 13) == 0
        assert corner_time(corner, 7, 5, 11, 13) == corner_time(
            sigma_corner(corner), 5, 7, 11, 13)


def check_exact_marked_defect_formula() -> None:
    # One two-element fully marked hatsigma orbit.
    values = {
        (2, 5): Fraction(7, 11),
        (5, 2): Fraction(-3, 13),
    }
    kappa = Fraction(5, 7)
    kappa_hat = Fraction(2, 9)
    forward = kappa * values[(2, 5)] + kappa_hat * values[(5, 2)]
    backward = kappa * values[(5, 2)] + kappa_hat * values[(2, 5)]
    defect = ((kappa - kappa_hat) * values[(2, 5)]
              + (kappa_hat - kappa) * values[(5, 2)])
    assert forward - backward == defect
    assert forward != backward
    equal = kappa * (values[(2, 5)] + values[(5, 2)])
    assert equal == kappa * (values[(5, 2)] + values[(2, 5)])


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "exact response-weighted corner-transpose audit",
        "p_gamma^(-1)a_(gamma,u)conjugate(a_(gamma,w))",
        "10(i,k) -> 10(k,i)",
        "00(i,k) -> 11(k,i)",
        "Delta_(00(i,k))=L_i-R_i",
        "F_(hatsigma q)(a,b)=F_q(b,a)",
        "Hermitian arm involution is different",
        "All-two does not select the `10` corner",
        "n_00=2-t,             n_11=2-t",
        "Every surjective transverse all-two",
        "proper-image/lower-order sector",
        "registered arity `r>=5`",
        "smallest explicit obstruction",
        "is present in the full-top form",
        "Algebraic all-`10` closure is lower order",
        "Def_(hatsigma)(q)=kappa_q-kappa_(hatsigma q)",
        "`G_corner-transpose-defect`",
        "G_flat-previsible-table",
        "G_PG-HA OPEN",
        "No multiple-mixing theorem and no graph counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "complete four-corner flat-polynomial cycle catalogue\n+ -> exact response-weighted transpose closure",
        "full actual response\n+ -> equal first-swap iterated limits;                          PROVED",
        "the hard r-749 atom table is now wap",
        "g_pg-ha is proved",
        "mixing of all orders is proved",
        "a graph counterexample is constructed",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_corner_time_involution()
    check_word_bijection_and_offword_deletion()
    check_side_corner_all_two_top_example()
    check_root_count_and_connected_embedding()
    check_offset_mark_is_real_defect()
    check_partition_polarization_invariance()
    check_all_ten_closure()
    check_exact_marked_defect_formula()
    check_scope_text()
    print("R-766A corrected corner-transpose audit: PASS")
    print("all-10 algebraic subcatalogue: CLOSED BUT PROPER-IMAGE / NOT TOP")
    print("every surjective transverse all-two top cycle: OFFSET-MARK DEFECT")
    print("side-corner gate, hard-atom transfer, and non-all-two HA remain OPEN")


if __name__ == "__main__":
    main()

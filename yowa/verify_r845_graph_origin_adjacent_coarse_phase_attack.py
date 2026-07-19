#!/usr/bin/env python3
"""Exact finite checks for R-845.

Checks the rank-two rotation algebra and hidden rank-one product, the
diagonal cyclic-module pullback identity, signed-support automorphisms, a
finite centralizer-phase shadow, the full strict adjacent-channel family,
and the period-eight absence firewall.

It does not prove joining equivariance, a noncontractive cyclic compiler,
rho=1, a mixing zero-entropy coarse-private graph joining, or multiple
mixing.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as F
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r845_graph_origin_adjacent_coarse_phase_attack.md"

PINNED = {
    "finite_rank_two_hidden_selector_audited_r839.sha256":
        "7b8fbf843a261b2aacd5e96952facda3df5bf927c6d7ead13e7030fc904edba4",
    "finite_rank_two_hidden_selector_r839.sha256":
        "0fe951f0a3d5e2af4de8acc45037bf8809074c9a20e01cf24724d5f4252f2776",
    "graph_origin_protected_feature_elimination_audited_r838.sha256":
        "31e0b0781f7b314a70e68ea4999f0882819a731be59590ad1465befe937bedbc",
    "finite_selector_process_privacy_audited_r834.sha256":
        "5b1cc5002b969ebe178ca7af98b64d6100065a98bc52ee5f1be10faad105b8d9",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


G = ((1, 0), (0, 1), (-1, 0), (0, -1))
H = ((1, -1), (1, 1), (-1, 1), (-1, -1))
ROTATION = ((0, -1), (1, 0))
SIGN = (1, 1, -1, -1)


def matvec(matrix, vector):
    return tuple(sum(matrix[i][j] * vector[j] for j in range(len(vector)))
                 for i in range(len(matrix)))


def transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left, right):
    right_t = transpose(right)
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in right_t) for row in left)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def sign_code(difference):
    return SIGN[difference % 4]


def check_phase_rotation_and_rank_one_product() -> None:
    identity = ((1, 0), (0, 1))
    minus_identity = ((-1, 0), (0, -1))
    assert matmul(ROTATION, ROTATION) == minus_identity
    assert matmul(minus_identity, minus_identity) == identity
    for index in range(4):
        assert matvec(ROTATION, G[index]) == G[(index + 1) % 4]
        assert matvec(ROTATION, H[index]) == H[(index + 1) % 4]

    inner = F(0)
    norm0 = F(0)
    norm1 = F(0)
    rotation_t = transpose(ROTATION)
    for i in range(4):
        for j in range(4):
            v0 = dot(G[i], H[j])
            v1 = dot(G[i], matvec(rotation_t, H[j]))
            assert v0 == sign_code(j - i)
            assert v1 == sign_code(j - i - 1)
            assert v0 * v1 == -((-1) ** i) * ((-1) ** j)
            assert dot(G[i], matvec(matmul(rotation_t, rotation_t), H[j])) == -v0
            norm0 += F(v0 * v0, 16)
            norm1 += F(v1 * v1, 16)
            inner += F(v0 * v1, 16)
    assert norm0 == norm1 == 1
    assert inner == 0


def check_support_stabilizer_and_unique_ordered_rotation() -> None:
    support = set(G)
    stabilizers = []
    ordered = []
    for entries in product((-1, 0, 1), repeat=4):
        matrix = ((entries[0], entries[1]), (entries[2], entries[3]))
        determinant = entries[0] * entries[3] - entries[1] * entries[2]
        if abs(determinant) != 1:
            continue
        if {matvec(matrix, point) for point in G} == support:
            stabilizers.append(matrix)
            if all(matvec(matrix, G[i]) == G[(i + 1) % 4] for i in range(4)):
                ordered.append(matrix)
    assert len(stabilizers) == 8
    assert ordered == [ROTATION]


def shift_matrix(matrix, amount):
    size = len(matrix)
    return tuple(tuple(matrix[(x + amount) % size][(y + amount) % size]
                       for y in range(size)) for x in range(size))


def graph_pullback(matrix, left_time, right_time):
    size = len(matrix)
    return tuple(matrix[(x + left_time) % size][(x + right_time) % size]
                 for x in range(size))


def shift_vector(vector, amount):
    size = len(vector)
    return tuple(vector[(x + amount) % size] for x in range(size))


def check_diagonal_cyclic_module_identity() -> None:
    size = 7
    tensor = tuple(tuple(F((3 * x + 5 * y + x * y) % 13 - 6, 4)
                         for y in range(size)) for x in range(size))
    coefficients = {-2: F(1, 3), 0: F(-1, 2), 3: F(5, 6)}
    compiled = tuple(tuple(sum(coefficients[t] * shift_matrix(tensor, t)[x][y]
                               for t in coefficients)
                           for y in range(size)) for x in range(size))
    for left_time, right_time in ((1, 5), (-3, 9), (8, -4)):
        original = graph_pullback(tensor, left_time, right_time)
        expected = tuple(sum(coefficients[t] * shift_vector(original, t)[x]
                             for t in coefficients) for x in range(size))
        assert graph_pullback(compiled, left_time, right_time) == expected


def check_finite_centralizer_phase_shadow() -> None:
    # On free orbits of cyclic coordinate permutation, choose a measurable-
    # finite analogue of a fundamental-domain phase alpha(Sx)=alpha(x)+1.
    alphabet = range(3)

    def symmetry(point):
        return point[1:] + point[:1]

    def time_map(point):
        return tuple((value + 1) % 3 for value in point)

    points = tuple(product(alphabet, repeat=4))
    free = tuple(point for point in points
                 if len({point, symmetry(point), symmetry(symmetry(point)),
                         symmetry(symmetry(symmetry(point)))}) == 4)
    assert free
    assert all(symmetry(time_map(point)) == time_map(symmetry(point)) for point in free)

    phase = {}
    unseen = set(free)
    while unseen:
        orbit = []
        point = min(unseen)
        for _ in range(4):
            orbit.append(point)
            point = symmetry(point)
        representative = min(orbit)
        point = representative
        for index in range(4):
            phase[point] = index
            point = symmetry(point)
        unseen -= set(orbit)
    assert all(phase[symmetry(point)] == (phase[point] + 1) % 4 for point in free)
    counts = Counter(phase.values())
    assert len(set(counts.values())) == 1
    assert all(matvec(ROTATION, G[phase[point]]) == G[phase[symmetry(point)]]
               for point in free)


def check_strict_adjacent_channel_family() -> None:
    crossover = F(1, 4)
    law = defaultdict(F)
    full = []
    for i in range(4):
        for j in range(4):
            difference = (j - i) % 4
            k = sign_code(difference)
            adjacent = sign_code(difference - 1)
            hidden = difference % 2
            for noise in (0, 1):
                probability = F(1, 16) * ((1 - crossover) if noise == 0 else crossover)
                observed = hidden ^ noise
                root = (k, observed)
                law[root] += probability
                full.append((i, j, root, adjacent, probability))
    assert sum(law.values()) == 1
    assert all(probability == F(1, 4) for probability in law.values())

    marginal_i = {i: F(1, 4) for i in range(4)}
    marginal_j = {j: F(1, 4) for j in range(4)}
    joint_i = defaultdict(F)
    joint_j = defaultdict(F)
    for i, j, root, _, probability in full:
        joint_i[(root, i)] += probability
        joint_j[(root, j)] += probability
    for (root, i), probability in joint_i.items():
        assert probability == law[root] * marginal_i[i]
    for (root, j), probability in joint_j.items():
        assert probability == law[root] * marginal_j[j]

    conditional_sum = defaultdict(F)
    for _, _, root, adjacent, probability in full:
        conditional_sum[root] += probability * adjacent
    response_squared = F(0)
    gain = 1 - 2 * crossover
    for root, probability in law.items():
        response = conditional_sum[root] / probability
        expected = -F(root[0]) * gain * ((-1) ** root[1])
        assert response == expected
        response_squared += probability * response * response
    assert response_squared == gain * gain == F(1, 4)


PERIOD_U = (1, 1, 0, 2, 3, 3, 2, 0)
PERIOD_W = (3, 0, 2, 1, 1, 2, 0, 3)


def rotate(word, phase):
    return tuple(word[(n + phase) % len(word)] for n in range(len(word)))


def check_period_eight_adjacent_absence() -> None:
    conditioned = defaultdict(list)
    for row_phase in range(8):
        i_path = rotate(PERIOD_U, row_phase)
        for column_phase in range(8):
            j_path = rotate(PERIOD_W, column_phase)
            k_path = tuple(sign_code(j_path[n] - i_path[n]) for n in range(8))
            adjacent = tuple(sign_code(j_path[n] - i_path[n] - 1) for n in range(8))
            conditioned[k_path].append(adjacent)
    assert len(conditioned) == 6
    for adjacent_paths in conditioned.values():
        counts = Counter(adjacent_paths)
        assert len(counts) == 2
        first, second = counts
        assert second == tuple(-value for value in first)
        assert counts[first] == counts[second]
        conditional_mean = tuple(
            sum(path[n] for path in adjacent_paths) / len(adjacent_paths)
            for n in range(8)
        )
        assert conditional_mean == (0.0,) * 8


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    text = normalized(REPORT)
    required = (
        "exact phase-rotation classification / two positive closure criteria",
        "v_0v_1=-p(y)p(z)",
        "fixed koopman time cannot implement the phase rotation",
        "contractive finite laurent compiler for the adjacent phase; impossible",
        "mixing zero entropy forbids finite centralizer phase symmetry; false",
        "joining-equivariant phase rotation ->adjacent decoder; proved",
        "rho=|1-2delta|",
        "theta=(1/2)i_2",
        "exactly two adjacent paths `k'=s(d-1)` occur",
        "g_graph-origin-joining-equivariant-odd-phase",
        "literal graph origin forces joining equivariance or rho=1; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "fixed or strongly recurrent one-leg koopman phase rotation; proved",
        "abstract channel laws force rho=1; proved",
        "three-reroot theta=(1/2)i selects the odd phase; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_phase_rotation_and_rank_one_product()
    check_support_stabilizer_and_unique_ordered_rotation()
    check_diagonal_cyclic_module_identity()
    check_finite_centralizer_phase_shadow()
    check_strict_adjacent_channel_family()
    check_period_eight_adjacent_absence()
    check_scope()
    print("R845 phase rotation/cyclic-module algebra: PASS")
    print("R845 strict-channel and period-eight absence firewalls: PASS")
    print("R845 joining-equivariant odd phase and graph-origin gate: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent deterministic checks for the hostile R-845 audit.

The script freezes the primary bundle and independently checks the exact
finite algebra used in R-845: the rank-two phase rotation, the centered
rank-one product, the support stabilizer, common-time graph pullback, a
finite exact shadow of the Laurent rigidity lemma, the cyclic-centralizer
phase construction, the full rational strict-channel family, and the
period-eight adjacent-phase firewall.

The Hilbert-space, spectral, entropy, and joining arguments are proved in
the accompanying audit report; finite enumeration cannot prove those
infinite statements.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as Q
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r845_graph_origin_adjacent_coarse_phase_attack.md"
AUDIT = ROOT / "audit_r845_graph_origin_adjacent_coarse_phase_hostile.md"

PINS = {
    "graph_origin_adjacent_coarse_phase_r845.sha256":
        "dbf0bb53bbc1d80881d273fc061688f022dbec98351b0863a8e9d562a1c4414a",
    "r845_graph_origin_adjacent_coarse_phase_attack.md":
        "3c044811ec43901400ed0cdefee467f91885568ce887661851ca49dce0b806fa",
    "verify_r845_graph_origin_adjacent_coarse_phase_attack.py":
        "e400472b7fb85e574b0b7629ccbab0051ce91713dbebcf96187873cb5a42bc60",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "finite_selector_process_privacy_audited_r834.sha256":
        "5b1cc5002b969ebe178ca7af98b64d6100065a98bc52ee5f1be10faad105b8d9",
    "graph_origin_protected_feature_elimination_audited_r838.sha256":
        "31e0b0781f7b314a70e68ea4999f0882819a731be59590ad1465befe937bedbc",
    "finite_rank_two_hidden_selector_audited_r839.sha256":
        "7b8fbf843a261b2aacd5e96952facda3df5bf927c6d7ead13e7030fc904edba4",
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_provenance() -> None:
    for name, expected in PINS.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, expected, actual)


G = ((1, 0), (0, 1), (-1, 0), (0, -1))
H = ((1, -1), (1, 1), (-1, 1), (-1, -1))
R = ((0, -1), (1, 0))
IDENTITY = ((1, 0), (0, 1))
MINUS_IDENTITY = ((-1, 0), (0, -1))
S = (1, 1, -1, -1)


def transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left, right):
    columns = transpose(right)
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in columns) for row in left)


def matvec(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def code(difference: int) -> int:
    return S[difference % 4]


def rank(matrix) -> int:
    work = [[Q(value) for value in row] for row in matrix]
    rows = len(work)
    columns = len(work[0])
    pivot_row = 0
    for column in range(columns):
        pivot = next((r for r in range(pivot_row, rows)
                      if work[r][column] != 0), None)
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        scale = work[pivot_row][column]
        work[pivot_row] = [value / scale for value in work[pivot_row]]
        for r in range(rows):
            if r == pivot_row:
                continue
            scale = work[r][column]
            if scale:
                work[r] = [a - scale * b
                           for a, b in zip(work[r], work[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def check_rank_two_phase_algebra() -> None:
    assert matmul(R, R) == MINUS_IDENTITY
    assert matmul(MINUS_IDENTITY, MINUS_IDENTITY) == IDENTITY
    assert all(matvec(R, G[i]) == G[(i + 1) % 4] for i in range(4))
    assert all(matvec(R, H[j]) == H[(j + 1) % 4] for j in range(4))

    table0 = []
    table1 = []
    parity_product = []
    rt = transpose(R)
    for i in range(4):
        row0 = []
        row1 = []
        rowp = []
        for j in range(4):
            v0 = dot(G[i], H[j])
            v1 = dot(G[i], matvec(rt, H[j]))
            assert v0 == code(j - i)
            assert v1 == code(j - i - 1)
            assert v0 * v1 == -((-1) ** i) * ((-1) ** j)
            row0.append(v0)
            row1.append(v1)
            rowp.append(v0 * v1)
        table0.append(tuple(row0))
        table1.append(tuple(row1))
        parity_product.append(tuple(rowp))

    assert rank(table0) == rank(table1) == 2
    assert rank(parity_product) == 1
    assert sum(map(sum, table0)) == sum(map(sum, table1)) == 0
    assert sum(table0[i][j] * table1[i][j]
               for i in range(4) for j in range(4)) == 0
    assert sum(value * value for row in table0 for value in row) == 16
    assert sum(value * value for row in table1 for value in row) == 16

    # Coefficient covariances: E GG^T=(1/2)I and E HH^T=I.  Thus the
    # normalized Schmidt squares are (1/2,1/2), i.e. Theta=(1/2)I.
    cov_g = tuple(tuple(sum(G[i][r] * G[i][t] for i in range(4)) * Q(1, 4)
                        for t in range(2)) for r in range(2))
    cov_h = tuple(tuple(sum(H[j][r] * H[j][t] for j in range(4)) * Q(1, 4)
                        for t in range(2)) for r in range(2))
    assert cov_g == ((Q(1, 2), 0), (0, Q(1, 2)))
    assert cov_h == ((1, 0), (0, 1))


def check_support_stabilizer() -> None:
    stabilizers = []
    ordered_increment = []
    for entries in product((-1, 0, 1), repeat=4):
        matrix = ((entries[0], entries[1]), (entries[2], entries[3]))
        determinant = entries[0] * entries[3] - entries[1] * entries[2]
        if abs(determinant) != 1:
            continue
        if {matvec(matrix, point) for point in G} == set(G):
            stabilizers.append(matrix)
            if all(matvec(matrix, G[i]) == G[(i + 1) % 4]
                   for i in range(4)):
                ordered_increment.append(matrix)
    assert len(stabilizers) == 8
    assert ordered_increment == [R]


def shift_word(word, amount):
    size = len(word)
    return tuple(word[(x + amount) % size] for x in range(size))


def shift_tensor(tensor, amount):
    size = len(tensor)
    return tuple(tuple(tensor[(x + amount) % size][(y + amount) % size]
                       for y in range(size)) for x in range(size))


def graph_pullback(tensor, a, b):
    size = len(tensor)
    return tuple(tensor[(x + a) % size][(x + b) % size]
                 for x in range(size))


def check_common_time_pullback() -> None:
    size = 11
    tensor = tuple(tuple(Q((7 * x + 3 * y + 2 * x * y) % 19 - 9, 5)
                         for y in range(size)) for x in range(size))
    coefficients = {-3: Q(2, 7), 0: Q(-5, 9), 4: Q(17, 63)}
    compiled = tuple(tuple(sum(coefficients[t] * shift_tensor(tensor, t)[x][y]
                               for t in coefficients)
                           for y in range(size)) for x in range(size))
    for a, b in ((1, 7), (-4, 15), (23, -8)):
        original = graph_pullback(tensor, a, b)
        expected = tuple(sum(coefficients[t] * shift_word(original, t)[x]
                             for t in coefficients) for x in range(size))
        assert graph_pullback(compiled, a, b) == expected


def gaussian_conjugate(value):
    return (value[0], -value[1])


def gaussian_add(left, right):
    return (left[0] + right[0], left[1] + right[1])


def gaussian_mul(left, right):
    return (left[0] * right[0] - left[1] * right[1],
            left[0] * right[1] + left[1] * right[0])


def autocorrelation(coefficients):
    result = defaultdict(lambda: (Q(0), Q(0)))
    for left_t, left in coefficients.items():
        for right_t, right in coefficients.items():
            exponent = left_t - right_t
            result[exponent] = gaussian_add(
                result[exponent], gaussian_mul(left, gaussian_conjugate(right)))
    return dict(result)


def check_finite_laurent_shadow() -> None:
    # Exhaust an exact Gaussian half-integer grid on exponents -2,...,2.
    # Whenever |p|^2 is identically one, the only solutions are unit
    # monomials, as in the general analytic proof in the audit report.
    values = ((Q(0), Q(0)), (Q(1), Q(0)), (Q(-1), Q(0)),
              (Q(0), Q(1)), (Q(0), Q(-1)),
              (Q(1, 2), Q(0)), (Q(-1, 2), Q(0)),
              (Q(0), Q(1, 2)), (Q(0), Q(-1, 2)))
    found = 0
    for raw in product(values, repeat=5):
        coefficients = {t: raw[t + 2] for t in range(-2, 3)
                        if raw[t + 2] != (0, 0)}
        if not coefficients:
            continue
        corr = autocorrelation(coefficients)
        constant_one = corr.get(0) == (Q(1), Q(0)) and all(
            exponent == 0 or value == (0, 0)
            for exponent, value in corr.items()
        )
        if constant_one:
            found += 1
            assert len(coefficients) == 1
            coefficient = next(iter(coefficients.values()))
            assert gaussian_mul(coefficient, gaussian_conjugate(coefficient)) == (1, 0)
    assert found == 20  # five exponents times four Gaussian unit phases


def check_cyclic_centralizer_shadow() -> None:
    alphabet = range(4)

    def symmetry(point):
        return point[1:] + point[:1]

    def coordinate_time(point):
        return tuple((value + 1) % 4 for value in point)

    points = tuple(product(alphabet, repeat=4))
    for point in points:
        orbit = {point}
        moved = point
        for _ in range(3):
            moved = symmetry(moved)
            orbit.add(moved)
        short = len(orbit) < 4
        collision_locus = point[0] == point[2] and point[1] == point[3]
        assert short == collision_locus
        assert symmetry(coordinate_time(point)) == coordinate_time(symmetry(point))

    free = {point for point in points
            if not (point[0] == point[2] and point[1] == point[3])}
    phase = {}
    while free:
        representative = min(free)
        orbit = []
        point = representative
        for phase_value in range(4):
            orbit.append(point)
            phase[point] = phase_value
            point = symmetry(point)
        free -= set(orbit)
    assert len(set(Counter(phase.values()).values())) == 1
    assert all(phase[symmetry(point)] == (phase[point] + 1) % 4
               for point in phase)
    assert all(G[phase[symmetry(point)]] == matvec(R, G[phase[point]])
               for point in phase)


def channel_law(delta: Q):
    records = []
    for i in range(4):
        for j in range(4):
            d = (j - i) % 4
            k = code(d)
            v1 = code(d - 1)
            parity = d % 2
            for noise in (0, 1):
                probability = Q(1, 16) * ((1 - delta) if noise == 0 else delta)
                if probability:
                    root = (k, parity ^ noise)
                    records.append((i, j, root, v1, probability))
    return records


def check_strict_channel_family() -> None:
    for delta in (Q(k, 8) for k in range(9)):
        records = channel_law(delta)
        root_law = defaultdict(Q)
        root_i = defaultdict(Q)
        root_j = defaultdict(Q)
        response_sum = defaultdict(Q)
        for i, j, root, v1, probability in records:
            root_law[root] += probability
            root_i[(root, i)] += probability
            root_j[(root, j)] += probability
            response_sum[root] += probability * v1
        assert sum(root_law.values()) == 1
        for root, root_probability in root_law.items():
            for i in range(4):
                assert root_i[(root, i)] == root_probability * Q(1, 4)
            for j in range(4):
                assert root_j[(root, j)] == root_probability * Q(1, 4)

        gain = 1 - 2 * delta
        rho_squared = Q(0)
        for root, probability in root_law.items():
            response = response_sum[root] / probability
            assert response == -root[0] * gain * ((-1) ** root[1])
            rho_squared += probability * response * response
        assert rho_squared == gain * gain


PERIOD_U = (1, 1, 0, 2, 3, 3, 2, 0)
PERIOD_W = (3, 0, 2, 1, 1, 2, 0, 3)


def rotate(word, phase):
    return tuple(word[(n + phase) % len(word)] for n in range(len(word)))


def check_period_eight_phase_claim() -> None:
    conditional = defaultdict(Counter)
    for r in range(8):
        i_path = rotate(PERIOD_U, r)
        for s in range(8):
            j_path = rotate(PERIOD_W, s)
            k_path = tuple(code(j_path[n] - i_path[n]) for n in range(8))
            adjacent = tuple(code(j_path[n] - i_path[n] - 1) for n in range(8))
            conditional[k_path][adjacent] += 1
    assert len(conditional) == 6
    assert sorted(sum(counts.values()) for counts in conditional.values()) == [8, 8, 8, 8, 16, 16]
    for counts in conditional.values():
        assert len(counts) == 2
        first, second = counts
        assert second == tuple(-entry for entry in first)
        assert counts[first] == counts[second]
        total = sum(counts.values())
        mean = tuple(sum(count * path[n] for path, count in counts.items()) / total
                     for n in range(8))
        assert mean == (0.0,) * 8


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope_language() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    primary_required = (
        "g_graph-origin-joining-equivariant-odd-phase",
        "literal graph origin forces joining equivariance or rho=1; open",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
        "a noncontractive or matrix-valued compiler remains unproved",
        "it is not a coarse-private joining",
    )
    audit_required = (
        "accepted unchanged",
        "contractive laurent compiler",
        "joining-equivariant phase",
        "conditional response",
        "period-eight",
        "multiple mixing theorem: open",
        "graph-origin counterexample: none",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_frozen_provenance()
    check_rank_two_phase_algebra()
    check_support_stabilizer()
    check_common_time_pullback()
    check_finite_laurent_shadow()
    check_cyclic_centralizer_shadow()
    check_strict_channel_family()
    check_period_eight_phase_claim()
    check_scope_language()
    print("R848 frozen R845 provenance and independent phase algebra: PASS")
    print("R848 Laurent/centralizer/channel/period-eight checks: PASS")
    print("R848 joining-equivariant odd-phase gate and theorem: OPEN")


if __name__ == "__main__":
    main()

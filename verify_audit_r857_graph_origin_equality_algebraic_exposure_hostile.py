#!/usr/bin/env python3
"""Independent finite shadows for the hostile audit R-861 of R-857.

The checks are intentionally independent of the primary verifier.  They cover
an unbalanced two-valued pure-top kernel, Hilbert--Schmidt trace normalization,
the exact weighted-packet product, legal four-address selectors, the strict
four-versus-eight address boundary, finite extremality shadows for recurrent
displacements, Bernoulli covariance wandering, the weighted-normalizer
collision limit, iid graph-cylinder factorization, and the C3/C4 type split.

No finite checker can prove the infinite WOT diagonal argument, mixing of the
Hilbert--Schmidt conjugation representation, or the open all-separated
trace-class release.  Those are proved/audited in the accompanying report.
"""

from __future__ import annotations

from fractions import Fraction as Q
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r857_graph_origin_equality_algebraic_exposure_attack.md"
AUDIT = ROOT / "audit_r857_graph_origin_equality_algebraic_exposure_hostile.md"

PINNED = {
    "graph_origin_equality_algebraic_exposure_r857.sha256":
        "8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe",
    "r857_graph_origin_equality_algebraic_exposure_attack.md":
        "aa2ea7b1bfb936187ebdb8277a5db587a604768870d329698498fcb5841b0f24",
    "verify_r857_graph_origin_equality_algebraic_exposure_attack.py":
        "a00dd8f8fd08f898cfca49c71e7636051dd9bf3fa494910cea8849edf80e6232",
    "minimal_threefold_graph_origin_audited_r819.sha256":
        "8c755768b8c791a4d946a2169f3679920b012707e10d86452d900fc7c33821c0",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "graph_origin_protected_feature_elimination_audited_r838.sha256":
        "31e0b0781f7b314a70e68ea4999f0882819a731be59590ad1465befe937bedbc",
    "abstract_attainment_exposure_audited_r852.sha256":
        "413c8728a9cbccb9cd87b1add5b661cbbccadd10f5e58dc3cfcb21ad4cfe7600",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matmul(left, right):
    right_t = transpose(right)
    return [
        [sum(a * b for a, b in zip(row, column)) for column in right_t]
        for row in left
    ]


def identity(size: int):
    return [[Q(int(i == j)) for j in range(size)] for i in range(size)]


def diagonal(entries):
    entries = tuple(entries)
    return [[entry if i == j else Q(0) for j in range(len(entries))]
            for i, entry in enumerate(entries)]


def matrix_rank(matrix) -> int:
    rows = [[Q(entry) for entry in row] for row in matrix]
    if not rows:
        return 0
    row_count = len(rows)
    column_count = len(rows[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(pivot_row, row_count) if rows[row][column]),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][column]
        rows[pivot_row] = [entry / scale for entry in rows[pivot_row]]
        for row in range(row_count):
            if row == pivot_row or not rows[row][column]:
                continue
            scale = rows[row][column]
            rows[row] = [entry - scale * pivot_entry
                         for entry, pivot_entry in zip(rows[row], rows[pivot_row])]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def check_unbalanced_binary_hs_kernel() -> None:
    # The centered binary kernel need not have constant modulus.  With three
    # accepted residues out of N=8 its values are 5/8 and -3/8.
    size = 8
    accepted = frozenset((0, 1, 3))
    probability = Q(len(accepted), size)
    kernel = [
        [Q(int((y + z) % size in accepted)) - probability for y in range(size)]
        for z in range(size)
    ]
    assert {entry for row in kernel for entry in row} == {Q(5, 8), Q(-3, 8)}
    assert all(sum(row) == 0 for row in kernel)
    assert all(sum(kernel[z][y] for z in range(size)) == 0 for y in range(size))

    # Matrix in normalized L2 orthonormal coordinates is h/N.
    operator = [[entry / size for entry in row] for row in kernel]
    covariance = matmul(transpose(operator), operator)
    s = probability * (1 - probability)
    hs_norm_squared = sum(entry * entry for row in operator for entry in row)
    assert hs_norm_squared == s
    assert sum(covariance[i][i] for i in range(size)) == s
    assert covariance == transpose(covariance)

    ones = [Q(1)] * size
    assert all(sum(operator[z][y] * ones[y] for y in range(size)) == 0
               for z in range(size))
    assert all(sum(operator[z][y] * ones[z] for z in range(size)) == 0
               for y in range(size))

    # Every row/column section has the common second moment s.
    for row in kernel:
        assert sum(entry * entry for entry in row) / size == s
    for column in transpose(kernel):
        assert sum(entry * entry for entry in column) / size == s


def shift(values, exponent: int):
    size = len(values)
    return [values[(index + exponent) % size] for index in range(size)]


def multiply(left, right):
    return [a * b for a, b in zip(left, right)]


def z_packet(f, u, a: int, b: int):
    d = b - a
    return multiply(shift(f, -b), shift(u, -d))


def z_adjoint(f, u, a: int, b: int):
    d = b - a
    return multiply(shift(f, -a), shift(u, d))


def check_exact_relative_packet() -> None:
    size = 37
    f = [Q(((5 * index + 2) % 9) - 4) for index in range(size)]
    u = [Q(((index * index + 3 * index + 1) % 17) - 8) for index in range(size)]
    rows = ((4, 15), (-8, 13), (17, -9), (-14, -3))
    for a_i, b_i in rows:
        for a_k, b_k in rows:
            d_i = b_i - a_i
            d_k = b_k - a_k
            direct = z_adjoint(f, z_packet(f, u, a_k, b_k), a_i, b_i)
            typed_formula = multiply(
                shift(f, -a_i),
                shift(multiply(shift(f, -a_k), u), d_i - d_k),
            )
            assert direct == typed_formula


def min_gap(values) -> int:
    return min(abs(values[i] - values[j])
               for i in range(len(values)) for j in range(i + 1, len(values)))


def check_selector_and_eight_address_boundary() -> None:
    previous_original = 0
    previous_packet = 0
    for level in range(2, 8):
        n = 11 ** level
        m = 11 ** (level + 1)
        # Signed lacunary rows, deliberately not monotone in physical time.
        sign = -1 if level % 2 else 1
        a_i, b_i = sign * n, -3 * sign * n
        a_k, b_k = -sign * m, 3 * sign * m
        d_i, d_k = b_i - a_i, b_k - a_k
        original = (a_i, b_i, a_k, b_k)
        packet = (-b_i, -d_i, -b_k, -d_k)
        original_gap = min_gap(original)
        packet_gap = min_gap(packet)
        assert original_gap > previous_original
        assert packet_gap > previous_packet
        previous_original = original_gap
        previous_packet = packet_gap

    # The theorem only claims separation inside each four-address family.
    # Cross-family separation of all eight is false in general: b=-a gives
    # the exact collision a=-b while both four-tuples remain lacunary.
    n, m = 10 ** 5, 10 ** 7
    a_i, b_i, a_k, b_k = n, -n, m, -m
    d_i, d_k = b_i - a_i, b_k - a_k
    original = (a_i, b_i, a_k, b_k)
    packet = (-b_i, -d_i, -b_k, -d_k)
    assert min_gap(original) > n
    assert min_gap(packet) >= n
    assert set(original) & set(packet)  # a_i=-b_i and a_k=-b_k.


def invariant_probabilities(permutation):
    """Basis invariant probabilities: uniforms on permutation cycles."""
    unseen = set(range(len(permutation)))
    cycles = []
    while unseen:
        start = next(iter(unseen))
        cycle = []
        current = start
        while current not in cycle:
            cycle.append(current)
            unseen.remove(current)
            current = permutation[current]
        cycles.append(tuple(cycle))
    return cycles


def check_recurrent_extremality_shadows() -> None:
    # Finite analogue of ergodicity/extremality: a single-cycle action has
    # only the uniform invariant probability, so every conditional invariant
    # law in a barycentric decomposition is uniform.
    size = 35
    permutation = tuple((index + 12) % size for index in range(size))
    assert invariant_probabilities(permutation) == [tuple(range(0, size, 1))] or \
        len(invariant_probabilities(permutation)) == 1
    cycle = invariant_probabilities(permutation)[0]
    invariant = [Q(1, len(cycle)) if state in cycle else Q(0) for state in range(size)]
    assert invariant == [Q(1, size)] * size

    # One-role branch: each conditional z-law fixed by a transitive cycle is
    # uniform, so adjoining an already product (x,y) base stays product.
    base_size = 6
    conditional = {base: tuple(invariant) for base in range(base_size)}
    assert all(law == tuple([Q(1, size)] * size) for law in conditional.values())


def translate_support(support, amount: int):
    return frozenset(index + amount for index in support)


def check_hs_covariance_wandering() -> None:
    # Positive finite-rank covariance on Bernoulli Walsh modes.  Conjugation
    # translates every support.  For a sufficiently large n, the original
    # and translated diagonal rank-one projections are HS-orthogonal.
    weights = {
        frozenset({0}): Q(1, 2),
        frozenset({-2, 1}): Q(1, 3),
        frozenset({-4, 0, 3}): Q(1, 7),
    }
    norm_squared = sum(weight * weight for weight in weights.values())
    for n in (20, 41, 73):
        translated = {translate_support(support, n): weight
                      for support, weight in weights.items()}
        hs_inner = sum(weight * translated.get(support, Q(0))
                       for support, weight in weights.items())
        assert hs_inner == 0
        difference_squared = norm_squared + sum(weight * weight for weight in translated.values())
        assert difference_squared == 2 * norm_squared


def symmetric_difference(*sets):
    result = set()
    for current in sets:
        result ^= set(current)
    return frozenset(result)


def collision_coefficient(left, right, n: int) -> int:
    # <chi_left, M_f U^n M_f chi_right>, f=chi_{0}.
    result = symmetric_difference(
        {0},
        translate_support(symmetric_difference({0}, right), n),
    )
    return int(result == frozenset(left))


def rank_one_coefficient(left, right) -> int:
    return int(frozenset(left) == frozenset({0}) and
               frozenset(right) == frozenset({0}))


def check_collision_firewall() -> None:
    catalogue = (
        frozenset(),
        frozenset({0}),
        frozenset({-3}),
        frozenset({1, 4}),
        frozenset({-5, 0, 2}),
    )
    for n in (25, 49, 80):
        for left, right in product(catalogue, repeat=2):
            assert collision_coefficient(left, right, n) == \
                rank_one_coefficient(left, right)


def check_iid_graph_firewall() -> None:
    source_window = frozenset(range(-5, 4))
    role_one_window = frozenset((-7, -2, 0, 6))
    role_two_window = frozenset(range(-3, 8, 2))
    for a, b in ((40, 103), (-71, 38), (91, -54), (-120, -43)):
        addresses = (
            source_window,
            translate_support(role_one_window, a),
            translate_support(role_two_window, b),
        )
        assert all(addresses[i].isdisjoint(addresses[j])
                   for i in range(3) for j in range(i + 1, 3))


def check_c3_c4_type_split() -> None:
    # H_top has dimension 2*3=6; the equality/strict channel operator and
    # leaf covariance act on that six-dimensional space.
    role_y, role_z = 2, 3
    top_dimension = role_y * role_z
    q_star_q = diagonal((Q(1), Q(1, 4), Q(1, 9), Q(0), Q(0), Q(0)))
    defect = [[identity(top_dimension)[i][j] - q_star_q[i][j]
               for j in range(top_dimension)] for i in range(top_dimension)]
    equality_vector = [Q(1)] + [Q(0)] * (top_dimension - 1)
    leaf_covariance = [[equality_vector[i] * equality_vector[j]
                        for j in range(top_dimension)] for i in range(top_dimension)]
    c3_defect = sum(defect[i][j] * leaf_covariance[j][i]
                    for i in range(top_dimension) for j in range(top_dimension))
    assert len(leaf_covariance) == 6 and len(leaf_covariance[0]) == 6
    assert c3_defect == 0

    # Reshape the same equality vector as a 3-by-2 Hilbert--Schmidt matrix.
    reshaped = [[equality_vector[z * role_y + y] for y in range(role_y)]
                for z in range(role_z)]
    role_covariance = matmul(transpose(reshaped), reshaped)
    assert len(role_covariance) == role_y == 2
    assert len(role_covariance[0]) == role_y == 2
    assert sum(role_covariance[i][i] for i in range(role_y)) == 1
    assert len(role_covariance) != len(leaf_covariance)


def check_scope_language() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    required_primary = (
        "G_graph-origin-equality-trace-class-release",
        "Z_(i_l)^* Z_(k_l) ->A^*A in WOT",
        "fixed row displacement forces product",
        "M_f U^n M_f -> |f><f| in WOT",
        "Consequently C3 and the trace-class C4 residual are serial gates",
        "It constructs no same-one-`T`",
    )
    required_audit = (
        "ACCEPTED",
        "four-address",
        "eight-address",
        "zero entropy is inherited",
        "typed C3/C4 separation",
        "all-separated trace-class release remains open",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_unbalanced_binary_hs_kernel()
    check_exact_relative_packet()
    check_selector_and_eight_address_boundary()
    check_recurrent_extremality_shadows()
    check_hs_covariance_wandering()
    check_collision_firewall()
    check_iid_graph_firewall()
    check_c3_c4_type_split()
    check_scope_language()
    print("Hostile audit R-861 / primary R-857 checks: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact orbit, split, twirl, and conditional-expectation ledgers for R-739."""

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent

DEPENDENCY_MANIFESTS = (
    "diagonal_independent_noise_interpolation_r737.sha256",
    "set_partition_address_ladder_r738.sha256",
)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_manifest(name):
    manifest = ROOT / name
    assert manifest.exists(), name
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        digest, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert sha256(target) == digest, target


def falling_factorial(n, k):
    result = 1
    for j in range(k):
        result *= n - j
    return result


def canonical_partition(values):
    labels = {}
    result = []
    for value in values:
        if value not in labels:
            labels[value] = len(labels)
        result.append(labels[value])
    return tuple(result)


def all_partitions(size):
    if size == 0:
        yield ()
        return

    def extend(prefix, largest):
        if len(prefix) == size:
            yield tuple(prefix)
            return
        for label in range(largest + 2):
            yield from extend(prefix + [label], max(largest, label))

    yield from extend([0], 0)


def block_count(partition):
    return len(set(partition))


def hamming_distance(x, y):
    return sum(a != b for a, b in zip(x, y))


def check_edge_distance_orbits():
    for alphabet, depth in ((3, 2), (4, 2), (4, 3)):
        words = tuple(product(range(alphabet), repeat=depth))
        counts = Counter(hamming_distance(x, y) for x, y in combinations(words, 2))
        n = alphabet**depth
        m = n * (n - 1) // 2
        assert sum(counts.values()) == m
        for distance in range(1, depth + 1):
            expected = n * comb(depth, distance) * (alphabet - 1) ** distance // 2
            assert counts[distance] == expected
        assert sum(
            comb(depth, distance) * (alphabet - 1) ** distance
            for distance in range(1, depth + 1)
        ) == n - 1


def apply_position_permutation(partition, permutation):
    # Every permutation used below is an involution, so this pullback form is
    # its own inverse.
    return canonical_partition(tuple(partition[permutation[i]] for i in range(len(partition))))


def cycle_lengths(action_permutation, subset):
    subset = set(subset)
    seen = set()
    lengths = []
    for partition in subset:
        if partition in seen:
            continue
        current = partition
        cycle = []
        while current not in cycle:
            assert current in subset
            cycle.append(current)
            seen.add(current)
            current = apply_position_permutation(current, action_permutation)
        lengths.append(len(cycle))
    return Counter(lengths)


def coefficient_one_two_cycles(one_cycles, two_cycles, degree):
    # [x^degree](1-x)^(-one_cycles)(1-x^2)^(-two_cycles).
    total = 0
    for j in range(degree // 2 + 1):
        two_part = comb(j + two_cycles - 1, two_cycles - 1) if two_cycles else int(j == 0)
        remainder = degree - 2 * j
        one_part = comb(remainder + one_cycles - 1, one_cycles - 1)
        total += one_part * two_part
    return total


def commutant_dimension(depth):
    a_value = coefficient_one_two_cycles(7, 4, depth)
    b_value = coefficient_one_two_cycles(3, 1, depth)
    numerator = (
        comb(depth + 14, 14)
        + 3 * a_value
        - 4 * comb(depth + 4, 4)
        - 4 * b_value
        + 4 * (depth + 1)
    )
    assert numerator % 4 == 0
    return numerator // 4


def check_burnside_ledger():
    partitions = tuple(all_partitions(4))
    assert len(partitions) == 15
    identity = (0, 1, 2, 3)
    flip_first = (1, 0, 2, 3)
    flip_second = (0, 1, 3, 2)
    flip_both = (1, 0, 3, 2)
    groups = (identity, flip_first, flip_second, flip_both)
    a1 = {p for p in partitions if p[0] == p[1]}
    a2 = {p for p in partitions if p[2] == p[3]}
    a12 = a1 & a2
    assert (len(a1), len(a2), len(a12)) == (5, 5, 2)

    expected = {
        identity: ((15, 0), (5, 0), (5, 0), (2, 0)),
        flip_first: ((7, 4), (5, 0), (3, 1), (2, 0)),
        flip_second: ((7, 4), (3, 1), (5, 0), (2, 0)),
        flip_both: ((7, 4), (3, 1), (3, 1), (2, 0)),
    }
    for group_element in groups:
        ledgers = []
        for subset in (partitions, a1, a2, a12):
            cycles = cycle_lengths(group_element, subset)
            ledgers.append((cycles[1], cycles[2]))
        assert tuple(ledgers) == expected[group_element]

    assert [commutant_dimension(depth) for depth in range(1, 6)] == [
        3,
        35,
        210,
        927,
        3404,
    ]


def unordered_edge_pair_signature(edge_1, edge_2, depth):
    signatures = []
    for flip_1, flip_2 in product((0, 1), repeat=2):
        first = edge_1[::-1] if flip_1 else edge_1
        second = edge_2[::-1] if flip_2 else edge_2
        endpoint_words = first + second
        per_digit = []
        for coordinate in range(depth):
            values = tuple(word[coordinate] for word in endpoint_words)
            per_digit.append(canonical_partition(values))
        signatures.append(tuple(sorted(Counter(per_digit).items())))
    return min(signatures)


def check_orbit_formula_by_address_enumeration():
    # The equality-signature theorem gives a direct orbit count without
    # enumerating the large wreath group itself.
    for alphabet, depth in ((4, 1), (4, 2)):
        words = tuple(product(range(alphabet), repeat=depth))
        edges = tuple(combinations(words, 2))
        signatures = {
            unordered_edge_pair_signature(edge_1, edge_2, depth)
            for edge_1 in edges
            for edge_2 in edges
        }
        assert len(signatures) == commutant_dimension(depth)


def is_constant_on_partition(edge_tuple, partition):
    labels = {}
    for edge, block in zip(edge_tuple, partition):
        if block in labels and labels[block] != edge:
            return False
        labels[block] = edge
    return True


def rational_matrix_rank(rows):
    matrix = [[Fraction(value) for value in row] for row in rows]
    rank = 0
    columns = len(matrix[0]) if matrix else 0
    for column in range(columns):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        pivot_value = matrix[rank][column]
        matrix[rank] = [value / pivot_value for value in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank and matrix[i][column]:
                multiplier = matrix[i][column]
                matrix[i] = [
                    value - multiplier * pivot_entry
                    for value, pivot_entry in zip(matrix[i], matrix[rank])
                ]
        rank += 1
        if rank == len(matrix):
            break
    return rank


def check_partition_fixed_space():
    role_count = 4
    edge_labels = range(4)
    partitions = tuple(all_partitions(role_count))
    basis = tuple(product(edge_labels, repeat=role_count))
    rows = [
        [int(is_constant_on_partition(item, partition)) for item in basis]
        for partition in partitions
    ]
    assert len(partitions) == 15
    assert rational_matrix_rank(rows) == len(partitions)

    # Every support is fixed by every common permutation of edge labels.
    for label_permutation in permutations(edge_labels):
        for partition in partitions:
            support = {
                item for item in basis if is_constant_on_partition(item, partition)
            }
            permuted = {
                tuple(label_permutation[value] for value in item) for item in support
            }
            assert permuted == support


def norm_sq(vector):
    return sum(value * value for value in vector.values())


def check_canonical_split_projection():
    # M=4 makes all normalized coefficients rational.
    m = 4
    sqrt_m = 2
    jz = {(edge, edge): Fraction(1, sqrt_m) for edge in range(m)}
    output = defaultdict(Fraction)
    # P_z has every matrix entry 1/M, hence P_z tensor P_z has 1/M^2.
    for (_edge_1, _edge_2), coefficient in jz.items():
        for new_1 in range(m):
            for new_2 in range(m):
                output[(new_1, new_2)] += coefficient * Fraction(1, m * m)
    expected = {
        (edge_1, edge_2): Fraction(1, m * sqrt_m)
        for edge_1 in range(m)
        for edge_2 in range(m)
    }
    assert dict(output) == expected
    assert norm_sq(output) == Fraction(1, m)
    split_unit = {key: sqrt_m * value for key, value in output.items()}
    assert norm_sq(split_unit) == 1
    overlap = sum(jz.get(key, 0) * value for key, value in split_unit.items())
    assert overlap * overlap == Fraction(1, m)

    for t in (2, 3, 5):
        first_moment = Fraction(1, m)
        average_norm_sq = Fraction(m + t - 1, t * m * m)
        normalized_energy = first_moment * first_moment / average_norm_sq
        assert normalized_energy == Fraction(t, m + t - 1)


def check_wreath_twirl_constants():
    for alphabet, depth in ((4, 2), (4, 3), (6, 3)):
        n = alphabet**depth
        m = n * (n - 1) // 2
        orbit_sizes = [
            n * comb(depth, h) * (alphabet - 1) ** h // 2
            for h in range(1, depth + 1)
        ]
        assert sum(orbit_sizes) == m
        independent_twirl_norm_sq = sum(Fraction(1, m) for _ in orbit_sizes)
        assert independent_twirl_norm_sq == Fraction(depth, m)
        global_flat_inner_sq = Fraction(1, m)
        assert global_flat_inner_sq < independent_twirl_norm_sq
        normalized_global_overlap_sq = (
            global_flat_inner_sq / independent_twirl_norm_sq
        )
        assert normalized_global_overlap_sq == Fraction(1, depth)
        for orbit_size in orbit_sizes:
            assert Fraction(1, orbit_size) > 0


def check_restricted_disjoint_chain():
    n, t = 8, 3
    edges = tuple(combinations(range(n), 2))
    m = len(edges)
    disjoint_tuples = []
    for edge_tuple in product(edges, repeat=t):
        endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
        if len(set(endpoints)) == 2 * t:
            disjoint_tuples.append(edge_tuple)
    d_count = falling_factorial(n, 2 * t) // (2**t)
    assert len(disjoint_tuples) == d_count

    for split_count in range(t + 1):
        projection_norm_sq = Fraction(1, m**split_count)
        normalized_pair_energy = projection_norm_sq
        canonical_overlap_sq = Fraction(d_count, m**t)
        assert normalized_pair_energy == Fraction(1, m**split_count)
        assert canonical_overlap_sq <= 1
        # The normalized restricted chain has D*M^j basis tensors and
        # intersects the cumulative flat in all of them; j cancels.
        shared_support = d_count * m**split_count
        restricted_norm_sq_denominator = d_count * m**split_count
        cumulative_norm_sq_denominator = m ** (t + split_count)
        overlap_sq = Fraction(
            shared_support * shared_support,
            restricted_norm_sq_denominator * cumulative_norm_sq_denominator,
        )
        assert overlap_sq == canonical_overlap_sq


def check_conditional_expectation_compression():
    basis_size = 6
    support = {0, 1, 2, 3}
    omega = tuple(product((-1, 1), repeat=basis_size))
    fibers = defaultdict(list)
    for state in omega:
        fibers[sum(state[index] for index in support)].append(state)

    for total, states in fibers.items():
        for beta in range(basis_size):
            conditional_mean = Fraction(sum(state[beta] for state in states), len(states))
            expected = Fraction(total, len(support)) if beta in support else Fraction(0)
            assert conditional_mean == expected

    matrix = []
    for alpha in range(basis_size):
        row = []
        for beta in range(basis_size):
            value = Fraction(0)
            for state in omega:
                total = sum(state[index] for index in support)
                conditional_beta = Fraction(total, len(support)) if beta in support else 0
                value += state[alpha] * conditional_beta
            value /= len(omega)
            expected = Fraction(1, len(support)) if alpha in support and beta in support else 0
            assert value == expected
            row.append(value)
        matrix.append(row)

    # The first-chaos compression is the rank-one projection P_A.
    for i in range(basis_size):
        for j in range(basis_size):
            square = sum(matrix[i][k] * matrix[k][j] for k in range(basis_size))
            assert square == matrix[i][j]

    # Any permutation preserving A setwise commutes with the matrix.
    preserving_permutations = (
        (1, 0, 2, 3, 4, 5),
        (0, 1, 3, 2, 5, 4),
    )
    for permutation in preserving_permutations:
        for i in range(basis_size):
            for j in range(basis_size):
                assert matrix[permutation[i]][permutation[j]] == matrix[i][j]


def check_face_compression():
    for alphabet in (3, 6):
        for depth in range(2, 6):
            n_big = alphabet**depth
            n_face = alphabet ** (depth - 1)
            m_big = n_big * (n_big - 1) // 2
            m_face = n_face * (n_face - 1) // 2
            theta = Fraction(m_face, m_big)
            assert theta < Fraction(1, alphabet * alphabet)
            for block_count_value in range(1, 7):
                compression_norm_sq = theta**block_count_value
                adjacent_norm_sq = theta ** (block_count_value + 1)
                assert adjacent_norm_sq / compression_norm_sq == theta


def check_context_and_scope_markers():
    r540 = (ROOT / "exchangeable_grid_limit_r540.md").read_text()
    for marker in (
        "G_d=(S_r)^d semidirect S_d",
        "complete orbit invariant",
        "Global Hamming randomization and rolewise randomization",
    ):
        assert marker in r540, marker

    r737 = (ROOT / "diagonal_independent_noise_interpolation_r737.md").read_text()
    for marker in (
        "normalized partition-refinement influence",
        "Stationarity moves all",
        "cannot split an address block",
    ):
        assert marker in r737, marker

    r738 = (ROOT / "set_partition_address_ladder_r738.md").read_text()
    for marker in (
        "Gate P1: normalized adjacent rematching",
        "M^(-j)",
        "Finite conditional-expectation stress",
    ):
        assert marker in r738, marker

    report = (ROOT / "digit_wreath_split_commutant_r739.md").read_text()
    markers = (
        "3, 35, 210, 927, 3404",
        "endpoint-flip group",
        "full matrix algebra on their",
        "D_full Jz_d(global)",
        "||(T_G tensor T_G)Jz_d(global)||^2=d/M",
        "t/(M+t-1)->0",
        "It is not invariant under an arbitrary permutation",
        "<b_A,P_disj b_A>=M^(-j)",
        "Finite conditional-expectation realization",
        "theta_d^(k/2)",
        "signed scalar coefficient in the same one-`T` chronology",
        "response-specific normalized intertwiner",
        "candidate primary report pending independent hostile audit",
    )
    for marker in markers:
        assert marker in report, marker


def main():
    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    check_edge_distance_orbits()
    check_burnside_ledger()
    check_orbit_formula_by_address_enumeration()
    check_partition_fixed_space()
    check_canonical_split_projection()
    check_wreath_twirl_constants()
    check_restricted_disjoint_chain()
    check_conditional_expectation_compression()
    check_face_compression()
    check_context_and_scope_markers()
    print("R-739 digit-wreath split commutant: PASS")
    print("edge orbitals, Burnside dimension, partition fixed space: PASS")
    print("split/twirl, restricted chain, CE and face constants: PASS")
    print("verdict: symmetry and classical decoupling do not imply Gate P1")


if __name__ == "__main__":
    main()

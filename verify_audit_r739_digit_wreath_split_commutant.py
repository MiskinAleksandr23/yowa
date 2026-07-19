#!/usr/bin/env python3
"""Independent hostile audit for the frozen R-739 symmetry stress."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "digit_wreath_split_commutant_r739.md":
        "060f796cecbd0cdf7cad26166c597a66db32e783d21a65528d53608764f73022",
    "verify_r739_digit_wreath_split_commutant.py":
        "87986db333f45d5dd285bb8aa0a622ce58c74ec609cfb0061b4bd64532c74f9f",
    "digit_wreath_split_commutant_r739.sha256":
        "89c040e006e9b8e7416084163ffa886bd7da8b6efa370c529dc569527f74b785",
}

# These two reports predate the local manifest convention.
DIRECT_DEPENDENCIES = {
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "exchangeable_grid_limit_r540.md":
        "dc3a587f3a5fc81447d2f2804e349253b3a55ea8566c0ee1dfbce054be2c55e6",
}

DEPENDENCY_MANIFESTS = {
    "one_t_interleaved_lower_frame_attack_r730.sha256":
        "618d127542e981c56b082f35aa5253bfade78a2a88cf3c40cbb966262a98b2c6",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256":
        "3d177fee118111ccd372867a218bc1fd369bd2826c67959ac8b7a18d219283ae",
    "one_t_mixed_limit_continuity_r732.sha256":
        "ea8c7bbe4c74095b4c25f5cb5caeaaff285c992ef69ab17cc449f2cb6c40a4b7",
    "audit_r732_one_t_mixed_limit_continuity.sha256":
        "d3a96495a4cccd6a1aa46672830100827caea388f9d5763c86593a5291736e65",
    "diagonal_independent_noise_interpolation_r737.sha256":
        "784f924b5b9abcb879781910ce51419538263f35572641e348c82594a24b0b12",
    "audit_r737_diagonal_independent_noise_interpolation.sha256":
        "24af49bb936567375adc7750daa3b71eb71416556ea696ded9ba03a92f182348",
    "set_partition_address_ladder_r738.sha256":
        "46095a74296848e2924ed61f23ad3162d62c84f749d8d52242346b426056d7c7",
    "audit_r738_set_partition_address_ladder.sha256":
        "f786717f90d8a921e34e23bd9f31f89755c075cc9e8af080b7fe00dda1b4f6d2",
    "licensed_rolewise_address_symmetry_r740.sha256":
        "4fdf3ed5067bfcb2410e31b1f82e4338b50ecd6d694c609906ef0dc00c4cdfd6",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, name = line.split(None, 1)
        target = ROOT / name.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target.name, digest(target), expected)


def dependency_integrity():
    for table in (FROZEN, DIRECT_DEPENDENCIES):
        for name, expected in table.items():
            target = ROOT / name
            assert target.exists(), target
            assert digest(target) == expected, (name, digest(target), expected)

    check_manifest(ROOT / "digit_wreath_split_commutant_r739.sha256")
    for name, expected in DEPENDENCY_MANIFESTS.items():
        manifest = ROOT / name
        assert manifest.exists(), manifest
        assert digest(manifest) == expected, (name, digest(manifest), expected)
        check_manifest(manifest)

    result = subprocess.run(
        ["python3", "verify_r739_digit_wreath_split_commutant.py"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    assert "PASS" in result.stdout


def all_partitions(size):
    """Restricted-growth encodings of set partitions of range(size)."""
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


def canonical_partition(values):
    labels = {}
    answer = []
    for value in values:
        if value not in labels:
            labels[value] = len(labels)
        answer.append(labels[value])
    return tuple(answer)


PARTITIONS4 = tuple(all_partitions(4))
FLIPS = (
    (0, 1, 2, 3),
    (1, 0, 2, 3),
    (0, 1, 3, 2),
    (1, 0, 3, 2),
)


def act_partition(partition, role_permutation):
    return canonical_partition(partition[role_permutation[i]] for i in range(4))


def act_signature(signature, role_permutation):
    return tuple(sorted(act_partition(pi, role_permutation) for pi in signature))


def canonical_signature(signature):
    signature = tuple(sorted(signature))
    return min(act_signature(signature, flip) for flip in FLIPS)


def cycle_structure(types, role_permutation):
    types = tuple(types)
    index = {pi: i for i, pi in enumerate(types)}
    mapping = [index[act_partition(pi, role_permutation)] for pi in types]
    seen = set()
    cycles = []
    for start in range(len(types)):
        if start in seen:
            continue
        current = start
        length = 0
        while current not in seen:
            seen.add(current)
            length += 1
            current = mapping[current]
        cycles.append(length)
    return tuple(sorted(cycles))


def coefficient_a(depth):
    # [x^d](1-x)^(-7)(1-x^2)^(-4)
    return sum(
        comb(depth - 2 * b + 6, 6) * comb(b + 3, 3)
        for b in range(depth // 2 + 1)
    )


def coefficient_b(depth):
    # [x^d](1-x)^(-3)(1-x^2)^(-1)
    return sum(comb(depth - 2 * b + 2, 2) for b in range(depth // 2 + 1))


def burnside_dimension(depth):
    numerator = (
        comb(depth + 14, 14)
        + 3 * coefficient_a(depth)
        - 4 * comb(depth + 4, 4)
        - 4 * coefficient_b(depth)
        + 4 * (depth + 1)
    )
    assert numerator % 4 == 0
    return numerator // 4


def burnside_and_signature_audit():
    assert len(PARTITIONS4) == 15
    assert cycle_structure(PARTITIONS4, FLIPS[0]) == (1,) * 15
    for flip in FLIPS[1:]:
        assert cycle_structure(PARTITIONS4, flip) == (1,) * 7 + (2,) * 4

    degenerate_first = tuple(pi for pi in PARTITIONS4 if pi[0] == pi[1])
    degenerate_second = tuple(pi for pi in PARTITIONS4 if pi[2] == pi[3])
    both = tuple(pi for pi in degenerate_first if pi[2] == pi[3])
    assert (len(degenerate_first), len(degenerate_second), len(both)) == (5, 5, 2)

    expected_subset_ledger = sorted([(1,) * 5] * 2 + [(1,) * 3 + (2,)] * 2)
    for subset in (degenerate_first, degenerate_second):
        assert sorted(cycle_structure(subset, flip) for flip in FLIPS) == expected_subset_ledger
    assert all(cycle_structure(both, flip) == (1, 1) for flip in FLIPS)

    expected = (3, 35, 210, 927, 3404)
    for depth, target in enumerate(expected, 1):
        # Directly enumerate digit-multisets, delete either globally
        # degenerate edge, and quotient by the two global orientation flips.
        orbit_keys = set()
        for signature in combinations_with_replacement(PARTITIONS4, depth):
            if all(pi[0] == pi[1] for pi in signature):
                continue
            if all(pi[2] == pi[3] for pi in signature):
                continue
            orbit_keys.add(canonical_signature(signature))
        assert len(orbit_keys) == target
        assert burnside_dimension(depth) == target


class UnionFind:
    def __init__(self, size):
        self.parent = list(range(size))
        self.rank = [0] * size

    def find(self, item):
        while self.parent[item] != item:
            self.parent[item] = self.parent[self.parent[item]]
            item = self.parent[item]
        return item

    def union(self, left, right):
        left, right = self.find(left), self.find(right)
        if left == right:
            return
        if self.rank[left] < self.rank[right]:
            left, right = right, left
        self.parent[right] = left
        if self.rank[left] == self.rank[right]:
            self.rank[left] += 1


def actual_wreath_orbits():
    # R=4 already realizes every one-digit equality partition of four roles.
    alphabet, depth = 4, 2
    words = tuple(product(range(alphabet), repeat=depth))
    word_index = {word: i for i, word in enumerate(words)}
    edges = tuple(combinations(range(len(words)), 2))
    edge_index = {edge: i for i, edge in enumerate(edges)}
    m = len(edges)

    generators = []
    for coordinate in range(depth):
        for symbol in range(alphabet - 1):
            mapping = []
            for word in words:
                image = list(word)
                if image[coordinate] == symbol:
                    image[coordinate] = symbol + 1
                elif image[coordinate] == symbol + 1:
                    image[coordinate] = symbol
                mapping.append(word_index[tuple(image)])
            generators.append(tuple(mapping))
    generators.append(tuple(word_index[(word[1], word[0])] for word in words))

    edge_generators = []
    for mapping in generators:
        edge_generators.append(tuple(
            edge_index[tuple(sorted((mapping[left], mapping[right])))]
            for left, right in edges
        ))

    edge_uf = UnionFind(m)
    pair_uf = UnionFind(m * m)
    for edge_mapping in edge_generators:
        for edge in range(m):
            edge_uf.union(edge, edge_mapping[edge])
        for first in range(m):
            image_first = edge_mapping[first]
            base = first * m
            image_base = image_first * m
            for second in range(m):
                pair_uf.union(base + second, image_base + edge_mapping[second])

    edge_components = defaultdict(list)
    for edge in range(m):
        edge_components[edge_uf.find(edge)].append(edge)
    assert len(edge_components) == depth
    for component in edge_components.values():
        distances = {
            sum(a != b for a, b in zip(words[edges[e][0]], words[edges[e][1]]))
            for e in component
        }
        assert len(distances) == 1
        distance = distances.pop()
        expected_size = len(words) * comb(depth, distance) * (alphabet - 1) ** distance // 2
        assert len(component) == expected_size

    def pair_signature(first, second):
        endpoints = (
            words[edges[first][0]], words[edges[first][1]],
            words[edges[second][0]], words[edges[second][1]],
        )
        signature = tuple(sorted(
            canonical_partition(endpoint[coordinate] for endpoint in endpoints)
            for coordinate in range(depth)
        ))
        return canonical_signature(signature)

    roots_to_signatures = defaultdict(set)
    signatures_to_roots = defaultdict(set)
    for first in range(m):
        for second in range(m):
            state = first * m + second
            root = pair_uf.find(state)
            signature = pair_signature(first, second)
            roots_to_signatures[root].add(signature)
            signatures_to_roots[signature].add(root)
    assert len(roots_to_signatures) == 35
    assert all(len(signatures) == 1 for signatures in roots_to_signatures.values())
    assert all(len(roots) == 1 for roots in signatures_to_roots.values())


def join_block_count(pi, tau):
    size = len(pi)
    uf = UnionFind(size)
    for partition in (pi, tau):
        for i in range(size):
            for j in range(i):
                if partition[i] == partition[j]:
                    uf.union(i, j)
    return len({uf.find(i) for i in range(size)})


def exact_rank(matrix):
    matrix = [[Fraction(value) for value in row] for row in matrix]
    rows, columns = len(matrix), len(matrix[0])
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows) if matrix[row][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][column]
        matrix[rank] = [value / scale for value in matrix[rank]]
        for row in range(rows):
            if row == rank or not matrix[row][column]:
                continue
            scale = matrix[row][column]
            matrix[row] = [
                value - scale * pivot_value
                for value, pivot_value in zip(matrix[row], matrix[rank])
            ]
        rank += 1
        if rank == rows:
            break
    return rank


def fixed_partition_space():
    # The unnormalized support Gram matrix is M^{|pi join tau|}.
    roles, m = 4, 4
    partitions4 = tuple(all_partitions(roles))
    gram = [
        [m ** join_block_count(pi, tau) for tau in partitions4]
        for pi in partitions4
    ]
    assert len(partitions4) == 15
    assert exact_rank(gram) == len(partitions4)


def split_and_twirl_constants():
    for m in (6, 15, 120):
        # Canonical full-edge split and the compensated map.
        output_support = m * m
        output_coefficient_squared = Fraction(1, m**3)
        full_split_norm_squared = output_support * output_coefficient_squared
        assert full_split_norm_squared == Fraction(1, m)
        assert m * full_split_norm_squared == 1  # sqrt(M)-compensated direction
        for t in (3, 4, 6):
            dbar_norm_squared = Fraction(m + t - 1, t * m * m)
            direct_gram_sum = Fraction(t, m) + Fraction(t * (t - 1), m * m)
            assert dbar_norm_squared == direct_gram_sum / (t * t)
            assert Fraction(1, m) == Fraction(1, t) * sum(Fraction(1, m) for _ in range(t))
            normalized_first_split_energy = Fraction(t, m + t - 1)
            assert normalized_first_split_energy == Fraction(t * t, m) / (
                t + Fraction(t * (t - 1), m)
            )

    for alphabet in (4, 6):
        for depth in range(1, 5):
            n = alphabet**depth
            m = n * (n - 1) // 2
            orbit_sizes = tuple(
                n * comb(depth, h) * (alphabet - 1) ** h // 2
                for h in range(1, depth + 1)
            )
            assert sum(orbit_sizes) == m
            # Independent wreath twirls retain the shared distance class.
            projected_norm_squared = sum(Fraction(1, m) for _ in orbit_sizes)
            assert projected_norm_squared == Fraction(depth, m)
            all_flat_inner_squared = Fraction(1, m)
            assert all_flat_inner_squared / projected_norm_squared == Fraction(1, depth)
            for orbit_size in orbit_sizes:
                one_class_support = orbit_size * orbit_size
                one_class_coefficient_squared = Fraction(1, orbit_size**3)
                assert one_class_support * one_class_coefficient_squared == Fraction(1, orbit_size)


def falling_factorial(n, k):
    answer = 1
    for shift in range(k):
        answer *= n - shift
    return answer


def restricted_chain():
    n, t = 6, 3
    edges = tuple(combinations(range(n), 2))
    m = len(edges)
    arms = tuple(
        arm for arm in product(range(m), repeat=t)
        if len({vertex for edge in arm for vertex in edges[edge]}) == 2 * t
    )
    d_count = falling_factorial(n, 2 * t) // (2**t)
    assert len(arms) == d_count == 90

    b0_support = {arm + arm for arm in arms}
    assert len(b0_support) == d_count
    for j in range(t + 1):
        split = tuple(range(j))
        support = set()
        for arm in arms:
            for replacement in product(range(m), repeat=j):
                bra = list(arm)
                for slot, edge in zip(split, replacement):
                    bra[slot] = edge
                support.add(arm + tuple(bra))
        assert len(support) == d_count * m**j
        assert len(support & b0_support) == d_count

        l_norm_squared = Fraction(len(support), d_count * m ** (2 * j))
        assert l_norm_squared == Fraction(1, m**j)
        assert Fraction(len(support), d_count * m**j) == 1  # ||b_A||^2
        overlap_b0_squared = Fraction(len(support & b0_support) ** 2, d_count * len(support))
        assert overlap_b0_squared == Fraction(1, m**j)
        cumulative_support_size = m ** (t + j)
        overlap_cumulative_squared = Fraction(len(support), cumulative_support_size)
        assert overlap_cumulative_squared == Fraction(d_count, m**t)

    # Exhaust the matched-pair group H_t=C2^t semidirect S_t on b0 support.
    for pair_permutation in permutations(range(t)):
        for flips in product((0, 1), repeat=t):
            image = set()
            for state in b0_support:
                pairs = [(state[i], state[t + i]) for i in range(t)]
                moved = [pairs[pair_permutation[i]] for i in range(t)]
                moved = [pair[::-1] if flips[i] else pair for i, pair in enumerate(moved)]
                image.add(tuple(pair[0] for pair in moved) + tuple(pair[1] for pair in moved))
            assert image == b0_support


def conditional_expectation_symmetry():
    b_size, a_size = 7, 4
    omega = tuple(product((-1, 1), repeat=b_size))
    fibers = defaultdict(list)
    for index, state in enumerate(omega):
        fibers[sum(state[:a_size])].append(index)

    def conditional(values):
        answer = [None] * len(omega)
        for indices in fibers.values():
            mean = sum((Fraction(values[index]) for index in indices), Fraction(0)) / len(indices)
            for index in indices:
                answer[index] = mean
        return tuple(answer)

    constant = (1,) * len(omega)
    assert conditional(constant) == tuple(Fraction(1) for _ in omega)
    chaos_images = []
    for alpha in range(b_size):
        coordinate = tuple(state[alpha] for state in omega)
        image = conditional(coordinate)
        expected = tuple(
            Fraction(sum(state[:a_size]), a_size) if alpha < a_size else Fraction(0)
            for state in omega
        )
        assert image == expected
        chaos_images.append(image)

    for alpha in range(b_size):
        for beta in range(b_size):
            inner = sum(
                Fraction(state[beta]) * chaos_images[alpha][index]
                for index, state in enumerate(omega)
            ) / len(omega)
            target = Fraction(1, a_size) if alpha < a_size and beta < a_size else Fraction(0)
            assert inner == target

    test_function = tuple(
        3 * state[0] * state[4] - 2 * state[1] * state[2] * state[5]
        + state[3] * state[6] + 4 * state[0] * state[1] * state[2]
        for state in omega
    )
    c_test = conditional(test_function)
    assert sum(c_test) == sum(test_function)
    assert sum(value * value for value in c_test) <= sum(value * value for value in test_function)
    nonnegative = tuple(value * value for value in test_function)
    assert all(value >= 0 for value in conditional(nonnegative))

    state_index = {state: i for i, state in enumerate(omega)}
    for perm_a in permutations(range(a_size)):
        for perm_c in permutations(range(a_size, b_size)):
            coordinate_permutation = perm_a + perm_c
            state_mapping = tuple(
                state_index[tuple(state[coordinate_permutation[i]] for i in range(b_size))]
                for state in omega
            )
            permuted_function = tuple(test_function[state_mapping[i]] for i in range(len(omega)))
            left = conditional(permuted_function)
            right = tuple(c_test[state_mapping[i]] for i in range(len(omega)))
            assert left == right


def face_normalization():
    alphabet = 6
    for depth in (2, 3, 4):
        n_big = alphabet**depth
        n_face = alphabet ** (depth - 1)
        m_big = n_big * (n_big - 1) // 2
        m_face = n_face * (n_face - 1) // 2
        theta = Fraction(m_face, m_big)
        displayed = Fraction(
            alphabet ** (depth - 1) * (alphabet ** (depth - 1) - 1),
            alphabet**depth * (alphabet**depth - 1),
        )
        assert theta == displayed
        scales_squared = {k: theta**k for k in range(1, 7)}
        for k in range(1, 6):
            assert scales_squared[k + 1] / scales_squared[k] == theta

    # Literal face count at depth two: fix the first digit and enumerate.
    words = tuple(product(range(alphabet), repeat=2))
    face = {index for index, word in enumerate(words) if word[0] == 0}
    edges = tuple(combinations(range(len(words)), 2))
    face_edges = tuple(edge for edge in edges if edge[0] in face and edge[1] in face)
    assert len(face_edges) == comb(alphabet, 2)
    assert len(tuple(product(face_edges, repeat=2))) == len(face_edges) ** 2


def scope_firewalls():
    report = (ROOT / "digit_wreath_split_commutant_r739.md").read_text(encoding="utf-8")
    report_words = " ".join(report.split())
    required_primary = (
        "substantially more symmetry than",
        "R-740 audits the smaller group actually forced",
        "They do not license the independent twirl",
        "rank-one partial isometry",
        "not invariant under an arbitrary permutation of the abstract edge set",
        "additional nonlinear range outside first chaos",
        "finite static implication stress",
        "not claimed to be one proper-face projective hierarchy",
        "A norm upper bound does not control its phase or give a lower bound",
        "deletes the starting witness",
        "No dimension-free reverse inequality",
        "No such theorem is proved here.",
        "not asserted to be physically forced",
        "not asserted to satisfy the entire ordered proper-face hierarchy",
    )
    for marker in required_primary:
        assert marker in report_words, marker

    r740 = (ROOT / "licensed_rolewise_address_symmetry_r740.md").read_text(encoding="utf-8")
    r740_words = " ".join(r740.split())
    for marker in (
        "Definition 1.1 (registered-forced)",
        "G_forced=Delta Z times <a>",
        "address representation of `Delta Z` is trivial",
        "granted digit-wreath twirl",
        "does not descend as a symmetry of the rooted conditional kernel",
    ):
        assert marker in r740_words, marker

    audit = (ROOT / "audit_r739_digit_wreath_split_commutant.md").read_text(encoding="utf-8")
    audit_words = " ".join(audit.split())
    for marker in (
        "ACCEPT",
        "binding scope qualifications",
        "global endpoint flips",
        "not physically forced",
        "full commutant does not select",
        "rank-one partial isometry",
        "static implication stress",
        "not a proper-face projective hierarchy",
        "independent-copy",
        "same-one-`T`",
        "R-740",
        "Gate P1 remains open",
    ):
        assert marker in audit_words, marker


def main():
    dependency_integrity()
    burnside_and_signature_audit()
    actual_wreath_orbits()
    fixed_partition_space()
    split_and_twirl_constants()
    restricted_chain()
    conditional_expectation_symmetry()
    face_normalization()
    scope_firewalls()
    print("R-739 independent hostile audit: ACCEPT")
    print("actual wreath orbits + Burnside quotient: PASS")
    print("split, restricted b_A, CE symmetry, face scales: PASS")
    print("scope: granted symmetry is not physical provenance; Gate P1 remains open")


if __name__ == "__main__":
    main()

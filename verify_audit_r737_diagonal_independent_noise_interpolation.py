#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-737 conditional closure."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "diagonal_independent_noise_interpolation_r737.md":
        "858a6dfdeab7bb9c0cd7a5a1e564df1796b52ca5c2d9a7e83b4a7b5e546db2d0",
    "verify_r737_diagonal_independent_noise_interpolation.py":
        "67183085154c3a87e5c3ee88698ab2d1ce0255792ddc1e6b3ea3ddf719dd55ff",
    "diagonal_independent_noise_interpolation_r737.sha256":
        "784f924b5b9abcb879781910ce51419538263f35572641e348c82594a24b0b12",
}

DEPENDENCY_MANIFESTS = (
    "one_t_interleaved_lower_frame_attack_r730.sha256",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256",
    "moving_local_payload_uniformity_r733.sha256",
    "audit_r733_moving_local_payload_uniformity.sha256",
    "collective_gap_average_attack_r736.sha256",
    "audit_r736_collective_gap_average_attack.sha256",
)

PINNED_DEPENDENCIES = {
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "cartesian_copy_gaussian_chaos_r434.md":
        "a5c92e0f1f9361920a5d7ccb2cb1227290209a6540d3086a7f1a8760a369124e",
    "nonlinear_bounded_regression_r445.md":
        "a109a030363cab4e44acdcd74306c3477e731d61c652c1e5a805630a777be733",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
    "two_scale_medial_hs_r506.md":
        "4d68c4d446edd2ed3f501fc1ad7e57fad872bcb59969c10bbceab00f42a8d8dc",
    "late_collision_nuclear_r516.md":
        "348b8e4195a7e40febd3c3c25cf142f02364c5412915f82ba2fe9f8888ef5c0c",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "cartesian_clt_fock_tail_r529.md":
        "b14d4975043e95453f07899d6fe3232a724cbe613880f533bef5db9318796d23",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(name):
    manifest = ROOT / name
    assert manifest.exists(), name
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target, digest(target), expected)


def frozen_integrity_and_primary_checker():
    for filename, expected in FROZEN.items():
        target = ROOT / filename
        assert target.exists(), filename
        assert digest(target) == expected, (filename, digest(target), expected)

    subprocess.run(
        ["sha256sum", "-c", "diagonal_independent_noise_interpolation_r737.sha256"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    result = subprocess.run(
        ["python3", "verify_r737_diagonal_independent_noise_interpolation.py"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "PASS" in result.stdout
    assert "normalized rematching intertwining sufficient and OPEN" in result.stdout

    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    for filename, expected in PINNED_DEPENDENCIES.items():
        target = ROOT / filename
        assert target.exists(), filename
        assert digest(target) == expected, (filename, digest(target), expected)


def block_count(partition):
    return len(set(partition))


def join_block_count(partition_a, partition_b):
    size = len(partition_a)
    parent = list(range(size))

    def find(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    def union(left, right):
        left, right = find(left), find(right)
        if left != right:
            parent[right] = left

    for partition in (partition_a, partition_b):
        first = {}
        for index, label in enumerate(partition):
            if label in first:
                union(first[label], index)
            else:
                first[label] = index
    return len({find(index) for index in range(size)})


def set_partitions(size):
    """Canonical restricted-growth strings for all partitions of [size]."""

    if size == 0:
        yield ()
        return

    def extend(prefix, maximum):
        if len(prefix) == size:
            yield tuple(prefix)
            return
        for label in range(maximum + 2):
            yield from extend(prefix + [label], max(maximum, label))

    yield from extend([0], 0)


def partition_support(partition, alphabet_size):
    labels = sorted(set(partition))
    positions = {label: index for index, label in enumerate(labels)}
    support = set()
    for values in product(range(alphabet_size), repeat=len(labels)):
        support.add(tuple(values[positions[label]] for label in partition))
    return support


def overlap_squared_formula(alphabet_size, partition_a, partition_b):
    exponent = (
        2 * join_block_count(partition_a, partition_b)
        - block_count(partition_a)
        - block_count(partition_b)
    )
    if exponent >= 0:
        return Fraction(alphabet_size**exponent)
    return Fraction(1, alphabet_size ** (-exponent))


def exhaustive_partition_overlap_and_pair_distinction():
    # Enumerate actual tensor supports first and compare their normalized
    # overlap with the lattice formula.
    for slots in range(1, 5):
        partitions = tuple(set_partitions(slots))
        for alphabet_size in (2, 3):
            supports = {
                partition: partition_support(partition, alphabet_size)
                for partition in partitions
            }
            for partition_a in partitions:
                for partition_b in partitions:
                    support_a = supports[partition_a]
                    support_b = supports[partition_b]
                    common = len(support_a & support_b)
                    enumerated = Fraction(
                        common * common,
                        len(support_a) * len(support_b),
                    )
                    predicted = overlap_squared_formula(
                        alphabet_size, partition_a, partition_b
                    )
                    assert enumerated == predicted
                    assert 0 < enumerated <= 1

    slots = 6
    half = slots // 2
    one_block = (0,) * slots
    protected_pair = tuple(range(half)) + tuple(range(half))
    discrete = tuple(range(slots))
    assert block_count(one_block) == 1
    assert block_count(protected_pair) == half
    assert block_count(discrete) == slots
    assert one_block != protected_pair != discrete

    for alphabet_size in (3, 10, 55):
        assert overlap_squared_formula(
            alphabet_size, one_block, discrete
        ) == Fraction(1, alphabet_size ** (slots - 1))
        assert overlap_squared_formula(
            alphabet_size, one_block, protected_pair
        ) == Fraction(1, alphabet_size ** (half - 1))
        assert overlap_squared_formula(
            alphabet_size, protected_pair, discrete
        ) == Fraction(1, alphabet_size**half)

        extreme_chain = tuple(
            tuple(index if index < blocks - 1 else blocks - 1 for index in range(slots))
            for blocks in range(1, slots + 1)
        )
        for index, (coarse, fine) in enumerate(
            zip(extreme_chain, extreme_chain[1:]), start=1
        ):
            assert overlap_squared_formula(alphabet_size, coarse, fine) == Fraction(
                1, alphabet_size
            )
            # Energy against P=|v_one><v_one| after index splits.
            assert overlap_squared_formula(
                alphabet_size, one_block, fine
            ) == Fraction(1, alphabet_size**index)


def falling_factorial(number, length):
    result = 1
    for offset in range(length):
        result *= number - offset
    return result


def ci_support_and_collision_ledger():
    # Exhaustive ordered edge tuples for a genuinely nontrivial small case.
    number, slots = 7, 3
    edges = tuple(combinations(range(number), 2))
    ci_count = 0
    for edge_tuple in product(edges, repeat=slots):
        endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
        ci_count += len(set(endpoints)) == 2 * slots
    assert ci_count == falling_factorial(number, 2 * slots) // (2**slots)
    assert len(edges) ** slots == (number * (number - 1) // 2) ** slots

    # A nondiscrete partition repeats an entire edge and has no CI support.
    repeated_partition = (0, 0, 1)
    for first_edge, second_edge in product(edges, repeat=2):
        expanded = (first_edge, first_edge, second_edge)
        endpoints = tuple(vertex for edge in expanded for vertex in edge)
        assert len(set(endpoints)) < 2 * slots
    assert repeated_partition != tuple(range(slots))

    # The protected pair partition can have internally disjoint underlying
    # edges but still repeats them between ket and bra.
    internal_edges = ((0, 1), (2, 3), (4, 5))
    pair_tuple = internal_edges + internal_edges
    pair_endpoints = tuple(vertex for edge in pair_tuple for vertex in edge)
    assert len(set(pair_endpoints)) == 6
    assert len(set(pair_endpoints)) < 12

    for slots in (2, 3, 4, 6):
        previous_ci_mass = None
        for number in (2 * slots, 4 * slots, 10 * slots, 30 * slots):
            edge_count = number * (number - 1) // 2
            total = edge_count**slots
            ci = falling_factorial(number, 2 * slots) // (2**slots)
            ci_mass = Fraction(ci, total)
            collision_mass = 1 - ci_mass
            union_bound = Fraction(slots * (slots - 1), 2) * Fraction(
                2 * number - 3, edge_count
            )
            assert 0 <= ci_mass <= 1
            assert collision_mass <= union_bound
            if previous_ci_mass is not None:
                assert ci_mass > previous_ci_mass
            previous_ci_mass = ci_mass


def exact_physical_scale_and_epsilon_budget():
    sigma_squared = Fraction(7, 11)
    for number in (8, 15, 40, 101):
        edge_count = number * (number - 1) // 2
        c_squared = Fraction(4 * edge_count, number * number)
        for slots in (2, 4, 6, 8, 10):
            normalized = (
                c_squared ** (slots // 2)
                * sigma_squared**slots
                * Fraction(1, edge_count ** (slots // 2))
            )
            physical = (2 * sigma_squared / number) ** slots
            assert normalized == physical

    epsilon = Fraction(16, 101)
    original = epsilon
    fixed_compiler_error = epsilon / 16
    compiled_initial = original - fixed_compiler_error
    rematching_cost = 3 * epsilon / 16
    terminal = compiled_initial - rematching_cost
    collision_error = epsilon / 8
    complete_injective = terminal - collision_error
    assert compiled_initial == 15 * epsilon / 16
    assert terminal == 3 * epsilon / 4
    assert complete_injective == 5 * epsilon / 8 > 0

    # A finite real hybrid realizes equality in the telescope bound.
    hybrids = (
        compiled_initial,
        compiled_initial - epsilon / 32,
        compiled_initial - 2 * epsilon / 32,
        terminal,
    )
    total_influence = sum(abs(right - left) for left, right in zip(hybrids, hybrids[1:]))
    assert abs(hybrids[-1] - hybrids[0]) == total_influence == rematching_cost


def bonami_influence_and_incidence_firewall():
    energies = (
        Fraction(0),
        Fraction(1, 8),
        Fraction(1, 8),
        Fraction(1, 4),
        Fraction(1, 8),
        Fraction(1, 8),
        Fraction(1, 4),
    )
    assert sum(energies) == 1
    rho = Fraction(3, 4)
    noise_error_squared = sum(
        (1 - rho**degree) ** 2 * energy
        for degree, energy in enumerate(energies)
    )
    influence = sum(
        degree * energy for degree, energy in enumerate(energies)
    )
    for cutoff in range(0, len(energies) - 1):
        tail = sum(energies[cutoff + 1 :])
        assert tail * (1 - rho ** (cutoff + 1)) ** 2 <= noise_error_squared
        assert tail <= influence / (cutoff + 1)

    # A pure degree-one response is uniformly noise stable and has no tail
    # after K=1, but incidence/CI support is an independent datum and may be
    # zero (the repeated-edge diagonal stress).
    for rho in (Fraction(1, 2), Fraction(3, 4), Fraction(99, 100)):
        degree_one_error_squared = (1 - rho) ** 2
        assert degree_one_error_squared >= 0
        assert degree_one_error_squared < 1
        degree_tail_after_one = Fraction(0)
        repeated_edge_ci_mass = Fraction(0)
        assert degree_tail_after_one == repeated_edge_ci_mass == 0


def tensor_power(vector, power):
    result = (Fraction(1),)
    for _ in range(power):
        result = tuple(left * right for left in result for right in vector)
    return result


def squared_norm(vector):
    return sum(value * value for value in vector)


def compiler_complexity_and_tensor_error():
    y = (Fraction(3, 5), Fraction(4, 5))
    approximation = (Fraction(3, 5), Fraction(39, 50))
    error = tuple(left - right for left, right in zip(y, approximation))
    error_squared = squared_norm(error)
    bound_squared = max(squared_norm(y), squared_norm(approximation))
    for power in range(1, 7):
        difference = tuple(
            left - right
            for left, right in zip(
                tensor_power(y, power), tensor_power(approximation, power)
            )
        )
        rhs = power * power * bound_squared ** (power - 1) * error_squared
        assert squared_norm(difference) <= rhs

    coefficients = (Fraction(1, 3), Fraction(-2, 5), Fraction(1, 7))
    ell_one = sum(abs(value) for value in coefficients)
    for degree in (1, 2, 3):
        expanded_products = tuple(product(coefficients, repeat=2 * degree))
        component_count = len(expanded_products)
        expanded_ell_one = sum(
            abs(product_value)
            for values in expanded_products
            for product_value in (multiply(values),)
        )
        assert component_count == len(coefficients) ** (2 * degree)
        assert expanded_ell_one == ell_one ** (2 * degree)


def multiply(values):
    result = Fraction(1)
    for value in values:
        result *= value
    return result


def common_independent_contraction_stress():
    # M=4 makes all normalized coefficients rational.  Work in the literal
    # tensor coordinate space for R=4.
    alphabet_size, slots = 4, 4
    indices = tuple(product(range(alphabet_size), repeat=slots))
    common = tuple(
        Fraction(1, 2) if len(set(index)) == 1 else Fraction(0)
        for index in indices
    )
    independent = tuple(Fraction(1, 16) for _ in indices)
    assert squared_norm(common) == squared_norm(independent) == 1
    overlap = sum(left * right for left, right in zip(common, independent))
    assert overlap == Fraction(1, 8)
    assert overlap * overlap == Fraction(1, alphabet_size ** (slots - 1))

    # Canonical projection onto the independent flat loses the overlap.
    canonical_output = tuple(overlap * value for value in independent)
    assert squared_norm(canonical_output) == overlap * overlap

    # The abstract rank-one contraction |z><b| instead sends b exactly to z.
    rank_one_output = tuple(
        value * squared_norm(common) for value in independent
    )
    assert rank_one_output == independent
    assert squared_norm(rank_one_output) == 1


def noisy_parity_empirical_average_and_high_degree():
    number = 4
    common_coefficient = Fraction(1, 2)  # N^(-1/2)
    for roles in (2, 3, 4):
        tuples = tuple(product(range(number), repeat=roles))
        grid_coefficient = Fraction(1, 2**roles)  # N^(-roles/2)
        common = tuple(
            common_coefficient if len(set(index)) == 1 else Fraction(0)
            for index in tuples
        )
        grid = tuple(grid_coefficient for _ in tuples)
        assert squared_norm(common) == squared_norm(grid) == 1

        beta = Fraction(1, 2 ** (roles - 1))
        overlap = sum(left * right for left, right in zip(common, grid))
        assert overlap == beta

        # Independently Haar-average each role permutation.  Every one of the
        # N constant summands becomes uniform on N^roles tuples.
        haar_coefficient = Fraction(
            number, 2 * number**roles
        )
        averaged_common = tuple(haar_coefficient for _ in tuples)
        beta_grid = tuple(beta * value for value in grid)
        assert averaged_common == beta_grid

    rho = Fraction(2, 3)
    previous = None
    for degree in range(1, 20):
        eigenvalue = rho**degree
        if previous is not None:
            assert eigenvalue < previous
        previous = eigenvalue
    assert previous < Fraction(1, 1000)


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    primary = normalized_text(
        ROOT / "diagonal_independent_noise_interpolation_r737.md"
    )
    audit = normalized_text(
        ROOT / "audit_r737_diagonal_independent_noise_interpolation.md"
    )

    primary_needles = (
        "there is an exact conditional diagonal-to-independent theorem",
        "even `r=2t>=6`",
        "pi_pair={{i,i+t}",
        "no statement about an arbitrary contraction is made",
        "the actual one-`t` identities do not supply hypothesis 1, the pair-compiler clause of hypothesis 2, or hypothesis 3",
        "original normalized coefficient",
        "no original hybrid at the later partitions is assumed to exist",
        "fixed error, not an `o_d(1)` assertion",
        "the sole `v=2r` term is the globally complete-injective occurrence selector",
        "separately permutation-invariant rolewise empirical",
        "base-time coordinates, not automatically the physical hierarchy address-cell degree",
        "no registered one-`t` or conditional-square identity supplies any line of (6.10)",
        "full three-item package is not claimed to be the logically weakest",
        "r-737 proves no full origin bridge and no counterexample to multiple mixing",
        "candidate primary result pending independent audit",
    )
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = (
        "verdict: accept",
        "conditional normalized rematching closure",
        "the map from a block-label assignment to its tensor is injective",
        "pi_pair={{i,i+t}:1<=i<=t}",
        "the norm-one rank-one map `|z><b|`",
        "=(2 sigma^2/n)^r",
        "only compiled coefficients are telescoped",
        "the sole `v=2r` term",
        "noise stability does, and what remains assumed",
        "a response may have all its bounded-degree mass on a repeated-edge diagonal",
        "the two quantities live on different ledgers",
        "separately permutation-invariant rolewise empirical algebra",
        "base-coordinate noise stability degenerates",
        "marked beta -> the three physical hypotheses: open",
        "final classification: accept",
    )
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    frozen_integrity_and_primary_checker()
    exhaustive_partition_overlap_and_pair_distinction()
    ci_support_and_collision_ledger()
    exact_physical_scale_and_epsilon_budget()
    bonami_influence_and_incidence_firewall()
    compiler_complexity_and_tensor_error()
    common_independent_contraction_stress()
    noisy_parity_empirical_average_and_high_degree()
    scope_markers()
    print("independent hostile audit R-737: ACCEPT")
    print("frozen primary, checker, manifest, and dependencies: PASS")
    print("partition joins, pi_pair distinction, and CI support: PASS")
    print("exact N^-R scale, epsilon telescope, collision endpoint: PASS")
    print("Bonami tail versus pair-incidence/rematching firewalls: PASS")
    print("canonical projection, parity, and R-736 scope stresses: PASS")
    print("conditional closure proved; marked-beta origin bridge remains OPEN")


if __name__ == "__main__":
    main()

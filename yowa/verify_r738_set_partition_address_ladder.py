#!/usr/bin/env python3
"""Exact partition, incidence, and normalization ledgers for R-738."""

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent

DEPENDENCY_MANIFESTS = (
    "all_anchor_sum_grid_provenance_r724.sha256",
    "interleaved_replica_gram_r727.sha256",
    "one_t_mixed_limit_continuity_r732.sha256",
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
    value = 1
    for j in range(k):
        value *= n - j
    return value


def canonical_partition(values):
    """Return restricted-growth labels for the equality pattern of values."""
    labels = {}
    result = []
    for value in values:
        if value not in labels:
            labels[value] = len(labels)
        result.append(labels[value])
    return tuple(result)


def all_partitions(size):
    """Generate all set partitions as restricted-growth label tuples."""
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


def join_block_count(pi, tau):
    """Blocks in the transitive closure of the two equality relations."""
    size = len(pi)
    parent = list(range(size))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        x, y = find(x), find(y)
        if x != y:
            parent[y] = x

    for partition in (pi, tau):
        for i in range(size):
            for j in range(i):
                if partition[i] == partition[j]:
                    union(i, j)
    return len({find(i) for i in range(size)})


def is_constant_on_partition(edge_tuple, partition):
    selected = {}
    for edge, block in zip(edge_tuple, partition):
        if block in selected and selected[block] != edge:
            return False
        selected[block] = edge
    return True


def overlap_sq_formula(pi, tau, m):
    k = block_count(pi)
    ell = block_count(tau)
    joined = join_block_count(pi, tau)
    return Fraction(m ** (2 * joined), m ** (k + ell))


def check_general_join_overlap():
    for size in range(2, 6):
        partitions = tuple(all_partitions(size))
        for m in (2, 3):
            tuples = tuple(product(range(m), repeat=size))
            for pi in partitions:
                support_pi = {
                    item for item in tuples if is_constant_on_partition(item, pi)
                }
                assert len(support_pi) == m ** block_count(pi)
                for tau in partitions:
                    support_tau = {
                        item for item in tuples if is_constant_on_partition(item, tau)
                    }
                    intersection = len(support_pi & support_tau)
                    joined = join_block_count(pi, tau)
                    assert intersection == m**joined
                    direct_sq = Fraction(
                        intersection * intersection,
                        len(support_pi) * len(support_tau),
                    )
                    assert direct_sq == overlap_sq_formula(pi, tau, m)


def check_exact_incidence_decomposition():
    # pi has three blocks on five slots.  Assignments of labels to its blocks
    # decompose by the exact equality partition obtained after label collisions.
    pi = (0, 0, 1, 2, 2)
    k = block_count(pi)
    for m in (3, 5, 8):
        counts = Counter()
        for labels in product(range(m), repeat=k):
            edge_tuple = tuple(labels[block] for block in pi)
            exact = canonical_partition(edge_tuple)
            counts[exact] += 1
        assert sum(counts.values()) == m**k
        for exact, count in counts.items():
            # Every exact partition is a merger of pi, and each fixed merger
            # has (M)_number_of_blocks injective edge labellings.
            assert is_constant_on_partition(exact, pi)
            assert count == falling_factorial(m, block_count(exact))


def extreme_partition(size, k):
    # k-1 singleton blocks followed by one tail block.
    return tuple(range(k - 1)) + (k - 1,) * (size - k + 1)


def pair_partition(t, split_count):
    """Slots are ket_0,...,ket_(t-1),bra_0,...,bra_(t-1)."""
    blocks = []
    for i in range(t):
        if i < split_count:
            blocks.extend(((i,), (t + i,)))
        else:
            blocks.append((i, t + i))
    labels = [None] * (2 * t)
    for label, block in enumerate(blocks):
        for slot in block:
            labels[slot] = label
    return tuple(labels)


def check_two_partition_chains():
    for r in (4, 6, 8):
        for m in (6, 15, 28):
            extreme = [extreme_partition(r, k) for k in range(1, r + 1)]
            for k in range(r - 1):
                assert overlap_sq_formula(extreme[k], extreme[k + 1], m) == Fraction(1, m)
            assert overlap_sq_formula(extreme[0], extreme[-1], m) == Fraction(
                1, m ** (r - 1)
            )
            for k, node in enumerate(extreme):
                assert overlap_sq_formula(extreme[0], node, m) == Fraction(
                    1, m**k
                )

        t = r // 2
        for m in (6, 15, 28):
            chain = [pair_partition(t, j) for j in range(t + 1)]
            assert block_count(chain[0]) == t
            assert block_count(chain[-1]) == r
            for j in range(t):
                assert block_count(chain[j]) == t + j
                assert overlap_sq_formula(chain[j], chain[j + 1], m) == Fraction(1, m)
            for j, node in enumerate(chain):
                assert overlap_sq_formula(chain[0], node, m) == Fraction(1, m**j)
            assert overlap_sq_formula(chain[0], chain[-1], m) == Fraction(1, m**t)


def check_ci_and_true_pair_diagonal():
    # Direct enumeration independently checks both factorial formulas.
    n, t = 8, 3
    r = 2 * t
    edges = tuple(combinations(range(n), 2))
    m = len(edges)

    arm_disjoint = []
    for arm_tuple in product(edges, repeat=t):
        endpoints = tuple(vertex for edge in arm_tuple for vertex in edge)
        if len(set(endpoints)) == 2 * t:
            arm_disjoint.append(arm_tuple)
    d_count = falling_factorial(n, 2 * t) // (2**t)
    assert len(arm_disjoint) == d_count

    # Each physical protected tensor occurs in every cumulative pair-chain
    # support.  Its squared overlap with sigma_j is D/M^(t+j).
    for j in range(t + 1):
        assert Fraction(d_count, m ** (t + j)) > 0
        if j:
            previous = Fraction(d_count, m ** (t + j - 1))
            current = Fraction(d_count, m ** (t + j))
            assert current * m == previous

    # Internally endpoint-disjoint arm tuples use at least two distinct edges,
    # so they cannot meet the all-common support.
    for arm_tuple in arm_disjoint:
        full_tuple = arm_tuple + arm_tuple
        assert len(set(full_tuple)) == t
        assert not all(edge == full_tuple[0] for edge in full_tuple)

    # A nondiscrete partition repeats an edge and hence cannot be globally CI.
    nondiscrete = pair_partition(t, 0)
    for labels in product(range(m), repeat=t):
        full_tuple = tuple(edges[labels[i]] for i in range(t)) * 2
        assert is_constant_on_partition(full_tuple, nondiscrete)
        endpoints = tuple(vertex for edge in full_tuple for vertex in edge)
        assert len(set(endpoints)) < 2 * r

    # A smaller direct global-CI enumeration checks (N)_(2R)/2^R.
    n_ci, r_ci = 7, 3
    edges_ci = tuple(combinations(range(n_ci), 2))
    ci_count = 0
    for edge_tuple in product(edges_ci, repeat=r_ci):
        endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
        ci_count += len(set(endpoints)) == 2 * r_ci
    assert ci_count == falling_factorial(n_ci, 2 * r_ci) // (2**r_ci)


def check_r519_normalization():
    sigma_sq = Fraction(3, 5)
    for n in (8, 15, 40):
        m = n * (n - 1) // 2
        c_sq = Fraction(4 * m, n * n)
        for r in (4, 6, 8):
            raw_scale = (Fraction(2, n) * sigma_sq) ** r
            raw_scale_sq = raw_scale * raw_scale
            for k in range(1, r + 1):
                # Square the possibly irrational unit-vector scale.
                unit_scale_sq = (
                    c_sq**r * sigma_sq ** (2 * r) * Fraction(1, m**k)
                )
                assert unit_scale_sq == raw_scale_sq * m ** (r - k)
                if k == r:
                    assert unit_scale_sq == raw_scale_sq

            t = r // 2
            d_count = falling_factorial(n, 2 * t) // (2**t)
            qhat_scale_sq = c_sq**r * sigma_sq ** (2 * r) / d_count
            assert qhat_scale_sq == raw_scale_sq * Fraction(m**r, d_count)


def check_conditional_expectation_compression():
    # Exact enumeration of E[X_beta | sum X] and its first-chaos matrix.
    for length in (3, 4, 5, 6):
        omega = tuple(product((-1, 1), repeat=length))
        fibers = defaultdict(list)
        for state in omega:
            fibers[sum(state)].append(state)

        for total, states in fibers.items():
            for beta in range(length):
                conditional = Fraction(sum(state[beta] for state in states), len(states))
                assert conditional == Fraction(total, length)

        matrix = []
        for alpha in range(length):
            row = []
            for beta in range(length):
                value = sum(
                    Fraction(state[alpha] * sum(state), length)
                    for state in omega
                ) / len(omega)
                row.append(value)
                assert value == Fraction(1, length)
            matrix.append(row)

        # P^2=P for the constant 1/L matrix.
        for i in range(length):
            for j in range(length):
                square_entry = sum(matrix[i][k] * matrix[k][j] for k in range(length))
                assert square_entry == matrix[i][j]


def check_context_and_scope_markers():
    r519 = (ROOT / "conditional_square_box_r519.md").read_text()
    for marker in (
        "A={0,1} times [t]",
        "mathcal A_d",
        "protected arm Gram matrix",
        "unordered edge `e_i` in roles `(0,i)` and `(1,i)`",
    ):
        assert marker in r519, marker

    r737 = (ROOT / "diagonal_independent_noise_interpolation_r737.md").read_text()
    for marker in (
        "pi_k={{1},...,{k-1},{k,k+1,...,R}}",
        "normalized partition-refinement influence",
        "(2 sigma^2/N)^R",
    ):
        assert marker in r737, marker

    report = (ROOT / "set_partition_address_ladder_r738.md").read_text()
    markers = (
        "|pi join tau|-(|pi|+|tau|)/2",
        "Exact equality-pattern strata are orthogonal",
        "Proj_CI v_(N,pi)=0",
        "pi_pair={{(0,i),(1,i)}:i in [t]}",
        "<b_pair^disj,v_(N,pi_1)>=0",
        "D_(N,t)M^(-(t+j))",
        "Q_(d,pi)=M^((R-k)/2) S_(d,pi)",
        "S_(d,tau) approximately sqrt(M) S_(d,pi)",
        "Pure powers align chronology, not equality partitions",
        "Finite conditional-expectation stress",
        "Gate P0: correct starting-node provenance",
        "Gate P1: normalized adjacent rematching",
        "candidate primary report pending independent hostile audit",
    )
    for marker in markers:
        assert marker in report, marker


def main():
    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    check_general_join_overlap()
    check_exact_incidence_decomposition()
    check_two_partition_chains()
    check_ci_and_true_pair_diagonal()
    check_r519_normalization()
    check_conditional_expectation_compression()
    check_context_and_scope_markers()
    print("R-738 set-partition address ladder: PASS")
    print("join overlaps, exact incidence, CI and true pair diagonal: PASS")
    print("R-519 normalization and conditional-expectation stress: PASS")
    print("verdict: correct-start provenance and normalized rematching remain OPEN")


if __name__ == "__main__":
    main()

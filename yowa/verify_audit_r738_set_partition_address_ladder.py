#!/usr/bin/env python3
"""Independent finite hostile audit for frozen R-738."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "set_partition_address_ladder_r738.md":
        "16a287af9d3e3c8ce841cda374158b63b028ce5f3ce9a431fef99ac737f3fbf1",
    "verify_r738_set_partition_address_ladder.py":
        "f5778f3094fb3e78af74981b3b09add9afc3585c432b93075e6f50fb1e8bbad3",
    "set_partition_address_ladder_r738.sha256":
        "46095a74296848e2924ed61f23ad3162d62c84f749d8d52242346b426056d7c7",
}

# R-519 predates the local manifest convention.  Pin its report directly.
DIRECT_DEPENDENCIES = {
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
}

# Pin every manifest before using it to authenticate the report/checker pair.
DEPENDENCY_MANIFESTS = {
    "all_anchor_sum_grid_provenance_r724.sha256":
        "3306ac57ec3cff4e4f8fa41e610031f4170e896c9c08cc90b8a4ec5cff1a0f87",
    "audit_r724_all_anchor_sum_grid_provenance.sha256":
        "56812768699d29f597241e02a52c0e05e1d061b1b7b3a5be3b8211f22c72bd22",
    "interleaved_replica_gram_r727.sha256":
        "fc01da494c6d674af90c802637991aee0df72029c7b4f752e586235bf70d4ce4",
    "audit_r727_interleaved_replica_gram.sha256":
        "bab4d676093e25800224f2fb57329d7bfde2323b1c36be80eb348054fdbd8005",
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
        assert digest(target) == expected, (target, digest(target), expected)


def dependency_integrity():
    for table in (FROZEN, DIRECT_DEPENDENCIES):
        for name, expected in table.items():
            target = ROOT / name
            assert target.exists(), target
            assert digest(target) == expected, (name, digest(target), expected)

    check_manifest(ROOT / "set_partition_address_ladder_r738.sha256")
    for name, expected in DEPENDENCY_MANIFESTS.items():
        manifest = ROOT / name
        assert manifest.exists(), manifest
        assert digest(manifest) == expected, (name, digest(manifest), expected)
        check_manifest(manifest)

    # Re-run the checker under audit and the newly completed R-737 audit on
    # which the conditional closing implication depends.
    for checker in (
        "verify_r738_set_partition_address_ladder.py",
        "verify_r737_diagonal_independent_noise_interpolation.py",
        "verify_audit_r737_diagonal_independent_noise_interpolation.py",
    ):
        result = subprocess.run(
            ["python3", checker], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
        assert "PASS" in result.stdout or "ACCEPT" in result.stdout, checker


def all_partitions(size):
    """Restricted-growth encodings of all partitions of range(size)."""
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


def canonical_partition(values):
    labels = {}
    out = []
    for value in values:
        if value not in labels:
            labels[value] = len(labels)
        out.append(labels[value])
    return tuple(out)


def falling_factorial(n, k):
    answer = 1
    for j in range(k):
        answer *= n - j
    return answer


def constant_on(values, partition):
    assigned = {}
    for value, block in zip(values, partition):
        if block in assigned and assigned[block] != value:
            return False
        assigned[block] = value
    return True


def join_count(pi, tau):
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


def overlap_squared(pi, tau, m):
    joined = join_count(pi, tau)
    return Fraction(
        m ** (2 * joined),
        m ** (block_count(pi) + block_count(tau)),
    )


def partition_join_and_strata():
    for size in range(2, 6):
        partitions = tuple(all_partitions(size))
        assignments = tuple(product(range(3), repeat=size))
        supports = {
            pi: {values for values in assignments if constant_on(values, pi)}
            for pi in partitions
        }
        for pi in partitions:
            assert len(supports[pi]) == 3 ** block_count(pi)
            for tau in partitions:
                intersection = len(supports[pi] & supports[tau])
                assert intersection == 3 ** join_count(pi, tau)
                direct = Fraction(
                    intersection * intersection,
                    len(supports[pi]) * len(supports[tau]),
                )
                assert direct == overlap_squared(pi, tau, 3)

    # Independently decompose every cumulative partition through five slots
    # into exact equality patterns, using enough labels for every stratum.
    m = 6
    for size in range(2, 6):
        for pi in all_partitions(size):
            k = block_count(pi)
            counts = Counter()
            for labels in product(range(m), repeat=k):
                role_values = tuple(labels[block] for block in pi)
                rho = canonical_partition(role_values)
                counts[rho] += 1
            assert sum(counts.values()) == m**k
            squared_coeff_sum = Fraction(0)
            for rho, count in counts.items():
                assert constant_on(rho, pi)  # rho is a merger of pi.
                ell = block_count(rho)
                assert count == falling_factorial(m, ell)
                squared_coeff_sum += Fraction(count, m**k)
            assert squared_coeff_sum == 1


def pair_partition(t, split_count):
    """Ket slots first, then bra slots; split the first split_count pairs."""
    blocks = []
    for i in range(t):
        if i < split_count:
            blocks.extend(((i,), (t + i,)))
        else:
            blocks.append((i, t + i))
    result = [None] * (2 * t)
    for label, block in enumerate(blocks):
        for slot in block:
            result[slot] = label
    return tuple(result)


def endpoint_and_pair_counts():
    # Directly enumerate the protected R-519 trace support.
    n, t = 8, 3
    edges = tuple(combinations(range(n), 2))
    m = len(edges)
    protected = []
    for arm in product(edges, repeat=t):
        endpoints = tuple(vertex for edge in arm for vertex in edge)
        if len(set(endpoints)) == 2 * t:
            protected.append(arm)
    d_count = falling_factorial(n, 2 * t) // (2**t)
    assert len(protected) == d_count

    # A protected tuple has t distinct edges: it misses the all-role common
    # node for t>=2, but it repeats every edge between ket and bra and so is
    # never globally complete-injective.
    for arm in protected:
        roles = arm + arm
        assert len(set(roles)) == t
        assert not all(edge == roles[0] for edge in roles)
        endpoints = tuple(vertex for edge in roles for vertex in edge)
        assert len(set(endpoints)) == 2 * t < 4 * t

    pair = pair_partition(t, 0)
    discrete = pair_partition(t, t)
    assert block_count(pair) == t
    assert block_count(discrete) == 2 * t
    for j in range(t + 1):
        node = pair_partition(t, j)
        assert block_count(node) == t + j
        assert overlap_squared(pair, node, m) == Fraction(1, m**j)
        restricted_energy = Fraction(d_count, m ** (t + j))
        if j:
            previous = Fraction(d_count, m ** (t + j - 1))
            assert restricted_energy * m == previous

    # Direct global-CI enumeration checks that edge slots remain ordered and
    # only the two orientations inside each unordered edge are divided out.
    n_ci, r_ci = 8, 3
    edges_ci = tuple(combinations(range(n_ci), 2))
    count = 0
    for edge_tuple in product(edges_ci, repeat=r_ci):
        endpoints = tuple(vertex for edge in edge_tuple for vertex in edge)
        count += len(set(endpoints)) == 2 * r_ci
    assert count == falling_factorial(n_ci, 2 * r_ci) // (2**r_ci)

    # Any cumulative nondiscrete support tensor repeats an edge and cannot be
    # in CI.  Exhaust this directly for four roles and a small edge alphabet.
    toy_edges = tuple(combinations(range(6), 2))
    for pi in all_partitions(4):
        if block_count(pi) == 4:
            continue
        for labels in product(range(len(toy_edges)), repeat=block_count(pi)):
            role_edges = tuple(toy_edges[labels[block]] for block in pi)
            endpoints = tuple(v for edge in role_edges for v in edge)
            assert len(set(endpoints)) < 8


def normalization_ledger():
    sigma_squared = Fraction(3, 7)
    for n in (8, 15, 31):
        m = n * (n - 1) // 2
        c_squared = Fraction(4 * m, n * n)
        for r in (4, 6, 8):
            raw = (Fraction(2, n) * sigma_squared) ** r
            raw_squared = raw * raw
            unit_scales = {}
            for k in range(1, r + 1):
                unit_squared = (
                    c_squared**r
                    * sigma_squared ** (2 * r)
                    * Fraction(1, m**k)
                )
                unit_scales[k] = unit_squared
                assert unit_squared == raw_squared * m ** (r - k)
            assert unit_scales[r] == raw_squared

            # Across one split, equality of normalized coefficients requires
            # the squared raw coefficient to grow by exactly M.
            for k in range(1, r):
                assert unit_scales[k] == m * unit_scales[k + 1]

            t = r // 2
            d_count = falling_factorial(n, 2 * t) // (2**t)
            qhat_squared = (
                c_squared**r
                * sigma_squared ** (2 * r)
                * Fraction(1, d_count)
            )
            assert qhat_squared == raw_squared * Fraction(m ** (2 * t), d_count)


def conditional_expectation_stress():
    for length in range(3, 8):
        omega = tuple(product((-1, 1), repeat=length))
        fibers = defaultdict(list)
        for state in omega:
            fibers[sum(state)].append(state)

        for total, states in fibers.items():
            for alpha in range(length):
                conditional_mean = Fraction(
                    sum(state[alpha] for state in states), len(states)
                )
                assert conditional_mean == Fraction(total, length)

        matrix = []
        for alpha in range(length):
            row = []
            for beta in range(length):
                entry = sum(
                    Fraction(state[alpha] * sum(state), length)
                    for state in omega
                ) / len(omega)
                assert entry == Fraction(1, length)
                row.append(entry)
            matrix.append(row)

        # The first-chaos compression is an idempotent rank-one matrix.
        for i in range(length):
            for j in range(length):
                square = sum(matrix[i][k] * matrix[k][j]
                             for k in range(length))
                assert square == matrix[i][j]
        assert sum(matrix[i][i] for i in range(length)) == 1

    # Algebraic energy of the pair-equal component of a split node.
    for m, t in ((3, 2), (4, 3)):
        length = m**t
        for j in range(t + 1):
            # L equal coordinates, each with squared coefficient M^(-(t+j));
            # the all-ones/L projection has energy M^(-j).
            coordinate_squared = Fraction(1, m ** (t + j))
            energy = length * coordinate_squared
            assert energy == Fraction(1, m**j)


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_and_qualification_markers():
    primary = normalized_text(ROOT / "set_partition_address_ladder_r738.md")
    audit = normalized_text(ROOT / "audit_r738_set_partition_address_ladder.md")

    primary_needles = (
        "m^(|pi join tau|-(|pi|+|tau|)/2)",
        "exact equality-pattern strata are orthogonal",
        "proj_ci v_(n,pi)=0",
        "pi_pair={{(0,i),(1,i)}:i in [t]}",
        "d_(n,t)=|a_(n,t)|=(n)_(2t)/2^t",
        "<b_pair^disj,v_(n,pi_1)>=0",
        "q_(d,pi)=m^((r-k)/2) s_(d,pi)",
        "s_(d,tau) approximately sqrt(m) s_(d,pi)",
        "only its invariant first-chaos compression is asserted to be rank one",
        "gate p0: correct starting-node provenance",
        "gate p1: normalized adjacent rematching",
        "the two origin gates are open",
    )
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = (
        "accept, with three binding scope qualifications",
        "apply only to the particular **pair-diagonal -> adjacent pair-rematching",
        "p0/p1 are not proved weaker than, stronger than, or derivable from",
        "gram trace diagonal",
        "static implication stress",
        "dependency hygiene, not a defect",
        "there is a genuine norm jump at the last node",
        "s_(d,tau) approximately sqrt(m) s_(d,pi)",
        "its remaining norm can be placed in the kernel",
        "the proper combined frontier is a partial order",
        "p0/p1 globally first among all origin routes; not claimed",
        "final status: accept with the three binding qualifications",
    )
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    dependency_integrity()
    partition_join_and_strata()
    endpoint_and_pair_counts()
    normalization_ledger()
    conditional_expectation_stress()
    scope_and_qualification_markers()
    print("R-738 independent hostile audit: ACCEPT WITH QUALIFICATIONS")
    print("join/strata, CI/pair incidence, and normalization: PASS")
    print("conditional-expectation compression and dependency scope: PASS")
    print("P0/P1 are route-local and remain OPEN")


if __name__ == "__main__":
    main()

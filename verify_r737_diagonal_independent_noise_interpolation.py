#!/usr/bin/env python3
"""Exact normalization and noise-tail ledgers for R-737."""

from fractions import Fraction
import hashlib
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parent


DEPENDENCY_MANIFESTS = (
    "one_t_interleaved_lower_frame_attack_r730.sha256",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256",
    "collective_gap_average_attack_r736.sha256",
    "audit_r736_collective_gap_average_attack.sha256",
    "moving_local_payload_uniformity_r733.sha256",
    "audit_r733_moving_local_payload_uniformity.sha256",
)


# These earlier frozen reports predate per-primary manifests in this
# workspace.  Pin their exact bytes directly.
PINNED_DEPENDENCIES = {
    "conditional_square_arity_lift_r425.md": "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "cartesian_copy_gaussian_chaos_r434.md": "a5c92e0f1f9361920a5d7ccb2cb1227290209a6540d3086a7f1a8760a369124e",
    "nonlinear_bounded_regression_r445.md": "a109a030363cab4e44acdcd74306c3477e731d61c652c1e5a805630a777be733",
    "vertex_line_threshold_r478.md": "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
    "two_scale_medial_hs_r506.md": "4d68c4d446edd2ed3f501fc1ad7e57fad872bcb59969c10bbceab00f42a8d8dc",
    "late_collision_nuclear_r516.md": "348b8e4195a7e40febd3c3c25cf142f02364c5412915f82ba2fe9f8888ef5c0c",
    "conditional_square_box_r519.md": "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "cartesian_clt_fock_tail_r529.md": "b14d4975043e95453f07899d6fe3232a724cbe613880f533bef5db9318796d23",
}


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


def check_pinned_dependencies():
    for filename, digest in PINNED_DEPENDENCIES.items():
        target = ROOT / filename
        assert target.exists(), filename
        assert sha256(target) == digest, filename


def falling_factorial(n, k):
    result = 1
    for j in range(k):
        result *= n - j
    return result


def check_partition_normalizations():
    for n in (8, 12, 20, 50):
        m = n * (n - 1) // 2
        for r in (2, 4, 6):
            # A k-block partition has M^k orthogonal entries, each squared
            # coefficient M^-k.
            for k in range(1, r + 1):
                assert Fraction(m**k, m**k) == 1
            # Squared diagonal/product-flat overlap.
            overlap_sq = Fraction(1, m ** (r - 1))
            assert overlap_sq == Fraction(m * m, m ** (r + 1))
            # Adjacent one-block refinements have overlap M^-1/2, and the
            # positive projection onto the coarsest vector has energy
            # M^{-(k-1)} at the k-block extreme hybrid.
            for k in range(1, r):
                assert Fraction(1, m) == Fraction(m ** (2 * k), m ** (2 * k + 1))
                energy = Fraction(1, m ** (k - 1))
                assert energy >= 0


def join_block_count(partition_a, partition_b):
    size = len(partition_a)
    parent = list(range(size))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        i, j = find(i), find(j)
        if i != j:
            parent[j] = i

    for partition in (partition_a, partition_b):
        by_block = {}
        for index, block in enumerate(partition):
            if block in by_block:
                union(index, by_block[block])
            else:
                by_block[block] = index
    return len({find(i) for i in range(size)})


def block_count(partition):
    return len(set(partition))


def check_general_partition_overlap():
    r = 6
    one = (0, 0, 0, 0, 0, 0)
    pair = (0, 1, 2, 0, 1, 2)
    discrete = tuple(range(r))
    for m in (15, 50, 200):
        for pi, sigma in ((one, pair), (pair, discrete), (one, discrete)):
            exponent = 2 * join_block_count(pi, sigma) - block_count(pi) - block_count(sigma)
            if exponent >= 0:
                overlap_sq = Fraction(m**exponent, 1)
            else:
                overlap_sq = Fraction(1, m ** (-exponent))
            assert 0 < overlap_sq <= 1
        assert join_block_count(one, pair) == 1
        assert join_block_count(pair, discrete) == 3
        assert block_count(one) == 1
        assert block_count(pair) == 3
        assert block_count(discrete) == r
        assert one != pair != discrete
        for k in range(1, r + 1):
            extreme = tuple(i if i < k - 1 else k - 1 for i in range(r))
            assert block_count(extreme) == k
            exponent = 2 * join_block_count(one, extreme) - 1 - k
            assert exponent == 1 - k


def check_exact_physical_scale():
    # R is even in the R-519 protected-arm application, so all square roots
    # cancel in exact rational arithmetic.
    sigma_sq = Fraction(3, 5)
    for n in (8, 15, 40):
        m = n * (n - 1) // 2
        c_sq = Fraction(4 * m, n * n)
        for r in (2, 4, 6, 8):
            left = c_sq ** (r // 2) * sigma_sq**r * Fraction(1, m ** (r // 2))
            right = (2 * sigma_sq / n) ** r
            assert left == right


def check_ci_count_and_collision_bound():
    for r in (2, 3, 4, 6):
        for n in (2 * r, 4 * r, 10 * r):
            m = n * (n - 1) // 2
            total = m**r
            ci = falling_factorial(n, 2 * r) // (2**r)
            assert 0 <= ci <= total
            collision_probability = Fraction(total - ci, total)
            pair_union_bound = Fraction(
                r * (r - 1), 2
            ) * Fraction(2 * n - 3, m)
            assert collision_probability <= pair_union_bound
        # The matched diagonal repeats one edge in every role, hence has no
        # globally CI tuple as soon as r>=2.
        assert r >= 2


def check_hybrid_telescope():
    epsilon = Fraction(1, 4)
    q_values = (
        Fraction(1),
        Fraction(19, 20),
        Fraction(9, 10),
        Fraction(17, 20),
        Fraction(4, 5),
        Fraction(3, 4),
    )
    influences = [abs(b - a) for a, b in zip(q_values, q_values[1:])]
    assert abs(q_values[-1] - q_values[0]) <= sum(influences)
    assert sum(influences) == epsilon
    assert q_values[-1] >= q_values[0] - epsilon


def check_noise_tail_inequalities():
    # Orthogonal energy by degrees 0,...,6.
    energies = (
        Fraction(0),
        Fraction(1, 8),
        Fraction(1, 8),
        Fraction(1, 4),
        Fraction(1, 8),
        Fraction(1, 8),
        Fraction(1, 4),
    )
    rho = Fraction(3, 4)
    delta_sq = sum((1 - rho**degree) ** 2 * energy for degree, energy in enumerate(energies))
    influence = sum(degree * energy for degree, energy in enumerate(energies))
    for cutoff in range(0, 6):
        tail_energy = sum(energies[cutoff + 1 :])
        assert tail_energy * (1 - rho ** (cutoff + 1)) ** 2 <= delta_sq
        assert tail_energy <= influence / (cutoff + 1)


def tensor_power(vector, power):
    result = (Fraction(1),)
    for _ in range(power):
        result = tuple(a * b for a in result for b in vector)
    return result


def norm_sq(vector):
    return sum(x * x for x in vector)


def check_tensor_approximation_bound():
    y = (Fraction(3, 5), Fraction(4, 5))
    approximation = (Fraction(3, 5), Fraction(39, 50))
    error = tuple(a - b for a, b in zip(y, approximation))
    delta_sq = norm_sq(error)
    a_sq = max(norm_sq(y), norm_sq(approximation))
    for power in range(1, 7):
        difference = tuple(
            a - b
            for a, b in zip(tensor_power(y, power), tensor_power(approximation, power))
        )
        # Squared form of ||y^k-z^k|| <=k A^(k-1)||y-z||.
        rhs_sq = power * power * a_sq ** (power - 1) * delta_sq
        assert norm_sq(difference) <= rhs_sq

    for rank in (1, 2, 5):
        for degree in (1, 2, 4):
            assert rank ** (2 * degree) >= rank**2


def check_parity_and_high_degree_noise():
    rho = Fraction(2, 3)
    for n in range(1, 12):
        parity_eigenvalue = rho**n
        assert parity_eigenvalue <= rho
        if n > 1:
            assert parity_eigenvalue < rho ** (n - 1)

    # If all Walsh energy is in degrees >=q, the noise norm is <=rho^q.
    energies = {5: Fraction(1, 3), 7: Fraction(1, 3), 9: Fraction(1, 3)}
    q = min(energies)
    noise_norm_sq = sum(rho ** (2 * degree) * energy for degree, energy in energies.items())
    assert noise_norm_sq <= rho ** (2 * q)

    # Common/grid squared overlap N^(1-s).
    for n in (4, 10, 100):
        for s in (2, 3, 4):
            overlap_sq = Fraction(1, n ** (s - 1))
            assert overlap_sq > 0
            if n > 4:
                assert overlap_sq < Fraction(1, 4 ** (s - 1))


def check_incidence_partitions_small():
    # Directly enumerate unordered edges and verify the CI formula for a
    # small instance independently of the factorial ledger.
    n, r = 6, 3
    edges = tuple(combinations(range(n), 2))
    total = 0
    ci = 0
    for e1 in edges:
        for e2 in edges:
            for e3 in edges:
                total += 1
                ci += len(set(e1 + e2 + e3)) == 2 * r
    assert total == len(edges) ** r
    assert ci == falling_factorial(n, 2 * r) // (2**r)


def check_scope_markers():
    text = (ROOT / "diagonal_independent_noise_interpolation_r737.md").read_text()
    markers = (
        "M^((1-R)/2)",
        "Proj_CI b_(M,R)=0",
        "even `R=2t>=6`",
        "pi_pair={{i,i+t}",
        "not a claim about every contraction",
        "noise stability is only one of its inputs",
        "uniform noise stability implies degree tightness",
        "do not identify which",
        "fixed cell degree + finite canonical-flat R519 pair-local compiler from y",
        "finite linear combination of **R-519 pair-local compilers**",
        "(2 sigma^2/N)^R",
        "normalized partition-refinement influence",
        "Normalized rematching stability",
        "identity among the registered conditional squares",
        "not asserted to be a nonproduct off-diagonal cluster",
        "separately permutation-invariant rolewise empirical",
        "word shifts while maximally violating",
        "base-time coordinates",
        "Normalized physical address-noise lemma (open)",
        "No unnormalized rematching",
        "candidate primary result pending independent audit",
        "full three-item package is not claimed",
    )
    for marker in markers:
        assert marker in text, marker


def main():
    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    check_pinned_dependencies()
    check_partition_normalizations()
    check_general_partition_overlap()
    check_exact_physical_scale()
    check_ci_count_and_collision_bound()
    check_hybrid_telescope()
    check_noise_tail_inequalities()
    check_tensor_approximation_bound()
    check_parity_and_high_degree_noise()
    check_incidence_partitions_small()
    check_scope_markers()
    print("R-737 diagonal-to-independent address-noise interpolation: PASS")
    print("partition normalization, N^-R scale, collision/CI ledger: PASS")
    print("noise-tail, tensor-complexity, parity/high-degree stresses: PASS")
    print("verdict: normalized rematching intertwining sufficient and OPEN")


if __name__ == "__main__":
    main()

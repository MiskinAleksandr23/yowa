#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-740 symmetry provenance."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

MANIFESTS = (
    "audit_r737_diagonal_independent_noise_interpolation.sha256",
    "audit_r738_set_partition_address_ladder.sha256",
    "digit_wreath_split_commutant_r739.sha256",
    "licensed_rolewise_address_symmetry_r740.sha256",
)

FROZEN = {
    "licensed_rolewise_address_symmetry_r740.md":
        "3c34e2bc09723107ddf387e70e4e2274f2dc9418643626b279596a69620ab4d3",
    "verify_r740_licensed_rolewise_address_symmetry.py":
        "cb6a248794fb943ec82c0a3711ac9867595103df567cadbc880200619000afa6",
    "licensed_rolewise_address_symmetry_r740.sha256":
        "4fdf3ed5067bfcb2410e31b1f82e4338b50ecd6d694c609906ef0dc00c4cdfd6",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(name):
    path = ROOT / name
    assert path.exists(), name
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target, digest(target), expected)


def check_frozen_inputs():
    for manifest in MANIFESTS:
        check_manifest(manifest)
    for filename, expected in FROZEN.items():
        path = ROOT / filename
        assert path.exists(), filename
        assert digest(path) == expected, (filename, digest(path), expected)

    primary = subprocess.run(
        ["python3", "verify_r740_licensed_rolewise_address_symmetry.py"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "R-740 licensed rolewise address symmetry: PASS" in primary.stdout


def matrix_multiply(left, right):
    assert len(left[0]) == len(right)
    return [
        [
            sum(left[i][k] * right[k][j] for k in range(len(right)))
            for j in range(len(right[0]))
        ]
        for i in range(len(left))
    ]


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def permutation_matrix(size, permutation):
    # (Uf)(x)=f(Tx): row x selects column T(x).
    return [
        [Fraction(int(permutation[row] == column)) for column in range(size)]
        for row in range(size)
    ]


def check_conditional_kernel_equivariance():
    anchor_states = (0, 1)
    remote_states = tuple(product(anchor_states, repeat=2))
    remote_index = {state: index for index, state in enumerate(remote_states)}

    # kappa_0 is transported to kappa_1 by flipping anchor and both remote
    # coordinates.  This differs from the primary's nonlinear stress.
    kernels = {
        0: {(0, 0): Fraction(1, 3), (0, 1): Fraction(2, 3)},
        1: {(1, 1): Fraction(1, 3), (1, 0): Fraction(2, 3)},
    }
    q_matrix = []
    for anchor in anchor_states:
        q_matrix.append([
            kernels[anchor].get(remote, Fraction(0)) for remote in remote_states
        ])

    anchor_flip = permutation_matrix(2, (1, 0))
    remote_permutation = tuple(
        remote_index[(1 - state[0], 1 - state[1])] for state in remote_states
    )
    remote_flip = permutation_matrix(4, remote_permutation)

    assert matrix_multiply(anchor_flip, q_matrix) == matrix_multiply(q_matrix, remote_flip)

    p_matrix = matrix_multiply(transpose(q_matrix), q_matrix)
    assert matrix_multiply(p_matrix, remote_flip) == matrix_multiply(remote_flip, p_matrix)

    # Signed powers add no rolewise freedom; for this involution they reduce
    # to the same two exact identities.
    identity_anchor = permutation_matrix(2, (0, 1))
    identity_remote = permutation_matrix(4, (0, 1, 2, 3))
    for power in range(-5, 6):
        ua = anchor_flip if power % 2 else identity_anchor
        ur = remote_flip if power % 2 else identity_remote
        assert matrix_multiply(ua, q_matrix) == matrix_multiply(q_matrix, ur)
        assert matrix_multiply(p_matrix, ur) == matrix_multiply(ur, p_matrix)


def canonical_partition(values):
    labels = {}
    result = []
    for value in values:
        if value not in labels:
            labels[value] = len(labels)
        result.append(labels[value])
    return tuple(result)


def set_partitions(size):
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


def act_partition(partition, slot_permutation):
    moved = [None] * len(partition)
    for old_slot, new_slot in enumerate(slot_permutation):
        moved[new_slot] = partition[old_slot]
    return canonical_partition(moved)


def arm_flip(t):
    return tuple(index + t if index < t else index - t for index in range(2 * t))


def check_reroot_stabilizer():
    for t in range(2, 7):
        identity = tuple(range(2 * t))
        flip = arm_flip(t)
        for root in range(2 * t):
            stabilizer = [element for element in (identity, flip) if element[root] == root]
            assert stabilizer == [identity]

        pair_partition = tuple(range(t)) + tuple(range(t))
        assert act_partition(pair_partition, flip) == pair_partition
        split = list(pair_partition)
        split[t] = t
        split = canonical_partition(split)
        assert len(set(split)) == t + 1
        assert act_partition(split, flip) == split
        assert split != pair_partition


OMEGA = tuple(product((-1, 1), repeat=2))


def multiply(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def phi(remote_roles):
    return Fraction(
        multiply(role[0] for role in remote_roles)
        + multiply(role[1] for role in remote_roles),
        2,
    )


def marginal(table, retained):
    result = defaultdict(Fraction)
    for atom, probability in table.items():
        result[tuple(atom[index] for index in retained)] += probability
    return dict(result)


def check_static_proper_product_kernel():
    rho = Fraction(1, 2)
    role_count = 3
    base = {}
    for anchor in OMEGA:
        for remote in product(OMEGA, repeat=role_count):
            density = 1 + rho * anchor[0] * phi(remote)
            assert Fraction(1, 2) <= density <= Fraction(3, 2)
            base[(anchor,) + remote] = density / (len(OMEGA) ** (role_count + 1))
    assert sum(base.values()) == 1
    for size in range(role_count + 1):
        for retained in combinations(range(role_count + 1), size):
            law = marginal(base, retained)
            assert set(law.values()) == {Fraction(1, len(OMEGA) ** size)}

    square = {}
    for arm_zero in product(OMEGA, repeat=role_count):
        for arm_one in product(OMEGA, repeat=role_count):
            density = 1 + rho * rho * phi(arm_zero) * phi(arm_one)
            square[arm_zero + arm_one] = density / len(OMEGA) ** (2 * role_count)
    assert sum(square.values()) == 1
    for size in range(2 * role_count):
        for retained in combinations(range(2 * role_count), size):
            law = marginal(square, retained)
            assert set(law.values()) == {Fraction(1, len(OMEGA) ** size)}

    def swap_label(role):
        return role[1], role[0]

    for atom, probability in square.items():
        assert square[atom[role_count:] + atom[:role_count]] == probability
        assert square[tuple(swap_label(role) for role in atom)] == probability

    arm_zero = ((-1, -1),) * 3
    arm_one = ((-1, 1), (-1, -1), (-1, 1))
    witness = arm_zero + arm_one
    partial_label = list(witness)
    partial_label[0] = swap_label(partial_label[0])
    partial_label[role_count] = swap_label(partial_label[role_count])
    partial_arm = list(witness)
    partial_arm[0], partial_arm[role_count] = partial_arm[role_count], partial_arm[0]
    normalizer = len(OMEGA) ** (2 * role_count)
    assert square[witness] == Fraction(5, 4 * normalizer)
    assert square[tuple(partial_label)] == Fraction(3, 4 * normalizer)
    assert square[tuple(partial_arm)] == Fraction(1, normalizer)


def weighted_fixed_partition_count(t, memo=None):
    # Recurrence by the block containing a fixed arm-pair.  A block of size
    # m has weight 1+2^(m-1).
    if memo is None:
        memo = {0: 1}
    if t in memo:
        return memo[t]
    total = 0
    for size in range(1, t + 1):
        total += (
            comb(t - 1, size - 1)
            * (1 + 2 ** (size - 1))
            * weighted_fixed_partition_count(t - size, memo)
        )
    memo[t] = total
    return total


def check_arm_commutant_counts():
    expected = {
        1: (2, 2, 2, 0, 4),
        2: (15, 7, 11, 4, 137),
        3: (203, 31, 117, 86, 21085),
        4: (4140, 164, 2152, 1988, 8583248),
    }
    for t, target in expected.items():
        partitions = tuple(set_partitions(2 * t))
        flip = arm_flip(t)
        fixed = sum(act_partition(partition, flip) == partition for partition in partitions)
        bell = len(partitions)
        plus = (bell + fixed) // 2
        minus = (bell - fixed) // 2
        commutant = plus * plus + minus * minus
        assert fixed == weighted_fixed_partition_count(t)
        assert (bell, fixed, plus, minus, commutant) == target


def block_count(partition):
    return len(set(partition))


def partition_vector(partition, alphabet_size):
    root = int(alphabet_size**0.5)
    assert root * root == alphabet_size
    blocks = sorted(set(partition))
    positions = {block: index for index, block in enumerate(blocks)}
    coefficient = Fraction(1, root ** block_count(partition))
    vector = {}
    for labels in product(range(alphabet_size), repeat=len(blocks)):
        index = tuple(labels[positions[block]] for block in partition)
        vector[index] = coefficient
    return vector


def norm_sq(vector):
    return sum(value * value for value in vector.values())


def one_slot_haar(vector, slot, alphabet_size):
    result = defaultdict(Fraction)
    for index, coefficient in vector.items():
        for label in range(alphabet_size):
            moved = list(index)
            moved[slot] = label
            result[tuple(moved)] += coefficient / alphabet_size
    return dict(result)


def check_one_slot_haar_general_partition():
    alphabet_size = 9
    sqrt_alphabet = 3
    coarse = (0, 0, 0, 1)
    refined = canonical_partition((0, 2, 0, 1))
    assert block_count(refined) == block_count(coarse) + 1
    coarse_vector = partition_vector(coarse, alphabet_size)
    refined_vector = partition_vector(refined, alphabet_size)
    assert norm_sq(coarse_vector) == norm_sq(refined_vector) == 1

    output = one_slot_haar(coarse_vector, 1, alphabet_size)
    expected = {
        index: coefficient / sqrt_alphabet
        for index, coefficient in refined_vector.items()
    }
    assert output == expected
    assert norm_sq(output) == Fraction(1, alphabet_size)
    assert one_slot_haar(output, 1, alphabet_size) == output
    compensated = {index: sqrt_alphabet * value for index, value in output.items()}
    assert compensated == refined_vector
    assert norm_sq(compensated) == 1


def normalized_text(filename):
    return " ".join((ROOT / filename).read_text(encoding="utf-8").lower().split())


def check_scope_markers():
    primary = normalized_text("licensed_rolewise_address_symmetry_r740.md")
    for marker in (
        "this is a universal-property statement",
        "does not claim a classification of every possible symmetry of every row",
        "the address representation of `delta z` is trivial",
        "it is only an upper symmetry envelope",
        "proper faces are laws, not symmetry operators",
        "not used to infer a globally exhaustive symmetry classification",
        "it is not generated by a one-`t` symmetry and has no physical provenance",
        "this is a statement about the scalar-compensated haar map",
        "r-740 addresses only one proposed source for p1",
        "counterexample to unrestricted multiple mixing; not claimed",
    ):
        assert marker in primary, marker

    audit = normalized_text("audit_r740_licensed_rolewise_address_symmetry.md")
    for marker in (
        "accept, with four binding scope readings",
        "delta z` is trivial only on the finite **address partition module**",
        "loss of an old arm swap under rerooting",
        "finite proper-product kernel stress",
        "dim comm(a)=21085",
        "||sqrt(m)r_i||=sqrt(m)",
        "final verdict: accept with scope qualifications",
        "no frozen primary file was modified",
    ):
        assert marker in audit, marker


def main():
    check_frozen_inputs()
    check_conditional_kernel_equivariance()
    check_reroot_stabilizer()
    check_static_proper_product_kernel()
    check_arm_commutant_counts()
    check_one_slot_haar_general_partition()
    check_scope_markers()
    print("R-740 independent hostile audit: ACCEPT WITH SCOPE QUALIFICATIONS")
    print("frozen primary, checker, manifest, and dependencies: PASS")
    print("conditional-kernel equivariance and reroot stabilizer: PASS")
    print("proper-product square kernel and symmetry failures: PASS")
    print("arm-involution commutant and one-slot Haar normalization: PASS")
    print("verdict: forced symmetries give NO ARROW to normalized Gate P1")


if __name__ == "__main__":
    main()

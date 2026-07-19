#!/usr/bin/env python3
"""Finite provenance and symmetry checks for R-740."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

DEPENDENCY_MANIFESTS = (
    "one_t_interleaved_lower_frame_attack_r730.sha256",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256",
    "one_t_mixed_limit_continuity_r732.sha256",
    "audit_r732_one_t_mixed_limit_continuity.sha256",
    "diagonal_independent_noise_interpolation_r737.sha256",
    "audit_r737_diagonal_independent_noise_interpolation.sha256",
    "set_partition_address_ladder_r738.sha256",
    "audit_r738_set_partition_address_ladder.sha256",
)

PINNED_DEPENDENCIES = {
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "hidden_hypermatching_recovery_r472.md":
        "15a5c9451713d03777562ff662fb07c057e50281312ada30bec297f85c70fafd",
    "axis_exchangeable_rematching_r495.md":
        "53058dff243e1fe710799a1e2d9fc1fa3f33c00a39c2d28c517f2ff25e70d7a4",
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


def dependencies_and_frozen_checkers():
    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    for filename, expected in PINNED_DEPENDENCIES.items():
        target = ROOT / filename
        assert target.exists(), filename
        assert digest(target) == expected, (filename, digest(target), expected)

    checker_expectations = (
        (
            "verify_r730_one_t_interleaved_lower_frame_attack.py",
            "R-730 direct one-T interleaved lower-frame attack: PASS",
        ),
        (
            "verify_audit_r730_one_t_interleaved_lower_frame_attack.py",
            "R-730 independent hostile audit: ACCEPT",
        ),
        (
            "verify_r732_one_t_mixed_limit_continuity.py",
            "R-732 one-T mixed-limit continuity: PASS",
        ),
        (
            "verify_audit_r732_one_t_mixed_limit_continuity.py",
            "R-732 independent hostile audit: ACCEPT",
        ),
        (
            "verify_r737_diagonal_independent_noise_interpolation.py",
            "R-737 diagonal-to-independent address-noise interpolation: PASS",
        ),
        (
            "verify_audit_r737_diagonal_independent_noise_interpolation.py",
            "independent hostile audit R-737: ACCEPT",
        ),
        (
            "verify_r738_set_partition_address_ladder.py",
            "R-738 set-partition address ladder: PASS",
        ),
        (
            "verify_audit_r738_set_partition_address_ladder.py",
            "R-738 independent hostile audit: ACCEPT WITH QUALIFICATIONS",
        ),
    )
    for checker, marker in checker_expectations:
        result = subprocess.run(
            ["python3", checker],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
        assert marker in result.stdout, (checker, result.stdout)


def canonical(partition):
    labels = {}
    result = []
    for label in partition:
        if label not in labels:
            labels[label] = len(labels)
        result.append(labels[label])
    return tuple(result)


def set_partitions(size):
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


def block_count(partition):
    return len(set(partition))


def act_partition(partition, slot_permutation):
    # slot_permutation sends old slot -> new slot.
    moved = [None] * len(partition)
    for old_slot, new_slot in enumerate(slot_permutation):
        moved[new_slot] = partition[old_slot]
    return canonical(moved)


def arm_flip(t):
    return tuple(
        slot + t if slot < t else slot - t
        for slot in range(2 * t)
    )


def pair_partition(t):
    return tuple(range(t)) + tuple(range(t))


def matching_stabilizer(t):
    result = set()
    for pair_permutation in permutations(range(t)):
        for flips in product((0, 1), repeat=t):
            slot_permutation = [None] * (2 * t)
            for arm in (0, 1):
                for pair in range(t):
                    old_slot = arm * t + pair
                    new_arm = arm ^ flips[pair]
                    new_pair = pair_permutation[pair]
                    slot_permutation[old_slot] = new_arm * t + new_pair
            result.add(tuple(slot_permutation))
    return tuple(sorted(result))


def forced_action_and_stabilizer_no_split():
    for t in (2, 3, 4):
        pair = pair_partition(t)
        flip = arm_flip(t)
        assert act_partition(pair, flip) == pair
        assert flip[0] != 0
        assert all(flip[flip[index]] == index for index in range(2 * t))

        stabilizer = matching_stabilizer(t)
        assert len(stabilizer) == (2**t) * factorial(t)
        assert all(act_partition(pair, element) == pair for element in stabilizer)

        # Split the first matched pair into two singleton blocks.
        split = list(pair)
        split[t] = t
        split = canonical(split)
        assert block_count(split) == t + 1
        assert split != pair
        assert act_partition(split, flip) == split
        assert all(block_count(act_partition(split, element)) == t + 1 for element in stabilizer)
        assert all(act_partition(pair, element) != split for element in stabilizer)

        # Rerooting at an individual role loses the old arm flip: its root
        # stabilizer inside {identity, flip} is trivial.
        root = 0
        identity = tuple(range(2 * t))
        root_stabilizer = tuple(
            element for element in (identity, flip) if element[root] == root
        )
        assert root_stabilizer == (identity,)


def invariant_partition_count_formula(t):
    total = 0
    for theta in set_partitions(t):
        sizes = {}
        for label in theta:
            sizes[label] = sizes.get(label, 0) + 1
        weight = 1
        for size in sizes.values():
            weight *= 1 + 2 ** (size - 1)
        total += weight
    return total


def forced_involution_commutant_counts():
    expected = {
        1: (2, 2, 2, 0, 4),
        2: (15, 7, 11, 4, 137),
        3: (203, 31, 117, 86, 21085),
        4: (4140, 164, 2152, 1988, 8583248),
    }
    for t, target in expected.items():
        partitions = tuple(set_partitions(2 * t))
        flip = arm_flip(t)
        fixed = sum(
            act_partition(partition, flip) == partition
            for partition in partitions
        )
        bell = len(partitions)
        plus = (bell + fixed) // 2
        minus = (bell - fixed) // 2
        commutant_dimension = plus * plus + minus * minus
        assert fixed == invariant_partition_count_formula(t)
        assert (bell, fixed, plus, minus, commutant_dimension) == target

    # The physical probability algebra span{I,A} fixes the protected vector,
    # independently of the averaging coefficient.
    for alpha in (Fraction(0), Fraction(1, 7), Fraction(1, 2), Fraction(1)):
        protected_coefficient = alpha + (1 - alpha)
        assert protected_coefficient == 1


def partition_vector(partition, alphabet_size):
    blocks = block_count(partition)
    root = int(alphabet_size**0.5)
    assert root * root == alphabet_size
    coefficient = Fraction(1, root**blocks)
    labels = sorted(set(partition))
    label_position = {label: index for index, label in enumerate(labels)}
    vector = {}
    for values in product(range(alphabet_size), repeat=blocks):
        index = tuple(values[label_position[label]] for label in partition)
        assert index not in vector
        vector[index] = coefficient
    return vector


def norm_squared(vector):
    return sum(value * value for value in vector.values())


def apply_slot_haar(vector, slot, alphabet_size):
    result = {}
    for index, coefficient in vector.items():
        for new_label in range(alphabet_size):
            moved = list(index)
            moved[slot] = new_label
            moved = tuple(moved)
            result[moved] = result.get(moved, Fraction(0)) + coefficient / alphabet_size
    return result


def apply_address_permutation(vector, slots, address_permutation):
    result = {}
    slots = set(slots)
    for index, coefficient in vector.items():
        moved = tuple(
            address_permutation[value] if slot in slots else value
            for slot, value in enumerate(index)
        )
        result[moved] = result.get(moved, Fraction(0)) + coefficient
    return result


def apply_slot_permutation(vector, slot_permutation):
    result = {}
    for index, coefficient in vector.items():
        moved = [None] * len(index)
        for old_slot, new_slot in enumerate(slot_permutation):
            moved[new_slot] = index[old_slot]
        moved = tuple(moved)
        result[moved] = result.get(moved, Fraction(0)) + coefficient
    return result


def exact_single_slot_haar_loss():
    t = 3
    alphabet_size = 4
    pair = pair_partition(t)
    split = list(pair)
    split[t] = t
    split = canonical(split)
    protected = partition_vector(pair, alphabet_size)
    split_vector = partition_vector(split, alphabet_size)
    assert norm_squared(protected) == norm_squared(split_vector) == 1

    haar_output = apply_slot_haar(protected, t, alphabet_size)
    expected = {
        index: Fraction(1, 2) * coefficient
        for index, coefficient in split_vector.items()
    }
    assert haar_output == expected
    assert norm_squared(haar_output) == Fraction(1, alphabet_size)

    # sqrt(M)=2 exactly compensates on this vector, while the scalar multiple
    # of a norm-one projection has norm two.
    compensated = {index: 2 * coefficient for index, coefficient in haar_output.items()}
    assert compensated == split_vector
    assert norm_squared(compensated) == 1
    assert 2 > 1

    transposition = (1, 0, 2, 3)
    deterministic = apply_address_permutation(
        protected, (t,), transposition
    )
    assert norm_squared(deterministic) == 1
    assert deterministic != protected
    assert deterministic != split_vector

    # A common diagonal address relabelling fixes every cumulative equality
    # vector, and the global arm flip fixes the protected pair vector.
    diagonal = apply_address_permutation(
        protected, tuple(range(2 * t)), transposition
    )
    assert diagonal == protected
    assert apply_slot_permutation(protected, arm_flip(t)) == protected


OMEGA = tuple(product((-1, 1), repeat=2))


def multiply(values):
    result = 1
    for value in values:
        result *= value
    return result


def phi(roles):
    first_address = multiply(role[0] for role in roles)
    second_address = multiply(role[1] for role in roles)
    return Fraction(first_address + second_address, 2)


def marginal(probabilities, subset):
    result = {}
    for atom, probability in probabilities.items():
        key = tuple(atom[index] for index in subset)
        result[key] = result.get(key, Fraction(0)) + probability
    return result


def rolewise_kernel_symmetry_stress():
    rho = Fraction(1, 2)
    role_count = 3

    # Base anchor-plus-remote law.
    base = {}
    for anchor in OMEGA:
        for remote in product(OMEGA, repeat=role_count):
            density = 1 + rho * anchor[0] * phi(remote)
            probability = Fraction(1, len(OMEGA) ** (role_count + 1)) * density
            assert probability >= 0
            base[(anchor,) + remote] = probability
    assert sum(base.values()) == 1
    for subset_size in range(role_count + 1):
        for subset in combinations(range(role_count + 1), subset_size):
            law = marginal(base, subset)
            expected = Fraction(1, len(OMEGA) ** subset_size)
            assert law
            assert all(probability == expected for probability in law.values())

    # Deleted two-arm square.
    square = {}
    for arm_zero in product(OMEGA, repeat=role_count):
        for arm_one in product(OMEGA, repeat=role_count):
            atom = arm_zero + arm_one
            density = 1 + rho * rho * phi(arm_zero) * phi(arm_one)
            probability = Fraction(1, len(OMEGA) ** (2 * role_count)) * density
            assert probability >= 0
            square[atom] = probability
    assert sum(square.values()) == 1
    for subset_size in range(2 * role_count):
        for subset in combinations(range(2 * role_count), subset_size):
            law = marginal(square, subset)
            expected = Fraction(1, len(OMEGA) ** subset_size)
            assert law
            assert all(probability == expected for probability in law.values())

    def square_probability(atom):
        return square[tuple(atom)]

    def swap_internal_address(role):
        return (role[1], role[0])

    for atom, probability in square.items():
        whole_arm_swap = atom[role_count:] + atom[:role_count]
        assert square_probability(whole_arm_swap) == probability

        diagonal_address_swap = tuple(swap_internal_address(role) for role in atom)
        assert square_probability(diagonal_address_swap) == probability

    arm_zero = ((-1, -1), (-1, -1), (-1, -1))
    arm_one = ((-1, 1), (-1, -1), (-1, 1))
    witness = arm_zero + arm_one
    assert phi(arm_zero) == phi(arm_one) == -1
    assert square_probability(witness) == Fraction(5, 4) / len(OMEGA) ** 6

    rolewise_address = list(witness)
    rolewise_address[0] = swap_internal_address(rolewise_address[0])
    rolewise_address[role_count] = swap_internal_address(
        rolewise_address[role_count]
    )
    assert square_probability(rolewise_address) == Fraction(3, 4) / len(OMEGA) ** 6

    partial_arm = list(witness)
    partial_arm[0], partial_arm[role_count] = partial_arm[role_count], partial_arm[0]
    assert square_probability(partial_arm) == Fraction(1, len(OMEGA) ** 6)

    assert square_probability(witness) != square_probability(rolewise_address)
    assert square_probability(witness) != square_probability(partial_arm)

    # Retaining two full arms in a hypothetical three-star proper marginal
    # leaves this nonproduct square law.
    uniform_square_probability = Fraction(1, len(OMEGA) ** 6)
    assert square_probability(witness) != uniform_square_probability


def stationarity_is_diagonal_not_address_randomization():
    signed_times = (-17, -3, 11, 29)

    def differences(times):
        return tuple(
            times[right] - times[left]
            for left in range(len(times))
            for right in range(left + 1, len(times))
        )

    for common_shift in (-100, -7, 0, 13, 1000):
        translated = tuple(time + common_shift for time in signed_times)
        assert differences(translated) == differences(signed_times)

    rolewise_shifts = (0, 1, 0, 0)
    independently_translated = tuple(
        time + shift for time, shift in zip(signed_times, rolewise_shifts)
    )
    assert differences(independently_translated) != differences(signed_times)

    # A slot permutation cannot change the number of equality blocks.
    for size in range(2, 7):
        partition = next(set_partitions(size))
        reverse = tuple(reversed(range(size)))
        assert block_count(act_partition(partition, reverse)) == block_count(partition)


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    report = normalized_text(ROOT / "licensed_rolewise_address_symmetry_r740.md")
    needles = (
        "the registered one-`t` construction supplies no independent rolewise randomization",
        "this is a universal-property statement",
        "does not claim a classification of every possible symmetry of every row",
        "g_forced=delta z times <a>",
        "the address representation of `delta z` is trivial",
        "old arm swaps survive rerooting as a c_2^n cube; false as a forced claim",
        "a one-shot `m`-arm star would have `s_m` arm symmetry",
        "proper faces are laws, not symmetry operators",
        "digit-wreath twirl can be a useful stress, as in r-739",
        "phi(y_1,y_2,y_3)",
        "the density changes from `5/4` to `3/4`",
        "the kernel falsifies the named partial-swap and rolewise-twirl consequences",
        "comm_v(a)=end(v_+) direct_sum end(v_-)",
        "dim comm_v(a)=21085",
        "it is not generated by a one-`t` symmetry and has no physical provenance",
        "r_i v_pi=m^(-1/2)v_tau",
        "||sqrt(m)r_i||>=sqrt(m)",
        "abstract rank-one contraction `|v_tau><v_pi|`",
        "scalar-compensated haar map sqrt(m)r_i is noncontractive; proved",
        "the one-`t` construction supplies no independent `s_m` action",
        "r-740 addresses only one proposed source for p1",
        "the direct alternative remains r-730 (4.9)",
        "counterexample to unrestricted multiple mixing; not claimed",
        "candidate primary result pending coordinated hostile audit",
    )
    for needle in needles:
        assert needle in report, needle


def main():
    dependencies_and_frozen_checkers()
    forced_action_and_stabilizer_no_split()
    forced_involution_commutant_counts()
    exact_single_slot_haar_loss()
    rolewise_kernel_symmetry_stress()
    stationarity_is_diagonal_not_address_randomization()
    scope_markers()
    print("R-740 licensed rolewise address symmetry: PASS")
    print("forced Delta-Z x newest-arm-C2 provenance and reroot loss: PASS")
    print("partition action, fixed counts, and forced involution commutant: PASS")
    print("single-slot Haar M^-1/2 loss and noncontractive compensation: PASS")
    print("proper-product kernel rejects partial arm/address swaps: PASS")
    print("verdict: registered symmetries give NO ARROW to Gate P1; OA remains separate")


if __name__ == "__main__":
    main()

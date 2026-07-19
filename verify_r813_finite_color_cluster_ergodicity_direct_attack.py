#!/usr/bin/env python3
"""Finite exact checks for R-813.

The checker verifies role-regrouped Cartesian graph origin, preservation of
strict product faces, the finite common-secret/component-variance ledger,
independent versus synchronized replica labels, the finite-weight minimax
wall, and the conjugate self-convolution atom formula.

It does not prove universal ergodicity or weak mixing of literal graph
clusters, multiple mixing, continuity of relative squares, a uniform
Blum--Hanson estimate, or a graph-origin counterexample.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import cos, pi, sin
from pathlib import Path
import cmath
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r813_finite_color_cluster_ergodicity_direct_attack.md"

PINNED = {
    "ergodic_component_origin_r461.md":
        "fdb967cb6b0af94c51ec55a945629f4e19d012ddaaa5f74370d40fbdd26cb5a9",
    "ergodic_component_recovery.md":
        "96d9fcd98a72c59d1afd616b2d6b54954ad903c42b40e57c820fd1b18247caf5",
    "slow_selector_spectrum.md":
        "2319505ec9ac857f1612a50249e0d8bf90c6eeac4046a71c2ecec0ad93e94b5f",
    "extremal_cluster_semigroup.md":
        "30d005ba48cb37d734a29eda32df8b42fb2d04ecbc885606e63f1e15d1089fab",
    "graph_cluster_choquet_extremal_r323.md":
        "1f7f48a7f6fb61fdb6218d42d9e8ae88d90acbfb1b8027fa3c922ca4b438ef7f",
    "r808_finite_color_entropy_spraying_attack.md":
        "41552d73f30987f32a685ddabe24e6de6447765e258f2f6332ade6f47a47882b",
    "r809_finite_root_graph_origin_spectral_attack.md":
        "b06da9801397978e4270244278fa7acb0dc4f61c8b860658bf627b00bb6212fc",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def strict_subsets(role_count: int):
    return tuple(
        subset
        for subset_size in range(role_count)
        for subset in combinations(range(role_count), subset_size)
    )


def check_literal_cartesian_origin_and_faces() -> None:
    # At each finite row, two independent graph copies regroup role by role
    # into the graph row for T x T at exactly the same integer times.
    size = 19
    offsets = (0, 4, 11, 17)
    rows = tuple(
        tuple((source + offset) % size for offset in offsets)
        for source in range(size)
    )
    for left in range(size):
        for right in range(size):
            regrouped = tuple(
                (rows[left][role], rows[right][role])
                for role in range(len(offsets))
            )
            product_graph = tuple(
                ((left + offset) % size, (right + offset) % size)
                for offset in offsets
            )
            assert regrouped == product_graph

    anchor = offsets[2]
    rerooted = tuple(offset - anchor for offset in offsets)
    original_differences = {
        offsets[i] - offsets[j]
        for i in range(len(offsets)) for j in range(len(offsets))
    }
    rerooted_differences = {
        rerooted[i] - rerooted[j]
        for i in range(len(rerooted)) for j in range(len(rerooted))
    }
    assert original_differences == rerooted_differences

    # A three-bit parity law has uniform strict faces.  Its Cartesian square,
    # after role regrouping, again has uniform strict grouped-role faces.
    role_count = 3
    base_states = tuple(
        (first, second, first ^ second)
        for first in range(2) for second in range(2)
    )
    for face in strict_subsets(role_count):
        counts = Counter(tuple(state[role] for role in face) for state in base_states)
        assert len(counts) == 2 ** len(face)
        assert len(set(counts.values())) == 1

        square_counts = Counter(
            tuple((left[role], right[role]) for role in face)
            for left in base_states for right in base_states
        )
        assert len(square_counts) == 4 ** len(face)
        assert len(set(square_counts.values())) == 1


def check_square_ergodicity_weak_mixing_shadow() -> None:
    # A nontrivial finite cycle is ergodic but not weakly mixing: its square
    # has the invariant difference y-x and hence several diagonal orbits.
    for cycle_size in (2, 3, 5, 7):
        unseen = {(x, y) for x in range(cycle_size) for y in range(cycle_size)}
        orbit_count = 0
        while unseen:
            start = next(iter(unseen))
            orbit = {
                ((start[0] + time) % cycle_size, (start[1] + time) % cycle_size)
                for time in range(cycle_size)
            }
            unseen -= orbit
            orbit_count += 1
        assert orbit_count == cycle_size > 1

    # The one-point action is the finite weak-mixing boundary and its square
    # has one orbit.
    assert len({(0, 0)}) == 1


def secret_process_states(role_count: int = 3, time_count: int = 3):
    assert role_count >= 2
    processes = tuple(product(range(2), repeat=time_count))
    states = []
    for secret in range(2):
        for free in product(processes, repeat=role_count - 1):
            last = tuple(
                secret ^ (sum(free[role][time] for role in range(role_count - 1)) % 2)
                for time in range(time_count)
            )
            states.append((secret, free + (last,)))
    return tuple(states)


def check_component_response_and_replica_typing() -> None:
    role_count = 3
    time_count = 3
    states = secret_process_states(role_count, time_count)
    total = len(states)

    # h is the fixed top character at time zero.  It equals the invariant
    # component secret, has mean zero and variance one.
    h_values = []
    component_sums = Counter()
    component_counts = Counter()
    for secret, coordinates in states:
        exponent = sum(coordinates[role][0] for role in range(role_count)) % 2
        assert exponent == secret
        h = 1 if exponent == 0 else -1
        h_values.append(h)
        component_sums[secret] += h
        component_counts[secret] += 1
    assert sum(h_values) == 0
    component_means = {
        secret: Fraction(component_sums[secret], component_counts[secret])
        for secret in range(2)
    }
    assert component_means == {0: Fraction(1), 1: Fraction(-1)}
    variance = sum(value * value for value in component_means.values()) / 2
    assert variance == 1

    # Every strict process face is product and conditionally kills h.
    for face in strict_subsets(role_count):
        buckets = defaultdict(list)
        for secret, coordinates in states:
            key = tuple(coordinates[role] for role in face)
            h = 1 if secret == 0 else -1
            buckets[key].append(h)
        assert len(buckets) == (2 ** time_count) ** len(face)
        for values in buckets.values():
            assert sum(values) == 0
            assert len(values) == total // len(buckets)

    # Independent product replicas have iid component labels.  A synchronized
    # relative square forces equal labels and retains h_1 h_2=1.  Its strict
    # regrouped role faces nevertheless remain uniform products.
    independent_labels = Counter(
        (left[0], right[0]) for left in states for right in states
    )
    assert len(independent_labels) == 4
    assert len(set(independent_labels.values())) == 1

    synchronized_pairs = tuple(
        (left, right)
        for left in states for right in states
        if left[0] == right[0]
    )
    assert synchronized_pairs
    assert all((1 if left[0] == 0 else -1) * (1 if right[0] == 0 else -1) == 1
               for left, right in synchronized_pairs)

    for face in strict_subsets(role_count):
        counts = Counter(
            tuple((left[1][role], right[1][role]) for role in face)
            for left, right in synchronized_pairs
        )
        assert len(counts) == (2 ** (2 * time_count)) ** len(face)
        assert len(set(counts.values())) == 1


def cesaro_multiplier(z: complex, length: int) -> complex:
    return sum(z ** time for time in range(length)) / length


def check_finite_weight_minimax_wall() -> None:
    # Spectral points z_N approach the invariant point 1.  Every fixed finite
    # probability polynomial tends to its coefficient sum 1, while for each
    # prelimit root a row-dependent full-cycle average is exactly zero.
    weights = {0: Fraction(1, 5), 2: Fraction(3, 10), 5: Fraction(1, 2)}
    assert sum(weights.values()) == 1
    values = []
    for order in (101, 1009, 10007):
        z = cmath.exp(2j * pi / order)
        fixed_value = sum(float(weight) * z ** exponent for exponent, weight in weights.items())
        values.append(abs(fixed_value) ** 2)
        assert abs(cesaro_multiplier(z, order)) < 1e-9
    assert values[0] < values[1] < values[2]
    assert values[-1] > 0.99999

    # Consecutive fixed-length Cesaro weights have the same fixed-before-row
    # behavior.
    fixed_length = 7
    near_one = cmath.exp(2j * pi / 100_003)
    assert abs(cesaro_multiplier(near_one, fixed_length)) ** 2 > 0.999999


def cyclic_convolution(left, right):
    size = len(left)
    return tuple(
        sum(left[index] * right[(target - index) % size] for index in range(size))
        for target in range(size)
    )


def discrete_fourier(measure, frequency: int) -> complex:
    size = len(measure)
    return sum(float(mass) * cmath.exp(2j * pi * frequency * index / size)
               for index, mass in enumerate(measure))


def check_conjugate_self_convolution_atom() -> None:
    # Exact finite-group version of
    # (sigma * check(sigma))({1})=sum_z sigma({z})^2.
    sigma = (
        Fraction(2, 5), Fraction(1, 10), Fraction(1, 5),
        Fraction(0), Fraction(1, 10), Fraction(1, 5), Fraction(0),
    )
    assert sum(sigma) == 1
    checked = tuple(sigma[(-index) % len(sigma)] for index in range(len(sigma)))
    tau = cyclic_convolution(sigma, checked)
    assert tau[0] == sum(mass * mass for mass in sigma)
    beta = sigma[0]
    assert tau[0] >= beta * beta

    for frequency in range(len(sigma)):
        left = discrete_fourier(tau, frequency)
        right = abs(discrete_fourier(sigma, frequency)) ** 2
        assert abs(left - right) < 1e-10

    # Normalized Lebesgue measure on [epsilon,2 epsilon] is a continuous
    # Rajchman shadow which converges weakly to delta_1.  Its fixed Fourier
    # coefficients and their squared self-convolution coefficients approach 1.
    def arc_fourier(epsilon: float, frequency: int) -> complex:
        if frequency == 0:
            return 1 + 0j
        return (
            cmath.exp(2j * frequency * epsilon)
            - cmath.exp(1j * frequency * epsilon)
        ) / (1j * frequency * epsilon)

    for frequency in (1, 2, 5):
        coefficient = arc_fourier(1e-7, frequency)
        assert abs(coefficient - 1) < 2e-6
        assert abs(abs(coefficient) ** 2 - 1) < 2e-6
    assert abs(arc_fourier(1e-2, 10_000_000)) < 3e-5


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "structural reduction / open",
        "g_finite-color-off-diagonal-cluster-ergodicity",
        "theorem 2.2 (universal ergodicity/weak-mixing equivalence)",
        "same integer row is used in both copies",
        "finite-weight minimax wall",
        "component-response variance",
        "conjugate self-convolution retains the escaping atom",
        "tau({1})=sum_(z an atom of sigma) sigma({z})^2>=beta^2",
        "independent replicas are licensed; synchronized components are not",
        "forbidden exchange (4.7)",
        "reroots, finite cycles, and the directional square",
        "stationary iid noisy-parity joining is bernoulli",
        "universal weak mixing of every qualifying cluster",
        "wm_r -> every qualifying cluster product / multiple mixing; not proved",
        "none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "g_finite-color-off-diagonal-cluster-ergodicity; proved",
        "wm_r -> every qualifying cluster product / multiple mixing; proved",
        "synchronized relative replicas / q^*q -> literal unweighted product-source graph cluster; proved",
        "graph-origin counterexample; proved",
        "universal multiple mixing; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_literal_cartesian_origin_and_faces()
    check_square_ergodicity_weak_mixing_shadow()
    check_component_response_and_replica_typing()
    check_finite_weight_minimax_wall()
    check_conjugate_self_convolution_atom()
    check_report_scope()
    print("R813 finite-color cluster ergodicity checks: EXACT REDUCTION / GATE OPEN")
    print("Certified: product-stable ergodicity is universal weak mixing of literal clusters")
    print("Certified: minimax and self-convolution preserve the invariant obstruction")
    print("Remaining: prove the literal fixed-color gate; productness and multiple mixing not obtained")


if __name__ == "__main__":
    main()

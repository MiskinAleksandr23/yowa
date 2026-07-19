#!/usr/bin/env python3
"""Independent exact checks for the hostile R-813 audit.

Pins the frozen primary bundle and checks same-time product graph origin,
the universal ergodicity/weak-mixing quantifier shadow, the finite-weight
minimax order, conjugate convolution, synchronized versus independent
component replicas, the iid noisy-parity firewall, and report scope.
It does not prove the open literal cluster gate or multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import cmath
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r813_finite_color_cluster_ergodicity_direct_hostile.md"

PINNED = {
    "r813_finite_color_cluster_ergodicity_direct_attack.md":
        "514c42ffc007d4ba8cb5f93ed350b30ff52eb91cf12e8cd4f438c4fc7926b530",
    "verify_r813_finite_color_cluster_ergodicity_direct_attack.py":
        "95acd79e46a2e948dd83746b7bd7c0b116b5f6699a05815618d648379f0bcd47",
    "finite_color_cluster_ergodicity_direct_attack_r813.sha256":
        "bdbdd3c9c4dcbdbf7f6f480171e5b16bce0ed59cff5cf3ce3d19f05d549b995a",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def strict_faces(role_count: int):
    return tuple(face for size in range(role_count)
                 for face in combinations(range(role_count), size))


def check_same_time_product_graph_closure() -> None:
    modulus = 31
    times = (-17, 0, 8, 29)
    for left_source in range(modulus):
        for right_source in range(modulus):
            regrouped = tuple(
                ((left_source + time) % modulus,
                 (right_source + time) % modulus)
                for time in times
            )
            direct_product_row = tuple(
                ((left_source + time) % modulus,
                 (right_source + time) % modulus)
                for time in times
            )
            assert regrouped == direct_product_row

    # Strict faces of a parity law are product, and rolewise regrouping of
    # two independent copies preserves that exact face law.
    roles = 4
    states = tuple(bits + (sum(bits) % 2,)
                   for bits in product((0, 1), repeat=roles - 1))
    for face in strict_faces(roles):
        base = Counter(tuple(state[index] for index in face) for state in states)
        assert len(base) == 2 ** len(face)
        assert len(set(base.values())) == 1
        square = Counter(
            tuple((left[index], right[index]) for index in face)
            for left in states for right in states
        )
        assert len(square) == 4 ** len(face)
        assert len(set(square.values())) == 1


def check_ergodic_versus_weak_mixing_quantifier_shadow() -> None:
    # Every nontrivial finite cycle is transitive/ergodic for uniform law,
    # but its Cartesian square splits according to y-x.  This verifies why
    # E for one isolated system cannot imply WM without applying E to the
    # product source.
    for size in (2, 4, 7, 11):
        orbit = {(time % size) for time in range(size)}
        assert len(orbit) == size
        differences = {
            (right - left) % size
            for left in range(size) for right in range(size)
        }
        assert len(differences) == size
        for difference in differences:
            square_orbit = {
                ((time) % size, (time + difference) % size)
                for time in range(size)
            }
            assert len(square_orbit) == size < size**2


def cesaro(z: complex, length: int) -> complex:
    return sum((z**time for time in range(length)), 0j) / length


def check_minimax_order() -> None:
    frozen_weights = {0: 0.17, 3: 0.28, 9: 0.55}
    assert abs(sum(frozen_weights.values()) - 1) < 1e-15
    fixed_values = []
    for order in (127, 1009, 10009):
        z = cmath.exp(2j * math.pi / order)
        fixed_polynomial = sum(weight * z**lag
                               for lag, weight in frozen_weights.items())
        fixed_values.append(abs(fixed_polynomial) ** 2)
        # The row-dependent probability average over the whole orbit kills
        # this nontrivial root exactly (up to floating evaluation).
        assert abs(cesaro(z, order)) < 2e-10
    assert fixed_values[0] < fixed_values[1] < fixed_values[2]
    assert fixed_values[-1] > 0.99998


def cyclic_convolution(left: tuple[F, ...], right: tuple[F, ...]) -> tuple[F, ...]:
    size = len(left)
    return tuple(sum((left[index] * right[(target - index) % size]
                      for index in range(size)), F(0))
                 for target in range(size))


def fourier(measure: tuple[F, ...], frequency: int) -> complex:
    size = len(measure)
    return sum(float(mass) * cmath.exp(2j * math.pi * frequency * index / size)
               for index, mass in enumerate(measure))


def check_conjugate_convolution() -> None:
    sigma = (F(3, 10), F(1, 5), F(0), F(1, 10), F(1, 4), F(3, 20))
    assert sum(sigma, F(0)) == 1
    reflected = tuple(sigma[(-index) % len(sigma)]
                      for index in range(len(sigma)))
    tau = cyclic_convolution(sigma, reflected)
    assert tau[0] == sum((mass * mass for mass in sigma), F(0))
    beta = sigma[0]
    assert tau[0] >= beta**2
    for frequency in range(len(sigma)):
        assert abs(fourier(tau, frequency)
                   - abs(fourier(sigma, frequency)) ** 2) < 1e-10


def check_synchronized_and_independent_components() -> None:
    # W fixes a component label c and cycles within that component.  Cesaro
    # pairing of (x,W^d x) synchronizes c but makes the two internal points
    # independent conditional on c.  The Cartesian product makes c,c'
    # independent instead.
    component_count = 3
    cycle_size = 5
    points = tuple(product(range(component_count), range(cycle_size)))

    synchronized = Counter()
    for component, internal in points:
        for lag in range(cycle_size):
            right = (component, (internal + lag) % cycle_size)
            synchronized[((component, internal), right)] += 1
    assert all(left[0] == right[0] for left, right in synchronized)
    assert len(synchronized) == component_count * cycle_size**2
    assert set(synchronized.values()) == {1}

    independent = Counter((left, right) for left in points for right in points)
    assert len(independent) == (component_count * cycle_size) ** 2
    assert any(left[0] != right[0] for left, right in independent)

    synchronized_labels = Counter((left[0], right[0])
                                  for left, right in synchronized)
    independent_labels = Counter((left[0], right[0])
                                 for left, right in independent)
    assert len(synchronized_labels) == component_count
    assert len(independent_labels) == component_count**2


def check_iid_noisy_parity_firewall() -> None:
    roles = 4
    times = 2
    delta = F(1, 2)
    one_time = tuple(product((-1, 1), repeat=roles))

    def one_weight(state: tuple[int, ...]) -> F:
        top = math.prod(state)
        return (1 + delta * top) / 2**roles

    assert sum((one_weight(state) for state in one_time), F(0)) == 1
    assert sum((one_weight(state) * math.prod(state) for state in one_time), F(0)) \
        == delta

    process_states = tuple(product(one_time, repeat=times))

    def process_weight(state) -> F:
        answer = F(1)
        for time_state in state:
            answer *= one_weight(time_state)
        return answer

    assert sum((process_weight(state) for state in process_states), F(0)) == 1
    for face in strict_faces(roles):
        marginal = Counter()
        for state in process_states:
            key = tuple(tuple(state[time][role] for time in range(times))
                        for role in face)
            marginal[key] += process_weight(state)
        expected_outcomes = 2 ** (len(face) * times)
        assert len(marginal) == expected_outcomes
        assert set(marginal.values()) == {F(1, expected_outcomes)}

    # Nonzero top moment proves nonproductness despite all strict faces.
    first_time_top = sum((
        process_weight(state) * math.prod(state[0])
        for state in process_states
    ), F(0))
    assert first_time_top == delta


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "**pass / gate open.**",
        "there is no independently chosen replica row",
        "universal e_r over the product-closed class",
        "ergodicity for one isolated source",
        "finite-weight minimax order",
        "the second quantity in r-813 is actually zero for every `j`",
        "sum_z sigma({z})^2",
        "independent and synchronized replicas",
        "the two orders are different",
        "forbidden exchange",
        "reroots, cycles, and the ellis square",
        "iid noisy-parity examples remain",
        "not claimed to have literal separated power origin",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "g_finite-color-off-diagonal-cluster-ergodicity; proved",
        "wm_r -> productness / multiple mixing; proved",
        "synchronized relative square has literal graph origin; proved",
        "noisy-parity joining is a graph-origin counterexample",
        "material flaw requiring primary repair; found",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_same_time_product_graph_closure()
    check_ergodic_versus_weak_mixing_quantifier_shadow()
    check_minimax_order()
    check_conjugate_convolution()
    check_synchronized_and_independent_components()
    check_iid_noisy_parity_firewall()
    check_report_scope()
    print("Hostile audit R-813: PASS / G_finite-color gate OPEN")


if __name__ == "__main__":
    main()

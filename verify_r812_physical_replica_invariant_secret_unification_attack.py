#!/usr/bin/env python3
"""Exact finite checks for R-812.

The checker pins the frozen inputs and verifies the strong-complement
bounded-collision count away from the mandatory common source root, the
Gram identity, the same-index versus crossed-index WOT firewall, the
mixing-parity finite-block laws and current covariance, finite-power residue
arithmetic, and report scope.  It does not prove a same-row replica
spatialization, moving-base transfer, graph-cluster ergodicity, or multiple
mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import cmath
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r812_physical_replica_invariant_secret_unification_attack.md"

PINNED = {
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r808_finite_color_entropy_spraying_attack.md":
        "41552d73f30987f32a685ddabe24e6de6447765e258f2f6332ade6f47a47882b",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "r811_fixed_block_riesz_torsion_dichotomy.md":
        "70ecee5b9f9770802b432e41f1b4839daee155cf58e28cce1cd97e8815b432a4",
    "ergodic_component_origin_r461.md":
        "fdb967cb6b0af94c51ec55a945629f4e19d012ddaaa5f74370d40fbdd26cb5a9",
    "slow_selector_spectrum.md":
        "2319505ec9ac857f1612a50249e0d8bf90c6eeac4046a71c2ecec0ad93e94b5f",
    "singular_secret_decoder.md":
        "41d7843f5ac56cd39d1d1312c8fef34df090229a010a3175ee6ddc4a87a49aa3",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def subset_sums(generators: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(sum(bit * generator
                            for bit, generator in zip(bits, generators))
                        for bits in product((0, 1), repeat=len(generators))))


def remote_collision(x: int, y: int, total: int, radius: int) -> bool:
    times = (x, total - x, y, total - y)
    return any(abs(times[left] - times[right]) <= radius
               for left in range(4) for right in range(left + 1, 4))


def check_bounded_collision_density() -> None:
    for depth in range(1, 10):
        generators = tuple(2 * 9**index for index in range(depth))
        for index, generator in enumerate(generators):
            assert generator > 4 * sum(generators[:index])
        vertices = subset_sums(generators)
        count = len(vertices)
        total = sum(generators)
        assert count == 2**depth

        # No leaf has an internal midpoint collision: newest-digit
        # domination forbids 2x=C.
        assert all(2 * vertex != total for vertex in vertices)

        for radius in (0, 5, 100):
            low_count = sum(generator <= F(4 * radius, 3)
                            for generator in generators)
            if generators[-1] - sum(generators[:-1]) <= radius:
                continue
            bad = sum(remote_collision(x, y, total, radius)
                      for x in vertices for y in vertices)
            # Two cross forms x-y and x+y-C; each has at most
            # N*2^K choices.  The within-row forms are already too large.
            assert bad <= 2 * count * 2**low_count
            assert F(bad, count**2) <= F(2 ** (low_count + 1), count)

    # At radius zero the only remote collisions are x=y and x+y=C.
    generators = tuple(2 * 9**index for index in range(8))
    vertices = subset_sums(generators)
    total = sum(generators)
    exact_bad = [(x, y) for x in vertices for y in vertices
                 if remote_collision(x, y, total, 0)]
    assert len(exact_bad) == 2 * len(vertices)


def vector_inner(left: tuple[F, ...], right: tuple[F, ...]) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def check_gram_average_and_selection() -> None:
    # Every row has a common component plus one private orthogonal entry.
    # This finite model checks the complete Gram identity and that deleting
    # o(N^2) pairs cannot remove a fixed positive average.
    count = 64
    rows = tuple(
        tuple(F(1) if coordinate in (0, index + 1) else F(0)
              for coordinate in range(count + 1))
        for index in range(count)
    )
    barycenter = tuple(sum((row[coordinate] for row in rows), F(0)) / count
                       for coordinate in range(count + 1))
    norm_barycenter = vector_inner(barycenter, barycenter)
    gram_average = sum((vector_inner(left, right)
                        for left in rows for right in rows), F(0)) / count**2
    assert norm_barycenter == gram_average == 1 + F(1, count)

    # Removing at most O(N) pairs changes the normalized sum by O(1/N).
    removed = {(index, index) for index in range(count)}
    good_sum = sum((vector_inner(rows[left], rows[right])
                    for left in range(count) for right in range(count)
                    if (left, right) not in removed), F(0)) / count**2
    assert gram_average - good_sum == F(2, count)
    assert max(vector_inner(rows[left], rows[right])
               for left in range(count) for right in range(count)
               if (left, right) not in removed) >= good_sum


Sparse = dict[int, F]


def shift(vector: Sparse, amount: int) -> Sparse:
    return {index + amount: value for index, value in vector.items()}


def sparse_inner(left: Sparse, right: Sparse) -> F:
    return sum((value * right.get(index, F(0))
                for index, value in left.items()), F(0))


def check_same_index_wot_firewall() -> None:
    left = {-2: F(1), 0: F(-3), 5: F(2)}
    right = {-1: F(4), 3: F(-1), 7: F(5)}
    for amount in (50, 100, 1000):
        assert sparse_inner(shift(left, amount), right) == 0
        assert sparse_inner(shift(left, amount), shift(left, amount)) \
            == sparse_inner(left, left)

    for first, second in ((20, 80), (100, 250), (500, 900)):
        assert sparse_inner(shift(left, first), shift(right, second)) == 0
    # Same-index products retain the identity even though every fixed
    # matrix coefficient of the shifted vector eventually vanishes.
    assert sparse_inner(left, left) > 0


def all_sign_sequences(length: int):
    return tuple(product((-1, 1), repeat=length))


def check_mixing_parity_firewall() -> None:
    time_count = 3
    sequences = all_sign_sequences(time_count)
    states = []
    for source in sequences:
        for remote_a in sequences:
            remote_b = tuple(source[time] * remote_a[time]
                             for time in range(time_count))
            coordinates = (source, remote_a, remote_b)
            assert tuple(math.prod(coordinate[time]
                                   for coordinate in coordinates)
                         for time in range(time_count)) == (1,) * time_count
            states.append(coordinates)

    total = len(states)
    # Every strict process marginal is uniform over the whole time block.
    for subset_size in (1, 2):
        for subset in combinations(range(3), subset_size):
            counts = {}
            for coordinates in states:
                key = tuple(coordinates[index] for index in subset)
                counts[key] = counts.get(key, 0) + 1
            outcomes = 2 ** (subset_size * time_count)
            assert len(counts) == outcomes
            assert set(counts.values()) == {total // outcomes}

    # Conditional on the full source block, JA=JB=0 and J(AB)=source.
    for source in sequences:
        fiber = [coordinates for coordinates in states
                 if coordinates[0] == source]
        for time in range(time_count):
            ja = sum(coordinates[1][time] for coordinates in fiber)
            jb = sum(coordinates[2][time] for coordinates in fiber)
            jab = sum(coordinates[1][time] * coordinates[2][time]
                      for coordinates in fiber)
            assert ja == jb == 0
            assert jab == len(fiber) * source[time]


def check_torsion_power_and_residues() -> None:
    order = 6
    zeta = cmath.exp(2j * math.pi / order)
    assert abs(zeta**order - 1) < 1e-12
    assert abs(zeta - 1) > 0.5

    residues = (0, 2, 5, 1)
    for stage in range(1, 20):
        times = tuple(order * (stage**2 + (index + 1) * stage) + residue
                      for index, residue in enumerate(residues))
        for time, residue in zip(times, residues):
            quotient, actual_residue = divmod(time, order)
            assert actual_residue == residue
            assert time == order * quotient + residue

    # A zeta eigenvector becomes invariant under the order-th power.
    for exponent in range(1, 10):
        assert abs(zeta ** (order * exponent) - 1) < 1e-10


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "**partial positive / open; the two gates do not yet unify.**",
        "common-root collision has full weight",
        "not an all-separated one",
        "lemma 1.1 (bounded-collision pairs have zero density)",
        "the common source root is excluded",
        "j_j^*p_0j_j -> j^*p_0j",
        "same-index replica retains the identity collision",
        "proposition 3.1 (torsion-to-invariant power bridge)",
        "residues `s_ell` are absorbed into the fixed colors",
        "exact ergodic firewall",
        "resulting three-process joining is iid in time",
        "invariant projection of every centered fixed tensor is zero",
        "not a graph counterexample",
        "common-root paired complete-row witness",
        "moving-base r-124 barrier",
        "g_same-row-physical-replica-spatialization",
        "remain distinct live gates",
        "no universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "current physical norm nonvanishing -> ordinary all-separated paired complete-row witness; proved",
        "g_same-row-physical-replica-spatialization; proved",
        "g_current-diagonal-covariance-release; proved",
        "g_finite-color-off-diagonal-cluster-ergodicity; proved",
        "mixing parity firewall is a literal graph counterexample",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_bounded_collision_density()
    check_gram_average_and_selection()
    check_same_index_wot_firewall()
    check_mixing_parity_firewall()
    check_torsion_power_and_residues()
    check_report_scope()
    print("R812 physical-replica/invariant-secret checks: PARTIAL POSITIVE / OPEN")
    print("Certified: rooted lift, collision count, WOT firewall, torsion-power bridge")
    print("Remaining: same-row physical spatialization or direct current release")


if __name__ == "__main__":
    main()

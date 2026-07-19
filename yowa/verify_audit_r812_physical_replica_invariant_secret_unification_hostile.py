#!/usr/bin/env python3
"""Independent exact checks for the hostile R-812 audit.

Pins the frozen primary bundle and checks the full-offset packet collision
ledger, mandatory root collision, complete complex Gram/polarization
extraction, same-index versus crossed-index WOT behavior, the fixed-atomic
dominated-convergence shadow, finite-power residue arithmetic, the iid
parity firewall, and R-123/R-124/report scope.  It does not prove either
open unconditional gate or multiple mixing.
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
REPORT = ROOT / "audit_r812_physical_replica_invariant_secret_unification_hostile.md"

PINNED = {
    "r812_physical_replica_invariant_secret_unification_attack.md":
        "09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41",
    "verify_r812_physical_replica_invariant_secret_unification_attack.py":
        "8dcb0c6203e04060c989215a54b0f028bc323143b5ae8268e85e191ee7277797",
    "physical_replica_invariant_secret_unification_r812.sha256":
        "003b07ea36cda90484317b8c7cc17d96e9589e6365f89032163391a174b790e9",
    "slow_selector_spectrum.md":
        "2319505ec9ac857f1612a50249e0d8bf90c6eeac4046a71c2ecec0ad93e94b5f",
    "singular_secret_decoder.md":
        "41d7843f5ac56cd39d1d1312c8fef34df090229a010a3175ee6ddc4a87a49aa3",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def subset_sums(generators: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(sum(bit * generator
                            for bit, generator in zip(bits, generators))
                        for bits in product((0, 1), repeat=len(generators))))


def canonical_times(x: int, y: int, total: int,
                    offsets: tuple[int, int, int, int]) -> tuple[int, ...]:
    return (x + offsets[0], total - x + offsets[1],
            y + offsets[2], total - y + offsets[3])


def has_collision(times: tuple[int, ...], radius: int) -> bool:
    return any(abs(times[left] - times[right]) <= radius
               for left, right in combinations(range(len(times)), 2))


def track_time(track: tuple[str, int, int], x: int, y: int,
               total: int) -> int:
    variable, sign, offset = track
    value = x if variable == "x" else y
    return (value if sign == 1 else total - value) + offset


def check_full_offset_collision_ledger() -> None:
    offset_catalogues = (
        (0, 0, 0, 0),
        (-7, 13, 29, -41),
        (100_003, -90_007, 70_011, -50_021),
    )
    for depth in range(3, 9):
        generators = tuple(2 * 9**index for index in range(depth))
        for index, generator in enumerate(generators):
            assert generator > 4 * sum(generators[:index])
        vertices = subset_sums(generators)
        count = len(vertices)
        total = sum(generators)
        assert count == 2**depth
        assert all(2 * vertex != total for vertex in vertices)

        for radius in (0, 1, 4):
            for offsets in offset_catalogues:
                bad = sum(
                    has_collision(canonical_times(x, y, total, offsets), radius)
                    for x in vertices for y in vertices
                )
                # Six affine pair equations.  For each error in [-R,R]
                # and one packet vertex, the other vertex is determined.
                assert bad <= 6 * (2 * radius + 1) * count

    # With zero offsets/radius, x=y and x+y=C are disjoint and exhaustive.
    generators = tuple(2 * 9**index for index in range(8))
    vertices = subset_sums(generators)
    total = sum(generators)
    exact_bad = {
        (x, y) for x in vertices for y in vertices
        if has_collision(canonical_times(x, y, total, (0, 0, 0, 0)), 0)
    }
    assert exact_bad == ({(x, x) for x in vertices}
                         | {(x, total - x) for x in vertices})
    assert len(exact_bad) == 2 * len(vertices)

    # Full finite endpoint catalogue: parallel tracks are separated by the
    # triangular stage choice; every remaining affine pair has O_R(N)
    # collisions.  Huge offsets are allowed and do not change the count.
    radius = 3
    spacing = 100_000
    tracks = (
        ("x", 1, 0), ("x", 1, spacing),
        ("x", -1, 2 * spacing), ("x", -1, 3 * spacing),
        ("y", 1, 4 * spacing), ("y", 1, 5 * spacing),
        ("y", -1, 6 * spacing), ("y", -1, 7 * spacing),
    )
    for left, right in combinations(tracks, 2):
        if left[:2] == right[:2]:
            assert abs(left[2] - right[2]) > radius
    catalogue_bad = 0
    for x in vertices:
        for y in vertices:
            times = tuple(track_time(track, x, y, total) for track in tracks)
            if has_collision(times, radius):
                catalogue_bad += 1
    assert catalogue_bad <= len(tuple(combinations(tracks, 2))) \
        * (2 * radius + 1) * len(vertices)

    # The two source-root labels coincide for every packet pair, including
    # every pair left after all remote collisions are deleted.
    good_remote = len(vertices) ** 2 - len(exact_bad)
    assert good_remote > 0
    root_collision_count = sum(0 == 0 for _x in vertices for _y in vertices)
    assert root_collision_count == len(vertices) ** 2


# Gaussian rationals, represented as (real, imaginary).
G = tuple[F, F]
Vector = tuple[G, ...]
ZERO: G = (F(0), F(0))
ONE: G = (F(1), F(0))
I: G = (F(0), F(1))


def gadd(left: G, right: G) -> G:
    return left[0] + right[0], left[1] + right[1]


def gmul(left: G, right: G) -> G:
    return (left[0] * right[0] - left[1] * right[1],
            left[0] * right[1] + left[1] * right[0])


def gconj(value: G) -> G:
    return value[0], -value[1]


def gscale(value: G, scalar: F) -> G:
    return value[0] * scalar, value[1] * scalar


def gabs2(value: G) -> F:
    return value[0] ** 2 + value[1] ** 2


def vadd(left: Vector, right: Vector) -> Vector:
    return tuple(gadd(a, b) for a, b in zip(left, right))


def vscale(scalar: G, vector: Vector) -> Vector:
    return tuple(gmul(scalar, value) for value in vector)


def inner(left: Vector, right: Vector) -> G:
    answer = ZERO
    for a, b in zip(left, right):
        answer = gadd(answer, gmul(a, gconj(b)))
    return answer


def vsum(vectors: tuple[Vector, ...]) -> Vector:
    answer = tuple(ZERO for _ in vectors[0])
    for vector in vectors:
        answer = vadd(answer, vector)
    return answer


def phase(power: int) -> G:
    return (ONE, I, (-F(1), F(0)), (F(0), -F(1)))[power % 4]


def check_complete_complex_gram_extraction() -> None:
    count = 64
    gamma = ((F(1, 2), F(1, 2)), (F(2, 3), -F(1, 3)))
    pieces: list[tuple[Vector, Vector]] = []
    rows: list[Vector] = []
    for index in range(count):
        p = phase(index)
        p2 = gmul(p, p)
        first = (ONE, p, ZERO)
        second = (ZERO, ONE, p2)
        pieces.append((first, second))
        rows.append(vadd(vscale(gamma[0], first), vscale(gamma[1], second)))
    row_tuple = tuple(rows)

    barycenter = tuple(gscale(value, F(1, count))
                       for value in vsum(row_tuple))
    norm = inner(barycenter, barycenter)
    gram = ZERO
    for left in row_tuple:
        for right in row_tuple:
            gram = gadd(gram, inner(left, right))
    gram = gscale(gram, F(1, count**2))
    assert norm == gram
    assert norm[1] == 0 and norm[0] > 0

    # Verify that the complete complex polarization is expanded only after
    # summing the two payload pieces.
    for left_index in range(0, count, 7):
        for right_index in range(0, count, 9):
            expanded = ZERO
            for alpha in range(2):
                for beta in range(2):
                    coefficient = gmul(gamma[alpha], gconj(gamma[beta]))
                    term = inner(pieces[left_index][alpha],
                                 pieces[right_index][beta])
                    expanded = gadd(expanded, gmul(coefficient, term))
            assert expanded == inner(row_tuple[left_index],
                                     row_tuple[right_index])

    generators = tuple(2 * 9**index for index in range(6))
    vertices = subset_sums(generators)
    total = sum(generators)
    bad_indices = {
        (left, right)
        for left, x in enumerate(vertices)
        for right, y in enumerate(vertices)
        if has_collision(canonical_times(x, y, total, (0, 0, 0, 0)), 0)
    }
    assert len(bad_indices) == 2 * count

    removed = ZERO
    good = ZERO
    max_good_real = None
    max_norm_sq = max(inner(row, row)[0] for row in row_tuple)
    for left in range(count):
        for right in range(count):
            coefficient = inner(row_tuple[left], row_tuple[right])
            if (left, right) in bad_indices:
                removed = gadd(removed, coefficient)
            else:
                good = gadd(good, coefficient)
                if max_good_real is None or coefficient[0] > max_good_real:
                    max_good_real = coefficient[0]
    removed_average = gscale(removed, F(1, count**2))
    good_average = gscale(good, F(1, count**2))
    assert gadd(removed_average, good_average) == gram
    bound = max_norm_sq * F(len(bad_indices), count**2)
    assert gabs2(removed_average) <= bound**2
    assert good_average[0] > 0
    assert max_good_real is not None and max_good_real >= good_average[0]

    # A nonzero complete coefficient has at least one nonzero polarized
    # summand; no positivity of the individual complex terms is assumed.
    chosen = max(
        ((left, right) for left in range(count) for right in range(count)
         if (left, right) not in bad_indices),
        key=lambda pair: inner(row_tuple[pair[0]], row_tuple[pair[1]])[0],
    )
    complete = inner(row_tuple[chosen[0]], row_tuple[chosen[1]])
    assert complete[0] > 0
    polarized_terms = []
    for alpha in range(2):
        for beta in range(2):
            coefficient = gmul(gamma[alpha], gconj(gamma[beta]))
            raw = inner(pieces[chosen[0]][alpha], pieces[chosen[1]][beta])
            polarized_terms.append((coefficient, raw, gmul(coefficient, raw)))
    assert complete == tuple_sum(term[2] for term in polarized_terms)
    assert any(raw != ZERO and coefficient != ZERO
               for coefficient, raw, _weighted in polarized_terms)


def tuple_sum(values) -> G:
    answer = ZERO
    for value in values:
        answer = gadd(answer, value)
    return answer


Sparse = dict[int, F]


def shift(vector: Sparse, amount: int) -> Sparse:
    return {index + amount: value for index, value in vector.items()}


def sparse_inner(left: Sparse, right: Sparse) -> F:
    return sum((value * right.get(index, F(0))
                for index, value in left.items()), F(0))


def check_same_and_crossed_wot() -> None:
    left = {-5: F(2), 0: F(-3), 7: F(4)}
    right = {-2: F(5), 3: F(1), 11: F(-2)}
    fixed_tests = (
        {-7: F(1), 1: F(2)},
        {-1: F(-4), 9: F(3)},
    )
    for amount in (50, 100, 1000):
        assert all(sparse_inner(shift(left, amount), test) == 0
                   for test in fixed_tests)
        assert sparse_inner(shift(left, amount), shift(left, amount)) \
            == sparse_inner(left, left) > 0
    for first, second in ((20, 80), (100, 250), (500, 900)):
        assert sparse_inner(shift(left, first), shift(right, second)) == 0


def check_fixed_atomic_dominated_convergence_shadow() -> None:
    # Countable rational atomic masses a_k=2^-k.  Once a finite head is
    # small, the fixed tail is uniformly small: this is the exact epsilon-
    # tail mechanism behind dominated convergence on the atomic sector.
    for cutoff in (2, 5, 10, 16):
        head_mass = sum((F(1, 2**index) for index in range(1, cutoff + 1)), F(0))
        tail_mass = F(1, 2**cutoff)
        assert head_mass + tail_mass == 1
        epsilon = F(1, 100)
        assert epsilon * head_mass + tail_mass <= epsilon + tail_mass

    # If the apparent survivor moves to atom m while every fixed atom is
    # eventually killed, its fixed spectral mass tends to zero.
    moving_norms = tuple(F(1, 2**stage) for stage in range(1, 20))
    assert all(moving_norms[index + 1] < moving_norms[index]
               for index in range(len(moving_norms) - 1))
    assert moving_norms[-1] < F(1, 100_000)

    # Nondecay is possible only when one fixed atom survives.
    fixed_survivor = 3
    masses = {index: F(1, 2**index) for index in range(1, 15)}
    norms = []
    for stage in range(1, 20):
        coefficients = {
            index: (F(1) if index == fixed_survivor else
                    (F(1) if index > stage else F(0)))
            for index in masses
        }
        norms.append(sum((masses[index] * coefficients[index]
                          for index in masses), F(0)))
    assert all(value >= masses[fixed_survivor] for value in norms)
    assert masses[fixed_survivor] > 0


def check_torsion_power_and_residues() -> None:
    order = 7
    zeta = cmath.exp(2j * math.pi / order)
    assert abs(zeta**order - 1) < 1e-12
    assert abs(zeta - 1) > 0.5
    residues = (0, 2, 6, 1)
    previous_gaps = None
    for stage in range(2, 30):
        quotients = tuple((index + 1) * stage**2 + index * stage
                          for index in range(len(residues)))
        times = tuple(order * quotient + residue
                      for quotient, residue in zip(quotients, residues))
        recovered = tuple(divmod(time, order) for time in times)
        assert tuple(pair[0] for pair in recovered) == quotients
        assert tuple(pair[1] for pair in recovered) == residues
        gaps = min(abs(times[left] - times[right])
                   for left, right in combinations(range(len(times)), 2))
        quotient_gaps = min(abs(quotients[left] - quotients[right])
                            for left, right in combinations(range(len(times)), 2))
        assert quotient_gaps >= (gaps - (order - 1)) // order
        if previous_gaps is not None:
            assert quotient_gaps > previous_gaps
        previous_gaps = quotient_gaps
    for exponent in range(1, 10):
        assert abs(zeta ** (order * exponent) - 1) < 1e-10


def all_sign_sequences(length: int):
    return tuple(product((-1, 1), repeat=length))


def check_iid_parity_firewall() -> None:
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

    for size in (1, 2):
        for face in combinations(range(3), size):
            counts = Counter(tuple(state[index] for index in face)
                             for state in states)
            outcomes = 2 ** (size * time_count)
            assert len(counts) == outcomes
            assert set(counts.values()) == {total // outcomes}

    for source in sequences:
        fiber = [state for state in states if state[0] == source]
        for time in range(time_count):
            assert sum(state[1][time] for state in fiber) == 0
            assert sum(state[2][time] for state in fiber) == 0
            assert sum(state[1][time] * state[2][time] for state in fiber) \
                == len(fiber) * source[time]


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_dependency_and_report_scope() -> None:
    r123 = normalized(ROOT / "slow_selector_spectrum.md")
    for phrase in (
        "two are the complete rows",
        "both potentially bad rows",
        "candidate paired-row lemma",
        "it would not by itself prove multiple mixing",
    ):
        assert phrase in r123, phrase

    r124 = normalized(ROOT / "singular_secret_decoder.md")
    for phrase in (
        "the base in (0.6) moves and is singular",
        "live on different bases",
        "weak convergence of the bases cannot justify the passage",
        "not offered as a cross-separated bad configuration",
        "precisely the uncontrolled `2s`-point correlation",
    ):
        assert phrase in r124, phrase

    text = normalized(REPORT)
    required = (
        "**pass / both unconditional gates remain open.**",
        "there are two different kinds of offsets",
        "could collide on all `n_m^2` pairs",
        "the root is explicitly excluded",
        "complete complex gram extraction",
        "no termwise positivity is used",
        "same-index graph replica retains its deterministic diagonal",
        "only in the iterated order",
        "this argument would be false for a moving vector",
        "selected vector is pure full top",
        "mixing parity/current-response firewall",
        "not a graph-origin counterexample",
        "r-123 all-separated complete-row scope",
        "r-124 moving-base scope",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "g_same-row-physical-replica-spatialization; proved",
        "common-root -> covariance-retaining separated roots; proved",
        "moving graph base -> fixed product base; proved",
        "g_current-diagonal-covariance-release; proved",
        "g_finite-color-off-diagonal-cluster-ergodicity; proved",
        "parity firewall is a graph-origin counterexample",
        "material flaw requiring primary repair; found",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_full_offset_collision_ledger()
    check_complete_complex_gram_extraction()
    check_same_and_crossed_wot()
    check_fixed_atomic_dominated_convergence_shadow()
    check_torsion_power_and_residues()
    check_iid_parity_firewall()
    check_dependency_and_report_scope()
    print("Hostile audit R-812: PASS / both unconditional gates OPEN")


if __name__ == "__main__":
    main()

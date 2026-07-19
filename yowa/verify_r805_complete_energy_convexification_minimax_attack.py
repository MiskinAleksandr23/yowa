#!/usr/bin/env python3
"""Exact finite checks for R-805.

The checker verifies the affine nonnegative selection lemma, the Hilbert
variance identity and its inequality direction, an exact rank-one
positive-definite interval-energy firewall, cofinal graph-accuracy bounds,
noncancelling Banach--Saks dilution, finite minimax shadows, and bounded
majority-window stresses.

It does not prove a literal four-row graph-origin realization, the centered
cofinal fusion gate, marked-packet persistence, multiple mixing, or a
dynamical counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r805_complete_energy_convexification_minimax_attack.md"

PINNED = {
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "verify_r794_direct_adaptive_physical_diagonal_attack.py":
        "2b5629bade8d21a1acaa1de2081a134aad3549637ffa06967d2a1c900701ba56",
    "direct_adaptive_physical_diagonal_attack_r794.sha256":
        "fa9b7478c9854eb3c1fa8a1ca9a8712e619cea8c829b79aef79334a0c49db999",
    "r797_metastable_double_cesaro_fusion_attack.md":
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
    "verify_r797_metastable_double_cesaro_fusion_attack.py":
        "5bff521e1cefe71e17e3b0612064fc9df2bc98198f6d6340a2b681f41d1a4463",
    "metastable_double_cesaro_fusion_attack_r797.sha256":
        "ef661f1a875d4625c52dcfeb0a41e669be517e89c6f4c03df3d3c85a29d77774",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "verify_r799_crossed_partition_gram_variance_attack.py":
        "3c2c1e648a8f56a8ba18cbe5c3b8ec12f6c97076bf67fef247b7dedad6cc67c2",
    "crossed_partition_gram_variance_attack_r799.sha256":
        "7f450c23a95a51938c94c350110341bb70e8dcba2645e0a0eef90246e2c73e23",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "verify_r803_centered_four_row_cesaro_interchange_attack.py":
        "4d3601e7eedb48f50f097ed1b0a05594f6a75dd86791dc83808f8e3117afd837",
    "centered_four_row_cesaro_interchange_attack_r803.sha256":
        "0749513d9f23d51606950222b9ea163c0006993795fbcac483c2c06c94dea361",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vector = tuple[Fraction, ...]


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(x + y for x, y in zip(left, right))


def sub(left: Vector, right: Vector) -> Vector:
    return tuple(x - y for x, y in zip(left, right))


def scale(c: Fraction, vector: Vector) -> Vector:
    return tuple(c * x for x in vector)


def norm_sq(vector: Vector) -> Fraction:
    return inner(vector, vector)


def check_affine_complete_energy_selection() -> None:
    # Each row contains one complete nonnegative four-translation ledger.
    rows = (
        (Fraction(4), Fraction(1), Fraction(3), Fraction(2)),
        (Fraction(1, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5)),
        (Fraction(3), Fraction(2), Fraction(5), Fraction(1)),
    )
    weights = (Fraction(1, 10), Fraction(4, 5), Fraction(1, 10))
    row_means = tuple(sum(row, Fraction(0)) / len(row) for row in rows)
    affine_mean = sum((weight * mean for weight, mean in zip(weights, row_means)), Fraction(0))
    assert affine_mean == Fraction(37, 40)
    assert min(row_means) == Fraction(1, 2) <= affine_mean
    chosen = row_means.index(min(row_means))
    assert min(rows[chosen]) <= row_means[chosen]

    # Markov selection: mass above threshold is bounded by mean/threshold.
    threshold = Fraction(2)
    bad_mass = sum((w for w, mean in zip(weights, row_means) if mean > threshold), Fraction(0))
    assert bad_mass == Fraction(1, 5)
    assert bad_mass <= affine_mean / threshold


def check_hilbert_variance_identity_and_direction() -> None:
    vectors: tuple[Vector, ...] = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(2), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(3)),
    )
    weights = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    mean = tuple(
        sum((weight * vector[k] for weight, vector in zip(weights, vectors)), Fraction(0))
        for k in range(3)
    )
    affine_energy = sum((weight * norm_sq(vector) for weight, vector in zip(weights, vectors)), Fraction(0))
    dispersion = sum(
        (weight * norm_sq(sub(vector, mean)) for weight, vector in zip(weights, vectors)),
        Fraction(0),
    )
    assert affine_energy == norm_sq(mean) + dispersion
    assert norm_sq(mean) < affine_energy

    # Orthonormal arithmetic blocks converge strongly to zero while every
    # constituent energy stays one and dispersion tends to one.
    for q in (2, 5, 20, 100):
        convexified_energy = Fraction(1, q)
        constituent_average = Fraction(1)
        convex_variance = constituent_average - convexified_energy
        assert convexified_energy < constituent_average
        assert convexified_energy + convex_variance == constituent_average


def interval_correlation(length: int, lag: int) -> Fraction:
    assert length >= 1
    return Fraction(max(length - abs(lag), 0), length)


def interval_energy(length: int, lag: int) -> Fraction:
    value = interval_correlation(length, lag)
    return value * value


def ceil_fraction(value: Fraction) -> int:
    return (value.numerator + value.denominator - 1) // value.denominator


def tensor_interval_vector(length: int, shift: int) -> dict[tuple[int, int], Fraction]:
    # u tensor u has coefficient 1/n on every ordered pair in the interval.
    return {
        (i + shift, j + shift): Fraction(1, length)
        for i in range(1, length + 1)
        for j in range(1, length + 1)
    }


def sparse_inner(
    left: dict[tuple[int, int], Fraction],
    right: dict[tuple[int, int], Fraction],
) -> Fraction:
    if len(left) > len(right):
        left, right = right, left
    return sum((value * right.get(key, Fraction(0)) for key, value in left.items()), Fraction(0))


def check_complete_rank_one_positive_definite_energy() -> None:
    for length in (1, 2, 5, 11):
        base = tensor_interval_vector(length, 0)
        assert sparse_inner(base, base) == 1
        for lag in range(-length - 2, length + 3):
            shifted = tensor_interval_vector(length, lag)
            # Tensor-square coefficient equals the complete rank-one energy.
            assert sparse_inner(shifted, base) == interval_energy(length, lag)

    # Exact Gram realization proves the sampled Toeplitz matrices PSD.
    length = 7
    shifts = (-4, -1, 0, 2, 6)
    gram = tuple(
        tuple(interval_energy(length, a - b) for b in shifts)
        for a in shifts
    )
    tensors = tuple(tensor_interval_vector(length, shift) for shift in shifts)
    for i in range(len(shifts)):
        for j in range(len(shifts)):
            assert gram[i][j] == sparse_inner(tensors[i], tensors[j])
    for coefficients in product((-2, -1, 0, 1, 2), repeat=len(shifts)):
        quadratic = sum(
            (
                Fraction(coefficients[i] * coefficients[j]) * gram[i][j]
                for i in range(len(shifts))
                for j in range(len(shifts))
            ),
            Fraction(0),
        )
        assert quadratic >= 0


def check_fixed_row_decay_and_cofinal_accuracy() -> None:
    # Every fixed row has finite displacement support and hence Cesaro zero.
    for length in (1, 3, 10, 50):
        average_length = 10_000 * length
        mean = sum((interval_energy(length, a) for a in range(1, average_length + 1)), Fraction(0)) / average_length
        assert mean <= Fraction(length, average_length) == Fraction(1, 10_000)

    # Every fixed displacement converges to the invariant coefficient one.
    for lag in (1, 2, 10, 100):
        assert interval_energy(1_000_000 * lag, lag) > Fraction(999_997, 1_000_000)

    # Exact graph-accuracy threshold N_eta(M)=ceil(2M/eta).
    for average_length in (1, 3, 10, 50):
        for eta in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 100)):
            threshold = ceil_fraction(Fraction(2 * average_length, 1) / eta)
            for length in (threshold, threshold + 1, 10 * threshold):
                values = tuple(interval_energy(length, a) for a in range(1, average_length + 1))
                assert max((1 - value for value in values)) <= eta
                assert sum(values, Fraction(0)) / average_length >= 1 - eta

                # Any affine mixture of accurate complete energies obeys
                # the same lower bound, independently of signs or phases.
                weights = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
                lengths = (length, length + threshold, length + 2 * threshold)
                mixture_mean = sum(
                    (
                        weight
                        * sum((interval_energy(n, a) for a in range(1, average_length + 1)), Fraction(0))
                        / average_length
                        for weight, n in zip(weights, lengths)
                    ),
                    Fraction(0),
                )
                assert mixture_mean >= 1 - eta


def check_nonnegative_banach_saks_dilution() -> None:
    for q in (2, 5, 20, 100):
        average_length = 17
        eta = Fraction(1, 100)
        threshold = ceil_fraction(Fraction(2 * average_length, 1) / eta)
        lengths = tuple(threshold + 10 * s for s in range(q))

        # Distinct colors make the u_s orthonormal.  Equal convex weights
        # give norm squared 1/q and only quadratic diagonal weights in the
        # correlation of the averaged row.
        convex_vector_norm_sq = Fraction(1, q)
        assert convex_vector_norm_sq == sum((Fraction(1, q) ** 2 for _ in lengths), Fraction(0))

        for lag in range(1, average_length + 1):
            literal_affine_energy = sum(
                (Fraction(1, q) * interval_energy(length, lag) for length in lengths),
                Fraction(0),
            )
            convexified_correlation = sum(
                (Fraction(1, q * q) * interval_correlation(length, lag) for length in lengths),
                Fraction(0),
            )
            convexified_energy = convexified_correlation * convexified_correlation
            assert literal_affine_energy >= 1 - eta
            assert 0 <= convexified_correlation <= Fraction(1, q)
            assert convexified_energy <= Fraction(1, q * q)


def check_finite_minimax_shadows() -> None:
    # Any finitely supported row mixture can be killed by a displacement
    # beyond all its interval lengths.
    row_lengths = (3, 10, 50, 100)
    row_weights = (Fraction(1, 10), Fraction(1, 5), Fraction(3, 10), Fraction(2, 5))
    late_lag = max(row_lengths)
    payoff = sum(
        (weight * interval_energy(length, late_lag) for weight, length in zip(row_weights, row_lengths)),
        Fraction(0),
    )
    assert payoff == 0

    # Any finitely supported translation mixture is nearly maximized by one
    # sufficiently long row.
    lags = (1, 2, 7, 30)
    lag_weights = (Fraction(1, 7), Fraction(2, 7), Fraction(1, 7), Fraction(3, 7))
    eta = Fraction(1, 1000)
    length = ceil_fraction(Fraction(2 * max(lags), 1) / eta)
    payoff = sum(
        (weight * interval_energy(length, lag) for weight, lag in zip(lag_weights, lags)),
        Fraction(0),
    )
    assert payoff >= 1 - eta


def sign(value: int) -> int:
    assert value != 0
    return 1 if value > 0 else -1


def sign_sum_distribution(count: int) -> dict[int, int]:
    return {count - 2 * negatives: comb(count, negatives) for negatives in range(count + 1)}


def majority_correlation(window: int, lag: int) -> Fraction:
    assert window % 2 == 1 and window >= 1 and lag >= 0
    if lag >= window:
        return Fraction(0)
    shared = sign_sum_distribution(window - lag)
    unique = sign_sum_distribution(lag)
    numerator = 0
    for common, common_count in shared.items():
        for left, left_count in unique.items():
            for right, right_count in unique.items():
                numerator += (
                    common_count
                    * left_count
                    * right_count
                    * sign(common + left)
                    * sign(common + right)
                )
    return Fraction(numerator, 2 ** (window + lag))


def check_bounded_majority_firewall() -> None:
    for window in (1, 3, 5, 7, 9, 11):
        assert majority_correlation(window, 0) == 1
        assert majority_correlation(window, window) == 0
        for lag in range(1, window):
            correlation = majority_correlation(window, lag)
            assert 0 <= correlation <= 1

            # Exact atom-count version of the elementary overlap bound.
            shared_count = window - lag
            shared = sign_sum_distribution(shared_count)
            central_atom = Fraction(max(shared.values()), 2 ** shared_count)
            assert central_atom * central_atom <= Fraction(1, shared_count)
            probability_bound = min(Fraction(1), Fraction(2 * lag + 1) * central_atom)
            assert correlation >= 1 - 2 * probability_bound

    # Algebraic large-window threshold in (6.5), avoiding floating point.
    for average_length in (1, 3, 10, 50):
        for eta in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 100)):
            required_gap = ceil_fraction((Fraction(2 * (2 * average_length + 1), 1) / eta) ** 2)
            window = average_length + required_gap
            if window % 2 == 0:
                window += 1
            for lag in range(1, average_length + 1):
                # 2(2a+1)/sqrt(n-a)<=eta, checked after squaring.
                assert Fraction(4 * (2 * lag + 1) ** 2, window - lag) <= eta * eta


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "complete physical energy",
        "lemma 1.1 (affine complete-energy selection)",
        "the exact complete-energy selection lemma",
        "the hilbert variance identity",
        "exact positive-definite mixing firewall",
        "e_n(a)=||b_(n,c)(a)||^2",
        "there is no `36-16=20` crossed residue to blame",
        "exact banach--saks/mazur dilution without signs",
        "there is no phase cancellation",
        "minimax gap",
        "a uniformly bounded koopman version",
        "g_complete-energy-affine-cofinal-smallness",
        "g_centered-four-row-cofinal-fejer-fusion; open",
        "adaptive selected spacer -> inherited marked scalar persists; open separate",
        "not obtained",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "g_complete-energy-affine-cofinal-smallness; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "adaptive selected spacer -> inherited marked scalar persists; proved",
        "universal multiple mixing theorem; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_affine_complete_energy_selection()
    check_hilbert_variance_identity_and_direction()
    check_complete_rank_one_positive_definite_energy()
    check_fixed_row_decay_and_cofinal_accuracy()
    check_nonnegative_banach_saks_dilution()
    check_finite_minimax_shadows()
    check_bounded_majority_firewall()
    check_report_scope()
    print("R805 complete-energy convexification/minimax checks: FIREWALL PASS")
    print("Certified: nonnegative affine selection is valid, but its smallness premise is OPEN")
    print("Remaining: graph-specific cofinal fusion and marked-packet persistence")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile checks for frozen R-805.

This checker verifies whole-energy affine selection, the variance inequality
direction, tensor-square positive definiteness, cofinal block thresholds,
Banach--Saks scaling, finite shadows of the exact 0/1 minimax order, and the
literal-graph scope firewall.  It does not prove either open cofinal gate,
packet persistence, multiple mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r805_complete_energy_convexification_minimax_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r805_complete_energy_convexification_minimax_attack.py"
PRIMARY_MANIFEST = ROOT / "complete_energy_convexification_minimax_attack_r805.sha256"
AUDIT = ROOT / "audit_r805_complete_energy_convexification_minimax_hostile.md"

PINNED = {
    PRIMARY.name:
        "57d41a0fc859474c33333d1c4859f856d43db88ba339d677ddcd0cff622bedeb",
    PRIMARY_CHECKER.name:
        "81831e7919bfa5a93b30acfc7744dd8504778cba3dc2c34f0b261e8156ece3d4",
    PRIMARY_MANIFEST.name:
        "fe82d8c5ac9a3d3cfe716996ca4f6e4665e0eaec42b61adff4cbab9808eab18b",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r797_metastable_double_cesaro_fusion_attack.md":
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha(ROOT / name) == expected, name


def check_whole_energy_affine_selection() -> None:
    # Entries are complete nonnegative translation energies for each row.
    rows = (
        (F(9, 10), F(7, 10), F(8, 10), F(1)),
        (F(1, 20), F(1, 10), F(3, 20), F(1, 5)),
        (F(3, 2), F(2), F(5, 2), F(1)),
    )
    weights = (F(1, 10), F(4, 5), F(1, 10))
    row_energies = tuple(sum(row, F(0)) / len(row) for row in rows)
    affine = sum((weight * energy for weight, energy in zip(weights, row_energies)), F(0))
    assert min(row_energies) <= affine
    chosen = min(range(len(rows)), key=row_energies.__getitem__)
    assert min(rows[chosen]) <= row_energies[chosen]

    # The implication would be false for signed summands; this stress makes
    # nonnegativity visibly essential without changing the primary proof.
    signed = (F(-100), F(101))
    assert sum(signed, F(0)) / 2 <= 1
    assert max(signed) > 1


Vector = tuple[F, ...]


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def check_variance_direction() -> None:
    vectors = (
        (F(1), F(0), F(0), F(0)),
        (F(0), F(1), F(0), F(0)),
        (F(0), F(0), F(1), F(0)),
        (F(0), F(0), F(0), F(1)),
    )
    weights = (F(1, 4),) * 4
    mean = tuple(sum((w * v[k] for w, v in zip(weights, vectors)), F(0)) for k in range(4))
    affine = sum((w * dot(v, v) for w, v in zip(weights, vectors)), F(0))
    dispersion = sum(
        (w * dot(tuple(v[k] - mean[k] for k in range(4)),
                 tuple(v[k] - mean[k] for k in range(4)))
         for w, v in zip(weights, vectors)),
        F(0),
    )
    assert affine == 1
    assert dot(mean, mean) == F(1, 4)
    assert dispersion == F(3, 4)
    assert affine == dot(mean, mean) + dispersion


def interval_correlation(length: int, lag: int) -> F:
    return F(max(length - abs(lag), 0), length)


def interval_energy(length: int, lag: int) -> F:
    value = interval_correlation(length, lag)
    return value * value


def tensor_vector(length: int, shift: int) -> dict[tuple[int, int], F]:
    return {
        (left + shift, right + shift): F(1, length)
        for left in range(length) for right in range(length)
    }


def sparse_inner(left: dict[tuple[int, int], F], right: dict[tuple[int, int], F]) -> F:
    return sum((value * right.get(key, F(0)) for key, value in left.items()), F(0))


def check_tensor_square_positive_definiteness() -> None:
    length = 9
    shifts = (-8, -3, 0, 4, 11)
    tensors = tuple(tensor_vector(length, shift) for shift in shifts)
    gram = tuple(tuple(sparse_inner(left, right) for right in tensors) for left in tensors)
    for i, a in enumerate(shifts):
        for j, b in enumerate(shifts):
            assert gram[i][j] == interval_energy(length, a - b)

    for coefficients in product((-2, -1, 0, 1, 2), repeat=len(shifts)):
        quadratic = sum(
            (F(coefficients[i] * coefficients[j]) * gram[i][j]
             for i in range(len(shifts)) for j in range(len(shifts))),
            F(0),
        )
        assert quadratic >= 0


def ceil_fraction(value: F) -> int:
    return (value.numerator + value.denominator - 1) // value.denominator


def check_cofinal_block_thresholds() -> None:
    for length in (1, 2, 7, 31):
        for eta in (F(1, 2), F(1, 7), F(1, 100)):
            threshold = ceil_fraction(F(2 * length, 1) / eta)
            for row_cutoff in (0, threshold // 2, 10 * threshold, 10**6):
                row = max(threshold, row_cutoff)
                values = tuple(interval_energy(row, lag) for lag in range(1, length + 1))
                assert row >= row_cutoff
                assert all(1 - value <= eta for value in values)
                assert sum(values, F(0)) / length >= 1 - eta

    # The opposite fixed-row arrow is exact finite support.
    for row in (1, 5, 30):
        assert all(interval_energy(row, lag) == 0 for lag in range(row, row + 20))


def check_banach_saks_scaling() -> None:
    average_length = 19
    eta = F(1, 100)
    threshold = ceil_fraction(F(2 * average_length, 1) / eta)
    for count in (2, 5, 20, 100):
        lengths = tuple(threshold + index for index in range(count))
        assert sum((F(1, count) ** 2 for _ in lengths), F(0)) == F(1, count)
        for lag in range(1, average_length + 1):
            correlation = sum(
                (F(1, count**2) * interval_correlation(length, lag) for length in lengths),
                F(0),
            )
            convexified_energy = correlation**2
            affine_energy = sum(
                (F(1, count) * interval_energy(length, lag) for length in lengths),
                F(0),
            )
            assert convexified_energy <= F(1, count**2)
            assert affine_energy >= 1 - eta


def check_minimax_order_shadows() -> None:
    # Row distribution first: one pure lag beyond every finite row support
    # makes the payoff exactly zero.
    rows = (2, 9, 40, 101)
    weights = (F(1, 8), F(1, 8), F(1, 4), F(1, 2))
    lag = max(rows)
    assert sum((w * interval_energy(n, lag) for w, n in zip(weights, rows)), F(0)) == 0

    # Translation distribution first: one sufficiently long pure row makes
    # the payoff arbitrarily close to one.
    lags = (1, 4, 20, 70)
    weights = (F(1, 10), F(2, 10), F(3, 10), F(4, 10))
    eta = F(1, 10_000)
    row = ceil_fraction(F(2 * max(lags), 1) / eta)
    payoff = sum((w * interval_energy(row, a) for w, a in zip(weights, lags)), F(0))
    assert payoff >= 1 - eta


def check_scope() -> None:
    primary = " ".join(PRIMARY.read_text().lower().split())
    audit = " ".join(AUDIT.read_text().lower().split())

    for phrase in (
        "complete physical energy",
        "**whole** finite physical response before expanding its squared norm",
        "positive definite as a tensor-square matrix coefficient",
        "n_eta(m)=ceil(2m/eta)",
        "physical energy of the averaged vector is then `o(q^(-2))`",
        "exact minimax gap",
        "sup_lambda inf_nu",
        "inf_nu sup_lambda",
        "neither construction is asserted to be a literal same-sequence four-row graph compiler",
        "g_complete-energy-affine-cofinal-smallness",
        "not obtained",
    ):
        assert phrase in primary, phrase

    for phrase in (
        "**pass.**",
        "whole-energy typing",
        "positive definiteness is the tensor-square coefficient",
        "cofinal block threshold has the correct direction",
        "banach--saks scaling is `1/q` versus `1/q^2`",
        "the infinite minimax values are exactly `0` and `1`",
        "neither is asserted to be a literal fixed-color",
        "no primary file was modified by this audit",
        "not claimed",
        "not proved",
    ):
        assert phrase in audit, phrase

    forbidden = (
        "interval/majority firewall -> literal four-row graph-origin counterexample; proved",
        "g_complete-energy-affine-cofinal-smallness; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "multiple mixing; proved",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins_and_primary_manifest()
    check_whole_energy_affine_selection()
    check_variance_direction()
    check_tensor_square_positive_definiteness()
    check_cofinal_block_thresholds()
    check_banach_saks_scaling()
    check_minimax_order_shadows()
    check_scope()
    print("Hostile R805 complete-energy convexification/minimax audit: PASS")
    print("Verified: whole energy, tensor-square PD, thresholds, q-scaling, minimax 0/1")
    print("Scope: analytic firewall only; literal graph cofinal fusion remains OPEN")


if __name__ == "__main__":
    main()

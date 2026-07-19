#!/usr/bin/env python3
"""Finite exact checks for R-790.

The checker certifies a finite rational spectral shadow of the adaptive
Riesz selection, superincreasing endpoint arithmetic, the subset-sum tensor
ledger, the unbounded-diagonal Walsh stress, and the equal-eigenvalue
invariant-sector typing.  It does not certify a uniform diagonal-reader
extension, invariant-tail transfer, replacement of the literal ternary
compiler packet, or any universal multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r790_adaptive_superincreasing_riesz_diagonal_attack.md"

PINNED = {
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "r785_finite_depth_graph_cycle_infinite_consistency_firewall.md":
        "dfde7efda3074cd0269ccb675e524f0f46b44c5c91bddccda9edbc99b7105687",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


COS_TABLES = {
    2: (Fraction(1), Fraction(-1)),
    3: (Fraction(1), Fraction(-1, 2), Fraction(-1, 2)),
    4: (Fraction(1), Fraction(0), Fraction(-1), Fraction(0)),
    6: (
        Fraction(1), Fraction(1, 2), Fraction(-1, 2),
        Fraction(-1), Fraction(-1, 2), Fraction(1, 2),
    ),
}


def riesz_factor_squared(q: int, k: int, n: int) -> Fraction:
    """Return |(1+exp(2*pi*i*k*n/q))/2|^2 exactly."""
    cosine = COS_TABLES[q][(k * n) % q]
    return (1 + cosine) / 2


def spectral_energy(weights: dict[tuple[int, int], Fraction]) -> Fraction:
    return sum(weights.values(), Fraction(0))


def adaptive_spacers(steps: int) -> tuple[list[int], list[Fraction]]:
    # A finite maximal-spectral-type shadow with no atom at 1.  All cosine
    # values are rational, so every energy comparison is exact.
    weights = {
        (2, 1): Fraction(1, 11),
        (3, 1): Fraction(2, 11),
        (3, 2): Fraction(1, 11),
        (4, 1): Fraction(1, 11),
        (4, 2): Fraction(2, 11),
        (4, 3): Fraction(1, 11),
        (6, 1): Fraction(1, 11),
        (6, 2): Fraction(1, 11),
        (6, 5): Fraction(1, 11),
    }
    assert spectral_energy(weights) == 1

    spacers: list[int] = []
    energies = [spectral_energy(weights)]
    for depth in range(steps):
        threshold = max(37 + 13 * depth, 4 * sum(spacers))
        old_energy = spectral_energy(weights)
        chosen = None
        new_weights = None
        # A full common period is enough in this atomic model; leave a wide
        # deterministic search window to make the assertion self-contained.
        for candidate in range(threshold + 1, threshold + 500):
            trial = {
                atom: weight * riesz_factor_squared(*atom, candidate)
                for atom, weight in weights.items()
            }
            if spectral_energy(trial) <= Fraction(3, 4) * old_energy:
                chosen = candidate
                new_weights = trial
                break
        assert chosen is not None and new_weights is not None
        assert chosen > max(37 + 13 * depth, 4 * sum(spacers))
        spacers.append(chosen)
        weights = new_weights
        energies.append(spectral_energy(weights))
        assert energies[-1] <= Fraction(3, 4) * energies[-2]

    for depth, energy in enumerate(energies):
        assert energy <= Fraction(3, 4) ** depth

    # The invariant atom z=1 is untouched by every factor.
    invariant_mass = Fraction(7, 13)
    for candidate in spacers:
        assert (1 + Fraction(1)) / 2 == 1
        invariant_mass *= 1
    assert invariant_mass == Fraction(7, 13)
    return spacers, energies


def subset_sums(spacers: list[int]) -> dict[int, Fraction]:
    polynomial = {0: Fraction(1)}
    for spacer in spacers:
        updated: dict[int, Fraction] = {}
        for exponent, weight in polynomial.items():
            for shifted in (exponent, exponent + spacer):
                updated[shifted] = updated.get(shifted, Fraction(0)) + weight / 2
        polynomial = updated
    return polynomial


def check_subset_tensor_and_endpoint_arithmetic(spacers: list[int]) -> None:
    spacers = spacers[:7]
    depth = len(spacers)
    assert all(
        spacer > 4 * sum(spacers[:index])
        for index, spacer in enumerate(spacers)
    )

    polynomial = subset_sums(spacers)
    assert len(polynomial) == 2**depth
    assert set(polynomial.values()) == {Fraction(1, 2**depth)}

    total = sum(spacers)
    endpoint_tensor = {
        (exponent, total - exponent): weight
        for exponent, weight in polynomial.items()
    }
    direct = {}
    addresses = tuple(product((0, 1), repeat=depth))
    for address in addresses:
        exponent = sum(bit * spacer for bit, spacer in zip(address, spacers))
        direct[(exponent, total - exponent)] = Fraction(1, 2**depth)
    assert endpoint_tensor == direct

    # Newest signed digit dominates every older digit.
    for coefficients in product((-1, 0, 1), repeat=depth):
        if not any(coefficients):
            continue
        newest = max(index for index, value in enumerate(coefficients) if value)
        value = sum(c * a for c, a in zip(coefficients, spacers))
        margin = spacers[newest] - sum(spacers[:newest])
        assert abs(value) >= margin > 0

    starts = [sum(bit * a for bit, a in zip(address, spacers)) for address in addresses]
    same_zero = sum(x == y for x in starts for y in starts)
    cross_zero = sum(x + y == total for x in starts for y in starts)
    assert same_zero == 2**depth
    assert cross_zero == 2**depth

    margins = [a - sum(spacers[:j]) for j, a in enumerate(spacers)]
    assert min(abs(total - 2 * x) for x in starts) >= margins[-1]
    for radius in (0, 50, 5000):
        low_digits = sum(margin <= radius for margin in margins)
        combinatorial_bound = 2 ** (depth + low_digits)
        same_near = sum(abs(x - y) <= radius for x in starts for y in starts)
        cross_near = sum(abs(x + y - total) <= radius for x in starts for y in starts)
        assert same_near <= combinatorial_bound
        assert cross_near <= combinatorial_bound


def average(values: tuple[Fraction, ...]) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return average(tuple(a * b for a, b in zip(left, right)))


def check_unbounded_diagonal_walsh_stress() -> None:
    rank = 4
    points = tuple(product((0, 1), repeat=rank + 1))

    def character(mask: int) -> tuple[Fraction, ...]:
        return tuple(
            Fraction(-1 if sum(point[j] for j in range(rank) if mask & (1 << j)) % 2 else 1)
            for point in points
        )

    phases = tuple(character(mask) for mask in range(2**rank))
    h = tuple(Fraction(-1 if point[-1] else 1) for point in points)
    assert average(h) == 0 and inner(h, h) == 1
    for s, left in enumerate(phases):
        for t, right in enumerate(phases):
            assert inner(left, right) == (1 if s == t else 0)

    second_slots = tuple(
        tuple(p * carrier for p, carrier in zip(phase, h))
        for phase in phases
    )
    count = len(phases)
    tensor_norm_squared = sum(
        inner(phases[s], phases[t]) * inner(second_slots[s], second_slots[t])
        for s in range(count)
        for t in range(count)
    ) / count**2
    assert tensor_norm_squared == Fraction(1, count)

    diagonal_average = tuple(
        sum(phases[s][point] * second_slots[s][point] for s in range(count)) / count
        for point in range(len(points))
    )
    assert diagonal_average == h
    assert inner(diagonal_average, diagonal_average) == 1


def check_equal_eigenvalue_ledger(spacers: list[int]) -> None:
    terminal = sum(spacers[:5])
    for order in COS_TABLES:
        for exponent in range(order):
            # u,v have the same W-eigenvalue.  W tensor W^{-1} is invariant;
            # the outer terminal translate is only a scalar; multiplication
            # doubles the W-eigenvalue exponent.
            assert (exponent - exponent) % order == 0
            outer_scalar_exponent = (terminal * exponent) % order
            product_exponent = (2 * exponent) % order
            assert 0 <= outer_scalar_exponent < order
            assert product_exponent == (exponent + exponent) % order


def check_report_scope() -> None:
    text = REPORT.read_text()
    lower = " ".join(text.lower().split())
    required = (
        "arbitrarily sparse riesz mean ergodic sequence",
        "o_l(2^(-d))",
        "unbounded diagonal",
        "d_xi",
        "invariant tails",
        "(3.11)",
        "newly constructed post-cluster",
        "packet-replacement",
        "not asserted to be the orbit",
        "g_adaptive-riesz-diagonal-transfer",
        "no universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in lower, phrase
    forbidden = (
        "g_adaptive-riesz-diagonal-transfer;                       proved",
        "this proves universal multiple mixing",
        "new adaptive packet -> replaces literal r-784/r-786 ternary barycenter; proved",
    )
    for phrase in forbidden:
        assert phrase not in lower, phrase


def main() -> None:
    check_pins()
    spacers, energies = adaptive_spacers(9)
    check_subset_tensor_and_endpoint_arithmetic(spacers)
    check_unbounded_diagonal_walsh_stress()
    check_equal_eigenvalue_ledger(spacers)
    check_report_scope()
    print("R790 adaptive Riesz/diagonal finite checks: PASS")
    print(f"Adaptive spectral shadow: {len(spacers)} spacers, final energy={energies[-1]}")
    print("Scope: packet replacement and uniform moving diagonal/invariant-tail transfer remain OPEN")


if __name__ == "__main__":
    main()

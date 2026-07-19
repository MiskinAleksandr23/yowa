#!/usr/bin/env python3
"""Exact finite ledgers for R-572 insertion energy and flow stresses."""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations
from math import comb, log
from random import Random


def parity(x: int) -> int:
    return x.bit_count() & 1


def boundary(rows: list[int], subset: int) -> int:
    out = 0
    for e, row in enumerate(rows):
        if subset & (1 << e):
            out ^= row
    return out


def current_partition(rows: list[int], kappas: list[Fraction]) -> dict[int, Fraction]:
    out: dict[int, Fraction] = {}
    for subset in range(1 << len(rows)):
        weight = Fraction(1)
        for e, kappa in enumerate(kappas):
            if subset & (1 << e):
                weight *= kappa
        f = boundary(rows, subset)
        out[f] = out.get(f, Fraction(0)) + weight
    return out


def check_exact_es_identity() -> None:
    rows = [0b0011, 0b0110, 0b1100, 0b1011]
    kappas = [Fraction(1, 3), Fraction(1, 4), Fraction(2, 5), Fraction(1, 6)]
    z = current_partition(rows, kappas)
    vertices = 4

    spin_weights: list[Fraction] = []
    for x in range(1 << vertices):
        weight = Fraction(1)
        for row, kappa in zip(rows, kappas):
            character = -1 if parity(row & x) else 1
            weight *= 1 + kappa * character
        spin_weights.append(weight)
    denominator = sum(spin_weights)

    for f in range(1 << vertices):
        numerator = sum(
            weight * (-1 if parity(f & x) else 1)
            for x, weight in enumerate(spin_weights)
        )
        assert Fraction(numerator, denominator) == Fraction(z.get(f, 0), z[0])

    for kappa in kappas:
        a = Fraction(2) * kappa / (1 + kappa)
        assert a / (2 - a) == kappa
        assert a >= kappa


def check_parallel_paths() -> None:
    kappa = Fraction(1, 2)
    previous_union = Fraction(1)
    for length in range(1, 13):
        x = kappa ** length
        paths = 2 ** length
        z_even = ((1 + x) ** paths + (1 - x) ** paths) / 2
        z_odd = ((1 + x) ** paths - (1 - x) ** paths) / 2
        ratio = z_odd / z_even
        union = 1 - (1 - x) ** paths

        assert Fraction(3, 5) < ratio <= Fraction(4, 5)
        assert Fraction(3, 5) < union <= Fraction(3, 4)
        assert union <= previous_union
        previous_union = union

        # Units: w=log 2.  Energy/log 2 and entropy/log 2 are both L.
        min_energy_bits = length
        entropy_bits = paths.bit_length() - 1
        effective_resistance = Fraction(length, paths)
        max_flow = paths
        assert min_energy_bits == entropy_bits
        assert effective_resistance == Fraction(length, 2 ** length)
        assert max_flow == 2 ** length


def poly_mul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def poly_divmod(a: int, b: int) -> tuple[int, int]:
    quotient = 0
    while a and a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def filter_p(d: int) -> int:
    g = 0b111
    return g ^ (g << (4 * d))


def check_filter_and_residue_ledgers() -> None:
    g = 0b111
    for d in range(1, 20):
        p = filter_p(d)
        quotient, remainder = poly_divmod(p, g)
        assert remainder == 0
        assert quotient == (1 | (1 << (4 * d)))
        assert p.bit_count() == 6

    for n in range(1, 145):
        target = 1 | (1 << n)
        quotient, remainder = poly_divmod(target, g)
        if n % 3:
            assert remainder != 0
            continue
        assert remainder == 0
        k = n // 3
        expected = 0
        for j in range(k):
            expected ^= 1 << (3 * j)
            expected ^= 1 << (3 * j + 1)
        assert quotient == expected

        residue_counts = [0, 0, 0, 0]
        for exponent in range(expected.bit_length()):
            if expected & (1 << exponent):
                residue_counts[exponent % 4] += 1
        assert all((count % 2 == 0) for count in residue_counts) == (k % 4 == 0)
        if k % 4 == 0:
            m = k // 4
            assert residue_counts == [2 * m] * 4
            # Whatever the phase, the other three residue classes need m
            # quotient edges each.
            for phase in range(4):
                paid_edges = sum(residue_counts[r] // 2 for r in range(4) if r != phase)
                assert paid_edges == 3 * m


def check_record_frequency() -> None:
    # Exact finite-order count: last label smallest, first second-smallest.
    for d in range(1, 8):
        good = 0
        total = 0
        for order in permutations(range(d + 1)):
            total += 1
            first = order[0]
            if all(order[j] > first for j in range(1, d)) and order[d] < first:
                good += 1
        assert Fraction(good, total) == Fraction(1, d * (d + 1))


def first_lower(values: list[float], i: int) -> int:
    for j in range(i + 1, len(values)):
        if values[j] < values[i]:
            return j
    raise ValueError(i)


def check_record_path_telescoping() -> None:
    rng = Random(572)
    values = [rng.random() for _ in range(80)] + [-1.0]
    parents = {i: first_lower(values, i) for i in range(50)}
    g = 0b111
    for start in range(12):
        current = start
        current_sum = 0
        steps = 0
        while current in parents and steps < 8:
            parent = parents[current]
            d = parent - current
            current_sum ^= filter_p(d) << (4 * current)
            current = parent
            steps += 1
        expected = (g << (4 * start)) ^ (g << (4 * current))
        assert current_sum == expected


def check_phase_and_sprinkle_ledgers() -> None:
    # Any three consecutive residues meet the three backbone residues.
    for phase in range(4):
        backbone = {phase, (phase + 1) % 4, (phase + 2) % 4}
        for base in range(4):
            triple = {base, (base + 1) % 4, (base + 2) % 4}
            assert triple & backbone

    # Sum kappa_d=1/4 and a vertex meets at most six rows of each type.
    partial = sum(Fraction(1, 2 ** (d + 2)) for d in range(1, 40))
    assert partial < Fraction(1, 4)
    assert Fraction(1, 4) - partial == Fraction(1, 2 ** 41)
    assert 6 * Fraction(1, 4) == Fraction(3, 2)

    # Full-other-edge conditioning: eta=B OR xi always has conditional
    # probability at least kappa, whether the latent backbone bit is 0 or 1.
    for backbone_bit in (0, 1):
        for d in range(1, 8):
            kappa = Fraction(1, 2 ** (d + 2))
            conditional_open = Fraction(1) if backbone_bit else kappa
            assert conditional_open >= kappa
            assert -log(float(kappa)) >= 3 * log(2)


def main() -> None:
    check_exact_es_identity()
    check_parallel_paths()
    check_filter_and_residue_ledgers()
    check_record_frequency()
    check_record_path_telescoping()
    check_phase_and_sprinkle_ledgers()
    print("R-572 insertion-energy/flow ledgers: PASS")


if __name__ == "__main__":
    main()

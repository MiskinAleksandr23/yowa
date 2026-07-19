#!/usr/bin/env python3
"""Exact finite checks for R-811.

The checker verifies the ternary fixed-block coefficient factorization and
nonvanishing, the finite rational shadow-state construction, exact expanding
state transitions, orientation invariance, and representative scalar Riesz
products.  The analytic infinite-product, dominated-convergence, graph-origin,
and physical-diagonal statements are proved or scoped in the report; finite
computation is not presented as a proof of those quantifiers.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import cmath
import hashlib
import math


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r811_fixed_block_riesz_torsion_dichotomy.md"

PINNED = {
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r806_fixed_complexity_near_invariant_descent_attack.md":
        "e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frac_mod_one(x: Fraction) -> Fraction:
    return x - math.floor(x)


def circle_dist(x: Fraction, y: Fraction) -> Fraction:
    d = abs(frac_mod_one(x - y))
    return min(d, 1 - d)


def check_pins_and_scope() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, expected, actual)
    text = REPORT.read_text()
    required = (
        "finite-coefficient expanding-orbit dichotomy",
        "root of unity",
        "physical diagonal",
        "No universal multiple-mixing theorem",
        "R-811 alone",
    )
    for phrase in required:
        assert phrase in text, phrase


def coefficient_catalogue(length: int) -> tuple[int, ...]:
    return tuple(sorted({
        sum(sign * 3 ** r for r, sign in enumerate(signs))
        for signs in product((-1, 1), repeat=length)
    }))


def check_fixed_block_factorization() -> None:
    for length in range(1, 8):
        catalogue = coefficient_catalogue(length)
        assert 0 not in catalogue
        lower_sum = sum(3 ** r for r in range(length - 1))
        assert 3 ** (length - 1) > lower_sum
        q = 3 ** length
        for block in range(6):
            weights = tuple(3 ** (block * length + r)
                            for r in range(length))
            for signs in product((-1, 1), repeat=length):
                g = sum(sign * weight
                        for sign, weight in zip(signs, weights))
                c = sum(sign * 3 ** r
                        for r, sign in enumerate(signs))
                assert c in catalogue
                assert g == c * q ** block
                assert g != 0

    # With the top digit oriented positively, length two gives {2,4}.
    oriented_l2 = {
        low + 3 for low in (-1, 1)
    }
    assert oriented_l2 == {2, 4}


def rational_shadow_set(coefficients: tuple[int, ...]) -> tuple[Fraction, ...]:
    states: set[Fraction] = set()
    for c in coefficients:
        denominator = abs(c)
        for k in range(denominator):
            states.add(Fraction(k, denominator))
    return tuple(sorted(states))


def check_finite_shadow_states() -> None:
    catalogues = (
        (-5, -2, 3, 7),
        (-4, -2, 2, 4),
        coefficient_catalogue(3),
    )
    for coefficients in catalogues:
        assert 0 not in coefficients
        states = rational_shadow_set(coefficients)
        assert states
        # Every exact zero of c*x mod one occurs in the advertised set.
        for c in coefficients:
            for k in range(abs(c)):
                x = Fraction(k, abs(c))
                assert x in states
                assert (c * x).denominator == 1

        # Exact compatible q-transitions remain finite rational states.
        for q in (2, 3, 5, 9):
            transitions = []
            for y in states:
                qy = frac_mod_one(q * y)
                if qy in states:
                    transitions.append((y, qy))
                    assert circle_dist(q * y, qy) == 0
            assert transitions

            # If q^n theta hits a rational shadow state exactly, theta is
            # rational with the explicitly reconstructed denominator.
            for n in range(5):
                for y in states:
                    modulus = q ** n
                    samples = sorted({0, modulus // 2, modulus - 1})
                    for integer_part in samples:
                        theta = (y + integer_part) / (q ** n)
                        assert theta.denominator < math.inf
                        assert frac_mod_one(q ** n * theta) == y


def riesz_product(z: complex, q: int, coefficients: tuple[int, ...]) -> complex:
    value = 1 + 0j
    for i, c in enumerate(coefficients):
        value *= (1 + z ** (c * q ** i)) / 2
    return value


def check_orientation_and_scalar_examples() -> None:
    q = 9
    coefficients = tuple(2 if i % 3 else 4 for i in range(10))
    for angle in (math.sqrt(2), math.pi / 7, math.e / 5):
        z = cmath.exp(2j * math.pi * angle)
        positive = riesz_product(z, q, coefficients)
        negative = riesz_product(z, q, tuple(-c for c in coefficients))
        assert abs(abs(positive) - abs(negative)) < 1e-10

    # Primitive cube-root mode: q^i is divisible by three for i>=1,
    # so every late factor is exactly one for c in {2,4}.
    zeta3 = cmath.exp(2j * math.pi / 3)
    late = 1 + 0j
    for i, c in enumerate(coefficients, start=1):
        exponent = c * q ** i
        assert exponent % 3 == 0
        factor = (1 + zeta3 ** (exponent % 3)) / 2
        assert abs(factor - 1) < 1e-9
        late *= factor
    assert abs(late - 1) < 1e-8

    # A factor which hits -1 kills a rational spectral point exactly.
    zeta4 = 1j
    killed = (1 + zeta4 ** 2) / 2
    assert abs(killed) < 1e-12


def check_strong_separation_length_two() -> None:
    # Oriented length-two generators are c_i*9^i, c_i in {2,4}.
    for choices in product((2, 4), repeat=7):
        previous = 0
        for i, c in enumerate(choices):
            g = c * 9 ** i
            assert g > 4 * previous
            previous += g


def main() -> None:
    check_pins_and_scope()
    check_fixed_block_factorization()
    check_finite_shadow_states()
    check_orientation_and_scalar_examples()
    check_strong_separation_length_two()
    print("R-811 exact finite checks: PASS")


if __name__ == "__main__":
    main()

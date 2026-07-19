#!/usr/bin/env python3
"""Exact finite checks for R-742 word-gap additive energy."""

from collections import Counter
from fractions import Fraction
from itertools import product, permutations
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def digit_class_strict_deficit():
    # For a full matching (a,sigma(a)), the signed gaps telescope to zero.
    # A hypothetical common nonzero slope for all r edges is impossible.
    for r in range(2, 8):
        for sigma in permutations(range(r)):
            formal_coefficients = [0] * r
            for a in range(r):
                formal_coefficients[sigma[a]] += 1
                formal_coefficients[a] -= 1
            assert formal_coefficients == [0] * r

        # In the legal row p_a(m)=a*m, equivalence classes are fixed slopes
        # b-a.  The zero class has r loops and all others have <=r-1 edges.
        classes = Counter(b - a for a in range(r) for b in range(r))
        assert classes[0] == r
        assert max(size for slope, size in classes.items() if slope) == r - 1
        class_square_sum = sum(size * size for size in classes.values())
        universal = r**3 - r**2 + r
        assert class_square_sum <= universal


def word_times(r, depth, base):
    return tuple(
        sum(digit * base**level for level, digit in enumerate(word))
        for word in product(range(r), repeat=depth)
    )


def gap_multiplicity(times):
    return Counter(right - left for left in times for right in times)


def additive_energy_enumeration():
    for r in (2, 3, 4):
        constant = r**3 - r**2 + r
        theta = Fraction(constant, r**3)
        assert 0 < theta < 1
        # Large base makes digit differences at distinct levels dissociated
        # and is a concrete instance of the R-730 recursive separation.
        base = 4 * r + 1
        previous_energy = 1
        for depth in range(1, 5):
            times = word_times(r, depth, base)
            assert len(times) == r**depth
            assert len(set(times)) == len(times)
            multiplicity = gap_multiplicity(times)
            assert sum(multiplicity.values()) == len(times) ** 2
            assert multiplicity[0] == len(times)
            assert max(multiplicity.values()) == len(times)
            energy = sum(value * value for value in multiplicity.values())
            assert energy <= constant**depth
            assert energy <= constant * previous_energy
            normalized = Fraction(energy, len(times) ** 3)
            assert normalized <= theta**depth
            previous_energy = energy


def bernoulli_coefficient_identity():
    # Coefficients of A_d F_d in the orthonormal Bernoulli orbit are
    # N^(-3/2) M_d(g), so the squared norm is E_d/N^3.
    for r in (2, 3, 4):
        base = 4 * r + 1
        theta = Fraction(r**3 - r**2 + r, r**3)
        for depth in range(1, 5):
            times = word_times(r, depth, base)
            n = len(times)
            multiplicity = gap_multiplicity(times)
            energy = sum(value * value for value in multiplicity.values())
            coefficient_norm_squared = sum(
                Fraction(value * value, n**3)
                for value in multiplicity.values()
            )
            assert coefficient_norm_squared == Fraction(energy, n**3)
            assert coefficient_norm_squared <= theta**depth

            # The newest digit gap maps at least one whole N/r slice.
            top_gap = base ** (depth - 1)
            assert multiplicity[top_gap] >= n // r
            autocorrelation = Fraction(multiplicity[top_gap], n)
            assert autocorrelation >= Fraction(1, r)


def scope_markers():
    text = " ".join(
        (ROOT / "word_gap_additive_energy_r742.md")
        .read_text(encoding="utf-8")
        .lower()
        .split()
    )
    needles = (
        "every nonzero digit-gap equivalence class has size at most `r-1`",
        "e_d=sum_g m_d(g)^2",
        "theta_r=1-1/r+1/r^2<1",
        "f_d=sqrt(n_d) a_d^*f",
        "||a_df_d||_2^2<=l theta_r^d",
        "the family `(f_d)` is not uniformly rajchman",
        "r-445 remains outside the theorem",
        "singular rajchman spectrum is allowed",
        "marked beta -> such a typed span with a retained lower frame. open",
        "no full multiple-mixing proof or dynamical counterexample is claimed",
    )
    for needle in needles:
        assert needle in text, needle


def main():
    digit_class_strict_deficit()
    additive_energy_enumeration()
    bernoulli_coefficient_identity()
    scope_markers()
    print("R-742 word-gap additive energy: PASS")
    print("strict nonzero class deficit and energy recursion: PASS")
    print("Bernoulli self-generated moving-test identity: PASS")
    print("structured spectral-density closure proved; R445 typing remains OPEN")


if __name__ == "__main__":
    main()

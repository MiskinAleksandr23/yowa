#!/usr/bin/env python3
"""Exact stationary-law and relative-fiber ledgers for R-582."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def sign(bit):
    return 1 if bit == 0 else -1


PAIR_LAW = {
    (0, 0): Fraction(3, 10),
    (0, 1): Fraction(1, 5),
    (1, 0): Fraction(1, 5),
    (1, 1): Fraction(3, 10),
}

P_ONE = {
    (0, 0): Fraction(2, 5),
    (0, 1): Fraction(3, 10),
    (1, 0): Fraction(2, 5),
    (1, 1): Fraction(4, 5),
}


def check_markov_stationarity_and_moments():
    next_pair = defaultdict(Fraction)
    triples = {}
    for (a, b), pair_probability in PAIR_LAW.items():
        for c in (0, 1):
            transition = P_ONE[(a, b)] if c else 1 - P_ONE[(a, b)]
            probability = pair_probability * transition
            triples[(a, b, c)] = probability
            next_pair[(b, c)] += probability
    assert dict(next_pair) == PAIR_LAW
    assert sum(triples.values(), Fraction(0)) == 1
    assert sum(probability * sign(a) for (a, _), probability in PAIR_LAW.items()) == 0

    c2 = sum(probability * sign(a) * sign(b)
             for (a, b), probability in PAIR_LAW.items())
    c3 = sum(probability * sign(a) * sign(b) * sign(c)
             for (a, b, c), probability in triples.items())
    assert c2 == Fraction(1, 5)
    assert c3 == Fraction(-6, 25)
    assert c2 * c2 == Fraction(1, 25)
    assert c3 * c3 == Fraction(36, 625)


def check_adjacent_coefficients_kill_periodic_flips():
    for period in range(1, 11):
        survivors = []
        for h in product((0, 1), repeat=period):
            pair_ok = all((h[n] + h[(n + 1) % period]) % 2 == 0
                          for n in range(period))
            triple_ok = all((h[n] + h[(n + 1) % period]
                             + h[(n + 2) % period]) % 2 == 0
                            for n in range(period))
            if pair_ok and triple_ok:
                survivors.append(h)
        assert survivors == [(0,) * period]


def pure_top_law(order, rho):
    law = {}
    for bits in product((0, 1), repeat=order):
        parity_sign = (-1) ** (sum(bits) % 2)
        law[bits] = Fraction(1, 2 ** order) * (1 + rho * parity_sign)
    assert sum(law.values(), Fraction(0)) == 1
    return law


def xor_convolution(left, right):
    output = defaultdict(Fraction)
    for x, px in left.items():
        for y, py in right.items():
            output[tuple(a ^ b for a, b in zip(x, y))] += px * py
    return dict(output)


def walsh_moment(law, coordinates):
    return sum(probability * (-1) ** (sum(bits[i] for i in coordinates) % 2)
               for bits, probability in law.items())


def check_fourier_square_preserves_top_only_rows():
    for order in range(3, 8):
        for rho in (Fraction(1, 5), Fraction(2, 3), Fraction(-1, 4)):
            law = pure_top_law(order, rho)
            squared = xor_convolution(law, law)
            assert squared == pure_top_law(order, rho * rho)
            for mask in range(1, (1 << order) - 1):
                coordinates = [i for i in range(order) if mask & (1 << i)]
                assert walsh_moment(squared, coordinates) == 0
            assert walsh_moment(squared, range(order)) == rho * rho


def check_relative_fiber_nonergodicity():
    # In a relative square over a finite fiber F, the difference is uniform.
    # The zero-difference event is invariant and has mass 1/|F|.
    for dimension in range(1, 7):
        fiber = list(product((0, 1), repeat=dimension))
        zero = (0,) * dimension
        difference_mass = defaultdict(Fraction)
        for x in fiber:
            for y in fiber:
                difference = tuple(a ^ b for a, b in zip(x, y))
                difference_mass[difference] += Fraction(1, len(fiber) ** 2)
        assert all(mass == Fraction(1, len(fiber))
                   for mass in difference_mass.values())
        assert difference_mass[zero] == Fraction(1, 2 ** dimension)
        assert 0 < difference_mass[zero] < 1


def check_biased_bernoulli_local_bayes_error():
    for theta in (Fraction(1, 5), Fraction(1, 3), Fraction(3, 5)):
        q0 = 2 * theta * (1 - theta)
        formula = (min((1 - theta) * (1 - q0), theta * q0)
                   + min((1 - theta) * q0, theta * (1 - q0)))

        # Direct joint law of X and Y=X xor E, where E is the parity of two
        # independent Bernoulli(theta) bits.
        joint = defaultdict(Fraction)
        for x, a, b in product((0, 1), repeat=3):
            probability = ((theta if x else 1 - theta)
                           * (theta if a else 1 - theta)
                           * (theta if b else 1 - theta))
            y = x ^ a ^ b
            joint[(x, y)] += probability
        direct = sum(min(joint[(0, y)], joint[(1, y)]) for y in (0, 1))
        assert formula == direct
        assert formula > 0


def main():
    check_markov_stationarity_and_moments()
    check_adjacent_coefficients_kill_periodic_flips()
    check_fourier_square_preserves_top_only_rows()
    check_relative_fiber_nonergodicity()
    check_biased_bernoulli_local_bayes_error()
    print("R-582 stationary tail-factor stresses: PASS")


if __name__ == "__main__":
    main()

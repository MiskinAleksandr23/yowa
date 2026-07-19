#!/usr/bin/env python3
"""Finite exact checks for stationary_key_chart_r661.md.

The dynamical rigidity and zero-entropy tail theorems are proved in the
report.  These finite checks cover their algebraic ledgers:

* the R-639 mask/pad orthonormal key;
* common-translate covariance for signed offsets;
* exhaustive fair-binary line rigidity through four input roles;
* finite graph-law mismatch and parity proper faces;
* a finite cyclic row-memorizing decoder (explicitly not mixing), testing
  why a fixed raw lookup table can store moving graph carriers;
* a Z/4 larger-alphabet perfect secret with product proper faces but no
  recovery of a missing share;
* a finite zero-entropy invertible name whose every remote three-letter
  window decodes the state;
* the conditional-iid heat-bath identity and its nonsummable periodic load;
* parity versus majority influence growth.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, log


SIGNS = (-1, 1)


def product_sign(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_paired_key_orthonormality():
    number_of_masks = 6
    states = tuple(product(SIGNS, repeat=number_of_masks + 1))

    def expectation(function):
        return sum(function(state) for state in states) / len(states)

    functions = []
    for n in range(1, number_of_masks + 1):
        mask = lambda state, n=n: state[n]
        pad = lambda state, n=n: state[0] * state[n]
        functions.extend((mask, pad))
        assert all(mask(state) * pad(state) == state[0] for state in states)

    assert all(expectation(function) == 0 for function in functions)
    for i, first in enumerate(functions):
        for j, second in enumerate(functions):
            expected = 1 if i == j else 0
            assert expectation(lambda state, f=first, g=second: f(state) * g(state)) == expected


def shift_on_cycle(vector, amount):
    """U^amount for T(x)=x+1, hence (U^amount f)(x)=f(x-amount)."""

    size = len(vector)
    return tuple(vector[(x - amount) % size] for x in range(size))


def check_common_translate_covariance():
    size = 11
    f_1 = tuple(Fraction((3 * x + 1) % 7, 7) for x in range(size))
    f_2 = tuple(Fraction((x * x + 2) % 9, 9) for x in range(size))
    f_3 = tuple(Fraction((-2 * x + 5) % 8, 8) for x in range(size))
    offsets = (-3, 0, 4)

    absorbed = (
        shift_on_cycle(f_1, offsets[0]),
        shift_on_cycle(f_2, offsets[1]),
        shift_on_cycle(f_3, offsets[2]),
    )

    def circuit(a, b, c):
        return a * b + b * c - 2 * a * c + a

    fixed = tuple(circuit(*values) for values in zip(*absorbed))
    for anchor in (-19, -4, 0, 7, 23):
        moving = tuple(
            circuit(*values)
            for values in zip(
                shift_on_cycle(f_1, anchor + offsets[0]),
                shift_on_cycle(f_2, anchor + offsets[1]),
                shift_on_cycle(f_3, anchor + offsets[2]),
            )
        )
        assert moving == shift_on_cycle(fixed, anchor)


def truth_value(table, bits):
    index = sum(bit << position for position, bit in enumerate(bits))
    return 1 if (table >> index) & 1 else -1


def check_fair_binary_line_rigidity():
    for dimension in range(2, 5):
        survivors = []
        table_count = 1 << (1 << dimension)
        for table in range(table_count):
            valid = True
            for bits in product((0, 1), repeat=dimension):
                value = truth_value(table, bits)
                for coordinate in range(dimension):
                    flipped = list(bits)
                    flipped[coordinate] ^= 1
                    if truth_value(table, tuple(flipped)) == value:
                        valid = False
                        break
                if not valid:
                    break
            if valid:
                survivors.append(table)

        parity_values = tuple(
            product_sign(1 if bit else -1 for bit in bits)
            for bits in product((0, 1), repeat=dimension)
        )
        survivor_values = {
            tuple(truth_value(table, bits) for bits in product((0, 1), repeat=dimension))
            for table in survivors
        }
        assert survivor_values == {
            parity_values,
            tuple(-value for value in parity_values),
        }


def marginal(law, coordinates):
    answer = defaultdict(Fraction)
    for point, mass in law.items():
        answer[tuple(point[index] for index in coordinates)] += mass
    return dict(answer)


def check_finite_graph_mismatch():
    for remote_roles in range(2, 6):
        role_count = remote_roles + 1
        for denominator in (3, 7, 19):
            error = Fraction(1, denominator)
            law = defaultdict(Fraction)
            for remote in product(SIGNS, repeat=remote_roles):
                parity = product_sign(remote)
                law[(parity,) + remote] += (1 - error) / (2**remote_roles)
                law[(-parity,) + remote] += error / (2**remote_roles)

            assert sum(law.values(), Fraction()) == 1
            mismatch = sum(
                mass
                for point, mass in law.items()
                if point[0] != product_sign(point[1:])
            )
            assert mismatch == error
            for size in range(role_count):
                for coordinates in combinations(range(role_count), size):
                    expected = {
                        point: Fraction(1, 2**size)
                        for point in product(SIGNS, repeat=size)
                    }
                    assert marginal(law, coordinates) == expected


def check_finite_cyclic_row_memorizer_not_mixing():
    """Finite topology stress only: the cyclic permutation is not mixing."""

    size = 11
    secret = tuple(1 if x in {0, 1, 4, 7} else -1 for x in range(size))
    decoder = {}

    # G_m={(z,z-m)}.  For 1<=m<size these graph carriers are disjoint.
    for amount in range(1, size):
        for z in range(size):
            pair = (z, (z - amount) % size)
            assert pair not in decoder
            decoder[pair] = secret[(z + amount) % size]
    for z in range(size):
        decoder[(z, z)] = 1

    for amount in range(1, size):
        for x in range(size):
            first = (x - amount) % size
            second = (x - 2 * amount) % size
            assert decoder[(first, second)] == secret[x]

    # The underlying transformation has period ``size`` and is not mixing.
    event = {0}
    return_correlation = Fraction(len(event), size)
    product_correlation = Fraction(len(event) ** 2, size**2)
    assert return_correlation != product_correlation


def check_z4_nonlatin_perfect_secret():
    for share_count in range(2, 5):
        law = {}
        for shares in product(range(4), repeat=share_count):
            secret = sum(shares) % 2
            law[(secret,) + shares] = Fraction(1, 4**share_count)

        role_count = share_count + 1
        for size in range(role_count):
            for coordinates in combinations(range(role_count), size):
                actual = marginal(law, coordinates)
                alphabets = [range(2) if index == 0 else range(4) for index in coordinates]
                expected_mass = Fraction(1, (2 if 0 in coordinates else 1) * 4 ** sum(index != 0 for index in coordinates))
                expected = {
                    point: expected_mass
                    for point in product(*alphabets)
                }
                assert actual == expected

        # The secret is deterministic from all shares, but a missing share
        # has two possible Z/4 values after the secret and all other shares
        # are fixed.  Hence no parastrophic/Latin recovery is available.
        for missing in range(share_count):
            fibers = defaultdict(set)
            for shares in product(range(4), repeat=share_count):
                secret = sum(shares) % 2
                retained = shares[:missing] + shares[missing + 1 :]
                fibers[(secret,) + retained].add(shares[missing])
            assert all(len(values) == 2 for values in fibers.values())


def lfsr_step(state):
    a, b, c = state
    return b, c, a ^ c


def iterate(state, amount):
    for _ in range(amount):
        state = lfsr_step(state)
    return state


def check_zero_entropy_remote_decoder_and_heatbath():
    states = tuple(product((0, 1), repeat=3))
    assert len({lfsr_step(state) for state in states}) == len(states)

    def label(state, time):
        return iterate(state, time)[0]

    def key(state):
        a, b, c = state
        return a ^ (b & c)

    # Every consecutive three-letter future window identifies the state.
    for cutoff in range(15):
        decoder = {}
        for state in states:
            word = tuple(label(state, cutoff + offset) for offset in range(3))
            assert word not in decoder
            decoder[word] = key(state)
        for state in states:
            word = tuple(label(state, cutoff + offset) for offset in range(3))
            assert decoder[word] == key(state)

    # A is the sigma-field generated by coordinates b,c, deleting a.
    heatbath = []
    entropies = []
    for time in range(28):
        groups = defaultdict(list)
        for state in states:
            groups[state[1:]].append(label(state, time))

        r_time = Fraction()
        h_time = 0.0
        for values in groups.values():
            p = Fraction(sum(values), len(values))
            weight = Fraction(len(values), len(states))
            r_time += weight * (2 * p * (1 - p))
            for probability in (p, 1 - p):
                if probability:
                    h_time -= float(weight * probability) * log(float(probability))
        heatbath.append(r_time)
        entropies.append(h_time)
        assert float(r_time) <= h_time + 1e-12

    assert any(value > 0 for value in heatbath)
    period = 7
    assert heatbath[:period] == heatbath[period : 2 * period]
    assert sum(heatbath[:period], Fraction()) > 0
    assert sum(heatbath, Fraction()) == 4 * sum(heatbath[:period], Fraction())


def boolean_influence(function, dimension, coordinate):
    changed = 0
    for bits in product((0, 1), repeat=dimension):
        flipped = list(bits)
        flipped[coordinate] ^= 1
        if function(bits) != function(tuple(flipped)):
            changed += 1
    return Fraction(changed, 2**dimension)


def check_parity_majority_influences():
    for dimension in (3, 5, 7, 9):
        parity = lambda bits: sum(bits) % 2
        majority = lambda bits, d=dimension: int(sum(bits) > d // 2)
        parity_influences = [
            boolean_influence(parity, dimension, coordinate)
            for coordinate in range(dimension)
        ]
        majority_influences = [
            boolean_influence(majority, dimension, coordinate)
            for coordinate in range(dimension)
        ]
        expected_majority = Fraction(comb(dimension - 1, (dimension - 1) // 2), 2 ** (dimension - 1))
        assert parity_influences == [Fraction(1)] * dimension
        assert majority_influences == [expected_majority] * dimension
        assert sum(majority_influences, Fraction()) > 1


def main():
    check_paired_key_orthonormality()
    check_common_translate_covariance()
    check_fair_binary_line_rigidity()
    check_finite_graph_mismatch()
    check_finite_cyclic_row_memorizer_not_mixing()
    check_z4_nonlatin_perfect_secret()
    check_zero_entropy_remote_decoder_and_heatbath()
    check_parity_majority_influences()
    print("R661 stationary key/chart checks: PASS")


if __name__ == "__main__":
    main()

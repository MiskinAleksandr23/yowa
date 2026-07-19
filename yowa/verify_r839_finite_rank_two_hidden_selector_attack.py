#!/usr/bin/env python3
"""Exact finite checks for R-839.

The checker verifies the circulant rank-two code, antipodal sign masks and
switch-space entropy, the mixed-(2,1) Fourier firewall, the hidden-bit and
adjacent-phase identities, the R-834 period-eight complete-path firewall,
and report scope.

It does not prove that mixing gives switch richness or hidden-parity
privacy, construct a mixing zero-entropy firewall, establish graph origin,
or prove multiple mixing.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as F
import hashlib
from itertools import product
from math import log
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r839_finite_rank_two_hidden_selector_attack.md"

PINNED = {
    "r834_finite_selector_process_privacy_attack.md":
        "aebd6b8a4239914460136b12046cccf3bb3d633370d7e94b375fbce906b70052",
    "finite_selector_process_privacy_audited_r834.sha256":
        "5b1cc5002b969ebe178ca7af98b64d6100065a98bc52ee5f1be10faad105b8d9",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


SIGN = (1, 1, -1, -1)


def sign_code(difference: int) -> int:
    return SIGN[difference % 4]


def binary_rank(vectors, width: int) -> int:
    work = [sum((bit & 1) << index for index, bit in enumerate(vector))
            for vector in vectors]
    rank = 0
    for column in range(width):
        pivot = next((index for index in range(rank, len(work))
                      if (work[index] >> column) & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for index in range(len(work)):
            if index != rank and ((work[index] >> column) & 1):
                work[index] ^= work[rank]
        rank += 1
    return rank


def real_rank(matrix) -> int:
    work = [[F(value) for value in row] for row in matrix]
    rank = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(rank, len(work))
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][column]
        work[rank] = [entry / value for entry in work[rank]]
        for row in range(len(work)):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [a - factor * b for a, b in zip(work[row], work[rank])]
        rank += 1
    return rank


def check_circulant_rank_and_antipodal_masks() -> None:
    matrix = tuple(tuple(sign_code(j - i) for j in range(4)) for i in range(4))
    expected = (
        (1, 1, -1, -1),
        (-1, 1, 1, -1),
        (-1, -1, 1, 1),
        (1, -1, -1, 1),
    )
    assert matrix == expected
    assert real_rank(matrix) == 2
    assert all(sum(row) == 0 for row in matrix)
    assert all(sum(matrix[i][j] for i in range(4)) == 0 for j in range(4))

    width = 4
    for row_word in product(range(4), repeat=width):
        for column_word in product(range(4), repeat=width):
            original = tuple(sign_code(column_word[n] - row_word[n])
                             for n in range(width))
            for mask in product((0, 1), repeat=width):
                changed_row = tuple((row_word[n] + 2 * mask[n]) % 4
                                    for n in range(width))
                changed_column = tuple((column_word[n] + 2 * mask[n]) % 4
                                       for n in range(width))
                expected_flip = tuple(original[n] * (-1 if mask[n] else 1)
                                      for n in range(width))
                assert tuple(sign_code(column_word[n] - changed_row[n])
                             for n in range(width)) == expected_flip
                assert tuple(sign_code(changed_column[n] - row_word[n])
                             for n in range(width)) == expected_flip


def xor_vectors(left, right):
    return tuple(a ^ b for a, b in zip(left, right))


def span(generators, width):
    result = {(0,) * width}
    for generator in generators:
        result |= {xor_vectors(vector, generator) for vector in tuple(result)}
    return tuple(sorted(result))


def shannon(probabilities) -> float:
    return -sum(float(probability) * log(float(probability))
                for probability in probabilities if probability)


def check_switch_rank_entropy_bound() -> None:
    width = 4
    generators = ((1, 1, 0, 0), (0, 1, 1, 0))
    group = span(generators, width)
    assert binary_rank(generators, width) == 2
    assert len(group) == 4

    cube = tuple(product((-1, 1), repeat=width))

    def flip(word, mask):
        return tuple(word[n] * (-1 if mask[n] else 1) for n in range(width))

    unseen = set(cube)
    orbits = []
    while unseen:
        representative = min(unseen)
        orbit = tuple(sorted({flip(representative, mask) for mask in group}))
        assert len(orbit) == len(group)
        orbits.append(orbit)
        unseen -= set(orbit)

    # Put unequal mass on the four orbits, uniformly inside each orbit.
    orbit_masses = (F(1, 2), F(1, 4), F(1, 8), F(1, 8))
    law = {}
    for orbit, mass in zip(orbits, orbit_masses):
        for word in orbit:
            law[word] = mass / len(orbit)
    assert sum(law.values()) == 1
    for mask in group:
        assert all(law[flip(word, mask)] == probability
                   for word, probability in law.items())
    entropy = shannon(law.values())
    assert entropy + 1e-12 >= 2 * log(2)
    assert abs(entropy - (shannon(orbit_masses) + 2 * log(2))) < 1e-12

    full_generators = tuple(tuple(int(i == j) for i in range(width))
                            for j in range(width))
    full_group = span(full_generators, width)
    assert len(full_group) == 2 ** width
    assert binary_rank(full_generators, width) == width
    # The full sign-flip action has one orbit, so its invariant law is iid fair.
    assert {flip(cube[0], mask) for mask in full_group} == set(cube)


def check_mixed_frequency_firewall() -> None:
    epsilon = F(1, 2)
    real_i_power = (1, 0, -1, 0)
    law = {}
    for first in range(4):
        for second in range(4):
            perturbation = (-1) ** first * real_i_power[second]
            law[(first, second)] = F(1, 16) * (1 + epsilon * perturbation)
    assert min(law.values()) > 0
    assert sum(law.values()) == 1
    for value in range(4):
        assert sum(probability for (first, _), probability in law.items()
                   if first == value) == F(1, 4)
        assert sum(probability for (_, second), probability in law.items()
                   if second == value) == F(1, 4)

    for row in product(range(4), repeat=2):
        output = defaultdict(F)
        for selector, probability in law.items():
            signs = (sign_code(selector[0] - row[0]),
                     sign_code(selector[1] - row[1]))
            output[signs] += probability
        assert dict(output) == {
            (-1, -1): F(1, 4), (-1, 1): F(1, 4),
            (1, -1): F(1, 4), (1, 1): F(1, 4),
        }

    mixed_correlation = sum(
        probability * ((-1) ** first) * real_i_power[second]
        for (first, second), probability in law.items()
    )
    assert mixed_correlation == F(1, 4)
    translated = {(first, second): law[(first, (second - 2) % 4)]
                  for first in range(4) for second in range(4)}
    assert translated != law


def check_hidden_bits_and_adjacent_phase() -> None:
    for i in range(4):
        for j in range(4):
            difference = (j - i) % 4
            c = difference // 2
            e = difference % 2
            assert (i + 2 * c + e) % 4 == j

            x, a = divmod(i, 2)
            y, b = divmod(j, 2)
            assert e == (a + b) % 2
            assert c == (x + y + a * (1 - b)) % 2

            k = sign_code(difference)
            adjacent = sign_code(difference - 1)
            assert (-1) ** e == -k * adjacent
            assert (-1) ** e == ((-1) ** i) * ((-1) ** j)


PERIOD_U = (1, 1, 0, 2, 3, 3, 2, 0)
PERIOD_W = (3, 0, 2, 1, 1, 2, 0, 3)


def rotate(word, phase):
    return tuple(word[(n + phase) % len(word)] for n in range(len(word)))


def entropy_counter(counter: Counter) -> float:
    total = sum(counter.values())
    return shannon(F(count, total) for count in counter.values())


def conditional_entropy(joint: Counter, condition_index: tuple[int, ...]) -> float:
    total = sum(joint.values())
    conditions = Counter()
    for key, count in joint.items():
        condition = tuple(key[index] for index in condition_index)
        conditions[condition] += count
    return entropy_counter(joint) - entropy_counter(conditions)


def check_period_eight_privacy_and_entropy_identity() -> None:
    joint_k_i = Counter()
    joint_k_j = Counter()
    law_i, law_j, law_k = Counter(), Counter(), Counter()
    entropy_joint = Counter()
    j_paths = set()
    for row_phase in range(8):
        i_path = rotate(PERIOD_U, row_phase)
        for column_phase in range(8):
            j_path = rotate(PERIOD_W, column_phase)
            j_paths.add(j_path)
            k_path = tuple(sign_code(j_path[n] - i_path[n]) for n in range(8))
            c_path = tuple(0 if sign == 1 else 1 for sign in k_path)
            e_path = tuple((j_path[n] - i_path[n]) % 2 for n in range(8))
            joint_k_i[(k_path, i_path)] += 1
            joint_k_j[(k_path, j_path)] += 1
            law_i[i_path] += 1
            law_j[j_path] += 1
            law_k[k_path] += 1
            entropy_joint[(e_path, i_path, c_path)] += 1
    total = 64
    assert len(j_paths) == 8
    assert all(count * total == law_k[k] * law_i[i]
               for (k, i), count in joint_k_i.items())
    assert all(count * total == law_k[k] * law_j[j]
               for (k, j), count in joint_k_j.items())

    h_e_given_i_c = conditional_entropy(entropy_joint, (1, 2))
    assert abs(h_e_given_i_c - (entropy_counter(law_j) - entropy_counter(law_k))) < 1e-12

    # The R-834 pathwise selector-law lift fails for the displayed phases.
    rho = (0, 3, 2, 1, 0, 3, 2, 1)
    shifted_w = rotate(PERIOD_W, 1)
    transformed = tuple((shifted_w[n] + rho[n]) % 4 for n in range(8))
    assert transformed == (0, 1, 3, 2, 2, 3, 1, 0)
    assert transformed not in j_paths


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    text = normalized(REPORT)
    required = (
        "h(k_f)>=dim(l_f) log 2",
        "zero entropy forces `dim(l_[0,n))/n->0`",
        "mixed frequencies containing a hidden `2` coordinate are invisible",
        "privacy -> independent +2 selector flips; false",
        "h(e_f|i_f,c_f)=h(j_f)-h(c_f)",
        "private hidden parity exclusion",
        "(-1)^e=-k k'",
        "g_graph-origin-adjacent-coarse-phase",
        "no mixing zero-entropy process firewall is constructed",
        "mixing zero-entropy coarse-code process firewall; none",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "privacy -> independent +2 selector flips; proved",
        "mixing alone -> positive antipodal switch-rank density; proved",
        "mixing zero-entropy coarse-code process firewall; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_circulant_rank_and_antipodal_masks()
    check_switch_rank_entropy_bound()
    check_mixed_frequency_firewall()
    check_hidden_bits_and_adjacent_phase()
    check_period_eight_privacy_and_entropy_identity()
    check_scope()
    print("R839 antipodal switch-rank entropy: PASS")
    print("R839 mixed-frequency/hidden-bit/adjacent-phase ledgers: PASS")
    print("R839 mixing zero-entropy coarse-code and graph-origin gates: OPEN")


if __name__ == "__main__":
    main()

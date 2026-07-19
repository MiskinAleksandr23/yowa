#!/usr/bin/env python3
"""Exact finite checks for R-804.

The checker certifies the positive block disintegration, arbitrary-pair
terminal-defect typing, necessity of block complements for the standard
recursion, induced ternary separation/parity/midpoints, the cube-root
torsion firewall, Jensen's current-energy obstruction, and the distinct-set
count used by R-799.  It does not prove the centered four-row fusion, a
current-energy release, a sparse-candidate good-continuation theorem, or
multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r804_positive_block_subcube_packet_bridge_attack.md"

PINNED = {
    "r784_recursive_antidiagonal_depth_attack.md":
        "8746b8bebbb6fd756d4774fe19749e1b62f829297831ace51b0918ba889e2163",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(length: int) -> list[tuple[int, ...]]:
    return list(product((0, 1), repeat=length))


def concatenate(blocks: list[tuple[int, ...]]) -> tuple[int, ...]:
    return tuple(bit for block in blocks for bit in block)


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_expected_barycenter() -> None:
    # Two blocks of two coordinates.  Use a deliberately nonsymmetric
    # rational vector-valued leaf so equality is componentwise meaningful.
    words = bits(2)

    def leaf(word: tuple[int, ...]) -> tuple[Fraction, Fraction, Fraction]:
        value = sum((j + 2) * bit for j, bit in enumerate(word))
        return (Fraction(value), Fraction(value * value),
                Fraction((-1) ** sum(word) * (1 + value)))

    full = [Fraction(0), Fraction(0), Fraction(0)]
    for word in bits(4):
        for k, value in enumerate(leaf(word)):
            full[k] += value / 16

    laws: list[list[tuple[tuple[int, ...], tuple[int, ...]]]] = []
    complement_law = [(a, tuple(1 - x for x in a)) for a in words]
    distinct_law = [(a, b) for a in words for b in words if a != b]
    laws.extend((complement_law, distinct_law))

    for law in laws:
        expected = [Fraction(0), Fraction(0), Fraction(0)]
        total = len(law) ** 2 * 4
        for pair_1 in law:
            for pair_2 in law:
                pairs = (pair_1, pair_2)
                for selector in bits(2):
                    word = concatenate([
                        pairs[i][selector[i]] for i in range(2)
                    ])
                    for k, value in enumerate(leaf(word)):
                        expected[k] += value / total
        assert expected == full


def check_phase_probability_bound() -> None:
    # This saturates the algebraic inequality; probabilistic sharpness for
    # the non-strict event is approached by moving the low atom just below
    # delta/2.
    B = Fraction(7)
    delta = Fraction(2)
    p = delta / (2 * B - delta)
    expectation = p * B + (1 - p) * delta / 2
    assert expectation == delta
    assert 0 < p < 1


def time_of(word: tuple[int, ...], weights: tuple[int, ...]) -> int:
    return sum(bit * weight for bit, weight in zip(word, weights))


def check_affine_defect_and_complement_necessity() -> None:
    weights = (1, 3, 9, 27)
    block_ranges = ((0, 1), (2, 3))
    pairs = (
        ((0, 1), (1, 1)),       # arbitrary, not a complement
        ((1, 0), (0, 1)),       # complement
    )

    beta = 0
    generators: list[int] = []
    for indices, (a, b) in zip(block_ranges, pairs):
        local_weights = tuple(weights[j] for j in indices)
        qa = time_of(a, local_weights)
        qb = time_of(b, local_weights)
        beta += qa
        generators.append(qb - qa)
    total = sum(weights)
    G = sum(generators)
    defect = total - (2 * beta + G)

    for selector in bits(2):
        start = beta + sum(e * g for e, g in zip(selector, generators))
        mate = beta + sum((1 - e) * g
                          for e, g in zip(selector, generators))
        assert total - start == defect + mate
    assert defect != 0

    # Balanced uniqueness: for powers of three, numerical defect zero is
    # equivalent to coordinatewise complementarity.
    for a in bits(4):
        for b in bits(4):
            numerical_defect = sum(
                (1 - x - y) * weight
                for x, y, weight in zip(a, b, weights)
            )
            assert (numerical_defect == 0) == all(
                x + y == 1 for x, y in zip(a, b)
            )


def oriented_complement_generator(start: int, length: int,
                                    low_bits: tuple[int, ...]) -> tuple[int, int]:
    # The top a-bit is zero, so b=1-a gives positive orientation.
    a = low_bits + (0,)
    local_weights = tuple(3 ** (start + j) for j in range(length))
    q = time_of(a, local_weights)
    g = sum((1 - 2 * bit) * weight
            for bit, weight in zip(a, local_weights))
    return q, g


def check_ternary_dominance_parity_and_midpoint() -> None:
    for length in (2, 3, 4):
        previous_upper = 0
        beta = 0
        G = 0
        total = 0
        for block_index in range(4):
            start = block_index * length
            local_total = sum(3 ** (start + j) for j in range(length))
            candidates = [
                oriented_complement_generator(start, length, low)
                for low in bits(length - 1)
            ]
            min_g = min(g for _, g in candidates)
            max_g = max(g for _, g in candidates)
            assert min_g > 4 * previous_upper
            assert all(g % 2 == length % 2 for _, g in candidates)

            # Pick a nontrivial deterministic candidate and check base and
            # midpoint identities along the growing prefix.
            q, g = candidates[block_index % len(candidates)]
            assert 2 * q + g == local_total
            beta += q
            G += g
            total += local_total
            assert total == 2 * beta + G
            parity = total % 2
            assert parity == G % 2
            assert (total - parity) // 2 == beta + (G - parity) // 2

            # Every earlier oriented generator is bounded by the total
            # weight of its coordinates.
            previous_upper += max_g


def check_general_induced_superincrease() -> None:
    weights = [1]
    for _ in range(1, 9):
        weights.append(1 + 2 * sum(weights))
    blocks = ((0, 3), (1, 4, 5), (2, 6, 7, 8))
    previous_sum = 0
    generators: list[int] = []
    for indices in blocks:
        # Use all lower coefficients negatively and the highest positively,
        # the worst orientation for the lower bound.
        highest = max(indices)
        g = weights[highest] - sum(weights[j] for j in indices if j != highest)
        assert g > previous_sum
        generators.append(g)
        previous_sum += abs(g)
    subset_sums = {
        sum(e * g for e, g in zip(selector, generators))
        for selector in bits(len(generators))
    }
    assert len(subset_sums) == 2 ** len(generators)


def riesz_norm_squared_mod_three(generators: list[int]) -> Fraction:
    result = Fraction(1)
    for g in generators:
        result *= Fraction(1) if g % 3 == 0 else Fraction(1, 4)
    return result


def check_cube_root_torsion() -> None:
    # Arbitrary block pairs: at most the block containing coordinate zero
    # can have a nonzero residue modulo three.
    blocks = ((0, 4), (1, 5), (2, 6), (3, 7))
    weights = tuple(3 ** j for j in range(8))
    for choices in product(bits(2), repeat=len(blocks) * 2):
        generators = []
        for i, indices in enumerate(blocks):
            a = choices[2 * i]
            b = choices[2 * i + 1]
            local_weights = tuple(weights[j] for j in indices)
            generators.append(time_of(b, local_weights) -
                              time_of(a, local_weights))
        assert sum(g % 3 != 0 for g in generators) <= 1
        assert riesz_norm_squared_mod_three(generators) >= Fraction(1, 4)

    # Complement blocks have exactly one nondivisible generator.
    complement_generators = []
    for indices in blocks:
        a = tuple((j + len(indices)) % 2 for j in range(len(indices)))
        b = tuple(1 - x for x in a)
        local_weights = tuple(weights[j] for j in indices)
        complement_generators.append(time_of(b, local_weights) -
                                     time_of(a, local_weights))
    assert sum(g % 3 != 0 for g in complement_generators) == 1
    assert riesz_norm_squared_mod_three(complement_generators) == Fraction(1, 4)

    for count in range(2, 30):
        generators = [1] + [3 ** j for j in range(1, count)]
        # Real part of the character average tends to one; the exact number
        # of nontrivial summands remains one.
        assert sum(g % 3 != 0 for g in generators) == 1
        assert Fraction(count - 1, count) >= Fraction(1, 2)


def check_jensen_current_energy_firewall() -> None:
    words = bits(4)

    def leaf(word: tuple[int, ...]) -> Fraction:
        return Fraction(3 + sum((j + 1) * bit for j, bit in enumerate(word)))

    full = sum((leaf(word) for word in words), Fraction(0)) / len(words)
    block_words = bits(2)
    law = [(a, tuple(1 - x for x in a)) for a in block_words]
    means: list[Fraction] = []
    for pair_1 in law:
        for pair_2 in law:
            pairs = (pair_1, pair_2)
            mean = sum((
                leaf(concatenate([pairs[i][selector[i]] for i in range(2)]))
                for selector in bits(2)
            ), Fraction(0)) / 4
            means.append(mean)
    expected_mean = sum(means, Fraction(0)) / len(means)
    expected_square = sum((x * x for x in means), Fraction(0)) / len(means)
    assert expected_mean == full
    assert expected_square >= full * full


def check_distinct_difference_count() -> None:
    generators = (2, 11, 47, 191, 769, 3079)
    X = sorted({
        137 + sum(e * g for e, g in zip(selector, generators))
        for selector in bits(len(generators))
    })
    N = len(X)
    assert N == 2 ** len(generators)
    for lag in range(-100, 101):
        representations = sum(1 for x in X for y in X if x - y == lag)
        assert representations <= N
    for window in (0, 1, 5, 20, 100):
        near = sum(1 for x in X for y in X if abs(x - y) <= window)
        assert near <= (2 * window + 1) * N


def check_report_scope() -> None:
    text = REPORT.read_text().lower()
    required = (
        "e_(subcube) [subcube barycenter] = full inherited barycenter",
        "delta/(2b-delta)",
        "p(limsup_m e_m)",
        "delta+x_z(1-epsilon)",
        "iff b_i=1-a_i blockwise",
        "g_i>4sum_(h<i)g_h",
        "e_z ||b_z||_2^2 >= ||e_z b_z||_2^2",
        "primitive cube root",
        "g_block-subcube-current-energy-release",
        "g_complement-block-good-continuation",
        "open r-803",
        "global theorem;",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "g_block-subcube-current-energy-release;                         proved",
        "g_complement-block-good-continuation;                             proved",
        "global theorem;                                                   proved",
        "endpoint riesz contraction on ternary block generators\n+ -> probability of goodness tends to one;                        proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_expected_barycenter()
    check_phase_probability_bound()
    check_affine_defect_and_complement_necessity()
    check_ternary_dominance_parity_and_midpoint()
    check_general_induced_superincrease()
    check_cube_root_torsion()
    check_jensen_current_energy_firewall()
    check_distinct_difference_count()
    check_report_scope()
    print("R804 positive block-subcube bridge checks: OPEN")
    print("Certified: exact barycenter, typing, dominance, Jensen and torsion firewalls")
    print("Remaining: centered fusion plus current-energy or good-continuation release")


if __name__ == "__main__":
    main()

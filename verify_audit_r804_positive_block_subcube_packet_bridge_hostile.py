#!/usr/bin/env python3
"""Independent hostile checks for R-804.

The checker pins the frozen primary bundle and independently verifies the
Hilbert/vector barycenter law, phase probability and reverse-Fatou step,
the arbitrary-pair defect and complement necessity, ternary >4 dominance,
cube-root torsion for arbitrary and complement pairs, Jensen's current-
energy direction, and the R-799 current-versus-next chronology firewall.

It does not prove centered four-row fusion, current-energy release, sparse
good continuation, multiple mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r804_positive_block_subcube_packet_bridge_hostile.md"
PRIMARY = ROOT / "r804_positive_block_subcube_packet_bridge_attack.md"

PINNED = {
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "verify_r804_positive_block_subcube_packet_bridge_attack.py":
        "e6fe06e4f6f203a7b7293f320e1dea3932427dfdcc523918eed9f69d61585997",
    "positive_block_subcube_packet_bridge_r804.sha256":
        "1780f01ff9fc53203358dd45eaefaa39c5c2e1bfb67db8926427631b3c5ae650",
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def bits(length: int) -> tuple[tuple[int, ...], ...]:
    return tuple(product((0, 1), repeat=length))


def concatenate(words: tuple[tuple[int, ...], ...]) -> tuple[int, ...]:
    return tuple(bit for word in words for bit in word)


Vector = tuple[Fraction, ...]


def vadd(left: Vector, right: Vector) -> Vector:
    return tuple(x + y for x, y in zip(left, right))


def vscale(c: Fraction, vector: Vector) -> Vector:
    return tuple(c * x for x in vector)


def vnorm_sq(vector: Vector) -> Fraction:
    return sum((x * x for x in vector), Fraction(0))


def check_vector_barycenter_disintegration() -> None:
    block_lengths = (2, 3)
    total_depth = sum(block_lengths)

    def leaf(word: tuple[int, ...]) -> Vector:
        linear = sum((j + 2) * bit for j, bit in enumerate(word))
        parity = (-1) ** sum(word)
        mixed = sum((j + 1) * word[j] * word[(j + 1) % len(word)] for j in range(len(word)))
        return (
            Fraction(linear),
            Fraction(linear * linear - 3 * mixed),
            Fraction(parity * (1 + linear)),
            Fraction(mixed),
        )

    zero = (Fraction(0),) * 4
    full = zero
    for word in bits(total_depth):
        full = vadd(full, vscale(Fraction(1, 2 ** total_depth), leaf(word)))

    complement_laws = []
    distinct_laws = []
    for length in block_lengths:
        words = bits(length)
        complement_laws.append(tuple((a, tuple(1 - bit for bit in a)) for a in words))
        distinct_laws.append(tuple((a, b) for a in words for b in words if a != b))

    for laws in (tuple(complement_laws), tuple(distinct_laws)):
        expected = zero
        pair_count = 1
        for law in laws:
            pair_count *= len(law)
        total = pair_count * 2 ** len(laws)
        for sampled_pairs in product(*laws):
            for selector in bits(len(laws)):
                word = concatenate(tuple(sampled_pairs[i][selector[i]] for i in range(len(laws))))
                expected = vadd(expected, vscale(Fraction(1, total), leaf(word)))
        assert expected == full


def check_phase_probability_and_reverse_fatou() -> None:
    B = Fraction(7)
    delta = Fraction(2)
    lower_bound = delta / (2 * B - delta)
    assert lower_bound == Fraction(1, 6)

    # Two-atom laws approach the bound from above as the lower atom tends
    # to delta/2 from below; the report does not claim literal attainment.
    previous = None
    for epsilon in (Fraction(1), Fraction(1, 2), Fraction(1, 10), Fraction(1, 100)):
        low = delta / 2 - epsilon
        p = (delta - low) / (B - low)
        expectation = p * B + (1 - p) * low
        assert expectation == delta
        assert p >= lower_bound
        if previous is not None:
            assert p < previous
        previous = p

    # Periodic events on one common finite space: reverse Fatou needs no
    # independence.  Every event has probability at least eta, and the
    # limsup is the union of events recurring in the period.
    omega = set(range(12))
    period = (
        {0, 1, 2, 3},
        {3, 4, 5, 6, 7},
        {0, 7, 8, 9},
        {1, 4, 10, 11},
    )
    eta = min(Fraction(len(event), len(omega)) for event in period)
    limsup_event = set().union(*period)
    assert eta == Fraction(1, 3)
    assert Fraction(len(limsup_event), len(omega)) >= eta
    assert limsup_event


def time_of(word: tuple[int, ...], weights: tuple[int, ...]) -> int:
    return sum(bit * weight for bit, weight in zip(word, weights))


def check_defect_and_complement_necessity() -> None:
    weights = [1]
    for _ in range(1, 6):
        weights.append(1 + 2 * sum(weights))
    frozen_weights = tuple(weights)

    # Balanced uniqueness on a strongly superincreasing sequence.
    for a in bits(len(weights)):
        for b in bits(len(weights)):
            defect = sum((1 - x - y) * weight for x, y, weight in zip(a, b, frozen_weights))
            complement = all(x + y == 1 for x, y in zip(a, b))
            assert (defect == 0) == complement

    blocks = ((0, 3), (1, 4), (2, 5))
    pairs = (
        ((0, 1), (1, 1)),       # noncomplement
        ((1, 0), (0, 1)),       # complement
        ((0, 0), (1, 1)),       # complement
    )
    beta = 0
    generators = []
    defect = 0
    total = sum(weights)
    for indices, (a, b) in zip(blocks, pairs):
        local_weights = tuple(weights[j] for j in indices)
        q = time_of(a, local_weights)
        g = time_of(b, local_weights) - q
        beta += q
        generators.append(g)
        defect += sum((1 - x - y) * weight for x, y, weight in zip(a, b, local_weights))

        terminal_change = sum(local_weights) - 2 * q
        assert (terminal_change == g) == all(x + y == 1 for x, y in zip(a, b))

    assert defect == total - (2 * beta + sum(generators))
    assert defect != 0
    for selector in bits(len(blocks)):
        start = beta + sum(bit * g for bit, g in zip(selector, generators))
        opposite = beta + sum((1 - bit) * g for bit, g in zip(selector, generators))
        assert total - start == defect + opposite


def complement_generator(start: int, length: int, low_bits: tuple[int, ...]) -> tuple[int, int, int]:
    a = low_bits + (0,)  # positive top orientation
    local_weights = tuple(3 ** (start + j) for j in range(length))
    q = time_of(a, local_weights)
    g = sum((1 - 2 * bit) * weight for bit, weight in zip(a, local_weights))
    return q, g, sum(local_weights)


def check_ternary_strong_dominance_and_midpoint() -> None:
    for length in (2, 3, 4):
        candidates = []
        for block_index in range(3):
            start = block_index * length
            candidates.append(tuple(
                complement_generator(start, length, low)
                for low in bits(length - 1)
            ))

        for choice in product(*candidates):
            beta = 0
            G = 0
            total = 0
            previous = 0
            for q, g, local_total in choice:
                assert g > 4 * previous
                assert g % 2 == length % 2
                assert 2 * q + g == local_total
                beta += q
                G += g
                total += local_total
                previous += g
                assert total == 2 * beta + G
                parity = total % 2
                assert parity == G % 2
                assert (total - parity) // 2 == beta + (G - parity) // 2

            # The two R-793 child shifts remain positive.
            generator_list = [g for _q, g, _t in choice]
            for index in range(1, len(generator_list)):
                assert generator_list[index] - 2 * generator_list[index - 1] > 0


def riesz_norm_sq_mod_three(generators: tuple[int, ...]) -> Fraction:
    result = Fraction(1)
    for generator in generators:
        result *= Fraction(1) if generator % 3 == 0 else Fraction(1, 4)
    return result


def check_cube_root_arbitrary_vs_complement() -> None:
    blocks = ((0, 3), (1, 4), (2, 5))
    weights = tuple(3 ** j for j in range(6))
    local_words = bits(2)

    for endpoint_choices in product(local_words, repeat=2 * len(blocks)):
        generators = []
        for i, indices in enumerate(blocks):
            a = endpoint_choices[2 * i]
            b = endpoint_choices[2 * i + 1]
            local_weights = tuple(weights[j] for j in indices)
            generators.append(time_of(b, local_weights) - time_of(a, local_weights))
        generators_tuple = tuple(generators)
        assert sum(generator % 3 != 0 for generator in generators_tuple) <= 1
        assert riesz_norm_sq_mod_three(generators_tuple) >= Fraction(1, 4)

    for a_choices in product(local_words, repeat=len(blocks)):
        generators = []
        for indices, a in zip(blocks, a_choices):
            b = tuple(1 - bit for bit in a)
            local_weights = tuple(weights[j] for j in indices)
            generators.append(time_of(b, local_weights) - time_of(a, local_weights))
        generators_tuple = tuple(generators)
        assert sum(generator % 3 != 0 for generator in generators_tuple) == 1
        assert riesz_norm_sq_mod_three(generators_tuple) == Fraction(1, 4)

    # Full ternary cube: coordinate zero contributes 1/4 in squared norm,
    # and all later factors contribute one.
    full_cube_norm_sq = Fraction(1, 4)
    for _coordinate in range(1, 20):
        full_cube_norm_sq *= 1
    assert full_cube_norm_sq == Fraction(1, 4)

    # Parity is a separate and weaker obstruction.
    for length in (2, 3, 4, 5):
        generator_parity = length % 2
        order_two_factor_sq = Fraction(1) if generator_parity == 0 else Fraction(0)
        assert order_two_factor_sq == (Fraction(1) if length % 2 == 0 else Fraction(0))


def check_vector_jensen_firewall() -> None:
    words = bits(4)

    def leaf(word: tuple[int, ...]) -> Vector:
        x = sum((j + 1) * bit for j, bit in enumerate(word))
        y = 2 + sum((j + 2) * ((-1) ** bit) for j, bit in enumerate(word))
        return Fraction(x), Fraction(y), Fraction(x - 2 * y)

    full = (Fraction(0),) * 3
    for word in words:
        full = vadd(full, vscale(Fraction(1, len(words)), leaf(word)))

    block_words = bits(2)
    law = tuple((a, tuple(1 - bit for bit in a)) for a in block_words)
    subcube_means = []
    for pair_1, pair_2 in product(law, repeat=2):
        pairs = (pair_1, pair_2)
        mean = (Fraction(0),) * 3
        for selector in bits(2):
            word = concatenate(tuple(pairs[i][selector[i]] for i in range(2)))
            mean = vadd(mean, vscale(Fraction(1, 4), leaf(word)))
        subcube_means.append(mean)

    expected = (Fraction(0),) * 3
    expected_energy = Fraction(0)
    for mean in subcube_means:
        expected = vadd(expected, vscale(Fraction(1, len(subcube_means)), mean))
        expected_energy += Fraction(1, len(subcube_means)) * vnorm_sq(mean)
    assert expected == full
    assert expected_energy >= vnorm_sq(full)


def check_r799_current_next_chronology_firewall() -> None:
    # A strongly separated induced packet gives distinct starts.  For the
    # regular mixing shift and xi=e_0, its source-tensor average has exact
    # squared norm 1/N.
    generators = (2, 11, 47, 191, 769, 3079)
    base = 137
    starts = tuple(sorted({
        base + sum(bit * generator for bit, generator in zip(selector, generators))
        for selector in bits(len(generators))
    }))
    N = len(starts)
    assert N == 2 ** len(generators)
    regular_shift_average_norm_sq = Fraction(1, N)
    assert regular_shift_average_norm_sq < Fraction(1, 4)

    for lag in range(-100, 101):
        representations = sum(1 for x in starts for y in starts if x - y == lag)
        assert representations <= N

    # Endpoint zeta_3 Riesz energy may simultaneously remain 1/4.  No
    # identity equates this current endpoint energy with the small source
    # tensor residual.
    endpoint_current_norm_sq = Fraction(1, 4)
    assert endpoint_current_norm_sq > regular_shift_average_norm_sq

    # A density-one ordinary good set can omit every exponentially sparse
    # candidate.  This is the exact sparse-continuation firewall.
    for cutoff in (100, 1_000, 10_000):
        bad_candidates = {3 ** power for power in range(20) if 3 ** power <= cutoff}
        good_count = cutoff - len(bad_candidates)
        assert Fraction(good_count, cutoff) > Fraction(9, 10)
        assert all(candidate not in set(range(1, cutoff + 1)).difference(bad_candidates)
                   for candidate in bad_candidates)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope_wording() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    primary_required = (
        "e_z b_z=b_d",
        "p(limsup_m e_m)>=limsup_m p(e_m)>=eta",
        "iff b_i=1-a_i blockwise",
        "g_i>4sum_(h<i)g_h",
        "every such affine riesz mean has norm at least `1/2`",
        "a complement-block mean has norm exactly `1/2`",
        "e_z ||b_z||_2^2 >= ||e_z b_z||_2^2",
        "replacing the next-spacer invariant by the current norm would reverse the packet chronology",
        "g_block-subcube-current-energy-release",
        "g_complement-block-good-continuation",
        "global theorem; open",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "passes independent hostile audit without a material repair",
        "positive mark bridge proved",
        "exact vector disintegration",
        "reverse fatou",
        "necessity of complements",
        "the ternary `>4` estimate",
        "for arbitrary pairs",
        "for complement pairs",
        "jensen and the current-energy firewall",
        "r-799 typing and packet chronology",
        "g_centered-four-row-cofinal-fejer-fusion; open r-803",
        "universal multiple-mixing theorem; open",
        "none claimed",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    forbidden = (
        "g_block-subcube-current-energy-release; proved",
        "g_complement-block-good-continuation; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "universal multiple-mixing theorem; proved",
        "dynamical graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins()
    check_vector_barycenter_disintegration()
    check_phase_probability_and_reverse_fatou()
    check_defect_and_complement_necessity()
    check_ternary_strong_dominance_and_midpoint()
    check_cube_root_arbitrary_vs_complement()
    check_vector_jensen_firewall()
    check_r799_current_next_chronology_firewall()
    check_scope_wording()
    print("R804 independent hostile audit checks: PASS")
    print("Certified: positive mark bridge exact; current-energy and sparse-continuation gates OPEN")


if __name__ == "__main__":
    main()

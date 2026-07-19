#!/usr/bin/env python3
"""Exact finite checks for R-815.

The checker verifies the positive noisy-parity PI law, strict process-face
products, the exact conditional Walsh channel, the R-810 fiber-covariance
response constants, conditional-variance defect, current-time chronology,
the hard endpoint, and finite truncations of the nonattained norm-one
palette construction.  It also pins the frozen inputs and report scope.

It does not prove current graph saturation, norm attainment, a literal
graph-origin realization, the zero-entropy PID/perfect-secret frontier, or
multiple mixing.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r815_hard_response_equality_pid_frontier_attack.md"

PINNED = {
    "r791_carre_du_champ_multiplicative_domain_attack.md":
        "d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
    "translation_secret_network_r658.md":
        "2b587266dd671b0005d24921365fb3829ffbe1ac95f5b76274ae7f0ea4e90f52",
    "all_cut_tail_square_function_r597.md":
        "da0496cc76f8c594c08719b029c60e1884a2cc2913923dec093e8b170f7690e0",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def one_time_law(role_count: int, rho: F):
    """Return ((source, remotes), exact probability) for (3.1)."""
    denominator = 2 ** (role_count + 1)
    law = []
    for source in (-1, 1):
        for remotes in product((-1, 1), repeat=role_count):
            interaction = source * sign_product(remotes)
            probability = (F(1) + rho * interaction) / denominator
            law.append(((source, remotes), probability))
    return tuple(law)


def strict_subsets(size: int):
    return tuple(
        subset
        for subset_size in range(size)
        for subset in combinations(range(size), subset_size)
    )


def check_positive_proper_faces() -> None:
    for role_count in (2, 3, 4):
        for rho in (F(1, 7), F(1, 2), F(5, 6)):
            law = one_time_law(role_count, rho)
            assert sum((weight for _, weight in law), F(0)) == 1
            assert min(weight for _, weight in law) \
                == (F(1) - rho) / 2 ** (role_count + 1) > 0

            # Coordinates are numbered source=0, remotes=1,...,s.
            for subset in strict_subsets(role_count + 1):
                marginal = defaultdict(F)
                for (source, remotes), weight in law:
                    coordinates = (source,) + remotes
                    key = tuple(coordinates[index] for index in subset)
                    marginal[key] += weight
                assert len(marginal) == 2 ** len(subset)
                assert set(marginal.values()) == {F(1, 2 ** len(subset))}


def process_block_law(role_count: int, time_count: int, rho: F):
    """Enumerate a finite iid time block, grouped into role processes."""
    letter_law = one_time_law(role_count, rho)
    output = []
    for letters in product(letter_law, repeat=time_count):
        states = [entry[0] for entry in letters]
        weight = sign_product(entry[1] for entry in letters)
        source = tuple(state[0] for state in states)
        remotes = tuple(
            tuple(state[1][role] for state in states)
            for role in range(role_count)
        )
        output.append(((source,) + remotes, weight))
    return tuple(output)


def check_process_faces() -> None:
    role_count = 3
    time_count = 2
    law = process_block_law(role_count, time_count, F(3, 5))
    assert sum((weight for _, weight in law), F(0)) == 1
    for subset in strict_subsets(role_count + 1):
        marginal = defaultdict(F)
        for processes, weight in law:
            key = tuple(processes[index] for index in subset)
            marginal[key] += weight
        expected_count = 2 ** (time_count * len(subset))
        assert len(marginal) == expected_count
        assert set(marginal.values()) == {F(1, expected_count)}


def conditional_remote_expectation(role_count: int, rho: F, source: int,
                                   observable) -> F:
    law = one_time_law(role_count, rho)
    numerator = sum(
        (weight * observable(remotes)
         for (actual_source, remotes), weight in law
         if actual_source == source),
        F(0),
    )
    # The source marginal is fair.
    return 2 * numerator


def walsh(remotes: tuple[int, ...], subset: tuple[int, ...]) -> int:
    return sign_product(remotes[index] for index in subset)


def check_conditional_walsh_channel() -> None:
    for role_count in (2, 3, 4):
        full = tuple(range(role_count))
        for rho in (F(1, 4), F(2, 3), F(9, 10)):
            for subset in tuple(
                combination
                for size in range(role_count + 1)
                for combination in combinations(range(role_count), size)
            ):
                for source in (-1, 1):
                    actual = conditional_remote_expectation(
                        role_count, rho, source,
                        lambda remotes, subset=subset: walsh(remotes, subset),
                    )
                    if not subset:
                        expected = F(1)
                    elif subset == full:
                        expected = rho * source
                    else:
                        expected = F(0)
                    assert actual == expected

            # Walsh images are orthogonal and only the full character has
            # nonzero centered squared norm rho^2.
            centered_image_norms = []
            for size in range(1, role_count + 1):
                for subset in combinations(range(role_count), size):
                    values = tuple(
                        conditional_remote_expectation(
                            role_count, rho, source,
                            lambda remotes, subset=subset:
                                walsh(remotes, subset),
                        )
                        for source in (-1, 1)
                    )
                    centered_image_norms.append(
                        sum((value * value for value in values), F(0)) / 2
                    )
            assert max(centered_image_norms) == rho * rho


def check_process_walsh_multipliers() -> None:
    role_count = 3
    time_count = 2
    rho = F(3, 4)
    law = process_block_law(role_count, time_count, rho)

    source_fibers = defaultdict(list)
    for processes, weight in law:
        source_fibers[processes[0]].append((processes[1:], weight))

    bit_positions = tuple(
        (role, time)
        for role in range(role_count)
        for time in range(time_count)
    )
    for mask in range(1 << len(bit_positions)):
        selected = {
            bit_positions[index]
            for index in range(len(bit_positions))
            if (mask >> index) & 1
        }
        full_times = tuple(
            time
            for time in range(time_count)
            if all((role, time) in selected for role in range(role_count))
        )
        survives = all(
            sum((role, time) in selected for role in range(role_count))
            in (0, role_count)
            for time in range(time_count)
        )

        for source, fiber in source_fibers.items():
            source_probability = sum((weight for _, weight in fiber), F(0))
            assert source_probability == F(1, 2 ** time_count)
            numerator = F(0)
            for remotes, weight in fiber:
                value = sign_product(
                    remotes[role][time] for role, time in selected
                )
                numerator += weight * value
            actual = numerator / source_probability
            expected = (
                rho ** len(full_times)
                * sign_product(source[time] for time in full_times)
                if survives else F(0)
            )
            assert actual == expected


def check_r810_covariance_and_defect() -> None:
    role_count = 4
    rho = F(5, 8)
    split = (0, 2)
    complement = tuple(index for index in range(role_count)
                       if index not in split)
    full = tuple(range(role_count))

    for source in (-1, 1):
        qf = conditional_remote_expectation(
            role_count, rho, source,
            lambda remotes: walsh(remotes, split),
        )
        qg = conditional_remote_expectation(
            role_count, rho, source,
            lambda remotes: walsh(remotes, complement),
        )
        qfg = conditional_remote_expectation(
            role_count, rho, source,
            lambda remotes: walsh(remotes, full),
        )
        assert qf == qg == 0
        assert qfg == rho * source

    # B=rho*U, the unit marked response is rho and its energy is rho^2.
    marked_response = sum((F(source * (rho * source), 2)
                           for source in (-1, 1)), F(0))
    energy = sum((F((rho * source) ** 2, 2)
                  for source in (-1, 1)), F(0))
    assert marked_response == rho
    assert energy == rho * rho

    # For H^2=1, Gamma_Q(H)=Q1-|QH|^2=1-rho^2 pointwise.
    gamma = F(1) - rho * rho
    assert gamma > 0
    assert gamma + energy == 1


def check_current_chronology() -> None:
    # Split roles across two different times.  At each time a strict remote
    # face remains, so conditional expectation is zero unless the times
    # coincide.
    role_count = 3
    time_count = 3
    rho = F(2, 3)
    split = (0,)
    complement = (1, 2)
    law = process_block_law(role_count, time_count, rho)
    fibers = defaultdict(list)
    for processes, weight in law:
        fibers[processes[0]].append((processes[1:], weight))

    def response(source, first_time: int, second_time: int) -> F:
        fiber = fibers[source]
        source_probability = sum((weight for _, weight in fiber), F(0))
        numerator = F(0)
        for remotes, weight in fiber:
            first = sign_product(remotes[role][first_time] for role in split)
            second = sign_product(remotes[role][second_time]
                                  for role in complement)
            numerator += weight * first * second
        return numerator / source_probability

    for source in fibers:
        for first_time in range(time_count):
            for second_time in range(time_count):
                actual = response(source, first_time, second_time)
                expected = rho * source[first_time] \
                    if first_time == second_time else F(0)
                assert actual == expected

    # Current pairing x with C-x has a single midpoint among three leaves.
    total = 2
    leaves = tuple(range(3))
    midpoint = 1
    for source in fibers:
        average = sum((response(source, x, total - x) for x in leaves), F(0)) \
            / len(leaves)
        assert average == rho * source[midpoint] / len(leaves)
    marked_average = sum(
        (F(source[midpoint], 2 ** time_count)
         * (rho * source[midpoint] / len(leaves))
         for source in fibers),
        F(0),
    )
    assert marked_average == rho / len(leaves)


def check_hard_endpoint() -> None:
    role_count = 3
    law = one_time_law(role_count, F(1))
    positive = [(state, weight) for state, weight in law if weight > 0]
    zero = [(state, weight) for state, weight in law if weight == 0]
    assert len(positive) == len(zero) == 2 ** role_count
    for (source, remotes), weight in positive:
        assert source == sign_product(remotes)
        assert weight == F(1, 2 ** role_count)

    # Strict faces remain product even though full support is lost.
    for subset in strict_subsets(role_count + 1):
        marginal = defaultdict(F)
        for (source, remotes), weight in law:
            coordinates = (source,) + remotes
            marginal[tuple(coordinates[index] for index in subset)] += weight
        assert set(marginal.values()) == {F(1, 2 ** len(subset))}

    for source in (-1, 1):
        qh = conditional_remote_expectation(
            role_count, F(1), source, sign_product
        )
        assert qh == source


def check_nonattained_norm_one_truncations() -> None:
    # Finite truncations have exact norm rho_K<1.  These norms increase to
    # one, while every nonconstant Walsh multiplier remains strictly below
    # one.  This is the finite certificate behind Section 4.
    rhos = tuple(F(2 ** index - 1, 2 ** index) for index in range(1, 10))
    previous = F(0)
    for length in range(1, len(rhos) + 1):
        palette = rhos[:length]
        operator_norm = max(palette)
        assert operator_norm > previous
        assert operator_norm < 1
        assert F(1) - operator_norm == F(1, 2 ** length)
        previous = operator_norm

        multipliers = []
        for mask in range(1, 1 << length):
            multiplier = sign_product(
                palette[index]
                for index in range(length)
                if (mask >> index) & 1
            )
            multipliers.append(multiplier)
            assert multiplier < 1
            assert F(1) - multiplier * multiplier > 0
        assert max(multipliers) == operator_norm

    # A concrete nonzero finite Walsh expansion has strictly positive total
    # defect even when concentrated on the highest-response coordinates.
    coefficients = tuple(F(1, index + 2) for index in range(len(rhos)))
    defect = sum(
        coefficient * coefficient * (F(1) - rho * rho)
        for coefficient, rho in zip(coefficients, rhos)
    )
    assert defect > 0


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "a persistent current response is not hard markov equality",
        "only the second statement gives a deterministic common variable",
        "g_current-hard-saturation",
        "g_hard-mode-attainment",
        "attained equality is deterministic common data",
        "||q p_top||=rho",
        "c=rho u",
        "int gamma_q(h_0)=1-rho^2",
        "norm one can still have no equality vector",
        "md(q)=c1",
        "the hard endpoint and the r-487 frontier",
        "after the licensed least-order pinsker localization",
        "response at most `rho/n`",
        "they are not limits of the licensed separated graph rows",
        "not currently an available contradiction",
        "no theorem claim is made",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "nonzero marked current response -> ||q p_top||=1; proved",
        "||q p_top||=1 -> attained equality / nontrivial md; proved",
        "mixing zero-entropy multiplicative top factor -> contradiction; proved",
        "the noisy parity joining is a graph-origin counterexample",
        "g_current-hard-saturation; proved",
        "g_hard-mode-attainment; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_positive_proper_faces()
    check_process_faces()
    check_conditional_walsh_channel()
    check_process_walsh_multipliers()
    check_r810_covariance_and_defect()
    check_current_chronology()
    check_hard_endpoint()
    check_nonattained_norm_one_truncations()
    check_report_scope()
    print("R-815 exact finite checks: PASS")


if __name__ == "__main__":
    main()

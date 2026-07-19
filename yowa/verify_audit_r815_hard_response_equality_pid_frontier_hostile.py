#!/usr/bin/env python3
"""Independent exact checks for the hostile R-815 audit.

Pins the frozen primary bundle and checks the noisy proper-independent law,
the complete finite-process Walsh channel and top norm, the R-810 covariance
constants, scalar-MD defect, countable-palette norm/nonattainment shadows,
the hard deterministic endpoint, the rho/N packet chronology, R-487 scope,
and audit-report scope.  It proves neither open origin-sensitive gate.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r815_hard_response_equality_pid_frontier_hostile.md"

PINNED = {
    "r815_hard_response_equality_pid_frontier_attack.md":
        "cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726",
    "verify_r815_hard_response_equality_pid_frontier_attack.py":
        "53e0b118bc0af51b4e3336852cbce514ef8281acdfe87546ec28b7eee317fd83",
    "hard_response_equality_pid_frontier_r815.sha256":
        "68c1a3be288b69b3177b2a1b07d4c2a72cc2c3e4254a798dc82943b43b905ff3",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def sign_product(values) -> int | F:
    answer: int | F = 1
    for value in values:
        answer *= value
    return answer


def one_time_law(role_count: int, rho: F):
    denominator = 2 ** (role_count + 1)
    output = []
    for source in (-1, 1):
        for remotes in product((-1, 1), repeat=role_count):
            interaction = source * sign_product(remotes)
            output.append(((source, remotes),
                           (F(1) + rho * interaction) / denominator))
    return tuple(output)


def strict_subsets(size: int):
    return tuple(subset for length in range(size)
                 for subset in combinations(range(size), length))


def check_noisy_law_and_faces() -> None:
    for roles in (2, 3, 4):
        for rho in (F(1, 5), F(2, 3), F(9, 10)):
            law = one_time_law(roles, rho)
            assert sum((weight for _state, weight in law), F(0)) == 1
            assert min(weight for _state, weight in law) \
                == (1 - rho) / 2 ** (roles + 1) > 0
            for face in strict_subsets(roles + 1):
                marginal = defaultdict(F)
                for (source, remotes), weight in law:
                    state = (source,) + remotes
                    marginal[tuple(state[index] for index in face)] += weight
                assert len(marginal) == 2 ** len(face)
                assert set(marginal.values()) == {F(1, 2 ** len(face))}


def process_law(role_count: int, time_count: int, rho: F):
    letters = one_time_law(role_count, rho)
    output = []
    for block in product(letters, repeat=time_count):
        states = tuple(entry[0] for entry in block)
        weight = sign_product(entry[1] for entry in block)
        source = tuple(state[0] for state in states)
        remotes = tuple(tuple(state[1][role] for state in states)
                        for role in range(role_count))
        output.append(((source, remotes), weight))
    return tuple(output)


def remote_character(remotes, selected: frozenset[tuple[int, int]]) -> int:
    return int(sign_product(remotes[role][time]
                            for role, time in selected))


def source_character(source, times: tuple[int, ...]) -> int:
    return int(sign_product(source[time] for time in times))


def check_complete_walsh_channel_and_top_norm() -> None:
    roles = 3
    times = 2
    rho = F(3, 5)
    law = process_law(roles, times, rho)
    fibers = defaultdict(list)
    for (source, remotes), weight in law:
        fibers[source].append((remotes, weight))
    positions = tuple((role, time) for role in range(roles)
                      for time in range(times))

    surviving_keys = {}
    top_ratios = []
    centered_ratios = []
    for mask in range(1, 1 << len(positions)):
        selected = frozenset(positions[index]
                             for index in range(len(positions))
                             if (mask >> index) & 1)
        used_roles = {role for role, _time in selected}
        is_top = len(used_roles) == roles
        full_times = tuple(time for time in range(times)
                           if all((role, time) in selected
                                  for role in range(roles)))
        survives = all(sum((role, time) in selected for role in range(roles))
                       in (0, roles) for time in range(times))

        image = {}
        for source, fiber in fibers.items():
            source_mass = sum((weight for _remote, weight in fiber), F(0))
            numerator = sum((weight * remote_character(remotes, selected)
                             for remotes, weight in fiber), F(0))
            image[source] = numerator / source_mass
            expected = (rho ** len(full_times)
                        * source_character(source, full_times)) \
                if survives else F(0)
            assert image[source] == expected

        image_norm_sq = sum((value * value for value in image.values()), F(0)) \
            / len(image)
        ratio = image_norm_sq  # every nonconstant Walsh input has norm one
        centered_ratios.append(ratio)
        if is_top:
            top_ratios.append(ratio)
        if survives:
            key = full_times
            assert key not in surviving_keys  # orthogonal/injective images
            surviving_keys[key] = selected

    assert max(centered_ratios) == rho**2
    assert max(top_ratios) == rho**2
    assert any(selected == frozenset((role, 0) for role in range(roles))
               for selected in surviving_keys.values())

    # A strict centered operator norm makes every nonconstant L2 equality
    # impossible, hence the multiplicative domain is scalar.
    coefficients = tuple(F(index + 1, 17) for index in range(7))
    input_norm = sum((coefficient**2 for coefficient in coefficients), F(0))
    worst_output_norm = rho**2 * input_norm
    assert worst_output_norm < input_norm


def conditional_one_time(role_count: int, rho: F, source: int, observable) -> F:
    numerator = sum((weight * observable(remotes)
                     for (actual_source, remotes), weight
                     in one_time_law(role_count, rho)
                     if actual_source == source), F(0))
    return 2 * numerator


def check_covariance_constants() -> None:
    roles = 4
    rho = F(5, 8)
    split = (0, 2)
    complement = (1, 3)
    for source in (-1, 1):
        qf = conditional_one_time(
            roles, rho, source,
            lambda remote: sign_product(remote[index] for index in split),
        )
        qg = conditional_one_time(
            roles, rho, source,
            lambda remote: sign_product(remote[index] for index in complement),
        )
        qfg = conditional_one_time(roles, rho, source, sign_product)
        assert qf == qg == 0
        assert qfg == rho * source
    response = sum((F(source * (rho * source), 2)
                    for source in (-1, 1)), F(0))
    energy = sum((F((rho * source)**2, 2)
                  for source in (-1, 1)), F(0))
    assert response == rho
    assert energy == rho**2
    assert (1 - rho**2) + energy == 1


def check_palette_norm_one_without_attainment() -> None:
    rhos = tuple(F(2**index - 1, 2**index) for index in range(1, 15))
    for length in range(1, len(rhos) + 1):
        palette = rhos[:length]
        finite_norm = max(palette)
        assert finite_norm == 1 - F(1, 2**length) < 1
        multipliers = []
        for mask in range(1, 1 << min(length, 10)):
            multiplier = sign_product(palette[index]
                                      for index in range(min(length, 10))
                                      if (mask >> index) & 1)
            multipliers.append(multiplier)
            assert multiplier < 1
        assert max(multipliers) == max(palette[:min(length, 10)])
    assert 1 - rhos[-1] < F(1, 10_000)

    # Every concrete nonzero l2 coefficient sequence has positive defect;
    # this finite head plus an explicit positive coefficient already forces
    # strict loss, independently of how small later defects become.
    coefficients = tuple(F(1, index + 2) for index in range(len(rhos)))
    defects = tuple(coefficient**2 * (1 - rho**2)
                    for coefficient, rho in zip(coefficients, rhos))
    assert all(defect > 0 for defect in defects)
    assert sum(defects, F(0)) > 0


def check_hard_secret_endpoint() -> None:
    roles = 3
    law = one_time_law(roles, F(1))
    positive = tuple((state, weight) for state, weight in law if weight > 0)
    zero = tuple((state, weight) for state, weight in law if weight == 0)
    assert len(positive) == len(zero) == 2**roles
    for (source, remotes), weight in positive:
        assert source == sign_product(remotes)
        assert weight == F(1, 2**roles)
    for face in strict_subsets(roles + 1):
        marginal = defaultdict(F)
        for (source, remotes), weight in law:
            state = (source,) + remotes
            marginal[tuple(state[index] for index in face)] += weight
        assert set(marginal.values()) == {F(1, 2**len(face))}


def check_packet_chronology_bound() -> None:
    roles = 3
    times = 3
    rho = F(2, 3)
    split = (0,)
    complement = (1, 2)
    law = process_law(roles, times, rho)
    fibers = defaultdict(list)
    for (source, remotes), weight in law:
        fibers[source].append((remotes, weight))

    def response(source, first_time: int, second_time: int) -> F:
        fiber = fibers[source]
        mass = sum((weight for _remote, weight in fiber), F(0))
        numerator = F(0)
        for remotes, weight in fiber:
            first = sign_product(remotes[role][first_time] for role in split)
            second = sign_product(remotes[role][second_time]
                                  for role in complement)
            numerator += weight * first * second
        return numerator / mass

    total = times - 1
    leaves = tuple(range(times))
    midpoint = total // 2
    assert sum(2 * leaf == total for leaf in leaves) == 1
    for source in fibers:
        for first in leaves:
            for second in leaves:
                expected = rho * source[first] if first == second else F(0)
                assert response(source, first, second) == expected
        packet = sum((response(source, x, total - x) for x in leaves), F(0)) \
            / len(leaves)
        assert packet == rho * source[midpoint] / len(leaves)
    marked = sum((F(source[midpoint], 2**times)
                  * rho * source[midpoint] / len(leaves)
                  for source in fibers), F(0))
    assert marked == rho / len(leaves)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_r487_and_audit_scope() -> None:
    r487 = normalized(ROOT / "zero_entropy_secret_factor_r487.md")
    for phrase in (
        "h(s)<=h(t)",
        "a cross-splicing argument",
        "literally ryzhikov's open question 10",
        "the unrestricted mixing problem is not closed",
        "multiplicative top subalgebra",
    ):
        assert phrase in r487, phrase

    text = normalized(REPORT)
    required = (
        "**pass / hard saturation and attainment remain open.**",
        "complete walsh diagonalization of q",
        "||q||_(l2_0->l2_0)=||q p_top||=rho",
        "md(q)=c1",
        "countable palette: norm one without attainment",
        "approximate modes `h_(k,0)` escape",
        "attained equality and deterministic common data",
        "does **not** append \"contradiction\"",
        "rho/n",
        "not licensed separated graph clusters",
        "g_current-hard-saturation; open",
        "g_hard-mode-attainment; open",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "g_current-hard-saturation; proved",
        "g_hard-mode-attainment; proved",
        "unrestricted r-487/pid perfect-secret frontier; proved",
        "multiple mixing theorem; proved",
        "noisy parity is a graph counterexample",
        "material flaw requiring primary repair; found",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_noisy_law_and_faces()
    check_complete_walsh_channel_and_top_norm()
    check_covariance_constants()
    check_palette_norm_one_without_attainment()
    check_hard_secret_endpoint()
    check_packet_chronology_bound()
    check_r487_and_audit_scope()
    print("Hostile audit R-815: PASS / hard saturation and attainment OPEN")


if __name__ == "__main__":
    main()

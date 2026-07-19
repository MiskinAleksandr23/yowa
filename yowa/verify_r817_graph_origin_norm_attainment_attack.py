#!/usr/bin/env python3
"""Exact finite checks for R-817.

The checker verifies the finite Hoeffding square lift on noisy parity blocks,
the hard-core adjacent-swap permutation identities, strict role-face products
for a finite swap block, the majority boundary estimate, the independent
marked noisy lane, and the frozen report inputs.

It does not prove the missing same-sequence average-Gamma release, realize
the firewall as a scalar-power graph cluster, solve the R-487/PID frontier,
or prove multiple mixing.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r817_graph_origin_norm_attainment_attack.md"

PINNED = {
    "r791_carre_du_champ_multiplicative_domain_attack.md":
        "d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e",
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "r813_finite_color_cluster_ergodicity_direct_attack.md":
        "514c42ffc007d4ba8cb5f93ed350b30ff52eb91cf12e8cd4f438c4fc7926b530",
    "r815_hard_response_equality_pid_frontier_attack.md":
        "cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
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


def strict_subsets(size: int):
    return tuple(
        subset
        for subset_size in range(size)
        for subset in combinations(range(size), subset_size)
    )


def cyclic_hard_core_patterns(length: int):
    return tuple(
        bits for bits in product((0, 1), repeat=length)
        if all(not (bits[t] and bits[(t + 1) % length])
               for t in range(length))
    )


def swap_permutation(bits: tuple[int, ...]) -> tuple[int, ...]:
    """Permutation of a cyclic site block, with bit t marking edge t,t+1."""
    length = len(bits)
    answer = []
    for t in range(length):
        if bits[t]:
            answer.append((t + 1) % length)
        elif bits[(t - 1) % length]:
            answer.append((t - 1) % length)
        else:
            answer.append(t)
    return tuple(answer)


def check_hard_core_permutations() -> None:
    for length in range(3, 10):
        patterns = cyclic_hard_core_patterns(length)
        assert patterns
        for bits in patterns:
            pi = swap_permutation(bits)
            assert sorted(pi) == list(range(length))
            assert all(pi[pi[t]] == t for t in range(length))
            assert all(
                (pi[t] - t) % length in (0, 1, length - 1)
                for t in range(length)
            )

        # The support contains the all-zero pattern and every singleton
        # adjacent transposition, the local generators used in the proof.
        assert (0,) * length in patterns
        for edge in range(length):
            singleton = tuple(int(t == edge) for t in range(length))
            assert singleton in patterns


def check_finite_swap_proper_faces() -> None:
    """Enumerate a one-lane finite cyclic PI block exactly."""
    role_count = 3
    time_count = 3
    patterns = cyclic_hard_core_patterns(time_count)
    weight = F(1, len(patterns) * 2 ** (role_count * time_count))
    law = defaultdict(F)

    role_states = tuple(product((-1, 1), repeat=time_count))
    for bits in patterns:
        pi = swap_permutation(bits)
        for remotes in product(role_states, repeat=role_count):
            parity = tuple(
                sign_product(remotes[role][t] for role in range(role_count))
                for t in range(time_count)
            )
            source = tuple(parity[pi[t]] for t in range(time_count))
            law[(source,) + remotes] += weight

    assert sum(law.values(), F(0)) == 1
    for subset in strict_subsets(role_count + 1):
        marginal = defaultdict(F)
        for processes, probability in law.items():
            marginal[tuple(processes[index] for index in subset)] += probability
        expected_count = 2 ** (time_count * len(subset))
        assert len(marginal) == expected_count
        assert set(marginal.values()) == {F(1, expected_count)}


def linear_hard_core_patterns(edge_count: int):
    return tuple(
        bits for bits in product((0, 1), repeat=edge_count)
        if all(not (bits[t] and bits[t + 1])
               for t in range(edge_count - 1))
    )


def linear_swap_image(bits: tuple[int, ...], sites: set[int]) -> set[int]:
    """Edges are 0,...,L and sites 0,...,L+1."""
    image = set()
    for t in sites:
        if t < len(bits) and bits[t]:
            image.add(t + 1)
        elif t > 0 and bits[t - 1]:
            image.add(t - 1)
        else:
            image.add(t)
    return image


def central_window_probability(length: int, radius: int = 4) -> F:
    assert length % 2 == 1
    numerator = sum(
        comb(length, plus)
        for plus in range(length + 1)
        if abs(2 * plus - length) <= radius
    )
    return F(numerator, 2 ** length)


def check_majority_boundary() -> None:
    for length in (3, 5, 7, 9):
        interval = set(range(1, length + 1))
        for bits in linear_hard_core_patterns(length + 1):
            image = linear_swap_image(bits, interval)
            assert len(interval.symmetric_difference(image)) <= 4

    probabilities = [central_window_probability(length)
                     for length in (9, 25, 49, 99, 199)]
    assert probabilities[-1] < probabilities[0]
    # A coarse universal central-binomial scale check is enough here.
    for length, probability in zip((9, 25, 49, 99, 199), probabilities):
        assert float(probability) <= 5 / (length ** 0.5)

    # The fixed-coordinate Fourier coefficient of majority tends to zero.
    correlations = [F(comb(length - 1, (length - 1) // 2),
                      2 ** (length - 1))
                    for length in (9, 25, 49, 99)]
    assert all(correlations[index + 1] < correlations[index]
               for index in range(len(correlations) - 1))


def noisy_letter_law(role_count: int, rho: F):
    denominator = 2 ** (role_count + 1)
    law = []
    for source in (-1, 1):
        for remotes in product((-1, 1), repeat=role_count):
            interaction = source * sign_product(remotes)
            probability = (F(1) + rho * interaction) / denominator
            law.append(((source, remotes), probability))
    return tuple(law)


def noisy_block_law(role_count: int, time_count: int, rho: F):
    letters = noisy_letter_law(role_count, rho)
    law = []
    for block in product(letters, repeat=time_count):
        source = tuple(entry[0][0] for entry in block)
        remotes = tuple(
            tuple(entry[0][1][role] for entry in block)
            for role in range(role_count)
        )
        probability = sign_product(entry[1] for entry in block)
        law.append(((source, remotes), probability))
    return tuple(law)


def conditional_on_source(law, observable):
    fibers = defaultdict(lambda: [F(0), F(0)])
    # value list = [source mass, weighted observable]
    for (source, remotes), probability in law:
        fibers[source][0] += probability
        fibers[source][1] += probability * observable(remotes)
    return {source: numerator / mass
            for source, (mass, numerator) in fibers.items()}


def conditional_remote_square(remotes, subset, values):
    """Average values over remote states with fixed role subset."""
    grouped = defaultdict(lambda: [F(0), F(0)])
    for remote_state, value in zip(remotes, values):
        key = tuple(remote_state[index] for index in subset)
        grouped[key][0] += F(1)
        grouped[key][1] += value
    return {key: total / count for key, (count, total) in grouped.items()}


def check_square_top_lift() -> None:
    role_count = 3
    time_count = 2
    rho = F(7, 8)
    law = noisy_block_law(role_count, time_count, rho)

    def parity_process(remotes):
        return tuple(sign_product(remotes[role][time]
                                  for role in range(role_count))
                     for time in range(time_count))

    def h(remotes):
        parity = parity_process(remotes)
        return parity[0] + parity[1]

    qh = conditional_on_source(law, h)
    for source, value in qh.items():
        assert value == rho * (source[0] + source[1])

    # On the remote product, |h|^2=2+2 H_0 H_1 and the pure top projection
    # across roles is exactly k=2 H_0 H_1.
    remote_states = tuple(product(
        tuple(product((-1, 1), repeat=time_count)), repeat=role_count
    ))
    square_values = tuple(F(h(remotes) ** 2) for remotes in remote_states)
    conditional_tables = {}
    for size in range(role_count + 1):
        for subset in combinations(range(role_count), size):
            conditional_tables[subset] = conditional_remote_square(
                remote_states, subset, square_values
            )

    for index, remotes in enumerate(remote_states):
        top = F(0)
        for subset, table in conditional_tables.items():
            key = tuple(remotes[role] for role in subset)
            top += (-1) ** (role_count - len(subset)) * table[key]
        parity = parity_process(remotes)
        assert top == 2 * parity[0] * parity[1]

    def k(remotes):
        parity = parity_process(remotes)
        return 2 * parity[0] * parity[1]

    qk = conditional_on_source(law, k)
    for source, value in qk.items():
        assert value == 2 * rho * rho * source[0] * source[1]

    # Exact scalar defects and the report's quantitative bound.
    h_norm2 = F(2)
    qh_norm2 = sum((value * value for value in qh.values()), F(0)) \
        / len(qh)
    d_h = h_norm2 - qh_norm2
    assert d_h == 2 * (1 - rho * rho)

    k_norm2 = F(4)
    qk_norm2 = sum((value * value for value in qk.values()), F(0)) \
        / len(qk)
    d_k = k_norm2 - qk_norm2
    assert d_k == 4 * (1 - rho ** 4)
    # Here C=2 and s=3; (2.6) is intentionally generous.
    assert d_k <= 2 ** (2 * role_count + 2) * F(4) * d_h


def check_noisy_mark_lane() -> None:
    role_count = 4
    rho = F(3, 5)
    split = (0, 2)
    complement = tuple(index for index in range(role_count)
                       if index not in split)
    law = noisy_letter_law(role_count, rho)

    def conditional(observable):
        fibers = defaultdict(lambda: [F(0), F(0)])
        for (source, remotes), probability in law:
            fibers[source][0] += probability
            fibers[source][1] += probability * observable(remotes)
        return {source: numerator / mass
                for source, (mass, numerator) in fibers.items()}

    qf = conditional(lambda a: sign_product(a[index] for index in split))
    qg = conditional(
        lambda a: sign_product(a[index] for index in complement)
    )
    qfg = conditional(sign_product)
    assert set(qf.values()) == {F(0)}
    assert set(qg.values()) == {F(0)}
    assert all(qfg[source] == rho * source for source in (-1, 1))
    mark = sum((F(source) * qfg[source] for source in (-1, 1)), F(0)) / 2
    energy = sum((qfg[source] ** 2 for source in (-1, 1)), F(0)) / 2
    assert mark == rho
    assert energy == rho * rho


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Theorem 3.1 (marked average saturation implies attainment)",
        "2^(s+1) C sqrt(d_n)",
        "finite palette and coexistence of a frozen",
        "not a separated scalar-power graph cluster",
        "average leaf Gamma ->0",
        "R-487/PID frontier",
        "no further norm-attainment compactness gap",
    )
    for marker in required:
        assert marker in text, marker


def main() -> None:
    check_pins()
    check_hard_core_permutations()
    check_finite_swap_proper_faces()
    check_majority_boundary()
    check_square_top_lift()
    check_noisy_mark_lane()
    check_report_scope()
    print("R-817 graph-origin norm-attainment checks: PASS")
    print("Scope: attainment after marked saturation; no saturation/PID/theorem claim")


if __name__ == "__main__":
    main()


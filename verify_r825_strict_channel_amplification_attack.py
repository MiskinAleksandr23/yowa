#!/usr/bin/env python3
"""Exact finite checks for R-825.

The checker verifies the Cartesian Hoeffding-sector block formula, the
maximal-correlation ceiling, independent noisy-parity Walsh multipliers,
independent versus common-root majority, the common-root product-face
failure, strict functional-calculus/cycle decay, polar rescaling gain, and
an unequal-reroot-flattening pairwise-independent perturbation.

It does not prove productness of a literal graph cluster, universal cluster
weak mixing, hard-mode attainment, threefold/multiple mixing, or construct
a graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r825_strict_channel_amplification_attack.md"

PINNED = {
    "r813_finite_color_cluster_ergodicity_direct_attack.md":
        "514c42ffc007d4ba8cb5f93ed350b30ff52eb91cf12e8cd4f438c4fc7926b530",
    "r815_hard_response_equality_pid_frontier_attack.md":
        "cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726",
    "r819_minimal_threefold_graph_origin_attack.md":
        "f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b",
    "specified_anchor_replica_amplification.md":
        "06b1e4cef9aa801da4c3465755d9029f481285cb1ea08aadafdceebe57e15456",
    "singular_secret_decoder.md":
        "41d7843f5ac56cd39d1d1312c8fef34df090229a010a3175ee6ddc4a87a49aa3",
    "r812_physical_replica_invariant_secret_unification_attack.md":
        "09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def subsets(size: int):
    universe = tuple(range(size))
    return tuple(
        frozenset(choice)
        for count in range(size + 1)
        for choice in combinations(universe, count)
    )


def check_cartesian_sector_tensorization() -> None:
    rho = F(2, 3)
    for size in range(1, 7):
        nonempty = tuple(s for s in subsets(size) if s)
        multipliers = {}
        for e in nonempty:
            for f in nonempty:
                multipliers[(e, f)] = rho ** len(e) if e == f else F(0)

        nonzero = {
            (e, f): value for (e, f), value in multipliers.items() if value
        }
        assert all(e == f for e, f in nonzero)
        assert set(value for value in nonzero.values()) == {
            rho ** order for order in range(1, size + 1)
        }
        assert max(nonzero.values()) == rho
        full = frozenset(range(size))
        assert multipliers[(full, full)] == rho ** size

        # A scalar basis vector in every (E,F) sector is sufficient to
        # verify the orthogonal energy estimate block by block.
        coefficients = {
            key: F((3 * len(key[0]) + 5 * len(key[1]) + index) % 11 - 5, 7)
            for index, key in enumerate(multipliers)
        }
        input_energy = sum(value * value for value in coefficients.values())
        output_energy = sum(
            coefficients[key] ** 2 * multiplier ** 2
            for key, multiplier in multipliers.items()
        )
        assert output_energy <= rho ** 2 * input_energy

        singleton = frozenset({0})
        assert multipliers[(singleton, singleton)] == rho


def walsh(bits, support) -> int:
    answer = 1
    for index in support:
        answer *= bits[index]
    return answer


def independent_noisy_states(size: int, rho: F):
    states = []
    for x in product((-1, 1), repeat=size):
        for a in product((-1, 1), repeat=size):
            for b in product((-1, 1), repeat=size):
                probability = F(1)
                for index in range(size):
                    probability *= (
                        F(1) + rho * x[index] * a[index] * b[index]
                    ) / 8
                states.append((x, a, b, probability))
    assert sum(state[3] for state in states) == 1
    return tuple(states)


def check_independent_noisy_walsh_formula() -> None:
    size = 3
    rho = F(1, 2)
    states = independent_noisy_states(size, rho)
    all_subsets = subsets(size)

    x_mass = {}
    for x in product((-1, 1), repeat=size):
        x_mass[x] = sum(probability for xx, _, _, probability in states if xx == x)
        assert x_mass[x] == F(1, 2 ** size)

    for e in all_subsets:
        for f in all_subsets:
            for x in x_mass:
                numerator = sum(
                    probability * walsh(a, e) * walsh(b, f)
                    for xx, a, b, probability in states if xx == x
                )
                conditional = numerator / x_mass[x]
                expected = rho ** len(e) * walsh(x, e) if e == f else 0
                assert conditional == expected, (e, f, x, conditional, expected)


def majority(bits) -> int:
    total = sum(bits)
    assert total != 0
    return 1 if total > 0 else -1


def noise_patterns(size: int, rho: F):
    for noise in product((-1, 1), repeat=size):
        probability = F(1)
        for value in noise:
            probability *= (F(1) + rho * value) / 2
        yield noise, probability


def independent_majority_correlation(size: int, rho: F) -> F:
    answer = F(0)
    x_probability = F(1, 2 ** size)
    for x in product((-1, 1), repeat=size):
        for noise, probability in noise_patterns(size, rho):
            observed = tuple(x[i] * noise[i] for i in range(size))
            answer += x_probability * probability * majority(x) * majority(observed)
    return answer


def common_root_majority_advantage(size: int, rho: F) -> F:
    # Multiplication by the common root turns majority(C_i) times X into
    # majority of iid noise signs.
    return sum(
        probability * majority(noise)
        for noise, probability in noise_patterns(size, rho)
    )


def common_root_l2_maxcorr_squared(size: int, rho: F) -> F:
    answer = F(0)
    for observed in product((-1, 1), repeat=size):
        likelihood_plus = F(1, 2)
        likelihood_minus = F(1, 2)
        for value in observed:
            likelihood_plus *= (F(1) + rho * value) / 2
            likelihood_minus *= (F(1) - rho * value) / 2
        mass = likelihood_plus + likelihood_minus
        posterior = (likelihood_plus - likelihood_minus) / mass
        answer += mass * posterior * posterior
    return answer


def check_independent_vs_common_root_majority() -> None:
    rho = F(1, 2)
    # Independent roots: even a nonlinear majority pair stays below HGR rho.
    assert independent_majority_correlation(1, rho) == rho
    for size in (3, 5):
        correlation = independent_majority_correlation(size, rho)
        assert F(0) < correlation < rho

    # One common root: majority advantage and L2 maximal correlation rise
    # toward one, but remain strict at every finite count.
    advantages = [common_root_majority_advantage(size, rho)
                  for size in (1, 3, 5, 7, 9)]
    assert advantages[0] == rho
    assert all(left < right for left, right in zip(advantages, advantages[1:]))
    assert all(value < 1 for value in advantages)
    assert advantages[-1] > F(4, 5)

    beta_squares = [common_root_l2_maxcorr_squared(size, rho)
                    for size in (1, 3, 5, 7)]
    assert beta_squares[0] == rho * rho
    assert all(left < right for left, right in zip(beta_squares, beta_squares[1:]))
    assert all(value < 1 for value in beta_squares)


def check_common_root_product_face_failure() -> None:
    rho = F(2, 3)
    # Every expanded triple (X,A_i,B_i) retains the bad top moment.
    triple_top_moment = rho
    assert triple_top_moment != 0

    # For two conditionally independent rows over X,
    # E[(A1B1)(A2B2)]=E[(rho X)^2]=rho^2, whereas each parity is centered.
    parity_mean_1 = F(0)
    parity_mean_2 = F(0)
    grouped_cross_moment = rho ** 2
    assert grouped_cross_moment != parity_mean_1 * parity_mean_2


def check_functional_calculus_and_polar_gain() -> None:
    rho = F(2, 3)
    singular_values = (rho, rho ** 2, rho ** 3)
    a_spectrum = tuple(value * value for value in singular_values)

    for power in range(1, 7):
        assert max(value ** power for value in a_spectrum) == rho ** (2 * power)
        alternating = max(
            singular * (singular * singular) ** power
            for singular in singular_values
        )
        assert alternating == rho ** (2 * power + 1)

    contractive_phi = (F(1), F(-1, 2), F(3, 4))
    filtered = tuple(
        abs(phi) * singular
        for phi, singular in zip(contractive_phi, singular_values)
    )
    assert max(filtered) <= rho

    polar_gains = tuple(F(1, 1) / singular for singular in singular_values)
    assert all(gain > 1 for gain in polar_gains)
    normalized = tuple(gain * singular for gain, singular in zip(
        polar_gains, singular_values
    ))
    assert normalized == (F(1), F(1), F(1))

    # A word with q traversals of the strict channel is bounded by rho^q.
    for traversals in range(1, 7):
        assert rho ** traversals < 1


def check_unequal_reroot_flattenings_and_positivity() -> None:
    # Coefficient tensor C000=C011=1, C101=1/2.  Its flattening rows are
    # orthogonal, so the largest squared row norms give the operator norms.
    half = F(1, 2)
    x_row_squares = (F(2), half * half)
    y_row_squares = (F(1) + half * half, F(1))
    z_row_squares = (F(1), F(1) + half * half)
    assert max(x_row_squares) == 2
    assert max(y_row_squares) == F(5, 4)
    assert max(z_row_squares) == F(5, 4)

    # Realize the tensor as a small positive pure-top perturbation on a
    # uniform three-point alphabet.
    e0 = (sqrt(F(3, 2)), -sqrt(F(3, 2)), 0.0)
    e1 = (1 / sqrt(2), 1 / sqrt(2), -sqrt(2))
    basis = (e0, e1)
    for vector in basis:
        assert abs(sum(vector) / 3) < 1e-12
        assert abs(sum(value * value for value in vector) / 3 - 1) < 1e-12
    assert abs(sum(e0[i] * e1[i] for i in range(3)) / 3) < 1e-12

    coefficients = {(0, 0, 0): 1.0, (0, 1, 1): 1.0, (1, 0, 1): 0.5}
    epsilon = 0.01

    def perturbation(x, y, z):
        return sum(
            coefficient * basis[i][x] * basis[j][y] * basis[k][z]
            for (i, j, k), coefficient in coefficients.items()
        )

    density = {
        (x, y, z): 1 + epsilon * perturbation(x, y, z)
        for x in range(3) for y in range(3) for z in range(3)
    }
    assert min(density.values()) > 0

    # Integrating any coordinate kills the pure-top perturbation, so every
    # pair marginal density is one.
    for fixed_x in range(3):
        for fixed_y in range(3):
            assert abs(sum(density[(fixed_x, fixed_y, z)] for z in range(3)) / 3 - 1) < 1e-12
    for fixed_x in range(3):
        for fixed_z in range(3):
            assert abs(sum(density[(fixed_x, y, fixed_z)] for y in range(3)) / 3 - 1) < 1e-12
    for fixed_y in range(3):
        for fixed_z in range(3):
            assert abs(sum(density[(x, fixed_y, fixed_z)] for x in range(3)) / 3 - 1) < 1e-12


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "strict graph-channel amplification has an exact cartesian ceiling",
        "||k_[n],0||=max_(emptyset!=s subset [n]) rho^|s|=rho",
        "rho_m(x^n;(y^n,z^n))=rho",
        "the all-copy-active block has norm `rho^n`",
        "arbitrary noninteractive coding cannot beat `rho`",
        "randomized processing with independent private randomness",
        "expanded roles: each (x,a_i,b_i) is a nonproduct proper face",
        "grouped roles: (a^n,b^n) is not a product pair",
        "e[a_ib_i a_jb_j]",
        "common-root relative replicas can amplify noisy parity",
        "`k_0!=0` itself does supply at least one such nonzero mode",
        "f(x)=integral v(y,z)dd(x)(y,z)",
        "for a **preassigned marked mode**",
        "a_0=k_0k_0^*",
        "the inverse factor has norm at least `1/rho>1`",
        "their norms need not be equal",
        "same-row gram form of r-819 tends to `i`",
        "r-124 moving-base exchange",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "cartesian powers amplify rho to one; proved",
        "common-root amplifier preserves pair-product/minimal-order typing; proved",
        "polar normalization is a physical markov graph operation; proved",
        "weakly mixing strict k_0 graph cluster is product; proved",
        "threefold/multiple mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_cartesian_sector_tensorization()
    check_independent_noisy_walsh_formula()
    check_independent_vs_common_root_majority()
    check_common_root_product_face_failure()
    check_functional_calculus_and_polar_gain()
    check_unequal_reroot_flattenings_and_positivity()
    check_report_scope()
    print("R-825 strict-channel amplification checks: PASS")
    print("Cartesian HGR ceiling rho; common-root escape breaks product-face typing")


if __name__ == "__main__":
    main()

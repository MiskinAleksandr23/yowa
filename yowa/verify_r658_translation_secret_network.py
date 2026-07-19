#!/usr/bin/env python3
"""Exact finite checks for translation_secret_network_r658.md.

The checks separate four issues which the report keeps distinct:

* static hard/soft threshold entropy identities;
* an unrestricted finite entropy vector with arbitrarily many coalitions
  carrying one noisy syndrome (not a scalar one-orbit model);
* a literal stationary primitive de-Bruijn Markov realization at every
  anchor, including boundary and active-shape finite-volume Shearer tests; and
* exact finite-prefix Markov completion and the iid Gibbs susceptibility.

The LFSR check is algebraic.  These finite systems are stresses for proposed
inequalities, not counterexamples to multiple mixing.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import isclose, log
from pathlib import Path


Word = tuple[int, ...]
Law = dict[Word, Fraction]


def entropy(law: Law) -> float:
    return -sum(float(p) * log(float(p)) for p in law.values() if p)


def marginal(law: Law, coordinates: tuple[int, ...]) -> Law:
    out: defaultdict[Word, Fraction] = defaultdict(Fraction)
    for word, mass in law.items():
        out[tuple(word[i] for i in coordinates)] += mass
    return dict(out)


def uniform_law(alphabet: tuple[int, ...], length: int) -> Law:
    mass = Fraction(1, len(alphabet) ** length)
    return {word: mass for word in product(alphabet, repeat=length)}


def total_variation(left: Law, right: Law) -> Fraction:
    support = set(left) | set(right)
    return sum(abs(left.get(x, 0) - right.get(x, 0)) for x in support) / 2


def total_correlation(law: Law) -> float:
    width = len(next(iter(law)))
    return sum(entropy(marginal(law, (i,))) for i in range(width)) - entropy(law)


def mutual_information(law: Law, left: tuple[int, ...], right: tuple[int, ...]) -> float:
    both = left + tuple(i for i in right if i not in left)
    return entropy(marginal(law, left)) + entropy(marginal(law, right)) - entropy(
        marginal(law, both)
    )


def conditional_mutual_information(
    law: Law,
    left: tuple[int, ...],
    right: tuple[int, ...],
    condition: tuple[int, ...],
) -> float:
    if not condition:
        return mutual_information(law, left, right)
    lc = tuple(dict.fromkeys(left + condition))
    rc = tuple(dict.fromkeys(right + condition))
    lrc = tuple(dict.fromkeys(left + right + condition))
    return (
        entropy(marginal(law, lc))
        + entropy(marginal(law, rc))
        - entropy(marginal(law, condition))
        - entropy(marginal(law, lrc))
    )


def h2(probability: float) -> float:
    if probability <= 0.0 or probability >= 1.0:
        return 0.0
    return -probability * log(probability) - (1.0 - probability) * log(1.0 - probability)


def d_soft(rho: Fraction) -> float:
    value = float(rho)
    answer = 0.0
    for weight, factor in (((1 + value) / 2, 1 + value), ((1 - value) / 2, 1 - value)):
        if weight:
            answer += weight * log(factor)
    return answer


def soft_parity_law(r: int, rho: Fraction) -> Law:
    assert r >= 2 and -1 <= rho <= 1
    return {
        word: Fraction(1, 2**r) * (1 + rho * _sign_product(word))
        for word in product((-1, 1), repeat=r)
    }


def _sign_product(word: tuple[int, ...]) -> int:
    answer = 1
    for value in word:
        answer *= value
    return answer


def check_soft_parity() -> dict[str, object]:
    for r in range(3, 7):
        for rho in (Fraction(-2, 3), Fraction(1, 5), Fraction(3, 4), Fraction(1)):
            law = soft_parity_law(r, rho)
            assert sum(law.values()) == 1
            for size in range(1, r):
                for coordinates in combinations(range(r), size):
                    assert marginal(law, coordinates) == uniform_law((-1, 1), size)

            claimed = d_soft(rho)
            assert isclose(total_correlation(law), claimed, abs_tol=2e-14)
            assert isclose(
                mutual_information(law, (0,), tuple(range(1, r))),
                claimed,
                abs_tol=2e-14,
            )

            uniform = uniform_law((-1, 1), r)
            assert total_variation(law, uniform) == abs(rho) / 2

            coalition = tuple(range(1, r))
            coalition_law = marginal(law, coalition)
            success = Fraction(0)
            for cword, cmass in coalition_law.items():
                masses = []
                for secret in (-1, 1):
                    full = (secret,) + cword
                    masses.append(law[full])
                success += max(masses)
            error = 1 - success
            assert error == (1 - abs(rho)) / 2

            conditional_entropy = log(2) - claimed
            assert isclose(
                conditional_entropy,
                h2((1 + abs(float(rho))) / 2),
                abs_tol=2e-14,
            )

    return {
        "orders_checked": "3..6",
        "soft_rho": "1/5, 3/4, -2/3",
        "hard_endpoint": "1",
        "TV": "|rho|/2",
    }


def check_endpoint_identity_with_coalition_defect() -> dict[str, object]:
    """Check I(Z;C)=delta-e with a genuinely nonproduct coalition e>0."""
    rho_coalition = Fraction(1, 2)
    rho_secret = Fraction(2, 3)
    law: defaultdict[Word, Fraction] = defaultdict(Fraction)
    for base, noise_two, noise_secret in product((-1, 1), repeat=3):
        mass = (
            Fraction(1, 2)
            * (1 + rho_coalition * noise_two)
            / 2
            * (1 + rho_secret * noise_secret)
            / 2
        )
        # Z=base*noise_secret and C=(base,base*noise_two).
        law[(base * noise_secret, base, base * noise_two)] += mass
    finite_law = dict(law)
    assert sum(finite_law.values()) == 1
    assert all(
        marginal(finite_law, (i,)) == uniform_law((-1, 1), 1)
        for i in range(3)
    )
    delta = total_correlation(finite_law)
    e = total_correlation(marginal(finite_law, (1, 2)))
    endpoint = mutual_information(finite_law, (0,), (1, 2))
    assert e > 0
    assert isclose(endpoint, delta - e, abs_tol=2e-14)
    assert isclose(e, d_soft(rho_coalition), abs_tol=2e-14)
    assert isclose(endpoint, d_soft(rho_secret), abs_tol=2e-14)
    assert delta <= log(2) + e + 2e-14
    assert delta <= 2 * log(2) + 2e-14
    return {
        "delta": delta,
        "coalition_e": e,
        "delta_minus_e": delta - e,
        "endpoint_information": endpoint,
    }


def repeated_syndrome_law(r: int, k_groups: int, rho: Fraction) -> Law:
    """Law of S followed by K groups of r-1 shares from (5.6)."""
    s = r - 1
    out: defaultdict[Word, Fraction] = defaultdict(Fraction)
    pad_count = k_groups * (s - 1)
    for secret in (-1, 1):
        for noise in (-1, 1):
            noise_mass = (1 + rho * noise) / 2
            for pads in product((-1, 1), repeat=pad_count):
                z = secret * noise
                named = [secret]
                cursor = 0
                for _ in range(k_groups):
                    group_pads = pads[cursor : cursor + s - 1]
                    cursor += s - 1
                    last = z * _sign_product(group_pads)
                    named.extend(group_pads)
                    named.append(last)
                mass = Fraction(1, 2) * noise_mass * Fraction(1, 2**pad_count)
                out[tuple(named)] += mass
    return dict(out)


def check_repeated_syndrome() -> dict[str, object]:
    r = 4
    s = r - 1
    k_groups = 3
    rho = Fraction(1, 2)
    law = repeated_syndrome_law(r, k_groups, rho)
    width = 1 + k_groups * s
    assert sum(law.values()) == 1

    # Every named collection below the failed order is exactly iid fair.
    for size in range(1, r):
        expected = uniform_law((-1, 1), size)
        for coordinates in combinations(range(width), size):
            assert marginal(law, coordinates) == expected

    target_edge = soft_parity_law(r, rho)
    groups = []
    for j in range(k_groups):
        group = tuple(range(1 + j * s, 1 + (j + 1) * s))
        groups.append(group)
        assert marginal(law, (0,) + group) == target_edge

    # The complete group parities are literally the same syndrome Z.
    for word, mass in law.items():
        if not mass:
            continue
        parities = [_sign_product(tuple(word[i] for i in group)) for group in groups]
        assert len(set(parities)) == 1

    defect = d_soft(rho)
    assert isclose(mutual_information(law, (0,), groups[0]), defect, abs_tol=2e-14)
    previous: tuple[int, ...] = ()
    innovations = []
    for group in groups:
        value = conditional_mutual_information(law, (0,), group, previous)
        innovations.append(value)
        previous += group
    assert isclose(innovations[0], defect, abs_tol=2e-14)
    assert all(abs(x) < 2e-14 for x in innovations[1:])

    for j, ell in combinations(range(k_groups), 2):
        assert isclose(
            mutual_information(law, groups[j], groups[ell]), log(2), abs_tol=2e-14
        )

    expected_entropy = log(2) + h2(3 / 4) + k_groups * (s - 1) * log(2)
    assert isclose(entropy(law), expected_entropy, abs_tol=2e-14)
    global_tc = width * log(2) - entropy(law)
    assert isclose(global_tc, k_groups * log(2) - h2(3 / 4), abs_tol=2e-14)
    return {
        "scope": "unrestricted finite entropic access structure; not scalar one-orbit",
        "r": r,
        "coalitions": k_groups,
        "named_variables": width,
        "later_innovations": innovations[1:],
        "global_TC_grows": global_tc,
        "coalition_mutual_information": "log(2)",
    }


def transition_probability(
    state: Word, appended: int, selected: tuple[int, ...], rho: Fraction
) -> Fraction:
    return Fraction(1, 2) * (
        1 + rho * appended * _sign_product(tuple(state[i] for i in selected))
    )


def block_law_debruijn(
    n: int, memory: int, selected: tuple[int, ...], rho: Fraction
) -> Law:
    assert n >= memory
    out: Law = {}
    for word in product((-1, 1), repeat=n):
        mass = Fraction(1, 2**memory)
        for t in range(memory, n):
            state = word[t - memory : t]
            mass *= transition_probability(state, word[t], selected, rho)
        out[word] = mass
    return out


def check_debruijn_chain() -> dict[str, object]:
    memory = 5
    selected = (0, 2)
    shape = (0, 2, memory)
    r = len(shape)
    rho = Fraction(1, 3)
    states = list(product((-1, 1), repeat=memory))
    alpha = (1 - abs(rho)) / 2

    # Stochastic rows, uniform stationarity, and a quantitative positive
    # D-step path between every ordered pair of states.
    for state in states:
        assert sum(transition_probability(state, z, selected, rho) for z in (-1, 1)) == 1
    for successor in states:
        incoming = Fraction(0)
        for dropped in (-1, 1):
            predecessor = (dropped,) + successor[:-1]
            incoming += transition_probability(predecessor, successor[-1], selected, rho)
        assert incoming == 1
    min_path = Fraction(1)
    for source in states:
        for target in states:
            state = source
            path_mass = Fraction(1)
            for symbol in target:
                path_mass *= transition_probability(state, symbol, selected, rho)
                state = state[1:] + (symbol,)
            assert state == target
            assert path_mass >= alpha**memory
            min_path = min(min_path, path_mass)

    one_step_law: defaultdict[Word, Fraction] = defaultdict(Fraction)
    for state in states:
        for z in (-1, 1):
            selected_word = tuple(state[i] for i in selected) + (z,)
            one_step_law[selected_word] += Fraction(1, 2**memory) * transition_probability(
                state, z, selected, rho
            )
    assert dict(one_step_law) == soft_parity_law(r, rho)

    rate = h2((1 + float(rho)) / 2)
    defect = d_soft(rho)
    assert isclose(log(2) - rate, defect, abs_tol=2e-14)

    # Fully quantified finite-volume instance of (4.6).
    n = 11
    law = block_law_debruijn(n, memory, selected, rho)
    assert sum(law.values()) == 1
    global_tc = n * log(2) - entropy(law)
    edge_count = n - memory
    assert edge_count * defect <= r * global_tc + 2e-13

    # Hard endpoint: the feedback is a bijective finite permutation.
    hard_successors = {}
    for state in states:
        possible = [
            z
            for z in (-1, 1)
            if transition_probability(state, z, selected, Fraction(1)) == 1
        ]
        assert len(possible) == 1
        hard_successors[state] = state[1:] + (possible[0],)
    assert len(set(hard_successors.values())) == len(states)

    return {
        "shape": shape,
        "states": len(states),
        "rho": str(rho),
        "P^D_lower_bound": str(alpha**memory),
        "observed_min_path": str(min_path),
        "finite_volume_N": n,
        "finite_volume_edges": edge_count,
    }


def source_markov_word_law(length: int) -> Law:
    alphabet = (0, 1)
    stationary = {0: Fraction(4, 7), 1: Fraction(3, 7)}
    kernel = {
        0: {0: Fraction(3, 4), 1: Fraction(1, 4)},
        1: {0: Fraction(1, 3), 1: Fraction(2, 3)},
    }
    out = {}
    for word in product(alphabet, repeat=length):
        mass = stationary[word[0]]
        for left, right in zip(word, word[1:]):
            mass *= kernel[left][right]
        out[word] = mass
    return out


def check_nonunit_weighted_shearer_boundary() -> dict[str, object]:
    """Check the boundary and a volume where both nonunit-weight shapes act."""
    r = 3
    shapes = ((0, 1, 2), (0, 2, 4))
    diameters = (2, 4)
    weights = (Fraction(2, 3), Fraction(5, 4))
    assert all(weight.denominator != 1 for weight in weights)

    catalogue_law = source_markov_word_law(max(diameters) + 1)
    delta_one = total_correlation(marginal(catalogue_law, shapes[0]))
    assert isclose(
        delta_one,
        total_correlation(marginal(catalogue_law, (1, 2, 3))),
        abs_tol=2e-14,
    )
    delta_two = total_correlation(marginal(catalogue_law, shapes[1]))
    deltas = (delta_one, delta_two)

    def verify_volume(n: int) -> tuple[tuple[int, ...], float, float]:
        law_n = source_markov_word_law(n)
        degrees = [Fraction(0) for _ in range(n)]
        for shape, diameter, weight in zip(shapes, diameters, weights):
            for anchor in range(n - diameter):
                for site in shape:
                    degrees[anchor + site] += weight
        cover_degree = r * sum(weights)
        assert max(degrees) <= cover_degree

        edge_counts = tuple(n - diameter for diameter in diameters)
        lhs = sum(
            float(weight) * edge_count * delta
            for weight, edge_count, delta in zip(weights, edge_counts, deltas)
        )
        global_tc = n * entropy(marginal(law_n, (0,))) - entropy(law_n)
        rhs = float(cover_degree) * global_tc
        assert lhs <= rhs + 2e-14
        return edge_counts, lhs, rhs

    boundary_n = max(diameters)
    boundary_edges, boundary_lhs, boundary_rhs = verify_volume(boundary_n)
    assert boundary_edges[1] == 0

    active_n = max(diameters) + 3
    active_edges, active_lhs, active_rhs = verify_volume(active_n)
    assert active_n > max(diameters)
    assert all(edge_count > 0 for edge_count in active_edges)

    return {
        "boundary_N_equals_max_D": boundary_n,
        "weights": tuple(str(x) for x in weights),
        "boundary_edge_counts": boundary_edges,
        "boundary_lhs": boundary_lhs,
        "boundary_rhs": boundary_rhs,
        "active_N_gt_max_D": active_n,
        "active_edge_counts": active_edges,
        "active_lhs": active_lhs,
        "active_rhs": active_rhs,
    }


def check_canonical_markovization() -> dict[str, object]:
    memory = 4
    states = list(product((0, 1), repeat=memory))
    pi = source_markov_word_law(memory)
    words_plus = source_markov_word_law(memory + 1)
    matrix: dict[tuple[Word, Word], Fraction] = {}
    for state in states:
        for appended in (0, 1):
            successor = state[1:] + (appended,)
            long_word = state + (appended,)
            matrix[(state, successor)] = words_plus[long_word] / pi[state]

    for state in states:
        assert sum(matrix[(state, state[1:] + (z,))] for z in (0, 1)) == 1
    for target in states:
        incoming = sum(
            pi[(first,) + target[:-1]]
            * matrix[((first,) + target[:-1], target)]
            for first in (0, 1)
        )
        assert incoming == pi[target]

    # Full positivity in memory steps: append the target word.
    for source in states:
        for target in states:
            state = source
            mass = Fraction(1)
            for symbol in target:
                successor = state[1:] + (symbol,)
                mass *= matrix[(state, successor)]
                state = successor
            assert state == target and mass > 0

    def output_law(length: int) -> Law:
        frontier: dict[tuple[Word, Word], Fraction] = {
            (state, (state[0],)): mass for state, mass in pi.items()
        }
        for _ in range(1, length):
            nxt: defaultdict[tuple[Word, Word], Fraction] = defaultdict(Fraction)
            for (state, output), mass in frontier.items():
                for symbol in (0, 1):
                    successor = state[1:] + (symbol,)
                    nxt[(successor, output + (successor[0],))] += mass * matrix[
                        (state, successor)
                    ]
            frontier = dict(nxt)
        answer: defaultdict[Word, Fraction] = defaultdict(Fraction)
        for (_, output), mass in frontier.items():
            answer[output] += mass
        return dict(answer)

    for length in range(1, memory + 2):
        assert output_law(length) == source_markov_word_law(length)

    # The chain entropy rate equals the source D-step conditional entropy.
    chain_rate = 0.0
    for state, state_mass in pi.items():
        for symbol in (0, 1):
            successor = state[1:] + (symbol,)
            probability = matrix[(state, successor)]
            chain_rate -= float(state_mass * probability) * log(float(probability))
    conditional = entropy(words_plus) - entropy(pi)
    assert isclose(chain_rate, conditional, abs_tol=2e-14)

    # Any subset in [0,D], hence a finite shape catalogue, is exact.
    full_output = output_law(memory + 1)
    for shape in ((0, 2, 4), (0, 1, 4), (1, 3), (0, 3, 4)):
        assert marginal(full_output, shape) == marginal(words_plus, shape)

    return {
        "memory": memory,
        "states": len(states),
        "matched_block_lengths": f"1..{memory + 1}",
        "entropy_rate": chain_rate,
    }


def golden_mean_word_law(length: int) -> Law:
    stationary = {0: Fraction(2, 3), 1: Fraction(1, 3)}
    kernel = {
        0: {0: Fraction(1, 2), 1: Fraction(1, 2)},
        1: {0: Fraction(1), 1: Fraction(0)},
    }
    out: Law = {}
    for word in product((0, 1), repeat=length):
        mass = stationary[word[0]]
        for left, right in zip(word, word[1:]):
            mass *= kernel[left][right]
        if mass:
            out[word] = mass
    return out


def check_forbidden_word_markovization() -> dict[str, object]:
    """Canonical completion on golden-mean support, with forbidden word 11."""
    memory = 3
    pi = golden_mean_word_law(memory)
    words_plus = golden_mean_word_law(memory + 1)
    states = sorted(pi)
    assert len(states) == 5
    assert all(not any(a == b == 1 for a, b in zip(state, state[1:])) for state in states)

    matrix: dict[tuple[Word, Word], Fraction] = {}
    for state in states:
        for appended in (0, 1):
            successor = state[1:] + (appended,)
            long_word = state + (appended,)
            mass = words_plus.get(long_word, Fraction(0))
            if successor in pi and mass:
                matrix[(state, successor)] = mass / pi[state]
    for state in states:
        assert sum(
            probability
            for (source, _), probability in matrix.items()
            if source == state
        ) == 1
    for target in states:
        incoming = sum(
            pi[source] * probability
            for (source, successor), probability in matrix.items()
            if successor == target
        )
        assert incoming == pi[target]

    # Find an exact exponent with every entry of the Boolean power positive.
    size = len(states)
    adjacency = [
        [int((states[i], states[j]) in matrix) for j in range(size)]
        for i in range(size)
    ]
    power_matrix = [row[:] for row in adjacency]
    primitive_exponent = None
    for exponent in range(1, 30):
        if all(all(row) for row in power_matrix):
            primitive_exponent = exponent
            break
        power_matrix = [
            [
                int(any(power_matrix[i][k] and adjacency[k][j] for k in range(size)))
                for j in range(size)
            ]
            for i in range(size)
        ]
    assert primitive_exponent is not None

    def output_law(length: int) -> Law:
        frontier: dict[tuple[Word, Word], Fraction] = {
            (state, (state[0],)): mass for state, mass in pi.items()
        }
        for _ in range(1, length):
            nxt: defaultdict[tuple[Word, Word], Fraction] = defaultdict(Fraction)
            for (state, output), mass in frontier.items():
                for (source, successor), probability in matrix.items():
                    if source == state:
                        nxt[(successor, output + (successor[0],))] += mass * probability
            frontier = dict(nxt)
        answer: defaultdict[Word, Fraction] = defaultdict(Fraction)
        for (_, output), mass in frontier.items():
            answer[output] += mass
        return dict(answer)

    for length in range(1, memory + 2):
        assert output_law(length) == golden_mean_word_law(length)

    state_rate = -sum(
        float(pi[source] * probability) * log(float(probability))
        for (source, _), probability in matrix.items()
    )
    output_rate = entropy(words_plus) - entropy(pi)
    assert isclose(state_rate, output_rate, abs_tol=2e-14)
    assert (1, 1) not in output_law(2)
    return {
        "memory": memory,
        "support_states": len(states),
        "full_states": 2**memory,
        "primitive_exponent": primitive_exponent,
        "state_output_entropy_rate": state_rate,
    }


def normalize_shape(shape: tuple[int, ...]) -> tuple[int, ...]:
    minimum = min(shape)
    return tuple(sorted(x - minimum for x in shape))


def check_gibbs_susceptibility() -> dict[str, object]:
    shapes = ((0, 2, 5), (0, 1, 4))
    catalogue = set()
    for shape in shapes:
        for size in range(1, len(shape) + 1):
            for subset in combinations(shape, size):
                catalogue.add(normalize_shape(subset))
    catalogue = sorted(catalogue)
    circumference = 17

    def shifted(shape: tuple[int, ...], amount: int) -> frozenset[int]:
        return frozenset((x + amount) % circumference for x in shape)

    matrix = []
    for left in catalogue:
        row = []
        left_set = frozenset(left)
        for right in catalogue:
            # At iid signs, E chi_A chi_B is one exactly when masks agree.
            derivative = sum(
                left_set == shifted(right, n) for n in range(circumference)
            )
            row.append(derivative)
        matrix.append(row)
    for i, row in enumerate(matrix):
        assert row == [int(i == j) for j in range(len(catalogue))]

    return {
        "shape_catalogue": shapes,
        "translation_classes": len(catalogue),
        "torus_size": circumference,
        "susceptibility": "identity",
        "scope": "Jacobian at iid only; no uniform radius, projective law, or mixing modulus",
    }


def poly_degree(value: int) -> int:
    return value.bit_length() - 1


def poly_mod(value: int, modulus: int) -> int:
    degree = poly_degree(modulus)
    while value and poly_degree(value) >= degree:
        value ^= modulus << (poly_degree(value) - degree)
    return value


def poly_mul_mod(left: int, right: int, modulus: int) -> int:
    answer = 0
    while right:
        if right & 1:
            answer ^= left
        right >>= 1
        left <<= 1
    return poly_mod(answer, modulus)


def poly_pow_mod(base: int, exponent: int, modulus: int) -> int:
    answer = 1
    while exponent:
        if exponent & 1:
            answer = poly_mul_mod(answer, base, modulus)
        base = poly_mul_mod(base, base, modulus)
        exponent >>= 1
    return answer


def poly_gcd(left: int, right: int) -> int:
    while right:
        left, right = right, poly_mod(left, right)
    return left


def is_prime_trial(number: int) -> bool:
    if number < 2:
        return False
    if number % 2 == 0:
        return number == 2
    divisor = 3
    while divisor * divisor <= number:
        if number % divisor == 0:
            return False
        divisor += 2
    return True


def check_lfsr() -> dict[str, object]:
    degree = 31
    polynomial = (1 << 31) | (1 << 3) | 1
    x = 0b10
    period = (1 << degree) - 1
    assert is_prime_trial(period)
    assert poly_degree(polynomial) == degree
    assert poly_pow_mod(x, 1 << degree, polynomial) == x
    assert poly_gcd(polynomial, (1 << 2) | x) == 1
    assert poly_pow_mod(x, period, polynomial) == 1

    for exponent in (0, 1, 7, 10):
        scale = 1 << exponent
        relation = (
            1
            ^ poly_pow_mod(x, 3 * scale, polynomial)
            ^ poly_pow_mod(x, 31 * scale, polynomial)
        )
        assert relation == 0
        offsets = (0, 3 * scale, 31 * scale)
        assert min(offsets[1] - offsets[0], offsets[2] - offsets[1]) == 3 * scale

    return {
        "polynomial": "u^31+u^3+1",
        "period": period,
        "checked_scales": (1, 2, 128, 1024),
        "scale_1024_gap": 3072,
    }


def fp_trim(poly: tuple[int, ...], prime: int) -> tuple[int, ...]:
    values = [value % prime for value in poly]
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values)


def fp_subtract(
    left: tuple[int, ...], right: tuple[int, ...], prime: int
) -> tuple[int, ...]:
    width = max(len(left), len(right))
    return fp_trim(
        tuple(
            (left[i] if i < len(left) else 0)
            - (right[i] if i < len(right) else 0)
            for i in range(width)
        ),
        prime,
    )


def fp_divmod(
    dividend: tuple[int, ...], divisor: tuple[int, ...], prime: int
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    remainder = list(fp_trim(dividend, prime))
    divisor = fp_trim(divisor, prime)
    assert divisor != (0,)
    quotient = [0] * max(1, len(remainder) - len(divisor) + 1)
    inverse_lead = pow(divisor[-1], -1, prime)
    while len(remainder) >= len(divisor) and any(remainder):
        shift = len(remainder) - len(divisor)
        coefficient = remainder[-1] * inverse_lead % prime
        quotient[shift] = coefficient
        for i, value in enumerate(divisor):
            remainder[shift + i] = (remainder[shift + i] - coefficient * value) % prime
        while len(remainder) > 1 and remainder[-1] == 0:
            remainder.pop()
    return fp_trim(tuple(quotient), prime), fp_trim(tuple(remainder), prime)


def fp_multiply_mod(
    left: tuple[int, ...],
    right: tuple[int, ...],
    modulus: tuple[int, ...],
    prime: int,
) -> tuple[int, ...]:
    raw = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            raw[i + j] = (raw[i + j] + x * y) % prime
    return fp_divmod(tuple(raw), modulus, prime)[1]


def fp_power_mod(
    base: tuple[int, ...],
    exponent: int,
    modulus: tuple[int, ...],
    prime: int,
) -> tuple[int, ...]:
    answer = (1,)
    while exponent:
        if exponent & 1:
            answer = fp_multiply_mod(answer, base, modulus, prime)
        base = fp_multiply_mod(base, base, modulus, prime)
        exponent >>= 1
    return fp_trim(answer, prime)


def fp_gcd(
    left: tuple[int, ...], right: tuple[int, ...], prime: int
) -> tuple[int, ...]:
    left = fp_trim(left, prime)
    right = fp_trim(right, prime)
    while right != (0,):
        left, right = right, fp_divmod(left, right, prime)[1]
    inverse = pow(left[-1], -1, prime)
    return fp_trim(tuple(inverse * value for value in left), prime)


def prime_divisors(number: int) -> tuple[int, ...]:
    answer = []
    divisor = 2
    while divisor * divisor <= number:
        if number % divisor == 0:
            answer.append(divisor)
            while number % divisor == 0:
                number //= divisor
        divisor += 1
    if number > 1:
        answer.append(number)
    return tuple(answer)


def fp_is_irreducible(polynomial: tuple[int, ...], prime: int) -> bool:
    polynomial = fp_trim(polynomial, prime)
    degree = len(polynomial) - 1
    assert degree >= 1 and polynomial[-1] == 1
    x = (0, 1)
    if fp_power_mod(x, prime**degree, polynomial, prime) != x:
        return False
    for divisor in prime_divisors(degree):
        test = fp_subtract(
            fp_power_mod(x, prime ** (degree // divisor), polynomial, prime),
            x,
            prime,
        )
        if len(fp_gcd(polynomial, test, prime)) > 1:
            return False
    return True


def find_full_coefficient_irreducible(degree: int) -> tuple[int, tuple[int, ...]]:
    for prime in (3, 5, 7, 11, 13, 17, 19):
        for lower in product(range(1, prime), repeat=degree):
            polynomial = tuple(lower) + (1,)
            if fp_is_irreducible(polynomial, prime):
                return prime, polynomial
    raise AssertionError(f"no test polynomial found in degree {degree}")


def fp_vector(value: tuple[int, ...], width: int, prime: int) -> list[int]:
    return [value[i] % prime if i < len(value) else 0 for i in range(width)]


def fp_rank(vectors: list[list[int]], prime: int) -> int:
    if not vectors:
        return 0
    matrix = [[entry % prime for entry in row] for row in vectors]
    rows = len(matrix)
    columns = len(matrix[0])
    rank = 0
    for column in range(columns):
        pivot = next((i for i in range(rank, rows) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, prime)
        matrix[rank] = [(inverse * value) % prime for value in matrix[rank]]
        for i in range(rows):
            if i != rank and matrix[i][column]:
                factor = matrix[i][column]
                matrix[i] = [
                    (x - factor * y) % prime
                    for x, y in zip(matrix[i], matrix[rank])
                ]
        rank += 1
        if rank == rows:
            break
    return rank


def check_finite_field_arbitrary_r_rank() -> dict[str, object]:
    certificates = []
    x = (0, 1)
    for r in range(3, 8):
        degree = r - 1
        prime, polynomial = find_full_coefficient_irreducible(degree)
        assert all(coefficient % prime for coefficient in polynomial)
        assert fp_is_irreducible(polynomial, prime)
        for frobenius_level in (0, 1, 2):
            elements = [
                fp_power_mod(x, i * prime**frobenius_level, polynomial, prime)
                for i in range(r)
            ]
            vectors = [fp_vector(value, degree, prime) for value in elements]
            assert fp_rank(vectors, prime) == degree
            for subset in combinations(vectors, degree):
                assert fp_rank(list(subset), prime) == degree
            relation = [0] * degree
            for coefficient, vector in zip(polynomial, vectors):
                relation = [
                    (left + coefficient * right) % prime
                    for left, right in zip(relation, vector)
                ]
            assert relation == [0] * degree
        certificates.append((r, prime, polynomial))
    return {
        "orders_checked": "r=3..7",
        "certificates": certificates,
        "rank_statement": "every r-1 subset has rank r-1; one full-support relation",
        "scope": "finite periodic algebraic stress, not a mixing one-orbit model",
    }


def check_fannes_and_capacity_numbers() -> dict[str, object]:
    rho = Fraction(1, 4)
    r = 4
    law = soft_parity_law(r, rho)
    uniform = uniform_law((-1, 1), r)
    tv = float(total_variation(law, uniform))
    omega = h2(tv) + tv * log(2**r - 1)
    defect = total_correlation(law)
    assert defect <= omega + 2e-14

    # The lower bound produced by (4.10) remains delta/r for equal shapes;
    # this is not a check that actual global total correlation is nonadditive.
    for k_shapes in (1, 2, 5, 20):
        weighted_average = (k_shapes * defect) / (k_shapes * r)
        assert isclose(weighted_average, defect / r, abs_tol=2e-14)
    return {
        "rho": str(rho),
        "TV": tv,
        "defect": defect,
        "Fannes_bound": omega,
        "fractional_cover_scope": "this estimate gives delta/r for every K; no nonadditivity claim",
    }


def check_report_contract() -> dict[str, object]:
    report = Path(__file__).with_name("translation_secret_network_r658.md")
    text = report.read_text(encoding="utf-8")
    required = (
        "endpoint total-correlation identity",
        "Exact relative-Pinsker localization before coding",
        "E(product_(i=1)^k U^(n_i(m))f_i | Pi)",
        "sum_j w_j(N-D_j)delta_j",
        "N>=max_j D_j",
        "Canonical exact Markovization",
        "unrestricted entropy-vector lower bound on a later innovation =0",
        "not a scalar one-orbit countermodel",
        "no transient residue",
        "uniform Gibbs radius alone",
        "No sharpness is",
        "Fannes--Audenaert",
        "q(u)=u^31+u^3+1",
        "Negative and interlaced original rows",
        "No such theorem is",
        "universal entropy and information-complexity inequalities used here",
        "This does not prove a zero lower bound for scalar mixing one-orbit",
        "neither realizes the common-syndrome joint network",
        "Conditioning alone has no automatic favorable sign in this ledger",
        "no uniform upper bound on the primitivity exponent or mixing time",
        "This entropy route can reopen only",
        "epsilon_cond=H(Z|C)=h-delta+e.                       (5.13)",
        "p_MAP<=1-exp(-epsilon_cond)<=epsilon_cond.           (5.15)",
    )
    for phrase in required:
        assert phrase in text, phrase
    assert len(text.splitlines()) >= 1000
    return {"report_lines": len(text.splitlines()), "required_phrases": len(required)}


def main() -> None:
    checks = (
        ("soft parity", check_soft_parity),
        ("endpoint identity with e>0", check_endpoint_identity_with_coalition_defect),
        ("repeated syndrome", check_repeated_syndrome),
        ("de Bruijn Markov chain", check_debruijn_chain),
        ("nonunit weighted Shearer boundary", check_nonunit_weighted_shearer_boundary),
        ("canonical Markovization", check_canonical_markovization),
        ("forbidden-word Markovization", check_forbidden_word_markovization),
        ("Gibbs susceptibility only", check_gibbs_susceptibility),
        ("LFSR", check_lfsr),
        ("finite-field arbitrary-r rank", check_finite_field_arbitrary_r_rank),
        ("Fannes and cover", check_fannes_and_capacity_numbers),
        ("report contract", check_report_contract),
    )
    for label, check in checks:
        result = check()
        print(f"{label}: PASS")
        for key, value in result.items():
            print(f"  {key}: {value}")
    print("all R-658 translation-secret-network checks passed")


if __name__ == "__main__":
    main()

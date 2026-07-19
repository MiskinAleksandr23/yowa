#!/usr/bin/env python3
"""Exact finite checks for common_shift_replication_r685.md.

All probability calculations use fractions.Fraction.  The script checks the
finite algebra behind the TV extraction recursion, covariance concentration,
hard/soft parity, adaptive incomplete transcripts, simultaneous load-two
redirection, the optimal radius formula, superlacunary collision avoidance,
and the primitive one-shape Markov compiler.  The qualitative mixing and
ordinary-limit arguments are proved in the report.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


F = Fraction
SIGNS = (-1, 1)


def prod_int(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def tv(first, second):
    keys = set(first) | set(second)
    return sum(abs(first.get(key, 0) - second.get(key, 0)) for key in keys) / 2


def marginal(law, coordinates):
    answer = {}
    for word, mass in law.items():
        key = tuple(word[index] for index in coordinates)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def soft_parity_law(r, rho):
    rho = F(rho)
    assert abs(rho) <= 1
    law = {}
    for word in product(SIGNS, repeat=r):
        law[word] = F(1, 2**r) * (1 + rho * prod_int(word))
    assert sum(law.values(), F(0)) == 1
    assert all(mass >= 0 for mass in law.values())
    return law


def tensor_rows(one_row_law, copies):
    words = tuple(one_row_law)
    law = {}
    for rows in product(words, repeat=copies):
        law[rows] = prod_int(one_row_law[row] for row in rows)
    assert sum(law.values(), F(0)) == 1
    return law


def expectation(law, statistic):
    return sum((mass * statistic(word) for word, mass in law.items()), F(0))


def check_soft_parity_replication_and_redirection():
    r, copies, rho = 4, 3, F(3, 5)
    one = soft_parity_law(r, rho)

    # Every proper role marginal is exactly fair product.
    for size in range(r):
        for roles in combinations(range(r), size):
            observed = marginal(one, roles)
            expected = {
                word: F(1, 2**size) for word in product(SIGNS, repeat=size)
            }
            assert observed == expected

    law = tensor_rows(one, copies)
    row_parity = lambda rows, a: prod_int(rows[a])
    means = [expectation(law, lambda rows, a=a: row_parity(rows, a)) for a in range(copies)]
    assert means == [rho] * copies
    for a, b in combinations(range(copies), 2):
        mixed = expectation(
            law, lambda rows, a=a, b=b: row_parity(rows, a) * row_parity(rows, b)
        )
        assert mixed - means[a] * means[b] == 0

    empirical = lambda rows: sum(row_parity(rows, a) for a in range(copies)) / F(copies)
    empirical_mean = expectation(law, empirical)
    empirical_var = expectation(law, lambda rows: (empirical(rows) - empirical_mean) ** 2)
    assert empirical_mean == rho
    assert empirical_var == (1 - rho * rho) / copies

    positive = lambda rows, a: F(1 + row_parity(rows, a), 2)
    p = (1 + rho) / 2
    positive_average = lambda rows: sum(positive(rows, a) for a in range(copies)) / F(copies)
    positive_var = expectation(
        law, lambda rows: (positive_average(rows) - p) ** 2
    )
    assert positive_var == p * (1 - p) / copies

    # A monomial using each role once retains rho precisely for an aligned
    # replica label.  Every nonconstant graph redirection loses it.
    for alpha in product(range(copies), repeat=r):
        actual = expectation(
            law,
            lambda rows, alpha=alpha: prod_int(rows[alpha[i]][i] for i in range(r)),
        )
        predicted = rho if len(set(alpha)) == 1 else F(0)
        assert actual == predicted

    return empirical_var, positive_var


def check_full_fourier_support():
    r, copies, rho = 3, 2, F(-2, 5)
    law = tensor_rows(soft_parity_law(r, rho), copies)
    cells = tuple((a, i) for a in range(copies) for i in range(r))
    for mask in range(1 << len(cells)):
        selected = {cells[j] for j in range(len(cells)) if (mask >> j) & 1}
        actual = expectation(
            law,
            lambda rows, selected=selected: prod_int(rows[a][i] for a, i in selected),
        )
        completed = 0
        predicted = F(1)
        for a in range(copies):
            roles = {i for aa, i in selected if aa == a}
            if roles and roles != set(range(r)):
                predicted = F(0)
                break
            if roles:
                completed += 1
        if predicted:
            predicted = rho**completed
        assert actual == predicted


def incomplete_protocol(rows, seed):
    """Adaptive protocol which never completes either three-role row."""
    queries = []

    def ask(a, i):
        answer = rows[a][i]
        queries.append((a, i, answer))
        return answer

    if seed == 0:
        first = ask(0, 0)
        if first == 1:
            ask(0, 1)
            second = ask(1, 2)
        else:
            ask(0, 2)
            second = ask(1, 1)
        if second == first:
            ask(1, 0)
    else:
        first = ask(1, 2)
        if first == -1:
            ask(1, 1)
            second = ask(0, 0)
        else:
            ask(1, 0)
            second = ask(0, 1)
        if second != first:
            ask(0, 2)

    for a in range(2):
        assert len({i for aa, i, _ in queries if aa == a}) < 3
    return seed, tuple(queries)


def completing_protocol(rows):
    """Completes row zero on a proper-prefix event of probability one half."""
    queries = [(0, 0, rows[0][0]), (0, 1, rows[0][1])]
    full = rows[0][0] * rows[0][1] == 1
    if full:
        queries.append((0, 2, rows[0][2]))
    else:
        queries.append((1, 0, rows[1][0]))
    return tuple(queries), full


def transcript_law(law, protocol, seeds=(None,)):
    answer = {}
    full_mass = F(0)
    for rows, mass in law.items():
        for seed in seeds:
            weight = mass / len(seeds)
            result = protocol(rows) if seed is None else protocol(rows, seed)
            if isinstance(result, tuple) and len(result) == 2 and isinstance(result[1], bool):
                transcript, full = result
                if full:
                    full_mass += weight
            else:
                transcript = result
            answer[transcript] = answer.get(transcript, F(0)) + weight
    assert sum(answer.values(), F(0)) == 1
    return answer, full_mass


def check_adaptive_transcripts():
    rho = F(3, 7)
    actual = tensor_rows(soft_parity_law(3, rho), 2)
    product_law = tensor_rows(soft_parity_law(3, 0), 2)

    p_trans, _ = transcript_law(actual, incomplete_protocol, seeds=(0, 1))
    q_trans, _ = transcript_law(product_law, incomplete_protocol, seeds=(0, 1))
    assert p_trans == q_trans

    p_full_trans, p_full = transcript_law(actual, completing_protocol)
    q_full_trans, q_full = transcript_law(product_law, completing_protocol)
    assert p_full == q_full == F(1, 2)
    assert tv(p_full_trans, q_full_trans) == abs(rho) * q_full / 2
    return p_full


def fair_product_law(length, p):
    law = {}
    for bits in product((0, 1), repeat=length):
        law[bits] = prod_int(p if bit else 1 - p for bit in bits)
    return law


def check_finite_algebra_tv_recursion():
    """Exact algebra used when a new approximately independent atom is added."""
    p = F(2, 5)
    law = {(): F(1)}
    error_budget = F(0)
    for stage in range(1, 6):
        extended = {}
        stage_error = F(0)
        for prefix, mass in law.items():
            sign = -1 if sum(prefix) % 2 else 1
            error = sign * mass / F(100 + 10 * stage)
            assert -mass * p <= error <= mass * (1 - p)
            extended[prefix + (1,)] = mass * p + error
            extended[prefix + (0,)] = mass * (1 - p) - error
            stage_error += abs(error)
        assert sum(extended.values(), F(0)) == 1
        previous_tv = tv(law, fair_product_law(stage - 1, p))
        current_tv = tv(extended, fair_product_law(stage, p))
        assert current_tv <= previous_tv + stage_error
        error_budget += stage_error
        assert current_tv <= error_budget
        law = extended
    return tv(law, fair_product_law(5, p)), error_budget


def check_covariance_identity_and_bound():
    # A fair sign law with a common positive pair interaction.  The density
    # is positive and every off-diagonal covariance is exactly theta.
    k, theta = 4, F(1, 20)
    law = {}
    for word in product(SIGNS, repeat=k):
        pair_sum = sum(word[i] * word[j] for i, j in combinations(range(k), 2))
        law[word] = F(1, 2**k) * (1 + theta * pair_sum)
    assert all(mass >= 0 for mass in law.values())
    assert sum(law.values(), F(0)) == 1
    means = [expectation(law, lambda word, i=i: word[i]) for i in range(k)]
    assert means == [0] * k
    for i, j in combinations(range(k), 2):
        assert expectation(law, lambda word, i=i, j=j: word[i] * word[j]) == theta
    average = lambda word: sum(word) / F(k)
    variance = expectation(law, lambda word: average(word) ** 2)
    claimed = F(1, k) + F(k - 1, k) * theta
    assert variance == claimed

    # For indicators Z=(1+Y)/2 this is the exact report formula.
    z_average = lambda word: sum(F(1 + value, 2) for value in word) / F(k)
    z_variance = expectation(law, lambda word: (z_average(word) - F(1, 2)) ** 2)
    assert z_variance == F(1, 4 * k) + F(k - 1, k) * theta / 4
    return variance


def optimal_radius(offsets, local_radius):
    low, high = min(offsets), max(offsets)
    brute = min(
        local_radius + max(abs(offset - center) for offset in offsets)
        for center in range(low - 2, high + 3)
    )
    closed = local_radius + (high - low + 1) // 2
    assert brute == closed
    return closed


def check_pairing_addresses_and_radius():
    roots = (-73, -20, 7, 91, 140)
    groups = ((0, 3), (1, 4), (2,))
    q_values = (-17, 0, 23, 61)
    local_radius = 3

    for group in groups:
        representative = group[0]
        differences = {i: roots[i] - roots[representative] for i in group}
        for i in group:
            for q in q_values:
                for u in range(-local_radius, local_radius + 1):
                    original = roots[i] + q + u
                    redirected = roots[representative] + differences[i] + q + u
                    assert original == redirected

        offsets = tuple(q + differences[i] for q in q_values for i in group)
        actual = optimal_radius(offsets, local_radius)
        if len(group) == 1:
            expected_diameter = max(q_values) - min(q_values)
        else:
            gap = abs(roots[group[1]] - roots[group[0]])
            expected_diameter = max(q_values) - min(q_values) + gap
        assert max(offsets) - min(offsets) == expected_diameter
        assert actual == local_radius + (expected_diameter + 1) // 2

    # A fair stationary two-state Markov chain with correlation a^d makes
    # the paired-stream fixed-letter TV error exactly |a|^d/2.
    a = F(1, 2)
    for gap in (1, 3, 8, 15):
        pair_law = {
            (x, y): F(1, 4) * (1 + a**gap * x * y)
            for x, y in product(SIGNS, repeat=2)
        }
        product_law = {(x, y): F(1, 4) for x, y in product(SIGNS, repeat=2)}
        assert tv(pair_law, product_law) == a**gap / 2


def check_superlacunary_collision_bound():
    base, r, radius = 101, 4, 7
    shape = (0,) + tuple(base**i for i in range(1, r))
    offsets = tuple(range(-radius, radius + 1))
    minimum_gap = min(abs(shape[i] - shape[j]) for i, j in combinations(range(r), 2))
    observed = min(
        abs((shape[i] + u) - (shape[j] + v))
        for i, j in combinations(range(r), 2)
        for u in offsets
        for v in offsets
    )
    assert observed >= minimum_gap - 2 * radius > 0

    # Any exact collision pays at least half the root gap in max radius.
    for i, j in combinations(range(r), 2):
        gap = shape[j] - shape[i]
        u = gap // 2
        v = u - gap
        assert shape[i] + u == shape[j] + v
        assert max(abs(u), abs(v)) >= (abs(gap) + 1) // 2
    return minimum_gap, observed


def markov_transition(shape, rho, state, appended):
    old_parity = prod_int(state[d] for d in shape[:-1])
    return F(1, 2) * (1 + rho * appended * old_parity)


def check_primitive_markov_compiler():
    shape, rho = (0, 2, 5), F(2, 5)
    diameter = shape[-1]
    states = tuple(product(SIGNS, repeat=diameter))
    uniform = F(1, 2**diameter)

    for state in states:
        probabilities = [markov_transition(shape, rho, state, z) for z in SIGNS]
        assert sum(probabilities, F(0)) == 1
        assert min(probabilities) == (1 - abs(rho)) / 2

    # Uniform stationarity of the D-block chain.
    for target in states:
        incoming = F(0)
        for predecessor_first in SIGNS:
            predecessor = (predecessor_first,) + target[:-1]
            incoming += uniform * markov_transition(shape, rho, predecessor, target[-1])
        assert incoming == uniform

    selected_law = {}
    for state in states:
        for appended in SIGNS:
            mass = uniform * markov_transition(shape, rho, state, appended)
            word = tuple(state[d] for d in shape[:-1]) + (appended,)
            selected_law[word] = selected_law.get(word, F(0)) + mass
    assert selected_law == soft_parity_law(len(shape), rho)

    # Positivity lets one reach any target state in exactly D appended steps.
    for source in states[:7]:
        for target in states[::5]:
            state = source
            path_mass = F(1)
            for symbol in target:
                path_mass *= markov_transition(shape, rho, state, symbol)
                state = state[1:] + (symbol,)
            assert state == target and path_mass > 0


def check_typed_one_shape_compiler():
    shape = (-91, 0, 17, 10_003)
    for q in (-1_000, 0, 73_221):
        read_addresses = tuple(-h + h + q for h in shape)
        assert read_addresses == (q,) * len(shape)


def check_report_markers():
    report = Path(__file__).with_name("common_shift_replication_r685.md").read_text()
    required = (
        "sparse iid extraction after freezing the row",
        "pairing into `ceil(r/2)` moving streams",
        "The shift-versus-gap circle",
        "Hard and soft parity",
        "unsupported implication is",
        "R-609",
        "R-618",
        "R-667",
        "R-680",
        "R-681",
    )
    for marker in required:
        assert marker in report


def main():
    empirical_var, indicator_var = check_soft_parity_replication_and_redirection()
    check_full_fourier_support()
    full_probability = check_adaptive_transcripts()
    recursion_tv, recursion_budget = check_finite_algebra_tv_recursion()
    covariance_var = check_covariance_identity_and_bound()
    check_pairing_addresses_and_radius()
    minimum_gap, observed_gap = check_superlacunary_collision_bound()
    check_primitive_markov_compiler()
    check_typed_one_shape_compiler()
    check_report_markers()
    print("R-685 exact checks passed")
    print(f"soft parity empirical variance: {empirical_var}")
    print(f"positive-parity indicator variance: {indicator_var}")
    print(f"full-row probability in adaptive audit: {full_probability}")
    print(f"finite-extension TV/budget: {recursion_tv} <= {recursion_budget}")
    print(f"correlated-sign average variance: {covariance_var}")
    print(f"superlacunary address gap: {observed_gap} >= {minimum_gap}-14")


if __name__ == "__main__":
    main()

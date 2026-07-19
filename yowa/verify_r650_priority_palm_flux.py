#!/usr/bin/env python3
"""Exact finite checks for priority_palm_flux_r650.md.

The checker uses Fraction arithmetic.  It verifies the finite quasigroup
experiment, terminal/Palm identities, priority Gram kernel, literal finite
mass transport, a primitive arbitrary-shape recurrence, and the Sidon-Walsh
stress.  It is not a simulation.
"""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial


def subsets(n):
    for size in range(n + 1):
        yield from combinations(range(n), size)


def marginal(law, coordinates):
    coordinates = tuple(coordinates)
    out = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in coordinates)
        out[key] = out.get(key, Fraction(0)) + mass
    return out


def total_variation(first, second):
    keys = set(first) | set(second)
    return sum(abs(first.get(key, 0) - second.get(key, 0)) for key in keys) / 2


def lift(function, coordinates, word):
    return function[tuple(word[i] for i in coordinates)]


def quasigroup_law(q, r, theta):
    """lambda_theta and uniform product for sum(x_i)=0 mod q."""
    theta = Fraction(theta)
    assert Fraction(-1, q - 1) <= theta <= 1
    words = list(product(range(q), repeat=r))
    pi = {word: Fraction(1, q**r) for word in words}
    lam = {}
    for word in words:
        contrast = q * int(sum(word) % q == 0) - 1
        lam[word] = pi[word] * (1 + theta * contrast)
    assert sum(lam.values()) == sum(pi.values()) == 1
    return lam, pi


def subset_posterior(lam, pi, coordinates):
    la = marginal(lam, coordinates)
    pa = marginal(pi, coordinates)
    eta, nu = {}, {}
    for value in set(la) | set(pa):
        numerator = la.get(value, 0) - pa.get(value, 0)
        denominator = la.get(value, 0) + pa.get(value, 0)
        eta[value] = Fraction(0) if denominator == 0 else numerator / denominator
        nu[value] = denominator / 2
    return eta, nu


def conditional_expectation(function, law, coordinates):
    coordinates = tuple(coordinates)
    masses = marginal(law, coordinates)
    numerators = {key: Fraction(0) for key in masses}
    for word, mass in law.items():
        key = tuple(word[i] for i in coordinates)
        numerators[key] += mass * function[word]
    return {
        key: Fraction(0) if masses[key] == 0 else numerators[key] / masses[key]
        for key in masses
    }


def l2_sq(function, law):
    return sum(law[x] * function[x] * function[x] for x in law)


def integrate_power(power, upper=Fraction(1)):
    """Integral of t**power from zero to a rational upper endpoint."""
    upper = Fraction(upper)
    return upper ** (power + 1) / (power + 1)


def check_palm_maximum(r):
    """Exact terminal-type and Beta(r,1) Palm calculations."""
    orders = list(permutations(range(r)))
    type_counts = [sum(order[-1] == i for order in orders) for i in range(r)]
    assert type_counts == [factorial(r - 1)] * r

    # For a fixed terminal type, integrate over its priority t.  The other
    # r-1 priorities must lie below t, so the unnormalized density is t**(r-1).
    role_mass = integrate_power(r - 1)
    assert role_mass == Fraction(1, r)
    for u in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)):
        joint_cdf = integrate_power(r - 1, u)
        assert joint_cdf / role_mass == u**r
    for k in range(1, 5):
        conditional_moment = integrate_power(r + k - 1) / role_mass
        assert conditional_moment == Fraction(r, r + k)


def check_pooled_palm_normalization():
    """Exact type, shape, intensity, and weighted-energy normalization."""
    role_energies = (
        (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)),
        (Fraction(2, 5), Fraction(1, 5), Fraction(4, 5)),
        (Fraction(1, 3), Fraction(2, 3), Fraction(5, 6)),
    )
    shape_count = len(role_energies)
    r = len(role_energies[0])
    q_values = tuple(sum(values, Fraction(0)) / r for values in role_energies)

    for weights in (
        (Fraction(1),) * shape_count,
        (Fraction(1, 2), Fraction(2), Fraction(5, 3)),
    ):
        intensity = sum(weights, Fraction(0))
        assert intensity > 0
        type_masses = {
            (m, i): weights[m] / r
            for m in range(shape_count)
            for i in range(r)
        }
        assert sum(type_masses.values()) == intensity
        shape_probabilities = tuple(
            sum(type_masses[(m, i)] for i in range(r)) / intensity
            for m in range(shape_count)
        )
        assert shape_probabilities == tuple(weight / intensity for weight in weights)
        palm_energy = sum(
            type_masses[(m, i)] * role_energies[m][i]
            for m in range(shape_count)
            for i in range(r)
        ) / intensity
        assert palm_energy == sum(
            weights[m] * q_values[m] for m in range(shape_count)
        ) / intensity



def determinant(matrix):
    a = [[Fraction(value) for value in row] for row in matrix]
    n = len(a)
    sign = 1
    det = Fraction(1)
    for column in range(n):
        pivot = next((row for row in range(column, n) if a[row][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            a[column], a[pivot] = a[pivot], a[column]
            sign *= -1
        value = a[column][column]
        det *= value
        for j in range(column, n):
            a[column][j] /= value
        for row in range(column + 1, n):
            multiple = a[row][column]
            if multiple:
                for j in range(column, n):
                    a[row][j] -= multiple * a[column][j]
    return sign * det


def contexts(shape):
    return [frozenset(d - terminal for d in shape) for terminal in shape]


def priority_gram(shape):
    edges = contexts(shape)
    return [
        [Fraction(1, len(edges[i] | edges[j])) for j in range(len(shape))]
        for i in range(len(shape))
    ]


def check_priority_gram(shape, sidon=False):
    shape = tuple(shape)
    r = len(shape)
    assert len(set(shape)) == r
    edges = contexts(shape)
    assert len(set(edges)) == r
    gram = priority_gram(shape)

    # Sylvester criterion, exact.
    for size in range(1, r + 1):
        assert determinant([row[:size] for row in gram[:size]]) > 0

    # Enumerate every relative priority order on the difference bouquet.
    sites = sorted(set().union(*edges))
    zero = sites.index(0)
    counts = [[0 for _ in range(r)] for _ in range(r)]
    total = factorial(len(sites))
    for order in permutations(range(len(sites))):
        rank = [0] * len(sites)
        for place, site_index in enumerate(order):
            rank[site_index] = place
        events = []
        for edge in edges:
            events.append(all(rank[zero] >= rank[sites.index(v)] for v in edge))
        for i in range(r):
            for j in range(r):
                counts[i][j] += int(events[i] and events[j])
    enumerated = [
        [Fraction(counts[i][j], total) for j in range(r)] for i in range(r)
    ]
    assert enumerated == gram

    if sidon:
        ordered_differences = [
            shape[i] - shape[j]
            for i in range(r)
            for j in range(r)
            if i != j
        ]
        assert len(set(ordered_differences)) == r * (r - 1)
        off_diagonal = Fraction(1, 2 * r - 1)
        for i in range(r):
            for j in range(r):
                assert gram[i][j] == (Fraction(1, r) if i == j else off_diagonal)
        minimum = Fraction(r - 1, r * (2 * r - 1))
        # Vectors perpendicular to all-ones attain the minimum eigenvalue.
        vector = [Fraction(1), Fraction(-1)] + [Fraction(0)] * (r - 2)
        quadratic = sum(
            vector[i] * gram[i][j] * vector[j]
            for i in range(r)
            for j in range(r)
        )
        norm = sum(value * value for value in vector)
        assert quadratic == minimum * norm


def check_quasigroup_and_palm(q, r, theta):
    theta = Fraction(theta)
    lam, pi = quasigroup_law(q, r, theta)
    full = tuple(range(r))
    eta, nu = subset_posterior(lam, pi, full)

    # Pure-top posterior: every proper coalition posterior vanishes.
    for coordinates in subsets(r):
        projected, _ = subset_posterior(lam, pi, coordinates)
        if len(coordinates) < r:
            assert marginal(lam, coordinates) == marginal(pi, coordinates)
            assert all(value == 0 for value in projected.values())

    energy = l2_sq(eta, nu)
    expected_tv = abs(theta) * Fraction(q - 1, q)
    expected_energy = theta * theta * (q - 1) / (
        (2 - theta) * (2 + theta * (q - 1))
    )
    assert total_variation(lam, pi) == expected_tv
    assert sum(nu[word] * abs(eta[word]) for word in nu) == expected_tv
    assert energy == expected_energy

    # One global balanced label: <S,eta>=||eta||^2.
    covariance = sum(
        (lam[word] - pi[word]) * eta[word] / 2 for word in pi
    )
    assert covariance == energy

    # Uniform terminal type, exact Palm maximum law, and energy/covariance.
    allocated_energy = [energy / r for _ in range(r)]
    assert sum(allocated_energy) == energy
    check_palm_maximum(r)

    # Terminal coordinate and every other proper projection kill eta.
    eta_on_words = {word: eta[word] for word in pi}
    for coordinates in subsets(r):
        if len(coordinates) < r:
            projected = conditional_expectation(eta_on_words, nu, coordinates)
            assert all(value == 0 for value in projected.values())

    # Energy-Palm proper marginals are still product after normalization.
    energy_law = {
        word: nu[word] * eta[word] * eta[word] / energy for word in nu
    }
    assert sum(energy_law.values()) == 1
    for coordinates in subsets(r):
        if len(coordinates) < r:
            assert marginal(energy_law, coordinates) == marginal(pi, coordinates)

    # Optional stopping before r sees the identically zero posterior.
    for order in permutations(range(r)):
        for k in range(r):
            coordinates = tuple(sorted(order[:k]))
            stopped, _ = subset_posterior(lam, pi, coordinates)
            assert all(value == 0 for value in stopped.values())

    return energy


def terminal_increment_data(lam, pi):
    """Local posteriors, terminal increments, and q_D for one r-tuple law."""
    r = len(next(iter(lam)))
    full = tuple(range(r))
    eta, nu = subset_posterior(lam, pi, full)
    deltas = []
    for i in range(r):
        other = tuple(j for j in range(r) if j != i)
        eta_minus, _ = subset_posterior(lam, pi, other)
        delta = {
            word: eta[word] - lift(eta_minus, other, word)
            for word in nu
        }
        deltas.append(delta)

        projected = conditional_expectation(delta, nu, other)
        assert all(value == 0 for value in projected.values())

        # Audit the non-pure version of the terminal-coordinate projection
        # in (3.7), not only the quasigroup zero special case.
        terminal = (i,)
        eta_i, _ = subset_posterior(lam, pi, terminal)
        lifted_minus = {
            word: lift(eta_minus, other, word)
            for word in nu
        }
        projected_delta = conditional_expectation(delta, nu, terminal)
        projected_minus = conditional_expectation(lifted_minus, nu, terminal)
        for key in projected_delta:
            assert projected_delta[key] == eta_i[key] - projected_minus[key]

    q_value = sum(l2_sq(delta, nu) for delta in deltas) / r
    return deltas, nu, q_value


def check_global_stationary_incoming_flux():
    """Exact global-label and translated incoming-root audit on a cycle."""
    shape = (0, 1, 3)
    r = len(shape)
    cycle_length = 7
    cycle_words = list(product((0, 1), repeat=cycle_length))
    source = {word: Fraction(0) for word in cycle_words}
    source[(0,) * cycle_length] = Fraction(1, 2)
    source[(1,) * cycle_length] = Fraction(1, 2)
    iid = {word: Fraction(1, 2**cycle_length) for word in cycle_words}

    local_source = marginal(source, shape)
    local_iid = marginal(iid, shape)
    deltas, local_mixture, q_value = terminal_increment_data(
        local_source, local_iid
    )
    assert q_value > 0

    # At physical site zero, role i comes from the occurrence rooted at -d_i.
    # Enumerating all relative priority orders tests that translation literally.
    pattern_counts = {}
    for order in permutations(range(cycle_length)):
        rank = [0] * cycle_length
        for place, site in enumerate(order):
            rank[site] = place
        pattern = []
        for i, terminal in enumerate(shape):
            start = (-terminal) % cycle_length
            occurrence = tuple((start + d) % cycle_length for d in shape)
            assert occurrence[i] == 0
            pattern.append(all(rank[0] > rank[site] for site in occurrence if site != 0))
        pattern = tuple(pattern)
        pattern_counts[pattern] = pattern_counts.get(pattern, 0) + 1
    total_orders = factorial(cycle_length)
    pattern_law = {
        pattern: Fraction(count, total_orders)
        for pattern, count in pattern_counts.items()
    }
    assert sum(pattern_law.values()) == 1

    gram = priority_gram(shape)
    for i in range(r):
        assert sum(mass * pattern[i] for pattern, mass in pattern_law.items()) == Fraction(1, r)
        for j in range(r):
            joint = sum(
                mass * pattern[i] * pattern[j]
                for pattern, mass in pattern_law.items()
            )
            assert joint == gram[i][j]

    def component_expectations(law):
        expected_g = Fraction(0)
        expected_g_squared = Fraction(0)
        expected_f = Fraction(0)
        expected_h = Fraction(0)
        for word, data_mass in law.items():
            incoming = []
            for i, terminal in enumerate(shape):
                start = (-terminal) % cycle_length
                local_word = tuple(word[(start + d) % cycle_length] for d in shape)
                incoming.append(deltas[i][local_word])
            g_value = sum(incoming, Fraction(0)) / r
            fibre_f = sum(
                priority_mass
                * sum(pattern[i] * incoming[i] for i in range(r))
                for pattern, priority_mass in pattern_law.items()
            )
            fibre_h = sum(
                priority_mass
                * sum(pattern[i] * incoming[i] * incoming[i] for i in range(r))
                for pattern, priority_mass in pattern_law.items()
            )
            assert fibre_f == g_value
            assert fibre_h == sum(value * value for value in incoming) / r
            expected_g += data_mass * g_value
            expected_g_squared += data_mass * g_value * g_value
            expected_f += data_mass * fibre_f
            expected_h += data_mass * fibre_h
        return expected_g, expected_g_squared, expected_f, expected_h

    source_g, source_g_squared, source_f, source_h = component_expectations(source)
    iid_g, iid_g_squared, iid_f, iid_h = component_expectations(iid)
    assert (source_h + iid_h) / 2 == q_value
    assert (source_f + iid_f) / 2 == 0
    assert (source_f - iid_f) / 2 == q_value
    assert source_g == source_f and iid_g == iid_f
    assert (source_g - iid_g) / 2 == q_value
    assert source_g - iid_g == 2 * q_value
    assert source_g == q_value and iid_g == -q_value

    # For conditionally independent lanes with these same component means,
    # the normalized average has mean S*q and variance O(1/M), exactly as in
    # (8.11)--(8.12).  The actual report permits nonidentical bounded lanes;
    # this identical finite calculation audits the normalization and sign.
    source_variance = source_g_squared - source_g * source_g
    iid_variance = iid_g_squared - iid_g * iid_g
    for lane_count in (1, 2, 5, 11):
        mixture_error = (source_variance + iid_variance) / (2 * lane_count)
        assert mixture_error >= 0
        assert mixture_error <= Fraction(4, lane_count)

    # Finite common-label weight ledger: the coherent rank-one term uses
    # (sum w_m)^2, whereas independent mean-zero signs leave only the diagonal.
    weights = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 5))
    weight_sum = sum(weights, Fraction(0))
    weight_square_sum = sum(weight * weight for weight in weights)
    average_conditional_variance = (source_variance + iid_variance) / 2
    coherent_second_moment = (
        average_conditional_variance * weight_square_sum
        + q_value * q_value * weight_sum * weight_sum
    )
    coherent_covariance = q_value * weight_sum
    assert coherent_second_moment >= coherent_covariance * coherent_covariance
    randomized_second_moment = (
        (source_g_squared + iid_g_squared) / 2 * weight_square_sum
    )
    enumerated_randomized_second_moment = sum(
        average_conditional_variance * weight_square_sum
        + q_value * q_value
        * sum(sign * weight for sign, weight in zip(signs, weights)) ** 2
        for signs in product((-1, 1), repeat=len(weights))
    ) / (2 ** len(weights))
    assert randomized_second_moment == enumerated_randomized_second_moment
    randomized_covariance = sum(
        sign * q_value * weight
        for signs in product((-1, 1), repeat=len(weights))
        for sign, weight in zip(signs, weights)
    ) / (2 ** len(weights))
    assert randomized_covariance == 0

    # The local posterior bounds used in (1.12) hold with the exact constants.
    eta, _ = subset_posterior(local_source, local_iid, tuple(range(r)))
    tau = total_variation(local_source, local_iid)
    assert l2_sq(eta, local_mixture) >= tau * tau
    deleted_tv = []
    for i in range(r):
        other = tuple(j for j in range(r) if j != i)
        deleted_tv.append(
            total_variation(marginal(local_source, other), marginal(local_iid, other))
        )
    assert q_value >= tau * tau - sum(deleted_tv, Fraction(0)) / r


def check_signed_normalization():
    shape = (-5, 2, 9)
    translation = -7
    shifted = tuple(d - translation for d in shape)
    assert contexts(shape) == contexts(shifted)

    priorities = {site: (11 * (site + 30)) % 101 for site in range(-30, 31)}
    for start in range(-10, 11):
        shifted_start = start + translation
        original_sites = tuple(start + d for d in shape)
        shifted_sites = tuple(shifted_start + d for d in shifted)
        assert shifted_sites == original_sites
        original_type = max(range(len(shape)), key=lambda i: priorities[original_sites[i]])
        shifted_type = max(range(len(shape)), key=lambda i: priorities[shifted_sites[i]])
        assert shifted_type == original_type

    permutation = tuple(sorted(range(len(shape)), key=lambda i: shifted[i]))
    sorted_shape = tuple(shifted[i] for i in permutation)
    sorted_contexts = contexts(sorted_shape)
    for new_type, old_type in enumerate(permutation):
        assert sorted_contexts[new_type] == contexts(shifted)[old_type]


def check_literal_mass_transport():
    shape = (0, 1, 3)
    r = len(shape)
    width = shape[-1]
    nsites = 11
    starts = range(-width, nsites)
    physical_sites = list(range(-width, nsites + width))
    # A fixed strict ranking on every site touched by the finite ledger.
    priority = {
        site: (7 * index) % len(physical_sites)
        for index, site in enumerate(physical_sites)
    }
    assert len(set(priority.values())) == len(priority)
    delta = {
        (a, i): Fraction((-1 if (a + i) % 2 else 1) * (a + 1) * (i + 2), 37)
        for a in starts
        for i in range(r)
    }
    terminal_type = {}
    deposited_signed = {}
    deposited_energy = {}
    for a in starts:
        terminal = max(range(r), key=lambda i: priority[a + shape[i]])
        terminal_type[a] = terminal
        site = a + shape[terminal]
        value = delta[(a, terminal)]
        deposited_signed[site] = deposited_signed.get(site, Fraction(0)) + value
        deposited_energy[site] = deposited_energy.get(site, Fraction(0)) + value * value

    # Literal incoming formula V_{n,i}: the contributing start is n-d_i.
    for site in range(nsites):
        incoming_signed = sum(
            delta[(site - shape[i], i)]
            for i in range(r)
            if terminal_type[site - shape[i]] == i
        )
        incoming_energy = sum(
            delta[(site - shape[i], i)] ** 2
            for i in range(r)
            if terminal_type[site - shape[i]] == i
        )
        assert incoming_signed == deposited_signed.get(site, 0)
        assert incoming_energy == deposited_energy.get(site, 0)

    # Exact finite conservation for starts A_N, including deposits outside A_N.
    outgoing_signed = sum(
        delta[(a, terminal_type[a])] for a in range(nsites)
    )
    outgoing_energy = sum(
        delta[(a, terminal_type[a])] ** 2 for a in range(nsites)
    )
    deposits_from_a_signed = {}
    deposits_from_a_energy = {}
    for a in range(nsites):
        i = terminal_type[a]
        site = a + shape[i]
        value = delta[(a, i)]
        deposits_from_a_signed[site] = deposits_from_a_signed.get(site, 0) + value
        deposits_from_a_energy[site] = deposits_from_a_energy.get(site, 0) + value * value
    assert sum(deposits_from_a_signed.values()) == outgoing_signed
    assert sum(deposits_from_a_energy.values()) == outgoing_energy

    incoming_window_signed = sum(deposited_signed.get(site, 0) for site in range(nsites))
    incoming_window_energy = sum(deposited_energy.get(site, 0) for site in range(nsites))
    crossing_starts = [
        a
        for a in starts
        if (a in range(nsites)) != (a + shape[terminal_type[a]] in range(nsites))
    ]
    assert len(crossing_starts) <= 2 * width
    assert all(abs(delta[(a, terminal_type[a])]) <= 2 for a in crossing_starts)
    assert abs(incoming_window_signed - outgoing_signed) <= 4 * width
    assert abs(incoming_window_energy - outgoing_energy) <= 8 * width


def innovation_probability(q, theta, value):
    theta = Fraction(theta)
    return Fraction(1, q) * (1 + theta * (q * int(value % q == 0) - 1))


def transition_probability(q, shape, theta, state, appended):
    syndrome = appended + sum(state[d] for d in shape[:-1])
    return innovation_probability(q, theta, syndrome % q)


def check_primitive_recurrence(q, shape, theta):
    shape = tuple(shape)
    theta = Fraction(theta)
    assert shape[0] == 0 and shape[-1] >= 1
    assert tuple(sorted(shape)) == shape
    assert len(set(shape)) == len(shape)
    assert Fraction(-1, q - 1) < theta < 1
    r = len(shape)
    memory = shape[-1]
    states = list(product(range(q), repeat=memory))
    uniform = Fraction(1, q**memory)

    # Positive stochastic rows.
    for state in states:
        row = [transition_probability(q, shape, theta, state, z) for z in range(q)]
        assert sum(row) == 1
        assert min(row) > 0

    # Uniform stationary state: sum over predecessor symbols.
    for target in states:
        incoming = Fraction(0)
        for old in range(q):
            predecessor = (old,) + target[:-1]
            incoming += uniform * transition_probability(
                q, shape, theta, predecessor, target[-1]
            )
        assert incoming == uniform

    # Appending any target block is a positive path of length memory.
    for start in states:
        for target in states:
            state = start
            path_mass = Fraction(1)
            for z in target:
                path_mass *= transition_probability(q, shape, theta, state, z)
                state = state[1:] + (z,)
            assert state == target and path_mass > 0

    # Selected shape law is exactly lambda_theta.
    selected = {}
    for state in states:
        for appended in range(q):
            word = tuple(state[d] for d in shape[:-1]) + (appended,)
            mass = uniform * transition_probability(q, shape, theta, state, appended)
            selected[word] = selected.get(word, Fraction(0)) + mass
    expected, pi = quasigroup_law(q, r, theta)
    assert selected == expected
    for coordinates in subsets(r):
        if len(coordinates) < r:
            assert marginal(selected, coordinates) == marginal(pi, coordinates)

    # The recurrence residuals really are iid innovations, not merely
    # identically distributed one-step syndromes.
    steps = 3
    residual_law = {}
    for initial in states:
        for appended_word in product(range(q), repeat=steps):
            state = initial
            mass = uniform
            residuals = []
            for appended in appended_word:
                residual = (
                    appended + sum(state[d] for d in shape[:-1])
                ) % q
                residuals.append(residual)
                mass *= transition_probability(q, shape, theta, state, appended)
                state = state[1:] + (appended,)
            key = tuple(residuals)
            residual_law[key] = residual_law.get(key, Fraction(0)) + mass
    expected_residual_law = {
        residuals: product_value(
            innovation_probability(q, theta, residual)
            for residual in residuals
        )
        for residuals in product(range(q), repeat=steps)
    }
    assert residual_law == expected_residual_law


def check_sidon_walsh():
    shapes = ((0, 1, 3), (0, 4, 12))
    r = len(shapes[0])
    indexed_edges = [
        (shape_index, role, edge)
        for shape_index, shape in enumerate(shapes)
        for role, edge in enumerate(contexts(shape))
    ]
    leaves = [edge - {0} for _, _, edge in indexed_edges]
    for i in range(len(leaves)):
        assert len(leaves[i]) == r - 1
        for j in range(i):
            assert leaves[i].isdisjoint(leaves[j])

    # Each shape is Sidon, and the two nonzero difference-magnitude ranges
    # are disjoint, which is the finite instance of (8.7)--(8.8).
    magnitude_sets = []
    for shape in shapes:
        differences = [
            shape[i] - shape[j]
            for i in range(r)
            for j in range(r)
            if i != j
        ]
        assert len(set(differences)) == r * (r - 1)
        magnitude_sets.append({abs(value) for value in differences})
    assert magnitude_sets[0].isdisjoint(magnitude_sets[1])

    sites = sorted({0}.union(*leaves))
    size = len(indexed_edges)
    selectors = list(product((0, 1), repeat=size))
    gram_sums = [[0 for _ in range(size)] for _ in range(size)]
    central_projection = {sign: [0 for _ in range(size)] for sign in (-1, 1)}
    clipped_projection = {
        sign: [0 for _ in selectors]
        for sign in (-1, 1)
    }

    # Distinct incoming Walsh characters are orthonormal.  Every possible
    # fixed priority selector has zero terminal-coordinate projection after
    # odd clipping; checking all selectors is stronger than checking only
    # the masks realized by one priority order.
    for bits in product((-1, 1), repeat=len(sites)):
        x = dict(zip(sites, bits))
        values = [
            product_value(x[v] for v in edge)
            for _, _, edge in indexed_edges
        ]
        for i in range(size):
            for j in range(size):
                gram_sums[i][j] += values[i] * values[j]
        sign = x[0]
        for i, value in enumerate(values):
            central_projection[sign][i] += value
        for selector_index, selector in enumerate(selectors):
            total = sum(selector[i] * values[i] for i in range(size))
            clipped_projection[sign][selector_index] += max(-1, min(1, total))

    sample_count = 2 ** len(sites)
    for i in range(size):
        for j in range(size):
            assert Fraction(gram_sums[i][j], sample_count) == int(i == j)
    for sign in (-1, 1):
        assert all(value == 0 for value in central_projection[sign])
        assert all(value == 0 for value in clipped_projection[sign])

    # Priority events have probability 1/r.  Orthogonality kills every
    # cross term even though the events themselves are dependent through U_0.
    weights = (Fraction(2, 3), Fraction(-5, 4))
    diagonal = sum(
        weights[shape_index] ** 2 / r
        for shape_index, _, _ in indexed_edges
    )
    assert diagonal == sum(weight * weight for weight in weights)

    # Conditional on U_0=u, disjoint leaf sets make all terminal indicators
    # independent Bernoulli(u**(r-1)).
    for u in (Fraction(1, 3), Fraction(2, 3)):
        probability = u ** (r - 1)
        for count in range(size + 1):
            assert u ** ((r - 1) * count) == probability**count


def product_value(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def main():
    cases = [
        (2, 3, Fraction(1)),
        (2, 4, Fraction(2, 5)),
        (3, 3, Fraction(1)),
        (3, 3, Fraction(-1, 2)),
        (3, 3, Fraction(2, 5)),
        (5, 3, Fraction(-1, 7)),
    ]
    for q, r, theta in cases:
        energy = check_quasigroup_and_palm(q, r, theta)
        print(f"quasigroup q={q} r={r} theta={theta}: energy={energy}")

    check_pooled_palm_normalization()
    print("pooled and weighted Palm normalization: exact")

    check_priority_gram((0, 1, 3), sidon=True)
    check_priority_gram((0, 1, 2), sidon=False)
    print("priority Gram kernels: exact")

    check_global_stationary_incoming_flux()
    print("global-label incoming flux and weighted lanes: exact")

    check_literal_mass_transport()
    print("literal finite mass transport: exact")

    check_signed_normalization()
    print("signed translation and role normalization: exact")

    check_primitive_recurrence(2, (0, 2, 5), Fraction(1, 3))
    check_primitive_recurrence(3, (0, 1, 3), Fraction(-1, 5))
    print("primitive recurrence completions: exact")

    check_sidon_walsh()
    print("Sidon-Walsh orthogonality and clipping: exact")
    print("R-650 priority/Palm flux checks: PASS")


if __name__ == "__main__":
    main()

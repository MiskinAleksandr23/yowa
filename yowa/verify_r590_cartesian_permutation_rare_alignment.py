#!/usr/bin/env python3
"""Exact finite ledgers for R-590 copy alignment and rare scaling."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from cmath import exp
from math import comb, cos, prod, sin, sqrt


def sign_vectors(n):
    return list(product((-1, 1), repeat=n))


def character(x, mask):
    value = 1
    for a, bit in enumerate(x):
        if mask & (1 << a):
            value *= bit
    return value


def walsh_coefficients(function, n):
    vectors = sign_vectors(n)
    return {
        mask: sum(function[x] * character(x, mask) for x in vectors)
        / (1 << n)
        for mask in range(1 << n)
    }


def function_from_coefficients(coefficients, n):
    return {
        x: sum(
            coefficient * character(x, mask)
            for mask, coefficient in coefficients.items()
        )
        for x in sign_vectors(n)
    }


def permute_vector(x, permutation):
    """The output coordinate a is the input coordinate permutation[a]."""
    return tuple(x[permutation[a]] for a in range(len(x)))


def image_mask(mask, permutation):
    image = 0
    for a in range(len(permutation)):
        if mask & (1 << a):
            image |= 1 << permutation[a]
    return image


def preimage_mask(mask, permutation):
    inverse = [0] * len(permutation)
    for a, image in enumerate(permutation):
        inverse[image] = a
    return image_mask(mask, inverse)


def pure_top_expectation(functions, rho, role_permutations=None):
    """Direct expectation under N iid pure-top sign particles."""
    n = len(next(iter(functions[0])))
    r = len(functions)
    vectors = sign_vectors(n)
    if role_permutations is None:
        role_permutations = [tuple(range(n))] * r

    expectation = Fraction(0)
    for role_vectors in product(vectors, repeat=r):
        probability = Fraction(1)
        for a in range(n):
            top_sign = prod(role_vectors[i][a] for i in range(r))
            probability *= Fraction(1 + rho * top_sign, 1 << r)
        value = prod(
            functions[i][permute_vector(role_vectors[i], role_permutations[i])]
            for i in range(r)
        )
        expectation += probability * value
    return expectation


def rectangle_formula(functions, rho):
    n = len(next(iter(functions[0])))
    hats = [walsh_coefficients(function, n) for function in functions]
    return sum(
        rho ** mask.bit_count() * prod(hat[mask] for hat in hats)
        for mask in range(1 << n)
    )


def check_rectangle_and_permutation_formulas():
    n = 3
    r = 3
    rho = Fraction(2, 5)
    coefficient_lists = [
        {0: Fraction(1, 10), 1: Fraction(1, 5), 6: Fraction(-1, 5),
         7: Fraction(1, 10)},
        {0: Fraction(-1, 8), 2: Fraction(1, 4), 5: Fraction(1, 8),
         7: Fraction(-1, 8)},
        {0: Fraction(1, 7), 4: Fraction(-2, 7), 3: Fraction(1, 7),
         7: Fraction(1, 7)},
    ]
    functions = [function_from_coefficients(c, n) for c in coefficient_lists]
    assert all(abs(value) <= 1 for f in functions for value in f.values())
    assert pure_top_expectation(functions, rho) == rectangle_formula(functions, rho)

    role_permutations = [(1, 0, 2), (2, 0, 1), (0, 2, 1)]
    transformed = [
        {x: functions[i][permute_vector(x, role_permutations[i])]
         for x in sign_vectors(n)}
        for i in range(r)
    ]
    direct = pure_top_expectation(functions, rho, role_permutations)
    assert direct == rectangle_formula(transformed, rho)

    # Check the precise Fourier reindexing under each fixed centralizer.
    original_hats = [walsh_coefficients(function, n) for function in functions]
    transformed_hats = [walsh_coefficients(function, n) for function in transformed]
    for i in range(r):
        for mask in range(1 << n):
            assert transformed_hats[i][mask] == original_hats[i][
                preimage_mask(mask, role_permutations[i])
            ]

    # Independently averaging the role permutations leaves only level sums.
    permutation_list = list(permutations(range(n)))
    averaged = Fraction(0)
    for role_permutations in product(permutation_list, repeat=r):
        transformed = [
            {x: functions[i][permute_vector(x, role_permutations[i])]
             for x in sign_vectors(n)}
            for i in range(r)
        ]
        averaged += rectangle_formula(transformed, rho)
    averaged /= len(permutation_list) ** r

    level_formula = Fraction(0)
    for k in range(n + 1):
        catalogue = comb(n, k)
        level_sums = [
            sum(hat[mask] for mask in range(1 << n)
                if mask.bit_count() == k)
            for hat in original_hats
        ]
        level_formula += (
            rho ** k * prod(level_sums) / catalogue ** (r - 1)
        )
    assert averaged == level_formula

    anchored_average = Fraction(0)
    identity = tuple(range(n))
    for remote_permutations in product(permutation_list, repeat=r - 1):
        role_permutations = (identity,) + remote_permutations
        transformed = [
            {x: functions[i][permute_vector(x, role_permutations[i])]
             for x in sign_vectors(n)}
            for i in range(r)
        ]
        anchored_average += rectangle_formula(transformed, rho)
    anchored_average /= len(permutation_list) ** (r - 1)
    assert anchored_average == level_formula


def check_dictator_alignment_gap():
    n = 4
    r = 3
    rho = Fraction(-3, 5)
    dictator = {x: x[0] for x in sign_vectors(n)}
    functions = [dictator] * r

    # A common copy retains the whole one-particle top response.
    assert pure_top_expectation(functions, rho) == rho

    # Fixed distinct labels split every particle into a proper role subset,
    # hence the three outputs are exactly independent fair signs.
    rematched = [tuple(range(n)), (1, 0, 2, 3), (2, 1, 0, 3)]
    assert pure_top_expectation(functions, rho, rematched) == 0

    # Independent uniform rematching is the mixture with common-label mass
    # n^(1-r), so its exact top coefficient is rho*n^(1-r).
    permutation_list = list(permutations(range(n)))
    averaged = Fraction(0)
    for role_permutations in product(permutation_list, repeat=r):
        # The fixed label tuple is product unless all selected labels agree.
        selected_labels = tuple(permutation[0] for permutation in role_permutations)
        averaged += rho if len(set(selected_labels)) == 1 else 0
    averaged /= len(permutation_list) ** r
    assert averaged == rho / n ** (r - 1)


def symmetric_function(n, values_by_number_of_pluses):
    return {
        x: values_by_number_of_pluses[sum(bit == 1 for bit in x)]
        for x in sign_vectors(n)
    }


def check_symmetric_bounded_no_go_ledger():
    # r=4 makes every catalogue exponent integral, so the Holder bound is
    # checked with exact rational arithmetic.
    n = 4
    r = 4
    rho = Fraction(2, 3)
    value_lists = [
        [Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(1)],
        [Fraction(1), Fraction(-1, 3), Fraction(1, 2), Fraction(-1, 2), Fraction(0)],
        [Fraction(1, 4), Fraction(-3, 4), Fraction(1), Fraction(0), Fraction(-1, 4)],
        [Fraction(-1, 5), Fraction(2, 5), Fraction(-1), Fraction(3, 5), Fraction(1, 5)],
    ]
    functions = [symmetric_function(n, values) for values in value_lists]
    hats = [walsh_coefficients(function, n) for function in functions]

    # Symmetry means a Fourier coefficient depends only on its level.
    for hat in hats:
        for k in range(n + 1):
            assert len({hat[m] for m in range(1 << n)
                        if m.bit_count() == k}) == 1

    correlation = rectangle_formula(functions, rho)
    product_of_means = prod(hat[0] for hat in hats)
    discrepancy = correlation - product_of_means
    soft_bound = max(
        abs(rho) ** k / comb(n, k) for k in range(1, n + 1)
    )
    assert abs(discrepancy) <= soft_bound

    hard_correlation = rectangle_formula(functions, Fraction(1))
    hard_discrepancy = hard_correlation - product_of_means
    full_parity_term = prod(hat[(1 << n) - 1] for hat in hats)
    assert abs(hard_discrepancy - full_parity_term) <= Fraction(1, n)


def elementary_average(n, k):
    catalogue = comb(n, k)
    masks = [mask for mask in range(1 << n) if mask.bit_count() == k]
    return {
        x: Fraction(sum(character(x, mask) for mask in masks), catalogue)
        for x in sign_vectors(n)
    }


def uniform_second_moment(function):
    return sum(value * value for value in function.values()) / len(function)


def check_u_statistics_and_hard_parity():
    n = 4
    k = 2
    r = 3
    rho = Fraction(1, 2)
    statistic = elementary_average(n, k)
    catalogue = comb(n, k)
    assert all(abs(value) <= 1 for value in statistic.values())
    assert uniform_second_moment(statistic) == Fraction(1, catalogue)
    assert pure_top_expectation([statistic] * r, rho) == (
        rho ** k * Fraction(1, catalogue ** (r - 1))
    )

    full_parity = elementary_average(n, n)
    assert pure_top_expectation([full_parity] * r, Fraction(1)) == 1
    assert pure_top_expectation([full_parity] * r, rho) == rho ** n


def majority_function(n):
    assert n % 2 == 1
    return {x: 1 if sum(x) > 0 else -1 for x in sign_vectors(n)}


def majority_closed_coefficient(n, k):
    if k % 2 == 0:
        return Fraction(0)
    m = (n - 1) // 2
    j = (k - 1) // 2
    return (
        (-1) ** j
        * Fraction(comb(m, j), comb(2 * m, 2 * j))
        * Fraction(comb(2 * m, m), 2 ** (2 * m))
    )


def check_majority_formula():
    n = 5
    r = 3
    rho = Fraction(1, 2)
    majority = majority_function(n)
    hats = walsh_coefficients(majority, n)
    for mask, coefficient in hats.items():
        assert coefficient == majority_closed_coefficient(n, mask.bit_count())

    closed_correlation = sum(
        comb(n, k) * rho ** k * majority_closed_coefficient(n, k) ** r
        for k in range(1, n + 1, 2)
    )
    assert pure_top_expectation([majority] * r, rho) == closed_correlation

    hard_correlation = pure_top_expectation([majority] * r, Fraction(1))
    hard_closed = sum(
        comb(n, k) * majority_closed_coefficient(n, k) ** r
        for k in range(1, n + 1, 2)
    )
    assert hard_correlation == hard_closed
    assert abs(hard_correlation) < 1


def check_gaussian_scaling_and_characters():
    n = 4
    r = 3
    sum_function = {x: sum(x) for x in sign_vectors(n)}
    for rho in (Fraction(2, 5), Fraction(1)):
        # After division by n^(r/2), this is rho*n^(1-r/2).
        assert pure_top_expectation([sum_function] * r, rho) == rho * n

    # General linear weights retain only common labels.
    weight_lists = [
        [Fraction(1, 2), Fraction(-1, 3), Fraction(1, 5), Fraction(1, 7)],
        [Fraction(2, 3), Fraction(1, 4), Fraction(-1, 6), Fraction(1, 8)],
        [Fraction(-1, 5), Fraction(3, 7), Fraction(1, 9), Fraction(1, 2)],
    ]
    linear_functions = [
        {x: sum(weight * bit for weight, bit in zip(weights, x))
         for x in sign_vectors(n)}
        for weights in weight_lists
    ]
    rho = Fraction(-1, 3)
    expected = rho * sum(
        prod(weight_lists[i][a] for i in range(r)) for a in range(n)
    )
    assert pure_top_expectation(linear_functions, rho) == expected

    # Exact bounded characteristic-function discrepancy at CLT scale.
    n = 9
    r = 3
    times = (0.3, -0.7, 0.5)
    for rho_float in (0.4, 1.0):
        one_particle = 0j
        for signs in product((-1, 1), repeat=r):
            probability = (1 + rho_float * prod(signs)) / (1 << r)
            phase = exp(1j * sum(times[i] * signs[i] for i in range(r)) / sqrt(n))
            one_particle += probability * phase
        closed = (
            prod(cos(t / sqrt(n)) for t in times)
            + rho_float * (1j ** r) * prod(sin(t / sqrt(n)) for t in times)
        )
        assert abs(one_particle - closed) < 1e-14
        joint_character = one_particle ** n
        product_character = prod(cos(t / sqrt(n)) for t in times) ** n
        assert abs(
            (joint_character - product_character)
            - (closed ** n - product_character)
        ) < 1e-14


def bernoulli_weight(bit, p):
    return p if bit else 1 - p


def thinned_particle_law(r, rho, p):
    law = defaultdict(Fraction)
    for signs in product((-1, 1), repeat=r):
        sign_probability = Fraction(1 + rho * prod(signs), 1 << r)
        for markers in product((0, 1), repeat=r):
            marker_probability = prod(bernoulli_weight(bit, p) for bit in markers)
            b = tuple(int(markers[i] and signs[i] == 1) for i in range(r))
            law[b] += sign_probability * marker_probability
    assert sum(law.values(), Fraction(0)) == 1
    return dict(law)


def joint_pgf(law, z):
    return sum(
        probability * prod(z[i] ** b[i] for i in range(len(z)))
        for b, probability in law.items()
    )


def count_law(particle_law, n):
    r = len(next(iter(particle_law)))
    law = {tuple([0] * r): Fraction(1)}
    for _ in range(n):
        updated = defaultdict(Fraction)
        for counts, count_probability in law.items():
            for b, particle_probability in particle_law.items():
                updated[tuple(counts[i] + b[i] for i in range(r))] += (
                    count_probability * particle_probability
                )
        law = dict(updated)
    return law


def check_rare_union_and_poisson_scaling():
    r = 3
    rho = Fraction(-2, 5)
    p = Fraction(2, 3)
    q = p / 2
    particle_law = thinned_particle_law(r, rho, p)
    z = (Fraction(2), Fraction(3), Fraction(5))
    t = tuple(value - 1 for value in z)
    one_particle_closed = (
        prod(1 + q * value for value in t)
        + rho * q ** r * prod(t)
    )
    assert joint_pgf(particle_law, z) == one_particle_closed

    # Every proper role subfamily is exactly independent Bernoulli(q).
    for first, second in product((0, 1), repeat=2):
        probability = sum(
            mass for b, mass in particle_law.items()
            if b[0] == first and b[1] == second
        )
        assert probability == bernoulli_weight(first, q) * bernoulli_weight(second, q)

    n = 4
    counts = count_law(particle_law, n)
    union_mean = 1 - (1 - q) ** n
    centered_union = sum(
        probability * prod(Fraction(int(count[i] > 0)) - union_mean for i in range(r))
        for count, probability in counts.items()
    )
    union_closed = (-1) ** r * (
        ((1 - q) ** r + rho * (-q) ** r) ** n
        - (1 - q) ** (r * n)
    )
    assert centered_union == union_closed

    centered_count_numerator = sum(
        probability * prod(count[i] - n * q for i in range(r))
        for count, probability in counts.items()
    )
    assert centered_count_numerator == rho * n * q ** r

    # The same rare formulas remain exact at deterministic hard XOR.
    hard_rho = Fraction(1)
    hard_particle_law = thinned_particle_law(r, hard_rho, p)
    assert joint_pgf(hard_particle_law, z) == (
        prod(1 + q * value for value in t) + hard_rho * q ** r * prod(t)
    )
    hard_counts = count_law(hard_particle_law, n)
    hard_centered_union = sum(
        probability * prod(Fraction(int(count[i] > 0)) - union_mean for i in range(r))
        for count, probability in hard_counts.items()
    )
    assert hard_centered_union == (-1) ** r * (
        ((1 - q) ** r + hard_rho * (-q) ** r) ** n
        - (1 - q) ** (r * n)
    )

    # In the legitimate q=lambda/N Poisson regime, the complete bounded
    # rectangle discrepancy is at most N*|rho|*q^r=O(N^(1-r)).
    lam = Fraction(1)
    previous_bound = None
    for n in (10, 30, 100):
        q_n = lam / n
        discrepancy = abs(
            ((1 - q_n) ** r + rho * (-q_n) ** r) ** n
            - (1 - q_n) ** (r * n)
        )
        bound = n * abs(rho) * q_n ** r
        assert discrepancy <= bound
        if previous_bound is not None:
            assert bound < previous_bound
        previous_bound = bound


def main():
    check_rectangle_and_permutation_formulas()
    check_dictator_alignment_gap()
    check_symmetric_bounded_no_go_ledger()
    check_u_statistics_and_hard_parity()
    check_majority_formula()
    check_gaussian_scaling_and_characters()
    check_rare_union_and_poisson_scaling()
    print("R-590 permutation/rare alignment ledgers: PASS")


if __name__ == "__main__":
    main()

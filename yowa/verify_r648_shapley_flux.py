#!/usr/bin/env python3
"""Exact finite checks for boolean_coalition_shapley_flux_r648.md.

All probabilities are Fractions.  The script checks the balanced binary
experiment, its subset martingales and Shapley allocations, and an explicit
primitive finite-memory Markov realization of every soft q-ary quasigroup
law used as a stress test in the report.
"""

from fractions import Fraction
from itertools import combinations, permutations, product


def subsets(n):
    for k in range(n + 1):
        yield from combinations(range(n), k)


def marginal(law, coordinates):
    coordinates = tuple(coordinates)
    out = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in coordinates)
        out[key] = out.get(key, Fraction(0)) + mass
    return out


def total_variation(p, q):
    keys = set(p) | set(q)
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in keys) / 2


def posterior_on_subset(lam, pi, coordinates):
    """E[S | X_coordinates] in the balanced lambda-versus-pi experiment."""
    la = marginal(lam, coordinates)
    pa = marginal(pi, coordinates)
    eta = {}
    nu = {}
    for x in set(la) | set(pa):
        a, b = la.get(x, 0), pa.get(x, 0)
        nu[x] = (a + b) / 2
        eta[x] = Fraction(0) if a + b == 0 else (a - b) / (a + b)
    return eta, nu


def lift(function, coordinates, word):
    return function[tuple(word[i] for i in coordinates)]


def l2_norm_sq(function, law):
    return sum(law[x] * function[x] * function[x] for x in law)


def conditional_expectation(function, law, coordinates):
    coordinates = tuple(coordinates)
    masses = marginal(law, coordinates)
    numerators = {x: Fraction(0) for x in masses}
    for word, mass in law.items():
        key = tuple(word[i] for i in coordinates)
        numerators[key] += mass * function[word]
    return {
        key: Fraction(0) if masses[key] == 0 else numerators[key] / masses[key]
        for key in masses
    }


def quasigroup_law(q, r, theta):
    """pi and lambda_theta with density 1+theta(q 1_{sum=0}-1)."""
    theta = Fraction(theta)
    assert Fraction(-1, q - 1) <= theta <= 1
    words = list(product(range(q), repeat=r))
    pi = {word: Fraction(1, q**r) for word in words}
    lam = {}
    for word in words:
        relation = sum(word) % q == 0
        density = 1 + theta * (q * int(relation) - 1)
        lam[word] = pi[word] * density
    assert sum(pi.values()) == sum(lam.values()) == 1
    return lam, pi


def check_static_quasigroup(q, r, theta):
    theta = Fraction(theta)
    lam, pi = quasigroup_law(q, r, theta)
    full = tuple(range(r))

    # Every proper marginal agrees exactly with product measure.
    for a in subsets(r):
        if len(a) < r:
            assert marginal(lam, a) == marginal(pi, a)

    eta, nu = posterior_on_subset(lam, pi, full)
    energy = l2_norm_sq(eta, nu)
    expected_tv = abs(theta) * Fraction(q - 1, q)
    expected_energy = theta * theta * (q - 1) / (
        (2 - theta) * (2 + theta * (q - 1))
    )
    assert total_variation(lam, pi) == expected_tv
    assert energy == expected_energy
    assert sum(nu[x] * abs(eta[x]) for x in nu) == expected_tv

    # The likelihood contrast is a pure top Hoeffding component under pi.
    likelihood_contrast = {
        word: theta * (q * int(sum(word) % q == 0) - 1) for word in pi
    }
    for a in subsets(r):
        if len(a) < r:
            projected = conditional_expectation(likelihood_contrast, pi, a)
            assert all(value == 0 for value in projected.values())
    likelihood_energy = l2_norm_sq(likelihood_contrast, pi)
    assert likelihood_energy == theta * theta * (q - 1)

    # Exact subset martingale and quadratic/vector Shapley calculations.
    allocated = [Fraction(0) for _ in range(r)]
    shapley = [{word: Fraction(0) for word in pi} for _ in range(r)]
    permutation_count = 0
    for order in permutations(range(r)):
        permutation_count += 1
        previous_coordinates = tuple()
        previous_eta, _ = posterior_on_subset(lam, pi, previous_coordinates)
        for role in order:
            coordinates = tuple(sorted(previous_coordinates + (role,)))
            current_eta, _ = posterior_on_subset(lam, pi, coordinates)
            increment = {
                word: lift(current_eta, coordinates, word)
                - lift(previous_eta, previous_coordinates, word)
                for word in pi
            }
            allocated[role] += l2_norm_sq(increment, nu)
            for word in pi:
                shapley[role][word] += increment[word]
            previous_coordinates, previous_eta = coordinates, current_eta

    for role in range(r):
        allocated[role] /= permutation_count
        assert allocated[role] == energy / r
        for word in pi:
            shapley[role][word] /= permutation_count
            assert shapley[role][word] == eta[word] / r
        # A fixed role label has not made the Shapley vector role-measurable:
        # every proper-coalition projection still kills it.
        for a in subsets(r):
            if len(a) < r:
                projected = conditional_expectation(shapley[role], nu, a)
                assert all(value == 0 for value in projected.values())

    # Boundary-Hodge Laplacian: sum_i (I-P_{-i}) eta = r eta.
    for role in range(r):
        other = tuple(i for i in range(r) if i != role)
        projected = conditional_expectation(eta, nu, other)
        assert all(value == 0 for value in projected.values())
    boundary_energy = r * energy
    assert boundary_energy == sum(
        l2_norm_sq(eta, nu) for _ in range(r)
    )

    # Both TV constants in the report are attained by canonical tests.
    positive_event = {word for word in pi if lam[word] > pi[word]}
    event_defect = abs(
        sum(lam[x] for x in positive_event) - sum(pi[x] for x in positive_event)
    )
    assert event_defect == expected_tv
    sign_test_defect = abs(
        sum((1 if lam[x] >= pi[x] else -1) * (lam[x] - pi[x]) for x in pi)
    )
    assert sign_test_defect == 2 * expected_tv

    return expected_tv, expected_energy


def transition_probability(q, shape, theta, state, new_symbol):
    """The q-ary K-memory quasigroup transition from Proposition 7.1."""
    theta = Fraction(theta)
    old_positions = shape[:-1]
    relation = (new_symbol + sum(state[d] for d in old_positions)) % q == 0
    return Fraction(1, q) * (1 + theta * (q * int(relation) - 1))


def check_primitive_markov_completion(q, shape, theta):
    theta = Fraction(theta)
    shape = tuple(shape)
    r = len(shape)
    k = shape[-1]
    assert shape[0] == 0 and tuple(sorted(shape)) == shape
    assert len(set(shape)) == r and k >= 1
    assert Fraction(-1, q - 1) < theta < 1

    states = list(product(range(q), repeat=k))
    uniform = Fraction(1, q**k)
    expected_floor = (
        (1 - theta) / q
        if theta >= 0
        else (1 + theta * (q - 1)) / q
    )

    # Rows sum to one and attain the exact positive transition floor (7.4a).
    for state in states:
        row = [transition_probability(q, shape, theta, state, z) for z in range(q)]
        assert sum(row) == 1
        assert all(value > 0 for value in row)
        assert min(row) == expected_floor

    # Uniform K-block law is stationary: sum over the q predecessor symbols.
    for target in states:
        incoming = Fraction(0)
        for old_symbol in range(q):
            predecessor = (old_symbol,) + target[:-1]
            incoming += uniform * transition_probability(
                q, shape, theta, predecessor, target[-1]
            )
        assert incoming == uniform

    # P^K is strictly positive: append the target word, one symbol per step.
    for start in states:
        for target in states:
            state = start
            path_probability = Fraction(1)
            for z in target:
                path_probability *= transition_probability(q, shape, theta, state, z)
                state = state[1:] + (z,)
            assert state == target and path_probability > 0

    # Compute the selected shape law under stationarity and compare exactly.
    selected = {}
    for state in states:
        for z in range(q):
            word = tuple(state[d] for d in shape[:-1]) + (z,)
            mass = uniform * transition_probability(q, shape, theta, state, z)
            selected[word] = selected.get(word, Fraction(0)) + mass
    expected, pi = quasigroup_law(q, r, theta)
    assert selected == expected
    for a in subsets(r):
        if len(a) < r:
            assert marginal(selected, a) == marginal(pi, a)


def main():
    static_cases = [
        (2, 3, Fraction(1)),          # hard parity
        (2, 3, Fraction(-1, 4)),      # negatively biased soft parity
        (2, 4, Fraction(2, 5)),       # soft parity
        (3, 3, Fraction(1)),          # hard ternary quasigroup
        (5, 3, Fraction(2, 7)),       # soft five-symbol quasigroup
    ]
    for q, r, theta in static_cases:
        tv, energy = check_static_quasigroup(q, r, theta)
        print(f"static q={q} r={r} theta={theta}: TV={tv}, energy={energy}")

    markov_cases = [
        (2, (0, 2, 5), Fraction(1, 3)),
        (3, (0, 1, 3), Fraction(2, 5)),
        (2, (0, 1, 3, 6), Fraction(-1, 4)),
    ]
    for q, shape, theta in markov_cases:
        check_primitive_markov_completion(q, shape, theta)
        print(f"primitive q={q} shape={shape} theta={theta}: exact")

    print("all exact R-648 Shapley-flux checks passed")


if __name__ == "__main__":
    main()

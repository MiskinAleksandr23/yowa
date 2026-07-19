#!/usr/bin/env python3
"""Exact finite checks for R-678 ordered-gap transport.

Only the Python standard library is used.  All probabilities and all scalar
identities are evaluated with fractions.Fraction.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


def prod_int(values):
    out = 1
    for value in values:
        out *= value
    return out


def sign_words(n):
    return list(product((-1, 1), repeat=n))


def pure_parity_law(r, rho):
    denominator = 2**r
    law = {}
    for word in sign_words(r):
        law[word] = (1 + rho * prod_int(word)) / denominator
    assert all(p >= 0 for p in law.values())
    assert sum(law.values(), Fraction(0)) == 1
    return law


def marginal(law, indices):
    out = defaultdict(Fraction)
    for word, probability in law.items():
        out[tuple(word[i] for i in indices)] += probability
    return dict(out)


def conditional_expectation(law, left_indices, target):
    masses = defaultdict(Fraction)
    numerators = defaultdict(Fraction)
    for word, probability in law.items():
        key = tuple(word[i] for i in left_indices)
        masses[key] += probability
        numerators[key] += probability * target(word)
    return {key: numerators[key] / masses[key] for key in masses}, masses


def check_pure_parity_and_cut_current():
    r = 5
    rho = Fraction(3, 7)
    law = pure_parity_law(r, rho)

    # Every proper marginal is exactly fair product.
    for size in range(r):
        for indices in combinations(range(r), size):
            got = marginal(law, indices)
            expected_mass = Fraction(1, 2**size)
            assert set(got) == set(sign_words(size))
            assert all(value == expected_mass for value in got.values())

    # At every ordered cut, E(R | left roles) = rho * left parity and its
    # L2 energy is exactly rho^2.  This is the non-spending current stress.
    for cut in range(1, r):
        left = tuple(range(cut))
        cond, masses = conditional_expectation(
            law, left, lambda word, cut=cut: prod_int(word[cut:])
        )
        for key, value in cond.items():
            assert value == rho * prod_int(key)
        energy = sum(masses[key] * cond[key] ** 2 for key in cond)
        assert energy == rho**2

    # Physical gaps merely repeat the same selected-role current.
    shape = (0, 2, 5, 9, 12)
    physical_energy = Fraction(0)
    for edge in range(shape[-1]):
        cut = sum(site <= edge for site in shape)
        assert 1 <= cut < r
        physical_energy += rho**2
    assert physical_energy == shape[-1] * rho**2


def compiler_transition(state, appended, shape, rho):
    word = state + (appended,)
    parity = prod_int(word[index] for index in shape)
    return Fraction(1, 2) * (1 + rho * parity)


def check_primitive_stationary_compiler():
    # The selected shape includes both endpoints.  Its full-support parity
    # block is compiled by a primitive order-D de Bruijn Markov chain.
    shape = (0, 2, 5, 6)
    D = shape[-1]
    rho = Fraction(2, 5)
    states = sign_words(D)

    transitions = {}
    for state in states:
        row_sum = Fraction(0)
        for appended in (-1, 1):
            probability = compiler_transition(state, appended, shape, rho)
            assert probability > 0
            target = state[1:] + (appended,)
            transitions[(state, target)] = probability
            row_sum += probability
        assert row_sum == 1

    # Uniform D-block stationarity: every column also sums to one.
    for target in states:
        column_sum = Fraction(0)
        for predecessor_symbol in (-1, 1):
            source = (predecessor_symbol,) + target[:-1]
            column_sum += transitions[(source, target)]
        assert column_sum == 1

    # Every source reaches every target in exactly D positive-probability
    # appends.  The all-plus state also has a self-loop, so the chain is
    # primitive rather than merely irreducible.
    for source in states:
        for target in states:
            state = source
            path_probability = Fraction(1)
            for appended in target:
                next_state = state[1:] + (appended,)
                path_probability *= transitions[(state, next_state)]
                state = next_state
            assert state == target
            assert path_probability > 0
    plus = (1,) * D
    assert transitions[(plus, plus)] > 0

    # The stationary (D+1)-block law is exactly the desired Walsh law.
    block_law = {}
    for word in sign_words(D + 1):
        state, appended = word[:-1], word[-1]
        got = Fraction(1, 2**D) * compiler_transition(
            state, appended, shape, rho
        )
        expected = Fraction(1, 2 ** (D + 1)) * (
            1 + rho * prod_int(word[index] for index in shape)
        )
        assert got == expected
        block_law[word] = got
    assert sum(block_law.values(), Fraction(0)) == 1

    selected = defaultdict(Fraction)
    for word, probability in block_law.items():
        selected[tuple(word[index] for index in shape)] += probability
    assert dict(selected) == pure_parity_law(len(shape), rho)

    # Sorting a signed/interlaced presentation changes only the role order
    # and a common translation, not the normalized physical shape.
    raw_times = (17, 11, 16, 13)  # role order is deliberately interlaced
    order = tuple(sorted(range(len(raw_times)), key=raw_times.__getitem__))
    sorted_times = tuple(raw_times[i] for i in order)
    normalized = tuple(value - sorted_times[0] for value in sorted_times)
    assert normalized == shape


def flux_at_edge(weights, kernel, edge):
    """Net rightward flux across edge+1/2 in the periodic lift."""
    n = len(weights)
    flux = Fraction(0)
    load = Fraction(0)
    for offset, probability in kernel.items():
        if offset > 0:
            sources = range(edge - offset + 1, edge + 1)
            sign = 1
        elif offset < 0:
            sources = range(edge + 1, edge - offset + 1)
            sign = -1
        else:
            sources = ()
            sign = 0
        for source in sources:
            mass = probability * weights[source % n]
            flux += sign * mass
            load += mass
    return flux, load


def check_mass_transport_and_crossing_flux():
    weights = tuple(Fraction(x, 7) for x in (2, 5, 3, 8, 4, 6, 1))
    kernel = {
        -2: Fraction(1, 5),
        0: Fraction(1, 10),
        3: Fraction(7, 10),
    }
    assert sum(kernel.values(), Fraction(0)) == 1
    n = len(weights)
    incoming = []
    flux = []
    load = []
    for edge in range(n):
        incoming.append(
            sum(
                probability * weights[(edge - offset) % n]
                for offset, probability in kernel.items()
            )
        )
        current, crossing_load = flux_at_edge(weights, kernel, edge)
        flux.append(current)
        load.append(crossing_load)

    # Discrete divergence: outgoing - incoming = J_e - J_(e-1).
    for edge in range(n):
        assert weights[edge] - incoming[edge] == flux[edge] - flux[edge - 1]
    assert sum(incoming, Fraction(0)) == sum(weights, Fraction(0))

    mean_weight = sum(weights, Fraction(0)) / n
    mean_displacement = sum(
        offset * probability for offset, probability in kernel.items()
    )
    mean_absolute_displacement = sum(
        abs(offset) * probability for offset, probability in kernel.items()
    )
    assert sum(flux, Fraction(0)) / n == mean_weight * mean_displacement
    assert sum(load, Fraction(0)) / n == mean_weight * mean_absolute_displacement

    # Exactly D common translates of a length-D hull cross each fixed edge.
    for D in range(1, 10):
        edge = 4
        starts = [start for start in range(edge - D - 2, edge + 3)
                  if start <= edge < start + D]
        assert starts == list(range(edge - D + 1, edge + 1))
        assert len(starts) == D


def cross_correlation(alpha, beta):
    out = defaultdict(Fraction)
    for s, a in alpha.items():
        for t, b in beta.items():
            out[s - t] += a * b  # real bilinear version
    return {k: value for k, value in out.items() if value}


def width(poly):
    support = [exponent for exponent, coefficient in poly.items() if coefficient]
    if not support:
        return None
    return max(support) - min(support)


def check_root_filter_rigidity():
    # Exhaust all nonzero {-1,0,1} filters on {-1,0,1}.  A nonzero cross
    # correlation supported only at lag zero forces common monomials.
    exponents = (-1, 0, 1)
    filters = []
    for coefficients in product((-1, 0, 1), repeat=len(exponents)):
        poly = {
            exponent: Fraction(coefficient)
            for exponent, coefficient in zip(exponents, coefficients)
            if coefficient
        }
        if poly:
            filters.append(poly)
    for alpha in filters:
        for beta in filters:
            q = cross_correlation(alpha, beta)
            if q and set(q) == {0}:
                assert width(alpha) == 0
                assert width(beta) == 0
                assert next(iter(alpha)) == next(iter(beta))

    # Endpoint widths add in P(z)Q(z^{-1}); this is the Laurent-unit proof.
    examples = [
        ({-2: Fraction(3), 1: Fraction(-1)}, {0: Fraction(2), 4: Fraction(5)}),
        ({3: Fraction(7)}, {-1: Fraction(2), 2: Fraction(1)}),
        ({-4: Fraction(2)}, {-4: Fraction(9)}),
    ]
    for alpha, beta in examples:
        q = cross_correlation(alpha, beta)
        assert width(q) == width(alpha) + width(beta)

    # Positive diffuse rootings: the same-root mass is at most either
    # largest atom.  Uniform rooting on L sites has exactly 1/L diagonal.
    positive_a = {0: Fraction(1, 2), 2: Fraction(1, 3), 5: Fraction(1, 6)}
    positive_b = {0: Fraction(1, 4), 1: Fraction(1, 2), 5: Fraction(1, 4)}
    q0 = cross_correlation(positive_a, positive_b).get(0, Fraction(0))
    assert q0 <= max(positive_a.values())
    assert q0 <= max(positive_b.values())
    for length in range(1, 12):
        uniform = {site: Fraction(1, length) for site in range(length)}
        assert cross_correlation(uniform, uniform)[0] == Fraction(1, length)

    # Bernoulli coordinate profiles separate all Laurent coefficients:
    # with A=xi_0 and B=xi_j, C(k)=1_(k=j), so the filtered coefficient is
    # precisely q(j).  No positivity or joining assumption hides a term.
    alpha = {-1: Fraction(2), 0: Fraction(-3), 2: Fraction(5)}
    beta = {0: Fraction(7), 1: Fraction(11)}
    q = cross_correlation(alpha, beta)
    for j in range(-4, 4):
        coordinates = sorted(set(alpha) | {j + t for t in beta})
        coordinate_index = {coordinate: i for i, coordinate in enumerate(coordinates)}
        filtered_bernoulli_inner_product = Fraction(0)
        for word in sign_words(len(coordinates)):
            left_value = sum(
                coefficient * word[coordinate_index[s]]
                for s, coefficient in alpha.items()
            )
            right_value = sum(
                coefficient * word[coordinate_index[j + t]]
                for t, coefficient in beta.items()
            )
            filtered_bernoulli_inner_product += (
                left_value * right_value / 2 ** len(coordinates)
            )
        assert filtered_bernoulli_inner_product == q.get(j, Fraction(0))


def rooted_collision_classes(times, left, right, left_anchor, right_anchor):
    addresses = {}
    for role in left:
        addresses[role] = times[role] - times[left_anchor]
    for role in right:
        addresses[role] = times[role] - times[right_anchor]
    classes = defaultdict(list)
    for role, address in addresses.items():
        classes[address].append(role)
    return addresses, tuple(sorted(tuple(sorted(value)) for value in classes.values()))


def check_collision_anchor_descent():
    left = (0, 1)
    right = (2, 3, 4)
    expected_classes = ((0, 2), (1, 3), (4,))
    for m in (9, 23, 101):
        times = (0, m, 3 * m + 1, 4 * m + 1, 7 * m + 2)
        addresses, classes = rooted_collision_classes(
            times, left, right, left_anchor=1, right_anchor=3
        )
        assert classes == expected_classes
        assert addresses[0] == addresses[2] == -m
        assert addresses[1] == addresses[3] == 0
        assert addresses[4] == 3 * m + 1

        # In a Bernoulli sign shift, roles 0/2 and 1/3 use the same fixed
        # one-site reader and role 4 is constant: the rooted product and the
        # product of the three fixed cluster means both equal one.
        multiplicities = defaultdict(int)
        for role in (0, 1, 2, 3):
            multiplicities[addresses[role]] += 1
        assert all(count % 2 == 0 for count in multiplicities.values())


def check_signed_ordering_quantifiers():
    # A genuinely signed/interlaced row.  After one fixed role permutation
    # and common translation, all adjacent ordered gaps diverge.
    for m in (10, 30, 100):
        role_times = (5 * m + 2, -2 * m + 1, 9 * m - 4, m + 3)
        order = tuple(sorted(range(4), key=role_times.__getitem__))
        assert order == (1, 3, 0, 2)
        ordered = tuple(role_times[i] for i in order)
        normalized = tuple(value - ordered[0] for value in ordered)
        gaps = tuple(normalized[i + 1] - normalized[i] for i in range(3))
        assert min(gaps) >= 3 * m - 2


def main():
    check_pure_parity_and_cut_current()
    check_primitive_stationary_compiler()
    check_mass_transport_and_crossing_flux()
    check_root_filter_rigidity()
    check_collision_anchor_descent()
    check_signed_ordering_quantifiers()
    print("R-678 ordered-gap transport checks: PASS")
    print("  pure parity cut current and physical-gap energy: exact")
    print("  primitive stationary one-shape compiler: exact")
    print("  mass/divergence/current/crossing-load ledger: exact")
    print("  finite scalar root-filter Laurent rigidity: exact")
    print("  collision anchoring and signed ordering: exact")


if __name__ == "__main__":
    main()

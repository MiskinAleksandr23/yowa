#!/usr/bin/env python3
"""Exact finite ledgers for R-613 replica-centralizer alignment.

The audits use rational arithmetic except for two displayed asymptotic
upper bounds.  Finite models verify algebraic/probabilistic identities;
they do not replace the Hewitt--Savage, mean-ergodic, homoclinic, or
quasirandom representation arguments in the report.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, exp


F = Fraction


def sign_product(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def one_cell_probability(row, rho):
    return F(1, 2 ** len(row)) * (1 + rho * sign_product(row))


def pure_top_sources(r, depth, rho):
    """Return ((role sequences), probability) for kappa_rho^depth."""
    rows = list(product((-1, 1), repeat=r))
    answer = []
    for cells in product(rows, repeat=depth):
        probability = F(1)
        for row in cells:
            probability *= one_cell_probability(row, rho)
        if probability:
            roles = tuple(
                tuple(cells[copy][role] for copy in range(depth))
                for role in range(r)
            )
            answer.append((roles, probability))
    assert sum((probability for _, probability in answer), F(0)) == 1
    return answer


def apply_permutation(sequence, permutation):
    """Output coordinate c reads source coordinate permutation[c]."""
    return tuple(sequence[permutation[c]] for c in range(len(sequence)))


def walsh_transform(table, depth):
    answer = {}
    states = list(product((-1, 1), repeat=depth))
    for mask in range(1 << depth):
        total = F(0)
        for state in states:
            character = sign_product(
                state[coordinate]
                for coordinate in range(depth)
                if (mask >> coordinate) & 1
            )
            total += table[state] * character
        answer[mask] = total / (2**depth)
    return answer


def direct_expectation(source_law, tables):
    return sum(
        (
            probability
            * sign_product(tables[role][roles[role]] for role in range(len(tables)))
            for roles, probability in source_law
        ),
        F(0),
    )


def independently_permuted_expectation(source_law, tables, depth):
    perms = list(permutations(range(depth)))
    identity = tuple(range(depth))
    total = F(0)
    count = 0
    # Diagonal invariance permits role zero to be fixed.
    for remote_perms in product(perms, repeat=len(tables) - 1):
        role_perms = (identity,) + remote_perms
        for roles, probability in source_law:
            total += probability * sign_product(
                tables[role][apply_permutation(roles[role], role_perms[role])]
                for role in range(len(tables))
            )
        count += 1
    return total / count


def audit_graph_stage_wreath_invariance():
    """Common copy maps preserve each graph law for signed rows."""
    modulus = 5
    copies = 2

    def t_power(value, exponent):
        return (value + exponent) % modulus

    def graph_law(times):
        law = Counter()
        for source in product(range(modulus), repeat=copies):
            row = tuple(
                tuple(t_power(source[copy], time) for copy in range(copies))
                for time in times
            )
            law[row] += 1
        return law

    def wreath_map(sequence, permutation, shifts):
        return tuple(
            (sequence[permutation[copy]] + shifts[copy]) % modulus
            for copy in range(copies)
        )

    permutation = (1, 0)
    shifts = (1, 3)  # coordinatewise maps commuting with the cyclic T
    signed_rows = [(-7, 0, 4), (5, -2, 9), (0, -11, 3)]
    for times in signed_rows:
        original = graph_law(times)
        transformed = Counter()
        for row, multiplicity in original.items():
            transformed[
                tuple(wreath_map(role, permutation, shifts) for role in row)
            ] += multiplicity
        assert transformed == original

    # A permutation in only one role changes the graph law.
    original = graph_law((0, 1, 3))
    rolewise = Counter()
    for row, multiplicity in original.items():
        changed = (row[0], apply_permutation(row[1], permutation), row[2])
        rolewise[changed] += multiplicity
    assert rolewise != original


def audit_pure_top_marginals_and_collisions():
    r, depth, rho = 3, 3, F(1, 2)
    one_rows = list(product((-1, 1), repeat=r))

    # Every proper one-cell role marginal is uniform product.
    cell_law = {row: one_cell_probability(row, rho) for row in one_rows}
    assert sum(cell_law.values(), F(0)) == 1
    for width in (1, 2):
        for roles in combinations(range(r), width):
            observed = defaultdict(F)
            for row, probability in cell_law.items():
                observed[tuple(row[role] for role in roles)] += probability
            assert set(observed.values()) == {F(1, 2**width)}

    sources = pure_top_sources(r, depth, rho)
    perms = list(permutations(range(depth)))
    identity = tuple(range(depth))

    # Common permutations reindex iid lambda-cells and preserve the law.
    original_law = defaultdict(F)
    common_law = defaultdict(F)
    common = perms[-1]
    for roles, probability in sources:
        original_law[roles] += probability
        common_law[tuple(apply_permutation(role, common) for role in roles)] += probability
    assert common_law == original_law

    # Exact one-output mixture after independent remote permutations.
    output_law = defaultdict(F)
    for perm1 in perms:
        for perm2 in perms:
            for roles, probability in sources:
                output = (
                    roles[0][0],
                    roles[1][perm1[0]],
                    roles[2][perm2[0]],
                )
                output_law[output] += probability / (len(perms) ** 2)
    collision = F(1, depth ** (r - 1))
    for row in one_rows:
        expected = (1 - collision) * F(1, 2**r) + collision * cell_law[row]
        assert output_law[row] == expected

    dictator = {
        state: F(state[0]) for state in product((-1, 1), repeat=depth)
    }
    tables = (dictator,) * r
    aligned = direct_expectation(sources, tables)
    rematched = independently_permuted_expectation(sources, tables, depth)
    assert aligned == rho
    assert rematched == rho * F(1, depth ** (r - 1))

    # Averaging just one role has the weaker, but still vanishing, 1/K loss.
    one_role_total = F(0)
    for perm0 in perms:
        for roles, probability in sources:
            one_role_total += (
                probability
                * dictator[apply_permutation(roles[0], perm0)]
                * dictator[roles[1]]
                * dictator[roles[2]]
            )
    one_role_total /= len(perms)
    assert one_role_total == rho / depth


def audit_walsh_and_positive_ledgers():
    r, depth, rho = 3, 3, F(1, 2)
    states = list(product((-1, 1), repeat=depth))
    sources = pure_top_sources(r, depth, rho)

    # Deliberately signed, nonsymmetric decoder tables.
    tables = (
        {x: F(x[0] + 2 * x[1] - x[2], 4) for x in states},
        {x: F(1 + x[0] * x[1] - x[2], 3) for x in states},
        {x: F(x[0] * x[2] - 2 * x[1], 3) for x in states},
    )
    transforms = tuple(walsh_transform(table, depth) for table in tables)

    direct = direct_expectation(sources, tables)
    walsh_direct = sum(
        (
            rho ** mask.bit_count()
            * sign_product(transform[mask] for transform in transforms)
            for mask in range(1 << depth)
        ),
        F(0),
    )
    assert direct == walsh_direct

    rematched = independently_permuted_expectation(sources, tables, depth)
    level_formula = F(0)
    for level in range(depth + 1):
        masks = [mask for mask in range(1 << depth) if mask.bit_count() == level]
        multiplicity = comb(depth, level)
        level_formula += (
            rho**level
            * F(1, multiplicity ** (r - 1))
            * sign_product(
                sum((transform[mask] for mask in masks), F(0))
                for transform in transforms
            )
        )
    assert rematched == level_formula

    # A positive single-character witness loses only catalogue collision
    # mass; no sign cancellation is available.
    depth = 4
    rho = F(2, 3)
    mask = (1 << 0) | (1 << 2)
    level = mask.bit_count()
    multiplicity = comb(depth, level)
    aligned_character = rho**level
    rematched_character = rho**level * F(1, multiplicity ** (r - 1))
    assert aligned_character == F(4, 9)
    assert rematched_character == F(1, 81)

    # Soft and hard full parity is invariant under all copy permutations.
    assert rho**depth == F(16, 81)
    assert F(1) ** depth == 1


def audit_majority_and_no_uniform_hs_gap():
    depth, r = 3, 3
    states = list(product((-1, 1), repeat=depth))

    majority = {
        state: F(1 if sum(state) > 0 else -1) for state in states
    }
    transform = walsh_transform(majority, depth)
    assert transform[1] == transform[2] == transform[4] == F(1, 2)
    assert transform[7] == F(-1, 2)

    for rho, expected in ((F(1), F(1, 4)), (F(1, 2), F(11, 64))):
        sources = pure_top_sources(r, depth, rho)
        observed = direct_expectation(sources, (majority,) * r)
        assert observed == expected

    # Finite Hewitt--Savage projection: dictator averages at L2 rate K^-1/2.
    dictator_average_l2 = sum(
        (F(1, 2**depth) * F(sum(state), depth) ** 2 for state in states),
        F(0),
    )
    assert dictator_average_l2 == F(1, depth)

    # But the moving full parity is centered, norm one, and fixed by S_K.
    full_parity = {state: F(sign_product(state)) for state in states}
    assert sum(full_parity.values(), F(0)) == 0
    assert set(full_parity.values()) == {F(-1), F(1)}
    for permutation in permutations(range(depth)):
        for state in states:
            assert full_parity[apply_permutation(state, permutation)] == full_parity[state]


def binomial_tail(depth, success_probability, cutoff, upper):
    values = range(cutoff, depth + 1) if upper else range(cutoff)
    return sum(
        (
            F(comb(depth, successes))
            * success_probability**successes
            * (1 - success_probability) ** (depth - successes)
            for successes in values
        ),
        F(0),
    )


def audit_empirical_rematching():
    r, depth, rho = 3, 3, F(1, 2)
    p, q = F(3, 4), F(1, 2)
    delta = p - q
    sources = pure_top_sources(r, depth, rho)
    perms = list(permutations(range(depth)))

    first = F(0)
    second = F(0)
    accept = F(0)
    for perm1 in perms:
        for perm2 in perms:
            for roles, probability in sources:
                successes = 0
                for copy in range(depth):
                    parity = (
                        roles[0][copy]
                        * roles[1][perm1[copy]]
                        * roles[2][perm2[copy]]
                    )
                    successes += parity == 1
                empirical = F(successes, depth)
                weight = probability / (len(perms) ** 2)
                first += weight * empirical
                second += weight * empirical * empirical
                if empirical >= (p + q) / 2:
                    accept += weight

    assert first == q + delta * F(1, depth ** (r - 1))
    variance = second - first * first
    bound = F(r * r, 2 * depth) + delta * delta * F(1, depth ** (r - 1))
    assert 0 <= variance <= bound

    aligned_accept = binomial_tail(depth, p, 2, upper=True)
    product_accept = binomial_tail(depth, q, 2, upper=True)
    assert aligned_accept == F(27, 32)
    assert product_accept == F(1, 2)
    assert product_accept < accept < aligned_accept

    # A larger exact binomial audit checks both Hoeffding inequalities.
    large_depth = 8
    cutoff = 5  # midpoint (p+q)/2 times 8
    false_negative = binomial_tail(large_depth, p, cutoff, upper=False)
    false_positive = binomial_tail(large_depth, q, cutoff, upper=True)
    hoeffding = exp(-large_depth * float(delta * delta) / 2)
    assert float(false_negative) <= hoeffding
    assert float(false_positive) <= hoeffding


def audit_hard_multiplication():
    """Finite additive-group version of the hard multiplication ledger."""
    order = 5
    triples = [(x, y, (x + y) % order) for x in range(order) for y in range(order)]
    for pair in ((0, 1), (0, 2), (1, 2)):
        counts = Counter((row[pair[0]], row[pair[1]]) for row in triples)
        assert len(counts) == order * order
        assert set(counts.values()) == {1}
    relation_probability = F(
        sum(z == (x + y) % order for x in range(order) for y in range(order) for z in range(order)),
        order**3,
    )
    assert relation_probability == F(1, order)
    assert all(z == (x + y) % order for x, y, z in triples)


def audit_source_change_identity():
    modulus = 7

    def s_power(value, exponent):
        return (value + exponent) % modulus

    def push_law(times, coordinate_maps):
        law = Counter()
        for source in range(modulus):
            row = tuple(
                coordinate_maps[role](s_power(source, times[role]))
                for role in range(len(times))
            )
            law[row] += 1
        return law

    times = (-5, 2, 11)  # arbitrary signed and interlaced before sorting
    reflection = lambda x: (-x) % modulus
    identity = lambda x: x

    lhs = push_law(times, (reflection, identity, identity))
    gaps = tuple(times[role] - times[0] for role in range(1, len(times)))

    def conjugate_inverse(gap):
        # S^gap U^-1 S^-gap, with U the involutive reflection.
        return lambda x: s_power(reflection(s_power(x, -gap)), gap)

    rhs = push_law(
        times,
        (identity,) + tuple(conjugate_inverse(gap) for gap in gaps),
    )
    assert lhs == rhs

    # For a commuting translation U=S^a, every conjugate is the same U^-1.
    shift = 3
    u_inverse = lambda x: s_power(x, -shift)
    for gap in (-13, -1, 0, 4, 19):
        conjugated = lambda x, gap=gap: s_power(
            u_inverse(s_power(x, -gap)), gap
        )
        assert all(conjugated(x) == u_inverse(x) for x in range(modulus))


def main():
    audit_graph_stage_wreath_invariance()
    audit_pure_top_marginals_and_collisions()
    audit_walsh_and_positive_ledgers()
    audit_majority_and_no_uniform_hs_gap()
    audit_empirical_rematching()
    audit_hard_multiplication()
    audit_source_change_identity()
    print("R-613 replica-centralizer ledgers: PASS")


if __name__ == "__main__":
    main()

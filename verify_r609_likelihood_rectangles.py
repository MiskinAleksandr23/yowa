#!/usr/bin/env python3
"""Finite audits for R-609 likelihood and rectangle ledgers.

Exact rational checks:
  * proper marginals for a two-copy noisy-parity block;
  * exact total variation, KL, bounded injective norm, and rectangle norm;
  * exact likelihood/defect scaling under lambda=a*pi+(1-a)*eta;
  * finite-copy empirical separation behind the countable-Cartesian
    unweighted singularization, with the Hoeffding ledger;
  * exact proper marginals and likelihood table for A_5 multiplication;
  * the A_5 irreducible-dimension ledger 1,3,3,4,5.
  * graph-source intertwining/recovery, tensor-product graph regrouping,
    and the M^(r-1) fiber rectangle expansion used in the zero-entropy
    translated-test theorem.

Deterministic floating-point audit:
  * normalized convolution operators for fixed seeded centered functions on
    A_5 satisfy the D(A_5)^(-1/2)=3^(-1/2) bound.

The numerical convolution loop is an audit, not a replacement for the
Schur-orthogonality proof in the note.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, exp, log, sqrt

import numpy as np


F = Fraction


def noisy_parity_table(r: int, k: int, rho: Fraction):
    role_states = list(product((-1, 1), repeat=k))
    joint_states = list(product(role_states, repeat=r))
    uniform = F(1, len(role_states) ** r)
    law = {}
    for row in joint_states:
        likelihood = F(1)
        for coordinate in range(k):
            full_parity = 1
            for role in range(r):
                full_parity *= row[role][coordinate]
            likelihood *= 1 + rho * full_parity
        law[row] = uniform * likelihood
    return role_states, law, uniform


def marginal(law, roles):
    answer = {}
    for row, probability in law.items():
        key = tuple(row[i] for i in roles)
        answer[key] = answer.get(key, F(0)) + probability
    return answer


def exact_sign_injective_norm(role_states, law, uniform):
    """Exact beta_infinity for r=3 by optimizing the last sign pointwise."""
    size = len(role_states)
    defects = np.empty((size, size, size), dtype=object)
    for i, x in enumerate(role_states):
        for j, y in enumerate(role_states):
            for ell, z in enumerate(role_states):
                defects[i, j, ell] = law[(x, y, z)] - uniform

    sign_functions = list(product((-1, 1), repeat=size))
    optimum = F(0)
    for first in sign_functions:
        for second in sign_functions:
            slices = []
            for ell in range(size):
                value = sum(
                    (
                        defects[i, j, ell] * first[i] * second[j]
                        for i in range(size)
                        for j in range(size)
                    ),
                    F(0),
                )
                slices.append(value)
            optimum = max(optimum, sum(map(abs, slices), F(0)))
    return optimum, defects


def exact_rectangle_norm(defects):
    """Exact three-party cylinder discrepancy, optimizing C after A,B."""
    size = defects.shape[0]
    optimum = F(0)
    for first_mask in range(1 << size):
        first = [i for i in range(size) if (first_mask >> i) & 1]
        for second_mask in range(1 << size):
            second = [j for j in range(size) if (second_mask >> j) & 1]
            slices = [
                sum(
                    (defects[i, j, ell] for i in first for j in second),
                    F(0),
                )
                for ell in range(size)
            ]
            # A proper marginal of the signed defect is zero, so the best
            # subset of third-role atoms has absolute mass half the l1 mass.
            assert sum(slices, F(0)) == 0
            optimum = max(optimum, sum(map(abs, slices), F(0)) / 2)
    return optimum


def audit_noisy_parity():
    r, k, rho = 3, 2, F(1, 2)
    role_states, law, uniform = noisy_parity_table(r, k, rho)
    assert sum(law.values(), F(0)) == 1

    for width in range(1, r):
        for roles in combinations(range(r), width):
            observed = marginal(law, roles)
            expected = F(1, len(role_states) ** width)
            assert len(observed) == len(role_states) ** width
            assert set(observed.values()) == {expected}

    tv = sum((abs(probability - uniform) for probability in law.values()), F(0)) / 2
    beta, defects = exact_sign_injective_norm(role_states, law, uniform)
    rectangle = exact_rectangle_norm(defects)
    assert beta == abs(rho)
    assert rectangle == abs(rho) / (2**r)
    assert beta == (2**r) * rectangle

    chi_square = sum(
        ((probability / uniform - 1) ** 2 * uniform for probability in law.values()),
        F(0),
    )
    assert chi_square == (1 + rho * rho) ** k - 1

    kl_direct = sum(
        (
            float(probability) * log(float(probability / uniform))
            for probability in law.values()
            if probability
        )
    )
    d_rho = (
        float((1 + rho) / 2) * log(float(1 + rho))
        + float((1 - rho) / 2) * log(float(1 - rho))
    )
    assert abs(kl_direct - k * d_rho) < 1e-12

    projective_catalogue_weight = (1 + abs(rho)) ** k - 1
    assert projective_catalogue_weight == F(5, 4)

    # Exact finite algebra behind the invariant Lebesgue split:
    # lambda=a*pi+(1-a)*eta has L_lambda=a+(1-a)L_eta, the positive
    # likelihood threshold is unchanged, and every signed gap scales by
    # 1-a.  (Singularity is an infinite-model statement, not tested here.)
    product_weight = uniform
    common_weight = F(1, 3)
    mixed_law = {
        row: common_weight * product_weight + (1 - common_weight) * probability
        for row, probability in law.items()
    }
    for row, probability in law.items():
        residual_likelihood = probability / product_weight
        mixed_likelihood = mixed_law[row] / product_weight
        assert mixed_likelihood == (
            common_weight + (1 - common_weight) * residual_likelihood
        )
        assert (mixed_likelihood >= 1) == (residual_likelihood >= 1)
        assert mixed_law[row] - product_weight == (
            (1 - common_weight) * (probability - product_weight)
        )
    mixed_tv = sum(
        (abs(probability - product_weight) for probability in mixed_law.values()),
        F(0),
    ) / 2
    assert mixed_tv == (1 - common_weight) * tv
    return tv, beta, rectangle, kl_direct


def audit_cartesian_singularization():
    """Finite tensor powers and the empirical test in Theorem 1.1."""
    r, rho = 3, F(1, 2)
    role_states_one, law_one, uniform_one = noisy_parity_table(r, 1, rho)
    role_states_two, law_two, uniform_two = noisy_parity_table(r, 2, rho)

    # Regrouping (X^r)^2 as (X^2)^r turns the two-copy law into the exact
    # tensor square.  The proper-marginal audit for this table is performed
    # independently in audit_noisy_parity.
    assert uniform_two == uniform_one * uniform_one
    for row in product(role_states_two, repeat=r):
        copy_zero = tuple((row[role][0],) for role in range(r))
        copy_one = tuple((row[role][1],) for role in range(r))
        assert law_two[row] == law_one[copy_zero] * law_one[copy_one]

    # H is the indicator that the full parity is +1.  Its means under the
    # joining and product are p=3/4 and q=1/2.  For depths divisible by 8,
    # the midpoint threshold is an integer count and both errors can be
    # evaluated exactly as binomial tails.
    p = (1 + rho) / 2
    q = F(1, 2)
    delta = p - q
    midpoint = (p + q) / 2
    records = []
    for depth in (8, 32, 128):
        threshold = midpoint * depth
        assert threshold.denominator == 1
        cutoff = threshold.numerator

        false_negative = sum(
            (
                F(comb(depth, successes))
                * p**successes
                * (1 - p) ** (depth - successes)
                for successes in range(cutoff)
            ),
            F(0),
        )
        false_positive = sum(
            (
                F(comb(depth, successes))
                * q**successes
                * (1 - q) ** (depth - successes)
                for successes in range(cutoff, depth + 1)
            ),
            F(0),
        )
        hoeffding_bound = exp(-depth * float(delta * delta) / 2)
        assert float(false_negative) <= hoeffding_bound + 1e-15
        assert float(false_positive) <= hoeffding_bound + 1e-15
        records.append((depth, false_negative, false_positive, hoeffding_bound))

    assert records[-1][1] < records[0][1]
    assert records[-1][2] < records[0][2]
    return records[-1]


def permutation_parity(value):
    inversions = sum(
        value[i] > value[j]
        for i in range(len(value))
        for j in range(i + 1, len(value))
    )
    return inversions % 2


def compose(first, second):
    """Permutation first after second."""
    return tuple(first[second[i]] for i in range(len(first)))


def alternating_group_5():
    return [p for p in permutations(range(5)) if permutation_parity(p) == 0]


def audit_a5_multiplication():
    group = alternating_group_5()
    order = len(group)
    assert order == 60
    index = {element: i for i, element in enumerate(group)}
    table = np.empty((order, order), dtype=np.int16)
    for i, first in enumerate(group):
        for j, second in enumerate(group):
            table[i, j] = index[compose(first, second)]

    identity = index[tuple(range(5))]
    inverse = np.empty(order, dtype=np.int16)
    for i in range(order):
        inverse[i] = next(j for j in range(order) if table[i, j] == identity)

    # Each of the three pair projections of (x,y,xy) is exactly uniform.
    counts_xy = np.zeros((order, order), dtype=np.int16)
    counts_xz = np.zeros((order, order), dtype=np.int16)
    counts_yz = np.zeros((order, order), dtype=np.int16)
    for x in range(order):
        for y in range(order):
            z = int(table[x, y])
            counts_xy[x, y] += 1
            counts_xz[x, z] += 1
            counts_yz[y, z] += 1
    assert np.all(counts_xy == 1)
    assert np.all(counts_xz == 1)
    assert np.all(counts_yz == 1)

    # Scale Lambda-Pi by |G|^3: a relation cell has weight |G|-1 and every
    # other cell weight -1.  Summing out any role is exactly zero.
    for x in range(order):
        for y in range(order):
            assert (order - 1) + (order - 1) * (-1) == 0
            z = int(table[x, y])
            matching_y = int(table[int(inverse[x]), z])
            assert matching_y == y
    for x in range(order):
        for z in range(order):
            matches = sum(int(table[x, y]) == z for y in range(order))
            assert matches == 1
    for y in range(order):
        for z in range(order):
            matches = sum(int(table[x, y]) == z for x in range(order))
            assert matches == 1

    tv = F(order - 1, order)
    kl = log(order)
    assert tv == F(59, 60)

    # Complex irreducible degrees of A_5.  This exact ledger gives D(A_5)=3.
    irreducible_degrees = (1, 3, 3, 4, 5)
    assert sum(degree * degree for degree in irreducible_degrees) == order
    quasirandom_dimension = min(irreducible_degrees[1:])
    assert quasirandom_dimension == 3

    # For each seeded f, audit the convolution operator on every g by SVD.
    rng = np.random.default_rng(609)
    worst_ratio = 0.0
    for _ in range(24):
        f = rng.normal(size=order)
        f -= f.mean()
        f /= sqrt(float(np.mean(f * f)))
        operator = np.empty((order, order), dtype=float)
        for z in range(order):
            for y in range(order):
                # x y=z, hence x=z y^{-1}.
                x = int(table[z, int(inverse[y])])
                operator[z, y] = f[x] / order
        operator_norm = float(np.linalg.svd(operator, compute_uv=False)[0])
        worst_ratio = max(worst_ratio, operator_norm)
        assert operator_norm <= 1 / sqrt(quasirandom_dimension) + 1e-10

    return tv, kl, quasirandom_dimension, worst_ratio


def audit_signed_rows():
    # A concrete arbitrary-signed family used only to check the quantifier
    # ledger: after common translation, all pair gaps are unchanged.
    for m in range(2, 20):
        row = (-m**3 - 7, 2 * m, m**3 + m)
        translated = tuple(value - row[1] for value in row)
        original_gaps = sorted(abs(a - b) for a, b in combinations(row, 2))
        translated_gaps = sorted(
            abs(a - b) for a, b in combinations(translated, 2)
        )
        assert original_gaps == translated_gaps
    return True


def audit_graph_intertwining_and_fiber_expansion():
    # Exact finite algebra audit of J_m T=(T x T x T)J_m and recovery from
    # every coordinate.  The cyclic model is used only for the identity.
    size = 11
    signed_row = (-17, 4, 29)

    def transform(x, power=1):
        return (x + power) % size

    def graph_map(x):
        return tuple(transform(x, power) for power in signed_row)

    for x in range(size):
        assert graph_map(transform(x)) == tuple(
            transform(coordinate) for coordinate in graph_map(x)
        )
        for role, power in enumerate(signed_row):
            assert transform(graph_map(x)[role], -power) == x

    # Two source copies audit the finite-cylinder identity
    # Deltahat_m=Delta_m^(tensor 2) after regrouping copy and role axes.
    # They also verify that the product transformation uses the same row
    # and retains coordinatewise source recovery.
    def product_transform(source, power=1):
        return tuple(transform(coordinate, power) for coordinate in source)

    def product_graph_map(source):
        return tuple(
            tuple(transform(source[copy], power) for copy in range(2))
            for power in signed_row
        )

    for source in product(range(size), repeat=2):
        tensor_by_copy = tuple(graph_map(source[copy]) for copy in range(2))
        regrouped = tuple(
            tuple(tensor_by_copy[copy][role] for copy in range(2))
            for role in range(len(signed_row))
        )
        assert product_graph_map(source) == regrouped
        assert product_graph_map(product_transform(source)) == tuple(
            product_transform(role_coordinate)
            for role_coordinate in product_graph_map(source)
        )
        for role, power in enumerate(signed_row):
            assert product_transform(product_graph_map(source)[role], -power) == source

    # A common translate average on the graph is the same Birkhoff average
    # after pullback.  Use one arbitrary finite joint test.
    def joint_test(row):
        return F((3 * row[0] + 5 * row[1] + 7 * row[2]) % 13, 13)

    length = 7
    for x in range(size):
        graph_average = sum(
            (
                joint_test(
                    tuple(transform(coordinate, time) for coordinate in graph_map(x))
                )
                for time in range(length)
            ),
            F(0),
        ) / length
        source_average = sum(
            (joint_test(graph_map(transform(x, time))) for time in range(length)),
            F(0),
        ) / length
        assert graph_average == source_average

    # Exact fiber decomposition (2.21o): an arbitrary M^r table uses at
    # most M^(r-1) bounded rectangles when the last role stores the fiber.
    alphabet_size, arity = 4, 3

    def finite_table(row):
        return F((row[0] + 2 * row[1] + 3 * row[2]) % 9, 8)

    assert all(F(0) <= finite_table(row) <= F(1) for row in product(range(4), repeat=3))
    rectangle_count = alphabet_size ** (arity - 1)
    for row in product(range(alphabet_size), repeat=arity):
        reconstructed = F(0)
        for prefix in product(range(alphabet_size), repeat=arity - 1):
            prefix_indicator = int(tuple(row[:-1]) == prefix)
            reconstructed += prefix_indicator * finite_table(prefix + (row[-1],))
        assert reconstructed == finite_table(row)
    assert rectangle_count == 16
    return rectangle_count


def main():
    noisy_tv, noisy_beta, noisy_rectangle, noisy_kl = audit_noisy_parity()
    copy_depth, false_negative, false_positive, hoeffding_bound = (
        audit_cartesian_singularization()
    )
    group_tv, group_kl, group_dimension, worst_ratio = audit_a5_multiplication()
    assert audit_signed_rows()
    rectangle_count = audit_graph_intertwining_and_fiber_expansion()
    print("R-609 finite likelihood/rectangle checker passed")
    print(
        "noisy parity k=2:",
        f"TV={float(noisy_tv):.6f}",
        f"beta={float(noisy_beta):.6f}",
        f"rectangle={float(noisy_rectangle):.6f}",
        f"KL={noisy_kl:.6f}",
    )
    print(
        "Cartesian singularization:",
        f"depth={copy_depth}",
        f"FN={float(false_negative):.6f}",
        f"FP={float(false_positive):.6f}",
        f"Hoeffding={hoeffding_bound:.6f}",
    )
    print(
        "A5 multiplication:",
        f"TV={float(group_tv):.6f}",
        f"KL={group_kl:.6f}",
        f"D={group_dimension}",
        f"worst sampled convolution norm={worst_ratio:.6f}",
        f"bound={1/sqrt(group_dimension):.6f}",
    )
    print("graph/fiber audit:", f"fiber rectangles={rectangle_count}")


if __name__ == "__main__":
    main()

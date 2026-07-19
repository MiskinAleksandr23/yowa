#!/usr/bin/env python3
"""Exact finite coupling checks for R-630.

The script checks only finite probability identities:

* the independent-remote mismatch of a binary tail secret;
* a finite-group pure-top law and its Hoeffding cancellations;
* an explicit co-immersed coupling for an iid-in-time top law;
* a strong finite Tsirelson brick and its overlap bound; and
* finite products in the split-word/brick scale ledgers.

It does not test filtration standardness or asymptotic multiple mixing.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product


def marginal(law, coordinates):
    out = defaultdict(Q)
    for word, mass in law.items():
        key = tuple(word[i] for i in coordinates)
        out[key] += mass
    return dict(out)


def pure_group_law(group_order, arity, noise):
    law = {}
    for word in product(range(group_order), repeat=arity):
        syndrome = sum(word) % group_order
        law[word] = noise[syndrome] / (group_order ** (arity - 1))
    assert sum(law.values(), Q(0)) == 1
    return law


def check_binary_remote_secret():
    """Independent remote fields fix the Bernoulli mismatch exactly."""
    u = Q(2, 5)
    joint = {
        (0, 0): (1 - u) ** 2,
        (0, 1): (1 - u) * u,
        (1, 0): u * (1 - u),
        (1, 1): u**2,
    }
    assert sum(joint.values(), Q(0)) == 1
    assert sum(m for (x, _), m in joint.items() if x == 1) == u
    assert sum(m for (_, y), m in joint.items() if y == 1) == u

    mismatch = joint[(0, 1)] + joint[(1, 0)]
    assert mismatch == 2 * u * (1 - u) == Q(12, 25)

    # For q=R-u, independent copies have squared distance 2||q||_2^2.
    squared_distance = sum(
        mass * ((Q(x) - u) - (Q(y) - u)) ** 2
        for (x, y), mass in joint.items()
    )
    q_norm_squared = u * (1 - u)
    assert squared_distance == 2 * q_norm_squared
    return u, mismatch, squared_distance


def check_pure_top_group_law():
    """Every proper marginal and proper Hoeffding projection vanishes."""
    group_order = 3
    arity = 4
    noise = (Q(1, 2), Q(1, 3), Q(1, 6))
    law = pure_group_law(group_order, arity, noise)
    roles = tuple(range(arity))

    for size in range(arity):
        for coordinates in combinations(roles, size):
            got = marginal(law, coordinates)
            expected = Q(1, group_order**size)
            assert len(got) == group_order**size
            assert set(got.values()) == {expected}

    uniform_atom = Q(1, group_order**arity)
    score = {
        word: group_order * noise[sum(word) % group_order] - 1
        for word in law
    }
    kappa = sum(
        (uniform_atom * score[word] ** 2 for word in law),
        Q(0),
    )
    assert kappa > 0

    # Conditional score means under product measure vanish on every proper
    # coordinate set.
    for size in range(arity):
        for coordinates in combinations(roles, size):
            sums = defaultdict(Q)
            masses = defaultdict(Q)
            for word, value in score.items():
                key = tuple(word[i] for i in coordinates)
                sums[key] += uniform_atom * value
                masses[key] += uniform_atom
            for key in sums:
                assert sums[key] / masses[key] == 0

    # Use f0=1_{x0=0}-1/3 and compute the fixed anchor response.
    response = {}
    for rest in product(range(group_order), repeat=arity - 1):
        response[rest] = sum(
            (
                Q(1, group_order)
                * (Q(x0 == 0) - Q(1, group_order))
                * score[(x0,) + rest]
                for x0 in range(group_order)
            ),
            Q(0),
        )
    response_norm_squared = sum(
        (value**2 for value in response.values()),
        Q(0),
    ) / (group_order ** (arity - 1))
    assert response_norm_squared > 0

    self_pairing = sum(
        (
            mass
            * (Q(word[0] == 0) - Q(1, group_order))
            * response[word[1:]]
            for word, mass in law.items()
        ),
        Q(0),
    )
    assert self_pairing == response_norm_squared
    return law, score, kappa, response_norm_squared


def check_iid_coimmersed_coupling(law, score):
    """Independent remote tuples and one shared new tuple satisfy immersion."""
    states = tuple(law)

    # Remote copies are exactly independent.
    for left in states:
        for right in states:
            remote_mass = law[left] * law[right]
            assert remote_mass > 0

    # The next tuple has the original law even after the whole joint remote
    # past is revealed. This is the finite conditional identity behind
    # immersion for both copies. The joint atom formula is
    # law[left] * law[right] * law[common].
    for left in states:
        for right in states:
            denominator = law[left] * law[right]
            conditional = {
                common: (
                    law[left] * law[right] * law[common] / denominator
                )
                for common in states
            }
            assert conditional == law

    # Both terminal copies use the common tuple. Verify both terminal
    # marginals and zero score-disagreement from the explicit pair law.
    terminal_pair = {(common, common): law[common] for common in states}
    first_marginal = {
        key[0]: mass for key, mass in marginal(terminal_pair, (0,)).items()
    }
    second_marginal = {
        key[0]: mass for key, mass in marginal(terminal_pair, (1,)).items()
    }
    assert first_marginal == law
    assert second_marginal == law
    score_disagreement = sum(
        (
            mass
            for (left, right), mass in terminal_pair.items()
            if score[left] != score[right]
        ),
        Q(0),
    )
    assert score_disagreement == 0
    return len(states), len(states) ** 3


def brick_support(middle_state):
    """Horizontal/vertical line in F_2^2 indexed by (slope, intercept)."""
    slope, intercept = middle_state
    points = tuple(product(range(2), repeat=2))
    if slope == 0:
        return {point for point in points if point[1] == intercept}
    return {point for point in points if point[0] == intercept}


def check_strong_brick():
    """A (2,2)-adic strong 1/2-brick from two line partitions."""
    endpoints0 = (0, 1)  # horizontal or vertical partition
    endpoints2 = tuple(product(range(2), repeat=2))
    middle = tuple(product(range(2), repeat=2))

    # Z0 and Z2 are independent uniform. Z1=(partition, block containing Z2).
    joint = {}
    for z0 in endpoints0:
        for point in endpoints2:
            intercept = point[1] if z0 == 0 else point[0]
            z1 = (z0, intercept)
            joint[(z0, z1, point)] = Q(1, 8)
    assert sum(joint.values(), Q(0)) == 1

    assert set(marginal(joint, (0, 2)).values()) == {Q(1, 8)}
    assert set(marginal(joint, (1,)).values()) == {Q(1, 4)}
    z0_z1 = marginal(joint, (0, 1))
    z1_z2 = marginal(joint, (1, 2))
    for z0 in endpoints0:
        successors = [
            mass / Q(1, 2)
            for (first, _), mass in z0_z1.items()
            if first == z0
        ]
        assert successors == [Q(1, 2), Q(1, 2)]
    for z1 in middle:
        successors = [
            mass / Q(1, 4)
            for (middle_value, _), mass in z1_z2.items()
            if middle_value == z1
        ]
        assert successors == [Q(1, 2), Q(1, 2)]

    # Both deterministic identities in the strong-brick definition.
    for (z0, z1, point), mass in joint.items():
        assert mass > 0
        assert z0 == z1[0]
        expected_intercept = point[1] if z0 == 0 else point[0]
        assert z1 == (z0, expected_intercept)

    alpha = Q(1, 2)
    largest_overlap = Q(0)
    for first, second in combinations(middle, 2):
        support_first = brick_support(first)
        support_second = brick_support(second)
        # Each conditional law is uniform on two points.
        overlap = Q(len(support_first & support_second), 2)
        largest_overlap = max(largest_overlap, overlap)
        assert overlap <= alpha
    assert largest_overlap == alpha

    # A coupling of the two conditional endpoint laws can match with
    # probability at most their overlap, hence disagreement >=1-alpha.
    assert 1 - largest_overlap == Q(1, 2)
    return alpha, largest_overlap


def check_scale_ledgers():
    # Dyadic split words: in base-2 units, sum 1/ell_n converges to one.
    partials = []
    total = Q(0)
    for depth in range(1, 13):
        total += Q(1, 2**depth)
        partials.append(total)
        assert total == 1 - Q(1, 2**depth)

    # Summable inhomogeneous brick errors leave a positive finite-depth
    # obstruction. A fixed stationary alpha makes the same bound decay.
    alphas = (Q(1, 4), Q(1, 8), Q(1, 16), Q(1, 32))
    inhomogeneous = Q(1, 2)
    for alpha in alphas:
        inhomogeneous *= 1 - alpha
    assert inhomogeneous > 0

    stationary = []
    value = Q(1, 2)
    for _ in range(12):
        value *= Q(1, 2)
        stationary.append(value)
    assert stationary[-1] < stationary[0]
    return partials[-1], inhomogeneous, stationary[-1]


def main():
    u, mismatch, squared_distance = check_binary_remote_secret()
    law, score, kappa, response_norm_squared = check_pure_top_group_law()
    state_count, coupling_atoms = check_iid_coimmersed_coupling(law, score)
    alpha, overlap = check_strong_brick()
    split_partial, brick_product, stationary_bound = check_scale_ledgers()

    print("R-630 finite coupling checks: PASS")
    print(f"binary parameter={u}, exact mismatch={mismatch}")
    print(f"real-copy squared distance={squared_distance}")
    print(f"group top score norm^2={kappa}")
    print(f"anchor response norm^2={response_norm_squared}")
    print(
        f"iid cosy coupling: {state_count} tuple states, "
        f"{coupling_atoms} exact atoms"
    )
    print(f"strong brick alpha={alpha}, largest overlap={overlap}")
    print(f"dyadic split-word partial={split_partial}")
    print(f"inhomogeneous brick lower bound={brick_product}")
    print(f"fixed-brick depth-12 bound={stationary_bound}")


if __name__ == "__main__":
    main()

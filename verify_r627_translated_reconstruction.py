#!/usr/bin/env python3
"""Deterministic checks for R-627 finite-law and recurrence ledgers."""

from __future__ import annotations

import itertools
import math
from collections import defaultdict, deque


def entropy(dist):
    return -sum(p * math.log(p) for p in dist.values() if p > 0.0)


def marginal(dist, coords):
    out = defaultdict(float)
    for x, p in dist.items():
        out[tuple(x[i] for i in coords)] += p
    return dict(out)


def total_correlation(dist):
    arity = len(next(iter(dist)))
    return sum(entropy(marginal(dist, (i,))) for i in range(arity)) - entropy(dist)


def conditional_total_correlation(joint, a_coord, b_coords):
    """TC of B coordinates conditioned on A."""
    h_a = entropy(marginal(joint, (a_coord,)))
    return (
        sum(entropy(marginal(joint, (a_coord, j))) - h_a for j in b_coords)
        - (entropy(marginal(joint, (a_coord,) + tuple(b_coords))) - h_a)
    )


def cmi(dist, a, b, c):
    ac = tuple(sorted(tuple(a) + tuple(c)))
    bc = tuple(sorted(tuple(b) + tuple(c)))
    cc = tuple(sorted(c))
    abc = tuple(sorted(tuple(a) + tuple(b) + tuple(c)))
    h_c = entropy(marginal(dist, cc)) if cc else 0.0
    return (
        entropy(marginal(dist, ac))
        + entropy(marginal(dist, bc))
        - h_c
        - entropy(marginal(dist, abc))
    )


def close(x, y, tol=1.0e-11):
    if abs(x - y) > tol:
        raise AssertionError(f"{x} != {y}")


def pure_group_law(q, r, noise):
    law = {}
    for x in itertools.product(range(q), repeat=r):
        syndrome = sum(x) % q
        law[x] = noise[syndrome] / (q ** (r - 1))
    close(sum(law.values()), 1.0)
    return law


def check_pure_likelihood():
    q, r = 3, 4
    noise = (0.55, 0.30, 0.15)
    law = pure_group_law(q, r, noise)
    uniform_atom = q ** (-r)

    # Every proper marginal is exactly uniform product.
    roles = tuple(range(r))
    for size in range(r):
        for coords in itertools.combinations(roles, size):
            marg = marginal(law, coords)
            expected = q ** (-size)
            assert len(marg) == q**size
            for p in marg.values():
                close(p, expected)

    # L=q theta(syndrome), K=L-1, and every proper conditional mean is zero.
    K = {}
    kappa = 0.0
    d = 0.0
    for x, p in law.items():
        likelihood = p / uniform_atom
        K[x] = likelihood - 1.0
        kappa += uniform_atom * K[x] ** 2
        if p:
            d += p * math.log(likelihood)
    assert kappa > 0 and d > 0

    for size in range(r):
        for coords in itertools.combinations(roles, size):
            sums = defaultdict(float)
            masses = defaultdict(float)
            for x, kval in K.items():
                key = tuple(x[i] for i in coords)
                sums[key] += uniform_atom * kval
                masses[key] += uniform_atom
            for key in sums:
                close(sums[key] / masses[key], 0.0)

    # Every nontrivial conditional cut has the same information d.
    for labels in itertools.product(range(3), repeat=r):
        a = tuple(i for i, z in enumerate(labels) if z == 0)
        b = tuple(i for i, z in enumerate(labels) if z == 1)
        c = tuple(i for i, z in enumerate(labels) if z == 2)
        if a and b:
            close(cmi(law, a, b, c), d)

    # The anchor posterior has squared norm equal to its self-pairing.
    posterior = {}
    for rest in itertools.product(range(q), repeat=r - 1):
        vals = {}
        for x0 in range(q):
            x = (x0,) + rest
            vals[x0] = law[x] / (q ** (-(r - 1)))
        close(sum(vals.values()), 1.0)
        posterior[rest] = vals
    anchor_information = 0.0
    for rest, post in posterior.items():
        for p in post.values():
            if p:
                anchor_information += q ** (-(r - 1)) * p * math.log(p * q)
    close(anchor_information, d)

    return q, r, noise, kappa, d


def check_tensor_hoeffding(q, noise, kappa):
    scores = tuple(q * p - 1.0 for p in noise)
    B = max(abs(x) for x in scores)
    k = 7
    threshold = k * kappa / 2.0
    false_product = 0.0
    false_joined = 0.0
    for syndromes in itertools.product(range(q), repeat=k):
        score_sum = sum(scores[s] for s in syndromes)
        p_product = q ** (-k)
        p_joined = math.prod(noise[s] for s in syndromes)
        if score_sum > threshold:
            false_product += p_product
        else:
            false_joined += p_joined
    bound = math.exp(-k * kappa**2 / (8.0 * B**2))
    assert false_product <= bound + 1.0e-12
    assert false_joined <= bound + 1.0e-12
    return false_product, false_joined, bound


def check_recurrence_register():
    q = 3
    shape = (0, 1, 3, 4)
    D = shape[-1]
    inputs = shape[:-1]
    noise = (0.55, 0.30, 0.15)
    states = tuple(itertools.product(range(q), repeat=D))
    index = {x: i for i, x in enumerate(states)}
    transitions = [[] for _ in states]
    column_sums = [0.0] * len(states)

    for state in states:
        row_sum = 0.0
        fixed_sum = sum(state[s] for s in inputs) % q
        for appended in range(q):
            syndrome = (appended + fixed_sum) % q
            prob = noise[syndrome]
            nxt = state[1:] + (appended,)
            transitions[index[state]].append((index[nxt], prob))
            column_sums[index[nxt]] += prob
            row_sum += prob
        close(row_sum, 1.0)
    for x in column_sums:
        close(x, 1.0)

    # Full-support appended symbols give the de Bruijn graph: verify strong
    # connectivity directly in this concrete instance.
    def reachable(graph, start):
        seen = {start}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            for v, prob in graph[u]:
                if prob > 0 and v not in seen:
                    seen.add(v)
                    queue.append(v)
        return seen

    assert len(reachable(transitions, 0)) == len(states)
    reverse = [[] for _ in states]
    for u, row in enumerate(transitions):
        for v, prob in row:
            reverse[v].append((u, prob))
    assert len(reachable(reverse, 0)) == len(states)
    assert any(v == 0 and p > 0 for v, p in transitions[0])

    noise_entropy = -sum(p * math.log(p) for p in noise)
    transition_entropy = 0.0
    uniform_state = 1.0 / len(states)
    for row in transitions:
        transition_entropy += uniform_state * entropy(
            {j: p for j, p in row}
        )
    close(transition_entropy, noise_entropy)
    return len(states), noise_entropy


def check_petals_and_soft_cycle():
    # A shared ternary secret observed through three independent additive
    # noise channels gives an explicit instance of the petal identity.
    q, petals = 3, 3
    noise = (0.7, 0.2, 0.1)
    joint = defaultdict(float)
    for a in range(q):
        for errors in itertools.product(range(q), repeat=petals):
            bs = tuple((a + e) % q for e in errors)
            joint[(a,) + bs] += (1.0 / q) * math.prod(noise[e] for e in errors)
    joint = dict(joint)
    b_coords = tuple(range(1, petals + 1))
    lhs = total_correlation(marginal(joint, b_coords))
    lhs -= conditional_total_correlation(joint, 0, b_coords)
    rhs = sum(
        cmi(joint, (0,), (j,), tuple()) for j in b_coords
    ) - cmi(joint, (0,), b_coords, tuple())
    close(lhs, rhs)

    # The two-edge syndrome law from Lemma 8.1.
    theta = 0.37
    errors = {
        (1, 1): (1 + 2 * theta) / 4,
        (1, -1): 1 / 4,
        (-1, 1): 1 / 4,
        (-1, -1): (1 - 2 * theta) / 4,
    }
    close(sum(errors.values()), 1.0)
    close(sum(p * e1 for (e1, _), p in errors.items()), theta)
    close(sum(p * e2 for (_, e2), p in errors.items()), theta)
    close(sum(p * e1 * e2 for (e1, e2), p in errors.items()), 0.0)


def check_incidence_ledger():
    shapes = ((0, 2, 9), (0, 101, 10007), (-11, 0, 50003))
    for shape in shapes:
        r = len(shape)
        incidences = 0
        for anchor_role in shape:
            translate = -anchor_role
            edge = tuple(translate + s for s in shape)
            assert 0 in edge
            incidences += sum(1 for j in edge if j != 0)
        assert incidences == r * (r - 1)


def main():
    q, _, noise, kappa, d = check_pure_likelihood()
    fp, fj, hb = check_tensor_hoeffding(q, noise, kappa)
    states, h_noise = check_recurrence_register()
    check_petals_and_soft_cycle()
    check_incidence_ledger()
    print("R-627 verification: all checks passed")
    print(f"  pure-law chi^2={kappa:.12f}, KL/all-cut CMI={d:.12f}")
    print(
        "  tensor errors product/joined/bound="
        f"{fp:.6f}/{fj:.6f}/{hb:.6f}"
    )
    print(f"  primitive recurrence states={states}, entropy={h_noise:.12f}")


if __name__ == "__main__":
    main()

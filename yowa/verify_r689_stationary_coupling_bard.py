#!/usr/bin/env python3
"""Exact finite checks for R-689 stationary coupling/bar-d ledgers."""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import comb
from pathlib import Path


def words(alphabet, length):
    return list(product(alphabet, repeat=length))


def marginal(dist, keep):
    out = defaultdict(Fraction)
    for x, mass in dist.items():
        out[tuple(x[i] for i in keep)] += mass
    return dict(out)


def total_variation(p, q):
    return Fraction(1, 2) * sum(
        abs(p.get(x, Fraction(0)) - q.get(x, Fraction(0)))
        for x in set(p) | set(q)
    )


def uniform(alphabet, length):
    sample = words(alphabet, length)
    mass = Fraction(1, len(sample))
    return {x: mass for x in sample}


def test_soft_parity_and_transport():
    alphabet = (-1, 1)
    epsilon = Fraction(2, 5)
    for r in range(3, 8):
        qdist = uniform(alphabet, r)
        pdist = {
            x: Fraction(1, 2**r) * (1 + epsilon * product_value(x))
            for x in words(alphabet, r)
        }
        assert sum(pdist.values()) == 1

        # Every proper role marginal is exactly uniform product.
        for size in range(r):
            for keep in combinations(range(r), size):
                assert marginal(pdist, keep) == uniform(alphabet, size)
        assert total_variation(pdist, qdist) == epsilon / 2

        # Exact optimal plan: retain common mass and flip role zero on excess
        # positive-parity atoms.
        plan = defaultdict(Fraction)
        for x in words(alphabet, r):
            plan[(x, x)] += min(pdist[x], qdist[x])
            if product_value(x) == 1:
                y = (-x[0],) + x[1:]
                plan[(x, y)] += pdist[x] - qdist[x]

        source = defaultdict(Fraction)
        target = defaultdict(Fraction)
        cost = Fraction(0)
        for (x, y), mass in plan.items():
            source[x] += mass
            target[y] += mass
            mismatches = sum(a != b for a, b in zip(x, y))
            cost += mass * Fraction(mismatches, r)
        assert dict(source) == pdist
        assert dict(target) == qdist
        assert cost == epsilon / (2 * r)


def product_value(x):
    ans = 1
    for value in x:
        ans *= value
    return ans


def test_role_deletion_cost_identity():
    for r in range(2, 9):
        for mismatch in words((0, 1), r):
            full = Fraction(sum(mismatch), r)
            deletion_average = Fraction(1, r) * sum(
                Fraction(sum(mismatch[j] for j in range(r) if j != i), r - 1)
                for i in range(r)
            )
            assert deletion_average == full


def plurality_distance(q, r):
    total = Fraction(0)
    for x in words(tuple(range(q)), r):
        largest = max(x.count(a) for a in range(q))
        total += Fraction(r - largest, r * q**r)
    return total


def test_plurality_coupling():
    expected_binary = {
        1: Fraction(0),
        2: Fraction(1, 4),
        3: Fraction(1, 4),
        4: Fraction(5, 16),
        5: Fraction(5, 16),
        6: Fraction(11, 32),
    }
    for r, answer in expected_binary.items():
        formula = Fraction(
            sum(comb(r, k) * min(k, r - k) for k in range(r + 1)),
            r * 2**r,
        )
        assert formula == answer == plurality_distance(2, r)

    # A symmetric plurality/tie kernel has a uniform output marginal and
    # realizes the stated expected cost.  This is the one-site kernel used
    # independently at each base time in the stationary construction.
    for q, r in ((2, 4), (3, 4), (4, 3)):
        joint = defaultdict(Fraction)
        for candidates in words(tuple(range(q)), r):
            counts = [candidates.count(a) for a in range(q)]
            winners = [a for a, count in enumerate(counts) if count == max(counts)]
            for chosen in winners:
                joint[(candidates, chosen)] += Fraction(1, q**r * len(winners))

        chosen_marginal = defaultdict(Fraction)
        cost = Fraction(0)
        for (candidates, chosen), mass in joint.items():
            chosen_marginal[chosen] += mass
            cost += mass * Fraction(sum(x != chosen for x in candidates), r)
        assert all(chosen_marginal[a] == Fraction(1, q) for a in range(q))
        assert cost == plurality_distance(q, r)


def make_transition(q, lags, epsilon):
    b = max(lags)

    def transition(state, z):
        predictors = [state[b - lag] for lag in lags]
        target = sum(predictors) % q
        return Fraction(1 - epsilon, q) + (epsilon if z == target else 0)

    return b, transition


def test_quasigroup_markov_compiler():
    q = 3
    r = 4
    length = 2
    lags = (2, 4, 6)
    epsilon = Fraction(1, 3)
    b, transition = make_transition(q, lags, epsilon)
    alphabet = tuple(range(q))
    states = words(alphabet, b)

    # Stochasticity, strict transition floor, and uniform stationarity.
    floor = Fraction(1 - epsilon, q)
    for state in states:
        row = [transition(state, z) for z in alphabet]
        assert sum(row) == 1
        assert min(row) == floor > 0
    uniform_state_mass = Fraction(1, q**b)
    for new_state in states:
        incoming = Fraction(0)
        for oldest in alphabet:
            predecessor = (oldest,) + new_state[:-1]
            incoming += uniform_state_mass * transition(predecessor, new_state[-1])
        assert incoming == uniform_state_mass

    # Full positive de Bruijn graph is irreducible in both directions; the
    # zero state has a self-loop, so the chain is primitive.
    index = {state: i for i, state in enumerate(states)}
    adjacency = [[] for _ in states]
    reverse = [[] for _ in states]
    for state in states:
        u = index[state]
        for z in alphabet:
            target = state[1:] + (z,)
            v = index[target]
            adjacency[u].append(v)
            reverse[v].append(u)

    def reached(graph):
        seen = {0}
        queue = deque([0])
        while queue:
            u = queue.popleft()
            for v in graph[u]:
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
        return seen

    assert len(reached(adjacency)) == len(states)
    assert len(reached(reverse)) == len(states)
    zero = (0,) * b
    assert index[zero] in adjacency[index[zero]]

    # Enumerate the literal scalar chain for two output steps and extract
    # the r role blocks.
    actual = defaultdict(Fraction)
    for state in states:
        for output in words(alphabet, length):
            history = list(state)
            mass = uniform_state_mass
            for z in output:
                current = tuple(history[-b:])
                mass *= transition(current, z)
                history.append(z)
            predictor_blocks = tuple(
                tuple(state[b - lag + k] for k in range(length)) for lag in lags
            )
            key = predictor_blocks + (output,)
            actual[key] += mass
    assert sum(actual.values()) == 1

    # Compare to an iid stack of one-time soft quasigroup laws.
    expected = {}
    block_alphabet = words(alphabet, length)
    for blocks in product(block_alphabet, repeat=r):
        mass = Fraction(1)
        for k in range(length):
            predictors = [blocks[j][k] for j in range(r - 1)]
            target = sum(predictors) % q
            conditional = Fraction(1 - epsilon, q)
            if blocks[-1][k] == target:
                conditional += epsilon
            mass *= Fraction(1, q ** (r - 1)) * conditional
        expected[blocks] = mass
    assert dict(actual) == expected

    # Every proper role-block marginal is exactly uniform product.
    for size in range(r):
        for keep in combinations(range(r), size):
            got = marginal(actual, keep)
            target = {
                x: Fraction(1, q ** (size * length))
                for x in product(block_alphabet, repeat=size)
            }
            assert got == target

    full_uniform = {
        x: Fraction(1, q ** (r * length))
        for x in product(block_alphabet, repeat=r)
    }
    assert total_variation(actual, full_uniform) > 0

    # The one-time total variation is epsilon*(1-1/q).
    one_time = defaultdict(Fraction)
    for blocks, mass in actual.items():
        one_time[tuple(block[0] for block in blocks)] += mass
    assert total_variation(one_time, uniform(alphabet, r)) == epsilon * (1 - Fraction(1, q))


def interval_union_size(shifts, length):
    return len({shift + k for shift in shifts for k in range(length)})


def test_moving_window_entropy_ledger():
    shifts = (0, 7, 15)
    r = len(shifts)
    assert interval_union_size(shifts, 3) == r * 3
    assert r * 3 - interval_union_size(shifts, 3) == 0
    assert interval_union_size(shifts, 100) == 115
    assert r * 100 - interval_union_size(shifts, 100) == 185
    # At fixed shifts, union-size/L tends to one source copy.
    ratios = [Fraction(interval_union_size(shifts, length), length) for length in (100, 1000, 10000)]
    assert ratios[0] > ratios[1] > ratios[2] > 1


def test_whitespace():
    root = Path(__file__).resolve().parent
    for name in ("stationary_coupling_bard_r689.md", Path(__file__).name):
        data = (root / name).read_text(encoding="utf-8")
        assert "\t" not in data
        assert all(line == line.rstrip() for line in data.splitlines())


def main():
    test_soft_parity_and_transport()
    test_role_deletion_cost_identity()
    test_plurality_coupling()
    test_quasigroup_markov_compiler()
    test_moving_window_entropy_ledger()
    test_whitespace()
    print("R689 stationary coupling, bar-d, deletion, compiler checks: PASS")


if __name__ == "__main__":
    main()

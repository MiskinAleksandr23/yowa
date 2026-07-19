#!/usr/bin/env python3
"""Independent exact checks for the adversarial audit of R-689."""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path


def words(alphabet, length):
    return list(product(alphabet, repeat=length))


def marginal(dist, keep):
    out = defaultdict(Fraction)
    for point, mass in dist.items():
        out[tuple(point[i] for i in keep)] += mass
    return dict(out)


def tv(p, q):
    return Fraction(1, 2) * sum(
        abs(p.get(x, Fraction(0)) - q.get(x, Fraction(0)))
        for x in set(p) | set(q)
    )


def test_stationarization_boundary_count():
    for length in range(1, 13):
        for window in range(1, 18):
            # A window starting at phase u stays inside its current block
            # exactly when u+window <= length.
            crossing = sum(
                phase + window > length for phase in range(length)
            )
            assert crossing == min(length, window - 1)


def test_deletion_normalization():
    for role_count in range(2, 10):
        for mismatch in words((0, 1), role_count):
            full = Fraction(sum(mismatch), role_count)
            projected = Fraction(1, role_count) * sum(
                Fraction(
                    sum(mismatch[j] for j in range(role_count) if j != i),
                    role_count - 1,
                )
                for i in range(role_count)
            )
            assert projected == full


def product_measure(atom_laws):
    result = {}
    alphabets = [tuple(law) for law in atom_laws]
    for point in product(*alphabets):
        mass = Fraction(1)
        for i, atom in enumerate(point):
            mass *= atom_laws[i][atom]
        result[point] = mass
    return result


def test_nonuniform_top_interaction():
    laws = (
        {0: Fraction(1, 3), 1: Fraction(2, 3)},
        {0: Fraction(1, 2), 1: Fraction(1, 3), 2: Fraction(1, 6)},
        {0: Fraction(1, 4), 1: Fraction(3, 4)},
    )
    centered = (
        {0: Fraction(2), 1: Fraction(-1)},
        {0: Fraction(1), 1: Fraction(-1), 2: Fraction(-1)},
        {0: Fraction(3), 1: Fraction(-1)},
    )
    for law, function in zip(laws, centered):
        assert sum(law[x] * function[x] for x in law) == 0

    base = product_measure(laws)
    epsilon = Fraction(1, 12)
    perturbed = {}
    for point, mass in base.items():
        contrast = prod(centered[i][point[i]] for i in range(len(laws)))
        perturbed[point] = mass * (1 + epsilon * contrast)
        assert perturbed[point] >= 0
    assert sum(perturbed.values()) == 1

    role_count = len(laws)
    for size in range(role_count):
        for keep in combinations(range(role_count), size):
            target = product_measure(tuple(laws[i] for i in keep))
            assert marginal(perturbed, keep) == target

    expected_tv = Fraction(abs(epsilon), 2)
    for law, function in zip(laws, centered):
        expected_tv *= sum(law[x] * abs(function[x]) for x in law)
    assert tv(perturbed, base) == expected_tv > 0


def plurality_distance(q, role_count):
    alphabet = tuple(range(q))
    total = Fraction(0)
    for candidates in words(alphabet, role_count):
        plurality = max(candidates.count(a) for a in alphabet)
        total += Fraction(role_count - plurality, role_count * q**role_count)
    return total


def test_plurality_and_shift_collisions():
    # Symmetric tie-breaking has uniform output and realizes the pointwise
    # plurality lower bound for both binary and genuinely nonbinary cases.
    for q, role_count in ((2, 2), (2, 5), (3, 4), (4, 3)):
        alphabet = tuple(range(q))
        joint = defaultdict(Fraction)
        for candidates in words(alphabet, role_count):
            counts = [candidates.count(a) for a in alphabet]
            winners = [a for a, count in enumerate(counts) if count == max(counts)]
            for winner in winners:
                joint[(candidates, winner)] += Fraction(
                    1, q**role_count * len(winners)
                )
        winner_law = defaultdict(Fraction)
        cost = Fraction(0)
        for (candidates, winner), mass in joint.items():
            winner_law[winner] += mass
            cost += mass * Fraction(
                sum(value != winner for value in candidates), role_count
            )
        assert all(winner_law[a] == Fraction(1, q) for a in alphabet)
        assert cost == plurality_distance(q, role_count)

    # A target coordinate is the pair (stream label,time).  Stream labels
    # prevent every apparent collision caused by repeated shifts or gaps.
    shapes = (
        (0, 0, -3, 5),
        (-10, -5, 0, 5),
        (17, -4, 17, -29),
    )
    for shifts in shapes:
        coordinate_sets = []
        for time in range(-7, 8):
            keys = {(i, time - shift) for i, shift in enumerate(shifts)}
            assert len(keys) == len(shifts)
            coordinate_sets.append(keys)
        for i, left in enumerate(coordinate_sets):
            for right in coordinate_sets[i + 1 :]:
                assert left.isdisjoint(right)


def quasigroup(values, q, offset):
    return (sum(values) + offset) % q


def compiler_case(q, role_count, length, lags, epsilon, offset):
    assert len(lags) == role_count - 1
    assert tuple(sorted(lags)) == tuple(lags)
    memory = lags[-1]
    assert all(lag >= length for lag in lags)
    intervals = [set(range(-lag, length - lag)) for lag in lags]
    assert all(
        intervals[i].isdisjoint(intervals[j])
        for i in range(len(intervals))
        for j in range(i + 1, len(intervals))
    )

    alphabet = tuple(range(q))
    states = words(alphabet, memory)
    floor = (1 - epsilon) / q

    def transition(state, output):
        predictors = tuple(state[memory - lag] for lag in lags)
        return floor + (
            epsilon if output == quasigroup(predictors, q, offset) else 0
        )

    # Kernel, positive floor, and uniform incoming mass.
    uniform_state = Fraction(1, q**memory)
    for state in states:
        row = [transition(state, output) for output in alphabet]
        assert sum(row) == 1
        assert min(row) >= floor > 0
    for new_state in states:
        incoming = Fraction(0)
        for oldest in alphabet:
            predecessor = (oldest,) + new_state[:-1]
            incoming += uniform_state * transition(predecessor, new_state[-1])
        assert incoming == uniform_state

    # Full de Bruijn support is strongly connected.  Constant self-loops are
    # positive even when the translated quasigroup does not fix zero.
    index = {state: i for i, state in enumerate(states)}
    graph = [[] for _ in states]
    reverse = [[] for _ in states]
    for state in states:
        source = index[state]
        for output in alphabet:
            target = index[state[1:] + (output,)]
            graph[source].append(target)
            reverse[target].append(source)

    def reachable(edges):
        seen = {0}
        queue = deque([0])
        while queue:
            source = queue.popleft()
            for target in edges[source]:
                if target not in seen:
                    seen.add(target)
                    queue.append(target)
        return seen

    assert len(reachable(graph)) == len(states)
    assert len(reachable(reverse)) == len(states)
    for symbol in alphabet:
        state = (symbol,) * memory
        assert transition(state, symbol) > 0
        assert index[state] in graph[index[state]]

    # Enumerate the literal chain over the output block.
    actual = defaultdict(Fraction)
    for state in states:
        for output_block in words(alphabet, length):
            history = list(state)
            mass = uniform_state
            for output in output_block:
                current = tuple(history[-memory:])
                mass *= transition(current, output)
                history.append(output)
            predictor_blocks = tuple(
                tuple(state[memory - lag + k] for k in range(length))
                for lag in lags
            )
            actual[predictor_blocks + (output_block,)] += mass
    assert sum(actual.values()) == 1

    # Independently build the tensor stack of one-time soft quasigroup laws.
    block_alphabet = words(alphabet, length)
    expected = {}
    for blocks in product(block_alphabet, repeat=role_count):
        mass = Fraction(1)
        for k in range(length):
            predictors = tuple(blocks[j][k] for j in range(role_count - 1))
            conditional = floor
            if blocks[-1][k] == quasigroup(predictors, q, offset):
                conditional += epsilon
            mass *= Fraction(1, q ** (role_count - 1)) * conditional
        expected[blocks] = mass
    assert dict(actual) == expected

    # Every proper collection of whole role blocks is uniform product.
    for size in range(role_count):
        for keep in combinations(range(role_count), size):
            got = marginal(actual, keep)
            target = {
                blocks: Fraction(1, q ** (size * length))
                for blocks in product(block_alphabet, repeat=size)
            }
            assert got == target

    full_uniform = {
        blocks: Fraction(1, q ** (role_count * length))
        for blocks in product(block_alphabet, repeat=role_count)
    }
    assert tv(actual, full_uniform) > 0


def test_compilers():
    # Offset one makes F(0,...,0) nonzero and audits the repaired self-loop
    # proof.  Both cases include nonconsecutive, irregular memories.
    compiler_case(
        q=2,
        role_count=3,
        length=2,
        lags=(2, 5),
        epsilon=Fraction(2, 5),
        offset=1,
    )
    compiler_case(
        q=3,
        role_count=4,
        length=2,
        lags=(2, 4, 7),
        epsilon=Fraction(1, 3),
        offset=1,
    )


def test_whitespace():
    root = Path(__file__).resolve().parent
    names = (
        "stationary_coupling_bard_r689.md",
        "verify_r689_stationary_coupling_bard.py",
        "audit_r689_stationary_coupling_bard.md",
        Path(__file__).name,
    )
    for name in names:
        text = (root / name).read_text(encoding="utf-8")
        assert "\t" not in text
        assert all(line == line.rstrip() for line in text.splitlines())


def main():
    test_stationarization_boundary_count()
    test_deletion_normalization()
    test_nonuniform_top_interaction()
    test_plurality_and_shift_collisions()
    test_compilers()
    test_whitespace()
    print("R689 independent stationary-coupling/bar-d audit: PASS")


if __name__ == "__main__":
    main()

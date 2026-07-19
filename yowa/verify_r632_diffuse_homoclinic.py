#!/usr/bin/env python3
"""Exact finite ledgers for R-632's diffuse homoclinic-distribution audit."""

from fractions import Fraction
from itertools import combinations, product


def transposition(n, a, b):
    p = list(range(n))
    p[a], p[b] = p[b], p[a]
    return tuple(p)


def energy(perm, values):
    n = len(values)
    return Fraction(sum((values[perm[x]] - values[x]) ** 2 for x in range(n)), n)


def component_count(n, permutations):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[b] = a

    for p in permutations:
        for x, y in enumerate(p):
            union(x, y)
    return len({find(x) for x in range(n)})


def check_partition_programming():
    n = 6
    blocks = ((0, 1, 2), (3, 4, 5))
    local = [transposition(n, a, b) for block in blocks for a, b in combinations(block, 2)]
    global_law = [transposition(n, a, b) for a, b in combinations(range(n), 2)]
    f = (1, 1, 1, -1, -1, -1)
    local_energy = sum(Fraction(energy(p, f)) for p in local) / len(local)
    global_energy = sum(Fraction(energy(p, f)) for p in global_law) / len(global_law)
    eps = Fraction(1, 7)
    mixed_energy = (1 - eps) * local_energy + eps * global_energy
    assert local_energy == 0
    assert global_energy == Fraction(4, 5)
    assert mixed_energy == Fraction(4, 35)
    assert mixed_energy <= 4 * eps
    assert component_count(n, local) == 2
    assert component_count(n, local + global_law) == 1
    return mixed_energy


def compose(p, q):
    """p after q."""
    return tuple(p[q[x]] for x in range(len(p)))


def check_tower_schedule():
    h = 7
    n = 2 * h
    swaps = [transposition(n, j, h + j) for j in range(h)]

    def scheduled(bits):
        p = tuple(range(n))
        for bit, swap in zip(bits, swaps):
            if bit:
                p = compose(swap, p)
        return p

    bits = (1, 0, 1, 1, 0, 0, 1)
    p = scheduled(bits)
    assert compose(p, p) == tuple(range(n))
    for j in range(h):
        z = [0] * n
        z[j], z[h + j] = 1, -1
        expected = Fraction(4, h) if bits[j] else Fraction(0)
        assert Fraction(energy(p, z)) == expected

    # Cyclic conjugation shifts the two-track swap schedule exactly.
    shift = tuple(list(range(1, h)) + [0] + list(range(h + 1, 2 * h)) + [h])
    shift_inv = tuple(shift.index(x) for x in range(n))
    conjugate = compose(compose(shift, p), shift_inv)
    shifted_bits = (bits[-1],) + bits[:-1]
    assert conjugate == scheduled(shifted_bits)
    return sum(bits), h


def build_typewriter_stages():
    stages = []
    start = 0
    for k, m in enumerate((2, 3, 5, 7), start=1):
        factor = 2 * k + 4
        intervals = []
        for _ in range(m):
            length = factor * (start + 1)
            intervals.append((start + 1, start + length))
            start += length
        stages.append((m, factor, intervals))
    return stages


def check_typewriter_schedule():
    stages = build_typewriter_stages()
    choices = list(product(*(range(m) for m, _, _ in stages)))
    total = len(choices)

    for k, (m, factor, intervals) in enumerate(stages):
        for j, _interval in enumerate(intervals):
            selected = sum(choice[k] == j for choice in choices)
            assert Fraction(selected, total) == Fraction(1, m)

    lower_densities = []
    for choice in choices:
        selected_intervals = []
        for k, j in enumerate(choice):
            lo, hi = stages[k][2][j]
            selected_intervals.append((lo, hi))
            ones = sum(b - a + 1 for a, b in selected_intervals if b <= hi)
            density = Fraction(ones, hi)
            factor = stages[k][1]
            assert density >= Fraction(factor, factor + 1)
            lower_densities.append(density)

    # Sparse independent single-site noise makes every finite Walsh mode
    # strictly contract while preserving the vanishing marginal ledger.
    coordinate_stage = {}
    for k, (_m, _factor, intervals) in enumerate(stages):
        for j, (lo, hi) in enumerate(intervals):
            for x in (lo, min(lo + 1, hi), hi):
                coordinate_stage[x] = (k, j)

    test_coordinates = tuple(sorted(coordinate_stage)[:3])
    conditional_sign_sum = Fraction(0)
    for choice in choices:
        block_parity = sum(choice[coordinate_stage[x][0]] == coordinate_stage[x][1]
                           for x in test_coordinates) % 2
        conditional_sign_sum += -1 if block_parity else 1
    block_sign = conditional_sign_sum / total
    noise_sign = Fraction(1)
    for x in test_coordinates:
        r = Fraction(1, 2 ** (x.bit_length() + 2))
        noise_sign *= 1 - 2 * r
    multiplier = block_sign * noise_sign
    walsh_energy = 2 * (1 - multiplier)
    assert abs(multiplier) < 1
    assert walsh_energy > 0
    return [Fraction(1, m) for m, _, _ in stages], min(lower_densities), walsh_energy


def main():
    finite_energy = check_partition_programming()
    active, height = check_tower_schedule()
    marginals, density, walsh_energy = check_typewriter_schedule()
    print("R-632 finite distribution checks: PASS")
    print(f"finite-horizon mixed energy={finite_energy}")
    print(f"tower schedule active={active}/{height}")
    print("typewriter stage marginals=" + ",".join(str(x) for x in marginals))
    print(f"selected-block prefix density lower bound={density}")
    print(f"sample Walsh energy with sparse noise={walsh_energy}")


if __name__ == "__main__":
    main()

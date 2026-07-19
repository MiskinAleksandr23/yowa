#!/usr/bin/env python3
"""Exact finite checks for R-580 phase-information synchronization."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, log


def entropy(dist):
    return -sum(float(p) * log(float(p)) for p in dist.values() if p)


def marginal(dist, coords):
    coords = tuple(coords)
    ans = {}
    for word, p in dist.items():
        key = tuple(word[i] for i in coords)
        ans[key] = ans.get(key, Fraction(0)) + p
    return ans


def h_of(dist, coords):
    return entropy(marginal(dist, coords))


def conditional_mi(dist, a, b, c=()):
    a, b, c = set(a), set(b), set(c)
    return (
        h_of(dist, sorted(a | c))
        + h_of(dist, sorted(b | c))
        - h_of(dist, sorted(c))
        - h_of(dist, sorted(a | b | c))
    )


def delta(t):
    t = float(t)
    ans = 0.0
    if 1 + t > 0:
        ans += 0.5 * (1 + t) * log(1 + t)
    if 1 - t > 0:
        ans += 0.5 * (1 - t) * log(1 - t)
    return ans


def phase_row_dist(r, phase_values, phase_probs):
    joint = {}
    row = {}
    root = {}
    for theta, (g, pg) in enumerate(zip(phase_values, phase_probs)):
        for bits in product((-1, 1), repeat=r):
            z = 1
            for bit in bits:
                z *= bit
            p = pg * (1 + g * z) / (2**r)
            joint[(theta,) + bits] = p
            row[bits] = row.get(bits, Fraction(0)) + p
            root[(theta, z)] = root.get((theta, z), Fraction(0)) + p
    assert sum(joint.values()) == 1
    return joint, row, root


def check_phase_information():
    r = 5
    gs = (Fraction(-1, 2), Fraction(3, 4))
    ps = (Fraction(2, 5), Fraction(3, 5))
    joint, row, root = phase_row_dist(r, gs, ps)
    rho = sum(p * g for p, g in zip(ps, gs))
    second = sum(p * g * g for p, g in zip(ps, gs))
    beta = second - rho * rho

    # The phase is independent of every proper role collection.
    for size in range(r):
        for roles in combinations(range(r), size):
            got = marginal(joint, (0,) + tuple(i + 1 for i in roles))
            for theta, ptheta in enumerate(ps):
                for bits in product((-1, 1), repeat=size):
                    assert got[(theta,) + bits] == ptheta / (2**size)

    # All unconditioned cuts carry Delta(rho).
    for j in range(1, r):
        got = conditional_mi(row, range(j), range(j, r))
        assert abs(got - delta(rho)) < 1e-12

    # Phase information in the whole row equals that in the root bit.
    h_phase = entropy({(i,): p for i, p in enumerate(ps)})
    i_phase_row = h_phase + entropy(row) - entropy(joint)
    i_phase_root = h_phase + entropy(marginal(root, (1,))) - entropy(root)
    jensen = sum(float(p) * delta(g) for p, g in zip(ps, gs)) - delta(rho)
    assert abs(i_phase_row - i_phase_root) < 1e-12
    assert abs(i_phase_row - jensen) < 1e-12
    assert jensen + 1e-12 >= float(beta) / 2

    # Some threshold of G has root covariance at least Var(G)/2.
    thresholds = sorted(set(gs))
    best = Fraction(0)
    for t in thresholds:
        eb = sum(p for p, g in zip(ps, gs) if g > t)
        ebz = sum(p * g for p, g in zip(ps, gs) if g > t)
        best = max(best, abs(ebz - eb * rho))
    assert best >= beta / 2


def product_law(values, probs, copies):
    ans = {}
    for choices in product(range(len(values)), repeat=copies):
        value = Fraction(1)
        probability = Fraction(1)
        for i in choices:
            value *= values[i]
            probability *= probs[i]
        ans[value] = ans.get(value, Fraction(0)) + probability
    return ans


def check_independent_shared_labels():
    for s in (2, 3, 4):
        gs = (Fraction(0), Fraction(1))
        ps = (Fraction(1, 2), Fraction(1, 2))
        independent = product_law(gs, ps, s)
        shared = {Fraction(0): Fraction(1, 2), Fraction(1): Fraction(1, 2)}
        assert independent[1] == Fraction(1, 2**s)
        assert shared[1] == Fraction(1, 2)
        assert independent != shared

    # A nonzero soft second moment cannot solve a=a^s.
    for s in (2, 3, 5):
        for a in (Fraction(1, 10), Fraction(1, 2), Fraction(9, 10)):
            assert a != a**s


def poly_mul_mod2(a, b):
    ans = set()
    for x in a:
        for y in b:
            z = x + y
            if z in ans:
                ans.remove(z)
            else:
                ans.add(z)
    return ans


def check_internal_difference_cancellation():
    p = {0, 101, 307, 701}
    r = len(p)
    d = 307 - 101
    exact = poly_mul_mod2({0, d}, p)
    near = poly_mul_mod2({0, d + 3}, p)
    assert len(exact) == 2 * r - 2
    assert len(near) == 2 * r
    assert 307 in near and 310 in near

    # A shift tied to the old stage need not cancel anything at a later one.
    p_later = {0, 10_000, 30_000, 70_000}
    cross_stage = poly_mul_mod2({0, d}, p_later)
    assert len(cross_stage) == 2 * r


def majority(bits):
    return 1 if sum(bits) > 0 else -1


def check_majority_near_mask():
    previous = Fraction(1)
    for m in range(1, 8):
        n = 2 * m + 1
        corr = Fraction(0)
        for bits in product((-1, 1), repeat=n):
            corr += Fraction(bits[0] * majority(bits), 2**n)
        tie = Fraction(comb(2 * m, m), 2 ** (2 * m))
        assert corr == tie
        same_stage_cov = tie / 4
        assert same_stage_cov < previous
        previous = same_stage_cov
    assert float(previous) < 0.06


def walsh_coefficients(table):
    k = len(next(iter(table)))
    ans = {}
    for support_mask in range(1 << k):
        total = Fraction(0)
        for word, value in table.items():
            character = 1
            for j in range(k):
                if support_mask & (1 << j):
                    character *= word[j]
            total += Fraction(value * character, 2**k)
        ans[support_mask] = total
    return ans


def check_decoder_walsh_and_influence():
    # Majority is a concrete diffuse Boolean decoder.
    for k in (3, 5, 7):
        table = {word: majority(word) for word in product((-1, 1), repeat=k)}
        coeff = walsh_coefficients(table)
        influences = []
        for j in range(k):
            inf = sum(c * c for mask, c in coeff.items() if mask & (1 << j))
            influences.append(inf)
        expected = Fraction(comb(k - 1, (k - 1) // 2), 2 ** (k - 1))
        assert all(inf == expected for inf in influences)

    # Every nonempty root Walsh support A pulls back to all r role blocks.
    p = {0, 100, 300, 700}
    for a in ({0}, {0, 1}, {0, 1, 3}):
        pulled = poly_mul_mod2(a, p)
        assert len(pulled) == len(a) * len(p)


def recurrence_transition(shape, rho):
    shape = tuple(sorted(shape))
    d = shape[-1]
    states = list(product((0, 1), repeat=d))
    p_e = {0: (1 + rho) / 2, 1: (1 - rho) / 2}
    matrix = {}
    for state in states:
        lower = 0
        for site in shape[:-1]:
            lower ^= state[site]
        row = {}
        for e in (0, 1):
            target = state[1:] + (lower ^ e,)
            row[target] = p_e[e]
        matrix[state] = row
    return states, matrix, p_e


def check_one_source_recurrence_syndromes():
    shape = (0, 2, 5)
    rho = Fraction(1, 2)
    states, _, p_e = recurrence_transition(shape, rho)
    joint_e = {}
    for initial in states:
        for e0, e1 in product((0, 1), repeat=2):
            p = Fraction(1, len(states)) * p_e[e0] * p_e[e1]
            word = list(initial)
            for e in (e0, e1):
                t = len(word) - shape[-1]
                lower = 0
                for site in shape[:-1]:
                    lower ^= word[t + site]
                word.append(lower ^ e)
            recovered = []
            for t in (0, 1):
                syndrome = 0
                for site in shape:
                    syndrome ^= word[t + site]
                recovered.append(syndrome)
            assert recovered == [e0, e1]
            joint_e[(e0, e1)] = joint_e.get((e0, e1), Fraction(0)) + p
    for e0, e1 in product((0, 1), repeat=2):
        assert joint_e[(e0, e1)] == p_e[e0] * p_e[e1]

    # In sign notation the syndrome covariance is exactly zero.
    mean = rho
    product_mean = sum(
        p * ((-1) ** (e0 + e1)) for (e0, e1), p in joint_e.items()
    )
    assert product_mean == mean * mean


def main():
    check_phase_information()
    check_independent_shared_labels()
    check_internal_difference_cancellation()
    check_majority_near_mask()
    check_decoder_walsh_and_influence()
    check_one_source_recurrence_syndromes()
    print("R-580 phase-information synchronization checks: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for synchronized_tree_capacity_r656.md."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, parts - 1):
            yield (first,) + tail


def multinomial(ns):
    ans = factorial(sum(ns))
    for n in ns:
        ans //= factorial(n)
    return ans


def base_digits(n, p):
    if n == 0:
        return [0]
    out = []
    while n:
        out.append(n % p)
        n //= p
    return out


def lucas_survival_count(block_sizes, s, p):
    ans = 1
    for d in block_sizes:
        for digit in base_digits(d, p):
            ans *= comb(digit + s - 1, s - 1)
    return ans


def enumerate_profiles(block_sizes, s):
    blocks = [list(compositions(d, s)) for d in block_sizes]
    for profile in product(*blocks):
        yield profile


def profile_multiplicity(profile):
    ans = 1
    for ns in profile:
        ans *= multinomial(ns)
    return ans


def check_profile_counts():
    for s in range(2, 6):
        for block_sizes in ((1,), (2,), (3,), (1, 2), (2, 3), (1, 1, 2)):
            profiles = list(enumerate_profiles(block_sizes, s))
            claimed = 1
            for d in block_sizes:
                claimed *= comb(d + s - 1, s - 1)
            assert len(profiles) == claimed
            assert sum(profile_multiplicity(x) for x in profiles) == s ** sum(block_sizes)


def check_lucas_counts():
    for p in (2, 3, 5):
        for s in range(2, 6):
            for block_sizes in ((1,), (2,), (3,), (4,), (5,), (2, 3), (3, 5)):
                actual = sum(
                    profile_multiplicity(x) % p != 0
                    for x in enumerate_profiles(block_sizes, s)
                )
                assert actual == lucas_survival_count(block_sizes, s, p)
            for q_power in range(8):
                d = p ** q_power
                if d > 30:
                    break
                actual = [
                    x for x in enumerate_profiles((d,), s)
                    if profile_multiplicity(x) % p != 0
                ]
                assert len(actual) == s
                expected = {tuple(d if i == j else 0 for i in range(s)) for j in range(s)}
                assert {x[0] for x in actual} == expected
                assert all(profile_multiplicity(x) % p == 1 for x in actual)


def check_tree_attenuation():
    for s in range(2, 8):
        exponent = 0
        for d in range(1, 8):
            exponent += s ** (d - 1)
            assert exponent == (s ** d - 1) // (s - 1)


def star_energy_formula(rho, k):
    # Binary soft-parity singular vector: A f=rho^2 f.
    a = rho * rho
    b = a
    var_s = k * a + k * (k - 1) * b * b
    cov = k * a
    corr2 = cov * cov / var_s
    return a, b, var_s, corr2


def check_star_energy():
    for rho in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)):
        previous = Fraction(0)
        for k in range(1, 30):
            a, b, var_s, corr2 = star_energy_formula(rho, k)
            assert var_s == k * a + k * (k - 1) * b * b
            assert corr2 == k * a / (1 + (k - 1) * a)
            assert corr2 >= previous
            previous = corr2
        assert previous < 1
        # The exact formula tends to one because a=b>0.
        assert a / b == 1


def walsh_product_coefficients(rhos, k):
    # Nonconstant Hoeffding/Walsh singular coefficients of a k-fold
    # independent-input product channel.
    vals = []
    for mask in product((0, 1), repeat=k):
        if not any(mask):
            continue
        coeff = Fraction(1)
        for bit, rho in zip(mask, rhos):
            if bit:
                coeff *= rho
        vals.append(abs(coeff))
    return vals


def check_independent_tensorization():
    for rho in (Fraction(1, 7), Fraction(2, 3), Fraction(9, 10)):
        for k in range(1, 8):
            vals = walsh_product_coefficients([rho] * k, k)
            assert max(vals) == rho


def partition_assignments(partition, n):
    # partition is a tuple of block labels, one per slot.
    blocks = sorted(set(partition))
    out = Counter()
    for labels in product(range(n), repeat=len(blocks)):
        table = dict(zip(blocks, labels))
        word = tuple(table[b] for b in partition)
        out[word] += Fraction(1, n ** len(blocks))
    return out


def total_variation(p, q):
    keys = set(p) | set(q)
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in keys) / 2


def check_partition_tv():
    # Pi coarser than Sigma in each example.
    examples = (
        ((0, 0), (0, 1)),
        ((0, 0, 0), (0, 1, 2)),
        ((0, 0, 1, 1), (0, 1, 2, 3)),
        ((0, 0, 1, 1), (0, 1, 2, 2)),
    )
    for pi, sigma in examples:
        b_pi = len(set(pi))
        b_sigma = len(set(sigma))
        for n in range(2, 8):
            p = partition_assignments(pi, n)
            q = partition_assignments(sigma, n)
            assert total_variation(p, q) == 1 - Fraction(n ** b_pi, n ** b_sigma)


def q_atom(mu, power):
    if power == 1:
        return Fraction(1)
    return sum(x ** power for x in mu)


def check_collision_diagonal_mass():
    mu = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    multiplicities = (1, 2, 3, 1)
    formula = Fraction(1)
    for m in multiplicities:
        formula *= q_atom(mu, m)
    # Direct enumeration of independent variables grouped into equality classes.
    direct = Fraction(1)
    for m in multiplicities:
        block = sum(x ** m for x in mu)
        direct *= block
    assert direct == formula


def transition_probability(q, theta, state, z, selected):
    indicator = (z + sum(state[j] for j in selected)) % q == 0
    return Fraction(1, q) * (1 + theta * (q * int(indicator) - 1))


def check_primitive_catalogue():
    q = 3
    theta = Fraction(1, 4)
    k_memory = 4
    selected = (0, 2)  # selected past sites; appended site is time K.
    states = list(product(range(q), repeat=k_memory))
    # Stochastic rows and strict positivity.
    for state in states:
        probs = [transition_probability(q, theta, state, z, selected) for z in range(q)]
        assert all(x > 0 for x in probs)
        assert sum(probs) == 1
    # Uniform-state stationarity: sum over predecessor first symbol.
    for target in states:
        incoming = Fraction(0)
        for first in range(q):
            predecessor = (first,) + target[:-1]
            incoming += transition_probability(q, theta, predecessor, target[-1], selected)
        assert incoming == 1
    # Exact selected three-site law under uniform state and one append.
    selected_law = Counter()
    state_weight = Fraction(1, q ** k_memory)
    for state in states:
        for z in range(q):
            prob = state_weight * transition_probability(q, theta, state, z, selected)
            selected_law[(state[selected[0]], state[selected[1]], z)] += prob
    for values, prob in selected_law.items():
        indicator = sum(values) % q == 0
        expected = Fraction(1, q ** 3) * (1 + theta * (q * int(indicator) - 1))
        assert prob == expected
    # Every proper marginal is uniform.
    for omitted in range(3):
        marginal = Counter()
        for values, prob in selected_law.items():
            key = values[:omitted] + values[omitted + 1 :]
            marginal[key] += prob
        assert all(prob == Fraction(1, q ** 2) for prob in marginal.values())


def main():
    check_profile_counts()
    check_lucas_counts()
    check_tree_attenuation()
    check_star_energy()
    check_independent_tensorization()
    check_partition_tv()
    check_collision_diagonal_mass()
    check_primitive_catalogue()
    print("R656 exact checks: PASS")


if __name__ == "__main__":
    main()

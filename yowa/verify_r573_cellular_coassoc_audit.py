#!/usr/bin/env python3
"""Independent finite ledgers for the R-573 audit of R-569."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product


def xor(p, q):
    return frozenset(set(p) ^ set(q))


def multiply(p, q):
    out = set()
    for i in p:
        for j in q:
            e = i + j
            if e in out:
                out.remove(e)
            else:
                out.add(e)
    return frozenset(out)


def weight(p):
    return len(p)


def divisible_by_phase(p, s):
    """Laurent divisibility by 1+u (odd s) or 1+u+u^2 (even s)."""
    if s % 2:
        return len(p) % 2 == 0
    parities = [0, 0, 0]
    for e in p:
        parities[e % 3] ^= 1
    return parities[0] == parities[1] == parities[2]


def q_row(s, M):
    if s % 2:
        return frozenset(j * M for j in range(1, s + 1))
    return frozenset([3 * M + 1, 6 * M + 2] +
                     [3 * j * M for j in range(3, s + 1)])


def phase_kernel(s):
    period = 1 if s % 2 else 3
    rows = []
    for a in product((-1, 1), repeat=period):
        ok = True
        for t in range(period):
            if s % 2:
                value = a[t] * a[(t + 1) % period]
            else:
                value = a[t] * a[(t + 1) % period] * a[(t + 2) % period]
            ok &= value == 1
        if ok:
            rows.append(a)
    return rows


def shift_word(x, k=1):
    n = len(x)
    return tuple(x[(t + k) % n] for t in range(n))


def cellular(p, x):
    n = len(x)
    return tuple(product_int(x[(t + e) % n] for e in p) for t in range(n))


def product_int(values):
    out = 1
    for value in values:
        out *= value
    return out


def nu_hat(p, s, beta):
    return beta ** weight(p) if divisible_by_phase(p, s) else Fraction(0)


def gamma_hat(p, r, s, beta):
    if not divisible_by_phase(xor(p, r), s):
        return Fraction(0)
    return beta ** (weight(p) + s * weight(r))


def check_phase_rows_and_stationarity():
    for s in range(2, 9):
        kernel = phase_kernel(s)
        assert len(kernel) == (2 if s % 2 else 4)
        assert {shift_word(a) for a in kernel} == set(kernel)
        assert sum(a[0] for a in kernel) == 0

        q = q_row(s, 40)
        assert len(q) == s
        assert divisible_by_phase(xor({0}, q), s)  # Q=1 mod L_s
        for a in kernel:
            # Repeat a to a common period and check Phi_Q a=a.
            word = tuple(a[t % len(a)] for t in range(12))
            assert cellular(q, word) == word


def check_periodic_graph_fourier_and_reverse():
    beta = Fraction(2, 5)
    tests = [frozenset(), frozenset({0}), frozenset({-2, 1}),
             frozenset({0, 2, 5})]
    for s in range(2, 8):
        q = q_row(s, 100)
        for p in tests:
            for r in tests:
                finite_graph = nu_hat(xor(p, multiply(r, q)), s, beta)
                limit_formula = gamma_hat(p, r, s, beta)
                assert finite_graph == limit_formula

                pq, rq = multiply(p, q), multiply(r, q)
                assert weight(pq) == s * weight(p)
                assert weight(rq) == s * weight(r)
                reverse = gamma_hat(pq, rq, s, beta)
                assert reverse == limit_formula ** s

        assert gamma_hat({0}, {0}, s, beta) == beta ** (s + 1)
        for r in tests:
            assert gamma_hat(frozenset(), r, s, beta) == nu_hat(r, s, beta) ** s


def pair_correlation(k, s, beta):
    return nu_hat(frozenset({0, k}), s, beta)


def check_mixing_and_proper_scope():
    beta = Fraction(1, 3)
    for s in range(2, 9):
        for k in range(1, 19):
            expected = beta**2 if (s % 2 or k % 3 == 0) else 0
            assert pair_correlation(k, s, beta) == expected

        d = sorted(q_row(s, 20))
        selected = [0] + d
        pair_values = [pair_correlation(abs(a - b), s, beta)
                       for a, b in combinations(selected, 2)]
        if s % 2:
            assert all(value == beta**2 for value in pair_values)
        elif s == 2:
            assert all(value == 0 for value in pair_values)
        else:
            assert beta**2 in pair_values


def law_counter(pairs):
    total = len(pairs)
    counts = Counter(pairs)
    return {key: Fraction(value, total) for key, value in counts.items()}


def check_commutativity_is_not_symmetry():
    alternating = [(1, -1, 1, -1), (-1, 1, -1, 1)]
    p = frozenset({0, 1})
    r = frozenset({0, 2})
    pr = multiply(p, r)
    left, right = [], []
    for x in alternating:
        px, rx = cellular(p, x), cellular(r, x)
        composed_1 = cellular(p, rx)
        composed_2 = cellular(r, px)
        assert composed_1 == composed_2 == cellular(pr, x)
        left.append((rx, composed_1))
        right.append((px, composed_2))
    assert law_counter(left) != law_counter(right)
    assert set(value[0] for value in left) == {((1, 1, 1, 1))}
    assert set(value[0] for value in right) == {((-1, -1, -1, -1))}


def walsh(word, support):
    return product_int(word[i] for i in support)


def check_bsc():
    theta = Fraction(1, 3)
    n = 4
    joint = defaultdict(Fraction)
    for x in product((-1, 1), repeat=n):
        for eps in product((-1, 1), repeat=n):
            prob = Fraction(1, 2**n)
            for e in eps:
                prob *= (1 + theta * e) / 2
            y = tuple(x[i] * eps[i] for i in range(n))
            joint[(x, y)] += prob
    assert sum(joint.values(), Fraction(0)) == 1

    x_marginal, y_marginal = defaultdict(Fraction), defaultdict(Fraction)
    for (x, y), prob in joint.items():
        x_marginal[x] += prob
        y_marginal[y] += prob
    assert set(x_marginal.values()) == {Fraction(1, 2**n)}
    assert set(y_marginal.values()) == {Fraction(1, 2**n)}

    # Cyclic stationarity of the full coupling.
    for (x, y), prob in joint.items():
        assert joint[(shift_word(x), shift_word(y))] == prob

    supports = [frozenset(c) for r in range(n + 1)
                for c in combinations(range(n), r)]
    for p in supports:
        for r in supports:
            direct = sum(prob * walsh(x, p) * walsh(y, r)
                         for (x, y), prob in joint.items())
            predicted = theta ** len(p) if p == r else Fraction(0)
            assert direct == predicted
            assert direct >= 0

    # Interior BSC is conditionally nondeterministic: every x has all y.
    for x in x_marginal:
        conditional_support = [y for y in y_marginal if joint[(x, y)] > 0]
        assert len(conditional_support) == 2**n

    # Fair Bernoulli has no nontrivial Fourier coefficient, including lagged pairs.
    for k in range(1, n):
        direct = sum(prob * x[0] * x[k] for (x, _), prob in joint.items())
        assert direct == 0


def check_fair_graphs_escape_to_product():
    tests = [frozenset(), frozenset({0}), frozenset({-1, 2})]
    for s in range(2, 7):
        q = q_row(s, 1000)
        for p in tests:
            for r in tests:
                graph_character_support = xor(p, multiply(r, q))
                if not p and not r:
                    assert not graph_character_support
                else:
                    assert graph_character_support


def main():
    check_phase_rows_and_stationarity()
    check_periodic_graph_fourier_and_reverse()
    check_mixing_and_proper_scope()
    check_commutativity_is_not_symmetry()
    check_bsc()
    check_fair_graphs_escape_to_product()
    print("R-573 independent cellular-coassociativity audit: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for R-657.

All arithmetic is integral or Fraction arithmetic.  The script checks only
the finite identities listed in the report; it does not claim to verify a
mixing theorem by computation.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd


def bits(mask, r):
    return tuple(i for i in range(r) if (mask >> i) & 1)


def parity(mask):
    return -1 if mask.bit_count() & 1 else 1


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(n, x):
    return tuple(n * a for a in x)


def qcanon(v):
    """Canonical representative of Z^r / Z(1,...,1), last coordinate 0."""
    z = v[-1]
    return tuple(a - z for a in v[:-1])


def nonconstant(v):
    return any(a != v[0] for a in v[1:])


def corner_vector(c, mask):
    return tuple(c[i] if (mask >> i) & 1 else 0 for i in range(len(c)))


def role_directions(h):
    r = len(h)
    out = []
    for i in range(r):
        v = [0] * r
        v[i] = h[i]
        out.append(qcanon(tuple(v)))
    return tuple(out)


def subset_sum(a, mask):
    x = (0,) * len(a[0])
    for i in bits(mask, len(a)):
        x = add(x, a[i])
    return x


def mixed_difference(F, x, a):
    total = 0
    for mask in range(1 << len(a)):
        total += parity(mask) * F(add(x, subset_sum(a, mask)))
    return total


def lcm(a, b):
    return abs(a * b) // gcd(a, b)


def polynomial_array(x):
    """An exact nonperiodic test array on Z^(r-1)."""
    linear = sum((i + 2) * v for i, v in enumerate(x))
    cubic = sum((i + 3) * v**3 for i, v in enumerate(x))
    cross = sum(x[i] * x[j] for i in range(len(x)) for j in range(i + 1, len(x)))
    return 7 + linear + cubic + cross


def check_quotient_corners():
    for r in range(2, 8):
        c = tuple(range(1, r + 1))
        h = tuple(11 * z for z in c)
        a = role_directions(h)

        assert qcanon((5,) * r) == (0,) * (r - 1)
        for mask in range(1, 1 << r):
            v = corner_vector(c, mask)
            assert nonconstant(v), (r, mask, v)
            assert qcanon(v) != (0,) * (r - 1)

        sums = [subset_sum(a, mask) for mask in range(1 << r)]
        assert len(set(sums)) == 1 << r

        # Weighted cycle relation: sum_i (L/h_i) a_i = 0.
        L = 1
        for z in h:
            L = lcm(L, z)
        ell = tuple(L // z for z in h)
        weighted = (0,) * (r - 1)
        for i in range(r):
            weighted = add(weighted, scale(ell[i], a[i]))
        assert weighted == (0,) * (r - 1)


def check_action_and_corner_signs():
    # A diagonal-invariant finite joining: average a seed tuple over a cycle.
    H = 13
    r = 4
    seeds = [(0, 2, 5, 9), (1, 3, 8, 11)]

    def f(i, x):
        return (i + 2) * x * x - 3 * x + i

    def direct_push(v):
        ans = Fraction(0)
        for seed in seeds:
            for q in range(H):
                y = tuple((seed[i] + q + v[i]) % H for i in range(r))
                p = 1
                for i in range(r):
                    p *= f(i, y[i])
                ans += p
        return ans / (len(seeds) * H)

    def koopman_side(v):
        ans = Fraction(0)
        for seed in seeds:
            for q in range(H):
                x = tuple((seed[i] + q) % H for i in range(r))
                p = 1
                for i in range(r):
                    p *= f(i, (x[i] + v[i]) % H)
                ans += p
        return ans / (len(seeds) * H)

    for v in [(0, 0, 0, 0), (3, -2, 7, 1), (-8, 4, 0, 9)]:
        assert direct_push(v) == koopman_side(v)

    # Symbolic inclusion-exclusion sign ledger.
    corner = {mask: Fraction(3 * mask - 5, 7) for mask in range(1 << r)}
    expansion = sum(parity(mask) * corner[mask] for mask in corner)
    manual = Fraction(0)
    for choices in product((0, 1), repeat=r):
        mask = sum(bit << i for i, bit in enumerate(choices))
        manual += (-1) ** sum(choices) * corner[mask]
    assert expansion == manual


def check_box_and_cycle_identities():
    for r in range(2, 6):
        h = tuple(5 * (i + 1) for i in range(r))
        a = role_directions(h)
        d = r - 1
        x = tuple(2 * i - 3 for i in range(d))
        N = tuple(2 + (i & 1) for i in range(r))

        lhs = 0
        for q in product(*(range(n) for n in N)):
            y = x
            for i in range(r):
                y = add(y, scale(q[i], a[i]))
            lhs += mixed_difference(polynomial_array, y, a)

        Na = tuple(scale(N[i], a[i]) for i in range(r))
        rhs = mixed_difference(polynomial_array, x, Na)
        assert lhs == rhs, (r, lhs, rhs)

        # One-role telescoping, including all the other difference factors.
        j = r // 2
        Nj = 7
        one_lhs = sum(
            mixed_difference(polynomial_array, add(x, scale(q, a[j])), a)
            for q in range(Nj)
        )
        other = tuple(a[i] for i in range(r) if i != j)

        def endpoint_array(y):
            return polynomial_array(y) - polynomial_array(add(y, scale(Nj, a[j])))

        one_rhs = mixed_difference(endpoint_array, x, other)
        assert one_lhs == one_rhs

        # Closed path and factorization of every long edge.
        L = 1
        for z in h:
            L = lcm(L, z)
        ell = tuple(L // z for z in h)
        prefix = (0,) * d
        cycle = 0
        for i in range(r):
            next_prefix = add(prefix, scale(ell[i], a[i]))
            cycle += polynomial_array(add(x, prefix))
            cycle -= polynomial_array(add(x, next_prefix))
            edge_sum = sum(
                polynomial_array(add(x, scale(q, a[i])))
                - polynomial_array(add(x, scale(q + 1, a[i])))
                for q in range(ell[i])
            )
            edge_direct = polynomial_array(x) - polynomial_array(
                add(x, scale(ell[i], a[i]))
            )
            assert edge_sum == edge_direct
            prefix = next_prefix
        assert prefix == (0,) * d
        assert cycle == 0

    # Dedicated nonvacuous repeated-point ledger requested by the audit.
    # The 105 parameter tuples collapse to 81 quotient-lattice points.
    h = (2, 3, 6)
    N = (7, 5, 3)
    x = (4, -2)
    a = ((2, 0), (0, 3), (-6, -6))
    assert role_directions(h) == a

    def repeated_point_array(y):
        u, v = y
        return u**2 * v + 2 * u * v**2 + u**4 * v**3 + 11 * u - 5 * v + 7

    assert mixed_difference(repeated_point_array, x, a) == 15_768
    parameter_points = []
    lhs = 0
    for q in product(*(range(n) for n in N)):
        y = x
        for i in range(3):
            y = add(y, scale(q[i], a[i]))
        parameter_points.append(y)
        lhs += mixed_difference(repeated_point_array, y, a)
    assert len(parameter_points) == 105
    assert len(set(parameter_points)) == 81

    Na = tuple(scale(N[i], a[i]) for i in range(3))
    rhs = mixed_difference(repeated_point_array, x, Na)
    assert lhs == 533_456_280
    assert rhs == 533_456_280
    assert lhs == rhs


def hard_soft_top_expectation(k, rho):
    return rho if len(set(k)) == 1 else Fraction(0)


def check_parity_joining():
    for r in (3, 4, 5):
        # Exhaustive one-time law with biased parity noise.
        for rho in (Fraction(1), Fraction(1, 3), Fraction(-2, 5)):
            law = Counter()
            p_plus = (1 + rho) / 2
            p_minus = (1 - rho) / 2
            for base in product((-1, 1), repeat=r - 1):
                for noise, pn in ((1, p_plus), (-1, p_minus)):
                    roles = tuple(base) + (noise * _prod(base),)
                    law[roles] += Fraction(1, 2 ** (r - 1)) * pn
            assert sum(law.values()) == 1

            for k in range(1, r):
                for I in combinations(range(r), k):
                    marginal = Counter()
                    for roles, p in law.items():
                        marginal[tuple(roles[i] for i in I)] += p
                    assert set(marginal.values()) == {Fraction(1, 2**k)}
                    assert len(marginal) == 2**k

        # Exhaustive hard parity over three time sites.
        time_count = 3
        variables = (r - 1) * time_count
        for k in product(range(time_count), repeat=r):
            total = 0
            for raw in product((-1, 1), repeat=variables):
                Y = [
                    raw[i * time_count : (i + 1) * time_count]
                    for i in range(r - 1)
                ]
                val = 1
                for i in range(r - 1):
                    val *= Y[i][k[i]]
                val *= _prod(Y[i][k[-1]] for i in range(r - 1))
                total += val
            expectation = Fraction(total, 2**variables)
            assert expectation == hard_soft_top_expectation(k, Fraction(1))

        # Every nonempty simultaneous corner vanishes; the empty corner stays.
        c = tuple(range(1, r + 1))
        M = 7
        rho = Fraction(2, 5)
        corner_sum = Fraction(0)
        for mask in range(1 << r):
            k = tuple(M * c[i] if (mask >> i) & 1 else 0 for i in range(r))
            value = hard_soft_top_expectation(k, rho)
            if mask == 0:
                assert value == rho
            else:
                assert value == 0
            corner_sum += parity(mask) * value
        assert corner_sum == rho

        # The quotient delta gives the same mixed derivative exactly.
        h = tuple(M * z for z in c)
        a = role_directions(h)
        zero = (0,) * (r - 1)
        delta = lambda x: int(x == zero)
        assert mixed_difference(delta, zero, a) == 1

        # It is a finite spike along one role: averages decay, the origin does not.
        values = {
            q: mixed_difference(delta, scale(q, a[0]), a)
            for q in range(-3, 4)
        }
        assert values[0] == 1
        assert sum(abs(v) for v in values.values()) >= 1
        for N in (10, 100):
            avg = Fraction(
                sum(mixed_difference(delta, scale(q, a[0]), a) for q in range(N)),
                N,
            )
            assert abs(avg) <= Fraction(2**r, N)


def _prod(values):
    out = 1
    for value in values:
        out *= value
    return out


def min_gap(row):
    return min(abs(row[i] - row[j]) for i in range(len(row)) for j in range(i + 1, len(row)))


def check_signed_separation_and_sparse_marker():
    r = 4
    h = tuple(7 * (i + 1) for i in range(r))
    H = max(h)
    for L in (10**3, 10**6, 10**9):
        row = tuple((i - 2) * L for i in range(r))
        Delta = min_gap(row)
        assert min(row) < 0 < max(row)
        for mask in range(1 << r):
            shifted = tuple(
                row[i] + (h[i] if (mask >> i) & 1 else 0) for i in range(r)
            )
            assert min_gap(shifted) >= Delta - 2 * H

    a = role_directions(h)
    Ls = (10**3, 10**6, 10**12)
    support = set()
    for L in Ls:
        row = (0, L, 3 * L, 7 * L)
        support.add(qcanon(row))
    marker = lambda x: int(x in support)
    for x in support:
        assert mixed_difference(marker, x, a) == 1
    clouds = []
    for x in support:
        cloud = {add(x, subset_sum(a, mask)) for mask in range(1 << r)}
        assert len(cloud) == 1 << r
        clouds.append(cloud)
    for i in range(len(clouds)):
        for j in range(i + 1, len(clouds)):
            assert clouds[i].isdisjoint(clouds[j])


def gf2_rank(vectors, d):
    rows = list(vectors)
    rank = 0
    for bit in range(d):
        pivot = next((j for j in range(rank, len(rows)) if (rows[j] >> bit) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for j in range(len(rows)):
            if j != rank and ((rows[j] >> bit) & 1):
                rows[j] ^= rows[rank]
        rank += 1
    return rank


def char(mask, state):
    return -1 if (mask & state).bit_count() & 1 else 1


def solve_cycle_coboundary(word):
    H = len(word)
    assert sum(word) == 0
    phi = [Fraction(0)] * H
    for t in range(H - 1):
        phi[t + 1] = phi[t] - word[t]
    assert phi[0] == phi[-1] - word[-1]
    for t in range(H):
        assert word[t] == phi[t] - phi[(t + 1) % H]
    return phi


def check_finite_cycle_parity():
    for r in (3, 4, 5):
        d = r - 1
        H = 1 << d
        role_masks = tuple(1 << i for i in range(d)) + ((1 << d) - 1,)

        for k in range(1, r):
            for I in combinations(range(r), k):
                vectors = tuple(role_masks[i] for i in I)
                assert gf2_rank(vectors, d) == k
                counts = Counter(
                    tuple(char(role_masks[i], state) for i in I)
                    for state in range(H)
                )
                assert set(counts.values()) == {H // (1 << k)}
                assert len(counts) == 1 << k

        words = []
        for role in role_masks:
            word = tuple(Fraction(char(role, state)) for state in range(H))
            assert sum(word) == 0
            solve_cycle_coboundary(word)
            words.append(word)
        for state in range(H):
            assert _prod(word[state] for word in words) == 1


def lfsr_orbit_5():
    """Primitive recurrence x^5+x^2+1: (s0,...,s4)->(...,s0+s2)."""
    state = (1, 0, 0, 0, 0)
    seen = []
    while state not in seen:
        seen.append(state)
        state = state[1:] + (state[0] ^ state[2],)
    assert state == seen[0]
    assert len(seen) == 31
    assert len(set(seen)) == 31
    assert (0, 0, 0, 0, 0) not in seen
    return seen


def state_to_mask(state):
    return sum(bit << i for i, bit in enumerate(state))


def check_lfsr_circuit():
    states = tuple(state_to_mask(s) for s in lfsr_orbit_5())
    d = 5
    H = len(states)
    r = 4
    roles = (1, 2, 4, 1 ^ 2 ^ 4)

    for k in range(1, r):
        for I in combinations(range(r), k):
            vectors = tuple(roles[i] for i in I)
            assert gf2_rank(vectors, d) == k
            counts = Counter(
                tuple(char(roles[i], state) for i in I) for state in states
            )
            uniform = Fraction(1, 1 << k)
            tv = sum(
                abs(Fraction(counts[y], H) - uniform)
                for y in product((-1, 1), repeat=k)
            ) / 2
            assert tv == Fraction(1, H) * (1 - Fraction(1, 1 << k))

    centered_words = []
    for role in roles:
        raw = tuple(Fraction(char(role, state)) for state in states)
        assert sum(raw) == -1
        centered = tuple(x + Fraction(1, H) for x in raw)
        assert sum(centered) == 0
        solve_cycle_coboundary(centered)
        centered_words.append(centered)

    top = sum(
        _prod(centered_words[i][t] for i in range(r)) for t in range(H)
    ) / H
    assert abs(top - 1) <= (1 + Fraction(1, H)) ** r - 1


def signed_sum_support(q):
    coeff = {}
    for digits in product((-1, 0, 1), repeat=len(q)):
        n = sum(d * z for d, z in zip(digits, q))
        assert n not in coeff, (n, digits, coeff.get(n))
        coeff[n] = digits
    return coeff


def check_riesz_finite_ledger():
    h = (7, 14, 21, 28)
    q = (100, 10_000, 1_000_000)
    assert q[0] > sum(h)
    assert q[1] > 3 * q[0]
    assert q[2] > 3 * (q[0] + q[1])
    support_digits = signed_sum_support(q)
    alpha = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 4))
    coeff = {}
    for n, digits in support_digits.items():
        value = Fraction(1)
        for j, digit in enumerate(digits):
            if digit:
                value *= alpha[j] / 2
        coeff[n] = value
    assert coeff[0] == 1

    mixed = Fraction(0)
    r = len(h)
    for mask in range(1 << r):
        lag = sum(h[i] for i in bits(mask, r))
        value = coeff.get(lag, Fraction(0))
        if mask:
            assert value == 0
        mixed += parity(mask) * value
    assert mixed == 1


def main():
    check_quotient_corners()
    check_action_and_corner_signs()
    check_box_and_cycle_identities()
    check_parity_joining()
    check_signed_separation_and_sparse_marker()
    check_finite_cycle_parity()
    check_lfsr_circuit()
    check_riesz_finite_ledger()
    print("R-657 exact checks: PASS")


if __name__ == "__main__":
    main()

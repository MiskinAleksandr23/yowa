#!/usr/bin/env python3
"""Exact finite checks for R-607 (all-dilation soft catalogues).

The script uses only integer/Fraction arithmetic.  It checks the algebraic
certificates and the finite probability laws used in the report; it does
not claim to decide the one-transformation multiple-mixing problem.
"""

from fractions import Fraction as F
from itertools import product


# ---------------------------------------------------------------------------
# F_2[u] arithmetic, with a polynomial stored as a bit mask.


def pdeg(p: int) -> int:
    return p.bit_length() - 1


def pmul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def pdivmod(a: int, b: int) -> tuple[int, int]:
    assert b
    q = 0
    db = pdeg(b)
    while a and pdeg(a) >= db:
        shift = pdeg(a) - db
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def pdivides(a: int, b: int) -> bool:
    """Return whether a divides b."""
    return pdivmod(b, a)[1] == 0


def pgcd(a: int, b: int) -> int:
    while b:
        _, r = pdivmod(a, b)
        a, b = b, r
    return a


def pdilate(p: int, s: int) -> int:
    out = 0
    i = 0
    while p:
        if p & 1:
            out |= 1 << (s * i)
        i += 1
        p >>= 1
    return out


def pfrom(exponents) -> int:
    out = 0
    for e in exponents:
        out ^= 1 << e
    return out


def support(p: int) -> list[int]:
    return [i for i in range(p.bit_length()) if (p >> i) & 1]


# ---------------------------------------------------------------------------
# Bivariate F_2[x,y] arithmetic, represented by sets of exponent pairs.


def bv_add(a, b):
    return set(a) ^ set(b)


def bv_mul(a, b):
    out = set()
    for i, j in a:
        for k, ell in b:
            mon = (i + k, j + ell)
            if mon in out:
                out.remove(mon)
            else:
                out.add(mon)
    return out


def bv_pow(a, n):
    out = {(0, 0)}
    base = set(a)
    while n:
        if n & 1:
            out = bv_mul(out, base)
        base = bv_mul(base, base)
        n >>= 1
    return out


def q_certificate(t: int):
    """Q_t=sum_{j=0}^q y^(q-j)(1+x)^j, q=2^t."""
    q = 1 << t
    one_plus_x = {(0, 0), (1, 0)}
    out = set()
    for j in range(q + 1):
        term = {(i, q - j) for i, _ in bv_pow(one_plus_x, j)}
        out = bv_add(out, term)
    return out


def substitute_xy(poly, a: int, b: int) -> int:
    return pfrom(i * a + j * b for i, j in poly)


def check_trinomial_certificates():
    pxy = {(0, 0), (1, 0), (0, 1)}
    for t in range(1, 7):
        q = 1 << t
        k = q + 1
        qt = q_certificate(t)
        assert len(qt) == 3**t + 2
        pk = {(0, 0), (k, 0), (0, k)}
        rhs = {(1, 0), (q, 0)}
        assert bv_add(pk, bv_mul(qt, pxy)) == rhs
        # Collisions after the one-variable substitution can only lower load.
        for a, b in ((5, 17), (7, 31), (11, 47)):
            P = pfrom((0, a, b))
            Q = substitute_xy(qt, a, b)
            assert pdilate(P, k) ^ pmul(Q, P) == pfrom((a, q * a))
            assert Q.bit_count() <= 3**t + 2


def check_power_sum_gcd():
    # Exhaust all normalized sparse polynomials of degree <= 9.
    for p in range(1, 1 << 10, 2):
        r = p.bit_count()
        if r < 2:
            continue
        g = 0
        for s in range(1, r + 1):
            g = pdilate(p, s) if g == 0 else pgcd(g, pdilate(p, s))
        if r & 1:
            assert g == 1
        else:
            assert pdivides(0b11, g)


# ---------------------------------------------------------------------------
# Exact probability calculations.


def walsh_moment(law, subset):
    ans = F(0)
    for x, prob in law.items():
        value = 1
        for i in subset:
            value *= x[i]
        ans += prob * value
    return ans


def all_subsets(n):
    for mask in range(1 << n):
        yield [i for i in range(n) if (mask >> i) & 1]


def check_summable_fourier_perturbation():
    biases = [F(1, 8), F(1, 16), F(1, 32), F(1, 64)]
    law = {}
    for x in product((-1, 1), repeat=len(biases)):
        prob = (F(1) + sum(b * z for b, z in zip(biases, x))) / 2 ** len(x)
        assert prob >= 0
        law[x] = prob
    assert sum(law.values()) == 1
    for subset in all_subsets(len(biases)):
        moment = walsh_moment(law, subset)
        if len(subset) == 0:
            assert moment == 1
        elif len(subset) == 1:
            assert moment == biases[subset[0]]
        else:
            assert moment == 0


def check_soft_certificate_law():
    """Positive Walsh law with biased inputs and an exactly fair endpoint."""
    beta = F(2, 5)  # <= 1/2
    gamma = F(1, 3)
    number_of_p_copies = 8
    base_law = {}
    # A has mean gamma.  D1,D2 have means beta and product moment zero.
    # The remaining D's are independent with mean beta.
    for values in product((-1, 1), repeat=1 + number_of_p_copies):
        a = values[0]
        ds = values[1:]
        prob = F(1 + gamma * a, 2)
        prob *= F(1) + beta * ds[0] + beta * ds[1]
        prob /= 4
        for d in ds[2:]:
            prob *= F(1 + beta * d, 2)
        assert prob >= 0
        endpoint = a
        for d in ds:
            endpoint *= d
        extended = values + (endpoint,)
        base_law[extended] = base_law.get(extended, F(0)) + prob
    assert sum(base_law.values()) == 1
    n = 2 + number_of_p_copies
    moments = [walsh_moment(base_law, subset) for subset in all_subsets(n)]
    assert all(m >= 0 for m in moments)
    assert walsh_moment(base_law, [0]) == gamma
    for j in range(1, 1 + number_of_p_copies):
        assert walsh_moment(base_law, [j]) == beta
    assert walsh_moment(base_law, [n - 1]) == 0
    # A * product(D_j) * endpoint is the constant +1.
    assert walsh_moment(base_law, list(range(n))) == 1


def check_sharp_certificate_law():
    for number_of_inputs in (4, 6, 9):
        beta_max = F(number_of_inputs - 1, number_of_inputs)
        # Mix the extremal law with Haar to test an interior common bias too.
        for beta in (beta_max, beta_max / 3):
            mix = beta / beta_max
            law = {}
            for ds in product((-1, 1), repeat=number_of_inputs):
                extremal = F(0)
                if all(d == 1 for d in ds):
                    extremal = F(1, 2)
                elif sum(d == -1 for d in ds) == 1:
                    extremal = F(1, 2 * number_of_inputs)
                prob = mix * extremal + (1 - mix) * F(1, 2**number_of_inputs)
                endpoint = 1
                for d in ds:
                    endpoint *= d
                law[ds + (endpoint,)] = prob
            assert sum(law.values()) == 1
            n = number_of_inputs + 1
            assert all(walsh_moment(law, A) >= 0 for A in all_subsets(n))
            for j in range(number_of_inputs):
                assert walsh_moment(law, [j]) == beta
            assert walsh_moment(law, [number_of_inputs]) == 0
            assert walsh_moment(law, list(range(n))) == 1


# ---------------------------------------------------------------------------
# Hard cyclotomic phase stress and the false Hankel/Toeplitz guesses.


def H(n: int) -> int:
    return pfrom((0, n, 2 * n))


def hard_phase_phi(generator: int, q: int) -> int:
    return int(pdivides(generator, q))


def det3(a):
    return (
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    )


def check_hard_phase_and_moment_matrices():
    generator = H(1)
    for N in range(1, 35, 3):
        for s in range(1, 10):
            assert pdivides(H(s), H(s * N))
        a = {s: hard_phase_phi(generator, H(s * N)) for s in range(1, 10)}
        assert all(a[s] == int(s % 3 != 0) for s in a)
        hankel = [[a[i + j] for j in (1, 2, 3)] for i in (1, 2, 3)]
        assert det3(hankel) == -2
        # Even after inserting the conventional Toeplitz value b_0=1,
        # the dilation sequence is not positive definite.
        b = lambda n: 1 if n == 0 else int(n % 3 != 0)
        positions = (0, 1, 3)
        toeplitz = [[b(abs(i - j)) for j in positions] for i in positions]
        assert det3(toeplitz) == -1

    # A stationary convex mixture of hard phases gives every fixed dilation
    # a positive lower bound.  Finite truncations suffice for the check.
    weights = {s: F(1, 2 ** (s + 2)) for s in range(1, 9)}
    for m in range(1, 8):
        L = 1
        for d in range(1, m + 1):
            # elementary lcm
            from math import gcd

            L = L * d // gcd(L, d)
        N = 1 + 3 * L
        for s, w in weights.items():
            phi = sum(
                wd * hard_phase_phi(H(d), H(s * N)) for d, wd in weights.items()
            )
            assert phi >= w
        # Proper two-point faces from the first m phases vanish; the tail is
        # the only possible contribution.
        pair = pfrom((0, N))
        for d in range(1, m + 1):
            assert not pdivides(H(d), pair)


# ---------------------------------------------------------------------------
# Primitive noisy recurrences and their countable-product lower bound.


def recurrence_fourier(generator: int, q: int, eta: F) -> F:
    quotient, remainder = pdivmod(q, generator)
    return F(0) if remainder else eta ** quotient.bit_count()


def check_primitive_transition():
    # Generator 1+u^2+u^5.  Register states are 5-bit words.
    generator = pfrom((0, 2, 5))
    D = pdeg(generator)
    eta = F(1, 3)
    pnoise = {0: (1 + eta) / 2, 1: (1 - eta) / 2}
    size = 1 << D
    matrix = [[F(0) for _ in range(size)] for _ in range(size)]
    lower = generator ^ (1 << D)
    for state in range(size):
        feedback = (state & lower).bit_count() & 1
        for eps, prob in pnoise.items():
            newbit = feedback ^ eps
            target = (state >> 1) | (newbit << (D - 1))
            matrix[state][target] += prob
    assert all(sum(row) == 1 for row in matrix)
    assert all(sum(matrix[i][j] for i in range(size)) == 1 for j in range(size))

    def mmul(a, b):
        return [
            [sum(a[i][k] * b[k][j] for k in range(size)) for j in range(size)]
            for i in range(size)
        ]

    power = [[F(int(i == j)) for j in range(size)] for i in range(size)]
    for _ in range(D):
        power = mmul(power, matrix)
    assert all(x > 0 for row in power for x in row)

    # Direct one-step expectation of the defining check equals eta.
    defining = F(0)
    for state in range(size):
        parity_without_new = (state & lower).bit_count() & 1
        for eps, prob in pnoise.items():
            newbit = parity_without_new ^ eps
            parity = parity_without_new ^ newbit
            defining += F(1, size) * prob * (1 if parity == 0 else -1)
    assert defining == eta


def check_recurrence_product_catalogue():
    P = pfrom((0, 2, 5))
    r = P.bit_count()
    components = (1, 2, 3, 4)
    c = {1: F(1, 4), 2: F(1, 8), 3: F(1, 16), 4: F(1, 32)}
    eta = {s: F(1, s + 2) for s in components}
    assert sum(c.values()) <= 1
    for target in components:
        sites = support(pdilate(P, target))
        total = F(0)
        for assignment in product(components, repeat=r):
            term = F(1)
            for comp in components:
                subset = [sites[i] for i, k in enumerate(assignment) if k == comp]
                q = pfrom(subset)
                term *= recurrence_fourier(pdilate(P, comp), q, eta[comp])
            for comp in assignment:
                term *= c[comp]
            total += term
        assert total >= c[target] ** r * eta[target]
        assert total >= 0

    # The explicit cyclotomic quotient has growing load, so every genuinely
    # noisy fixed recurrence attenuates it.
    generator = H(1)
    loads = []
    for N in range(1, 40, 3):
        quotient, rem = pdivmod(H(N), generator)
        assert rem == 0
        assert quotient.bit_count() == (4 * N - 1) // 3
        loads.append(quotient.bit_count())
    assert all(a < b for a, b in zip(loads, loads[1:]))


def selector_pattern_probability(sites, states, epsilon: F) -> F:
    if not sites:
        return F(1)
    prob = F(1, 2)
    persistence = 1 - 2 * epsilon
    for i in range(1, len(sites)):
        gap = sites[i] - sites[i - 1]
        same = (1 + persistence**gap) / 2
        prob *= same if states[i] == states[i - 1] else 1 - same
    return prob


def selector_fourier(A: int, P: int, theta: F, epsilon: F) -> F:
    sites = support(A)
    P3 = pdilate(P, 3)
    total = F(0)
    for states in product((0, 1), repeat=len(sites)):
        prob = selector_pattern_probability(sites, states, epsilon)
        q0 = pfrom(sites[i] for i, state in enumerate(states) if state == 0)
        q1 = pfrom(sites[i] for i, state in enumerate(states) if state == 1)
        total += prob * recurrence_fourier(P, q0, theta) * recurrence_fourier(
            P3, q1, theta
        )
    return total


def check_fixed_trinomial_selector_stress():
    P = pfrom((0, 2, 5))
    theta = F(999, 1000)
    epsilon = F(1, 100000)
    values = [selector_fourier(pdilate(P, s), P, theta, epsilon) for s in (1, 2, 3)]
    assert min(values) > F(49, 100)
    endpoint = pfrom((2, 4))
    assert selector_fourier(endpoint, P, theta, epsilon) == 0
    # Audit every Walsh coefficient on the finite site catalogue used here.
    sites = sorted(set(support(pdilate(P, 3))) | set(support(pdilate(P, 2))) | {2, 4})
    for mask in range(1 << len(sites)):
        A = pfrom(sites[i] for i in range(len(sites)) if (mask >> i) & 1)
        assert selector_fourier(A, P, theta, epsilon) >= 0


def check_all_root_lane_expansion():
    """Finite exact audit of the cyclic-root/countable-lane formula."""
    P = pfrom((0, 2, 5))
    sites = support(P)
    r = len(sites)
    eta = F(2, 5)
    weights = {k: F(1, 2**k) for k in range(1, 7)}
    C = sum(weights.values())
    for dilation in range(1, 6):
        total = F(0)
        for assignment in product(weights, repeat=r):
            term = F(1)
            for lane in weights:
                # R_lane^(dilation*n) places the base observable on residue
                # (dilation*n mod lane) at T-time floor(dilation*n/lane).
                residue_polys = {}
                for i, chosen_lane in enumerate(assignment):
                    if chosen_lane != lane:
                        continue
                    time = dilation * sites[i]
                    quotient, residue = divmod(time, lane)
                    residue_polys.setdefault(residue, []).append(quotient)
                for exponents in residue_polys.values():
                    term *= recurrence_fourier(P, pfrom(exponents), eta)
            for lane in assignment:
                term *= weights[lane] / C
            assert term >= 0
            total += term
        lower = (weights[dilation] / C) ** r * eta
        assert total >= lower
        # Independent pointwise squaring is the final sign lift in R-606.
        assert total**2 >= lower**2


def main():
    check_trinomial_certificates()
    check_power_sum_gcd()
    check_summable_fourier_perturbation()
    check_soft_certificate_law()
    check_sharp_certificate_law()
    check_hard_phase_and_moment_matrices()
    check_primitive_transition()
    check_recurrence_product_catalogue()
    check_fixed_trinomial_selector_stress()
    check_all_root_lane_expansion()
    print("R-607 all-dilation soft checks passed")


if __name__ == "__main__":
    main()

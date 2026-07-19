#!/usr/bin/env python3
"""Finite ledgers for R-591 residual-spectrum boundary.

Only the standard library is used.  Probability and cyclotomic calculations
are exact; floating point is confined to the Rokhlin-tower phase estimate.
The measure-theoretic density and weak-convergence theorems are proved in the
report rather than inferred from these finite checks.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import cmath
import math


SIGNS = (-1, 1)


def sign_product(values):
    out = 1
    for value in values:
        out *= value
    return out


# Exact arithmetic in Q(omega), omega^2+omega+1=0.
def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qscale(c, x):
    return (c * x[0], c * x[1])


def qmul(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def qpow(x, n):
    out = (F(1), F(0))
    while n:
        if n & 1:
            out = qmul(out, x)
        x = qmul(x, x)
        n //= 2
    return out


def char3(exponent):
    return ((F(1), F(0)), (F(0), F(1)), (F(-1), F(-1)))[exponent % 3]


def all_keep_sets(r):
    for size in range(1, r):
        yield from combinations(range(r), size)


def check_period_three_rank_boundary():
    """Proper process marginals, rank-three formula, and order mismatch."""
    r, horizon = 3, 3
    w = (1, 1, -1)
    states = []
    weight = F(1, 3 * 2 ** (2 * horizon))
    for theta in range(3):
        for remote_1 in product(SIGNS, repeat=horizon):
            for remote_2 in product(SIGNS, repeat=horizon):
                anchor = tuple(
                    w[(theta + t) % 3] * remote_1[t] * remote_2[t]
                    for t in range(horizon)
                )
                states.append(((anchor, remote_1, remote_2), theta, weight))

    assert sum((mass for _, _, mass in states), F(0)) == 1
    for keep in all_keep_sets(r):
        marginal = defaultdict(F)
        for roles, _, mass in states:
            marginal[tuple(roles[i] for i in keep)] += mass
        assert len(marginal) == 2 ** (horizon * len(keep))
        assert set(marginal.values()) == {F(1, 2 ** (horizon * len(keep)))}

    omega = char3(1)
    omega_squared = char3(2)
    coefficients = (omega_squared, omega, char3(0))
    for roles, theta, _ in states:
        roots = tuple(sign_product(role[t] for role in roles) for t in range(3))
        rhs = (F(0), F(0))
        for coefficient, root in zip(coefficients, roots):
            rhs = qadd(rhs, qscale(F(-root, 2), coefficient))
        assert rhs == char3(theta)

    # The left and right coordinate triples in (4.8) are orthogonal under
    # the ambient product of the role marginals, so all three nonzero
    # coefficients are genuine Schmidt directions.
    paths = list(product(SIGNS, repeat=3))
    for i in range(3):
        for j in range(3):
            gram = sum((path[i] * path[j] for path in paths), 0)
            assert gram == (len(paths) if i == j else 0)
    assert all(coefficient != (F(0), F(0)) for coefficient in coefficients)

    # If q^k factored rolewise, the anchor factor would transform by
    # omega^k under an order-two sign multiplier.  Squaring is impossible.
    d = tuple(F(w[(t + 1) % 3], w[t]) for t in range(3))
    assert tuple(value * value for value in d) == (1, 1, 1)
    for k in (1, 2):
        assert qpow(omega, 2 * k) != (F(1), F(0))

    # The ambient shift range really grows: coordinate 3 is orthogonal to
    # coordinates 0,1,2.  The support identity N_3=N_0 cannot be used here.
    paths4 = list(product(SIGNS, repeat=4))
    for i in range(4):
        for j in range(4):
            gram = sum((path[i] * path[j] for path in paths4), 0)
            assert gram == (len(paths4) if i == j else 0)


def hadamard(v, z):
    return -1 if ((v & z).bit_count() & 1) else 1


def tensor_hadamard(row, column, m, copies):
    out = 1
    for _ in range(copies):
        out *= hadamard(row % m, column % m)
        row //= m
        column //= m
    return out


def check_hadamard_secret():
    for k in range(6):
        m = 2**k
        for row in range(m):
            for other in range(m):
                dot = sum(hadamard(row, column) * hadamard(other, column)
                          for column in range(m))
                assert dot == (m if row == other else 0)
        # M equal squared Schmidt coefficients add to one.
        assert m * F(1, m) == 1

    # Finite Walsh sectors in (4.6d) are tensor Hadamard matrices of exact
    # rank M^|F|.  Orthogonal rows verify the no-cancellation rank ledger.
    for m in (2, 4):
        for copies in (1, 2, 3):
            size = m**copies
            for row in range(size):
                for other in range(size):
                    dot = sum(
                        tensor_hadamard(row, column, m, copies)
                        * tensor_hadamard(other, column, m, copies)
                        for column in range(size)
                    )
                    assert dot == (size if row == other else 0)

    # At k=2, the complete one-time law is itself product uniform; hence all
    # proper role projections are product, and q is the toggling clock sign.
    k, m = 2, 4
    alphabet = tuple(product(SIGNS, range(m)))
    full = defaultdict(F)
    q_check = defaultdict(set)
    sample_count = 2 * len(alphabet) ** 2 * m
    sample_weight = F(1, sample_count)
    for theta in range(2):
        z_clock = -1 if theta else 1
        for role_1 in alphabet:
            for role_2 in alphabet:
                u1, v1 = role_1
                u2, v2 = role_2
                h = u1 * u2 * hadamard(v1, v2)
                for v0 in range(m):
                    role_0 = (z_clock * h, v0)
                    roles = (role_0, role_1, role_2)
                    full[roles] += sample_weight
                    q_check[roles].add(role_0[0] * h)
    assert len(full) == len(alphabet) ** 3
    assert set(full.values()) == {F(1, len(alphabet) ** 3)}
    assert all(len(values) == 1 for values in q_check.values())


def noise_prob_3(value):
    return (F(2, 3), F(1, 6), F(1, 6))[value]


def check_noisy_period_three():
    """Exact proper marginals and atom-plus-Haar Fejer ledger."""
    q, r, horizon = 3, 3, 2
    states = []
    for theta in range(q):
        for b1 in product(range(q), repeat=horizon):
            for b2 in product(range(q), repeat=horizon):
                for noise in product(range(q), repeat=horizon):
                    mass = F(1, q ** (1 + 2 * horizon))
                    for value in noise:
                        mass *= noise_prob_3(value)
                    anchor = tuple(
                        (theta + t + noise[t] - b1[t] - b2[t]) % q
                        for t in range(horizon)
                    )
                    states.append(((anchor, b1, b2), theta, noise, mass))

    assert sum((mass for *_, mass in states), F(0)) == 1
    for keep in all_keep_sets(r):
        marginal = defaultdict(F)
        for roles, _, _, mass in states:
            marginal[tuple(roles[i] for i in keep)] += mass
        assert len(marginal) == q ** (horizon * len(keep))
        assert set(marginal.values()) == {F(1, q ** (horizon * len(keep)))}

    rho = (F(0), F(0))
    for value in range(q):
        rho = qadd(rho, qscale(noise_prob_3(value), char3(value)))
    assert rho == (F(1, 2), F(0))

    covariance = (F(0), F(0))
    for roles, _, _, mass in states:
        root = [sum(role[t] for role in roles) % q for t in range(horizon)]
        covariance = qadd(covariance, qscale(mass, char3(root[1] - root[0])))
    assert covariance == qscale(F(1, 4), char3(1))

    # After modulation, Y_t=omega^(Theta+E_t).  Its off-diagonal covariance
    # is rho^2 and its diagonal covariance is one, giving the exact norm of
    # every length-L recovery/Fejer average.
    rho_squared = F(1, 4)
    for length in range(1, 25):
        direct = F(length, length * length) + F(length * (length - 1), length * length) * rho_squared
        closed = rho_squared + (1 - rho_squared) / length
        assert direct == closed
        recovery_mse = closed - rho_squared
        assert recovery_mse == (1 - rho_squared) / length


def matrix_multiply(a, b):
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matrix_power(a, n):
    out = [[F(int(i == j)) for j in range(len(a))] for i in range(len(a))]
    while n:
        if n & 1:
            out = matrix_multiply(out, a)
        a = matrix_multiply(a, a)
        n //= 2
    return out


def check_markov_clock():
    for epsilon in (F(1, 2), F(1, 5), F(1, 20)):
        transition = [
            [epsilon / 2, 1 - epsilon + epsilon / 2],
            [1 - epsilon + epsilon / 2, epsilon / 2],
        ]
        assert all(sum(row, F(0)) == 1 for row in transition)
        assert all(entry > 0 for row in transition for entry in row)
        eigenvalue = -(1 - epsilon)
        character = (F(1), F(-1))
        image = tuple(sum((transition[i][j] * character[j] for j in range(2)), F(0))
                      for i in range(2))
        assert image == tuple(eigenvalue * value for value in character)
        for lag in range(8):
            power = matrix_power(transition, lag)
            correlation = sum(
                (F(1, 2) * character[i] * power[i][j] * character[j]
                 for i in range(2) for j in range(2)),
                F(0),
            )
            assert correlation == eigenvalue**lag


def shift_vector(vector, steps=1):
    steps %= len(vector)
    return vector[steps:] + vector[:steps]


def check_modulated_telescoping():
    h = [F(2), F(-3), F(5), F(7), F(-11)]
    zeta = F(-1)
    for length in range(1, 13):
        average = [F(0) for _ in h]
        for k in range(length):
            shifted = shift_vector(h, k)
            for i, value in enumerate(shifted):
                average[i] += zeta ** (-k) * value / length
        lhs = [shift_vector(average)[i] - zeta * average[i] for i in range(len(h))]
        shifted_l = shift_vector(h, length)
        rhs = [
            zeta * (zeta ** (-length) * shifted_l[i] - h[i]) / length
            for i in range(len(h))
        ]
        assert lhs == rhs


def check_tower_phases_and_windows():
    target = cmath.exp(0.731j)
    previous_defect = None
    for height in (17, 41, 101, 251):
        j = round(0.731 * height / (2 * math.pi)) % height
        if j == 0:
            j = 1
        zeta_h = cmath.exp(2j * math.pi * j / height)
        coefficients = [zeta_h**k for k in range(height)]
        assert abs(sum(coefficients)) < 1e-9 * height
        defect_squared = (
            sum(abs(coefficients[k + 1] - target * coefficients[k]) ** 2
                for k in range(height - 1))
            + abs(target * coefficients[-1]) ** 2
        ) / height
        assert defect_squared <= F(1, height) + (math.pi / height) ** 2 + 1e-12
        if previous_defect is not None:
            assert defect_squared < previous_defect
        previous_defect = defect_squared

    for scale in (10**2, 10**3, 10**4, 10**5):
        base = (0, scale, 3 * scale, 7 * scale)
        gap = min(abs(x - y) for i, x in enumerate(base) for y in base[i + 1 :])
        length = math.isqrt(scale)
        blocks = [set(range(p, p + length)) for p in base]
        assert all(blocks[i].isdisjoint(blocks[j])
                   for i in range(len(blocks)) for j in range(i + 1, len(blocks)))
        assert F(length, gap) <= F(1, math.isqrt(scale))
        lag = length - 1
        doubled = sorted([p for p in base] + [p + lag for p in base])
        assert len(set(doubled)) == 2 * len(base)
        assert min(b - a for a, b in zip(doubled, doubled[1:])) > 0


def check_typed_zero_one_ledger():
    grid = tuple(F(k, 4) for k in range(5))
    for arity in (3, 4):
        solutions = []
        for values in product(grid, repeat=arity):
            if all(values[k] == sign_product(values[i] for i in range(arity) if i != k)
                   for k in range(arity)):
                solutions.append(values)
        assert solutions == [(F(0),) * arity, (F(1),) * arity]


def main():
    check_period_three_rank_boundary()
    check_hadamard_secret()
    check_noisy_period_three()
    check_markov_clock()
    check_modulated_telescoping()
    check_tower_phases_and_windows()
    check_typed_zero_one_ledger()
    print("R-591 residual-spectrum ledgers: PASS")


if __name__ == "__main__":
    main()

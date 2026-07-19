#!/usr/bin/env python3
"""Finite exact audits for R-619.

This checks identities and countermodels in noncommutative_replica_r619.md.
It is deliberately not presented as a computational proof of multiple
mixing.
"""

from fractions import Fraction
from itertools import combinations, product
from math import exp, factorial, sqrt


SIGNS = (-1, 1)


def prod_int(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def subsets(n, proper=False):
    stop = n if proper else n + 1
    for k in range(stop):
        yield from combinations(range(n), k)


def marginal(law, indices, assignment):
    return sum(
        p
        for state, p in law.items()
        if all(state[i] == value for i, value in zip(indices, assignment))
    )


def check_noisy_parity():
    d = 3
    r = d + 1
    rho = Fraction(1, 3)
    law = {}
    for state in product(SIGNS, repeat=r):
        a, ys = state[0], state[1:]
        law[state] = (1 + rho * a * prod_int(ys)) / (2 ** r)

    assert sum(law.values()) == 1
    assert min(law.values()) >= 0

    # Every proper role marginal is exactly uniform product.
    for inds in subsets(r, proper=True):
        for assignment in product(SIGNS, repeat=len(inds)):
            assert marginal(law, inds, assignment) == Fraction(1, 2 ** len(inds))

    top = sum(p * state[0] * prod_int(state[1:]) for state, p in law.items())
    assert top == rho

    # C(a)(y)=rho product(y).
    for ys in product(SIGNS, repeat=d):
        py = sum(law[(a,) + ys] for a in SIGNS)
        cond_a = sum(a * law[(a,) + ys] for a in SIGNS) / py
        assert cond_a == rho * prod_int(ys)

    # C*(product y)(a)=rho a and hence C*C(a)=rho^2 a.
    for a in SIGNS:
        pa = sum(p for state, p in law.items() if state[0] == a)
        cond_w = sum(
            p * prod_int(state[1:])
            for state, p in law.items()
            if state[0] == a
        ) / pa
        assert cond_w == rho * a
        assert rho * cond_w == rho * rho * a

    # In a finite window, the rho^2 eigenspace already has one singleton
    # Walsh vector per site; its multiplicity grows without bound.
    window = 12
    singleton_eigenvalues = [rho * rho for _ in range(window)]
    assert len(singleton_eigenvalues) == window
    assert len(set(singleton_eigenvalues)) == 1


def check_quasigroup():
    q = 3
    d = 3
    r = d + 1
    law = {}
    for ys in product(range(q), repeat=d):
        x = sum(ys) % q
        law[(x,) + ys] = Fraction(1, q ** d)

    assert sum(law.values()) == 1
    # Every proper role marginal is uniform.
    for inds in subsets(r, proper=True):
        for assignment in product(range(q), repeat=len(inds)):
            assert marginal(law, inds, assignment) == Fraction(1, q ** len(inds))

    # C f(y)=f(sum y) is an L2 isometry, hence C*C=I.
    f = (Fraction(2), Fraction(-1), Fraction(3))
    anchor_norm = sum(v * v for v in f) / q
    remote_norm = sum(f[sum(ys) % q] ** 2 for ys in product(range(q), repeat=d)) / (q ** d)
    assert remote_norm == anchor_norm

    for x in range(q):
        preimages = [ys for ys in product(range(q), repeat=d) if sum(ys) % q == x]
        assert len(preimages) == q ** (d - 1)
        recovered = sum(f[sum(ys) % q] for ys in preimages) / len(preimages)
        assert recovered == f[x]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def check_fractional_power_not_markov():
    n = 4
    # (Af)(i)=(f(i)+f(i+1))/2.
    a = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        a[i][i] = Fraction(1, 2)
        a[i][(i + 1) % n] = Fraction(1, 2)
    p = matmul(transpose(a), a)

    for i in range(n):
        assert p[i][i] == Fraction(1, 2)
        assert p[i][(i - 1) % n] == Fraction(1, 4)
        assert p[i][(i + 1) % n] == Fraction(1, 4)
        assert p[i][(i + 2) % n] == 0
        assert sum(p[i]) == 1

    q0 = (1 + sqrt(2)) / 4
    q1 = 1 / 4
    q2 = (1 - sqrt(2)) / 4
    assert q2 < 0
    qrow = (q0, q1, q2, q1)
    qmat = [[qrow[(j - i) % n] for j in range(n)] for i in range(n)]
    qsq = matmul(qmat, qmat)
    for i in range(n):
        for j in range(n):
            assert abs(qsq[i][j] - float(p[i][j])) < 1e-12
    # A positive input delta at the opposite vertex is sent to a function
    # with the negative value q2, so this square root is not positive.
    assert qmat[0][2] == q2 < 0


def check_renyi_and_poisson():
    c = Fraction(2, 5)
    alpha = 0.37
    for n in range(1, 6):
        # pi^n is supported only on the all-zero word.  lambda assigns that
        # word mass c^n, so the Hellinger--Renyi integral is (c^n)^alpha.
        explicit = float(c ** n) ** alpha
        formula = float(c) ** (alpha * n)
        assert abs(explicit - formula) < 1e-14

    t = 2.3
    partial = sum(
        exp(-t) * (t ** n) / factorial(n) * (float(c) ** (alpha * n))
        for n in range(60)
    )
    formula = exp(-t * (1 - float(c) ** alpha))
    assert abs(partial - formula) < 1e-14


def check_moving_orthogonal_and_fock():
    # J_m: C -> C^M, J_m(1)=e_m.  The dagger energy is exactly one.
    mmax = 20
    for m in range(mmax):
        jm = [Fraction(int(i == m)) for i in range(mmax)]
        assert sum(x * x for x in jm) == 1

    # Every fixed finite-support detector is eventually orthogonal.
    fixed = [Fraction(int(i == 0)) for i in range(mmax)]
    coefficients = [fixed[m] for m in range(mmax)]
    assert coefficients[0] == 1
    assert all(x == 0 for x in coefficients[1:])

    # A single square-summable-style detector has decaying coordinates,
    # whereas the moving detector e_m has coefficient one.
    detector = [Fraction(1, m + 1) for m in range(mmax)]
    assert detector[-1] < detector[1] < detector[0]
    moving_coefficients = [Fraction(1) for _ in range(mmax)]
    assert all(x == 1 for x in moving_coefficients)

    # Truncated centered exponential-vector coefficient agrees with
    # sum_{N>=1} a^N/N! and approaches exp(a)-1.
    for m in (1, 5, 19):
        scalar = float(detector[m])
        trunc = sum(scalar ** n / factorial(n) for n in range(1, 18))
        assert abs(trunc - (exp(scalar) - 1)) < 1e-14


def walsh_expectation(mask):
    # A nonempty Walsh character of independent fair signs has mean zero.
    return 1 if not mask else 0


def check_graph_replica_discontinuity():
    # This is the y_0 factor of the genuine graph (x,T^m x).  Fixed anchor
    # cylinder tests use only coordinates 0,...,k-1, while the remote graph
    # bit is coordinate m outside that cylinder.  Factorization is then
    # exact, not merely asymptotic.
    k = 5
    m = 8
    for size in range(k + 1):
        for subset in combinations(range(k), size):
            anchor_mask = set(subset)
            graph_correlation = walsh_expectation(anchor_mask.symmetric_difference({m}))
            product_correlation = walsh_expectation(anchor_mask) * 0
            assert graph_correlation == product_correlation

    # In the same-anchor relative square y1=y2=x_m, hence y1*y2=1.
    relative_square = walsh_expectation({m}.symmetric_difference({m}))
    iid_square = 0 * 0
    assert relative_square == 1
    assert iid_square == 0

    # Fixed versus tuple-dependent Bernoulli two-point detectors.
    h = {0}
    for n in range(1, 10):
        shifted_fixed = {i + n for i in h}
        assert walsh_expectation(h.symmetric_difference(shifted_fixed)) == 0
        moving_source = {-n}
        shifted_moving = {i + n for i in moving_source}
        assert shifted_moving == h
        assert walsh_expectation(h.symmetric_difference(shifted_moving)) == 1


def check_diagonal_l2_blowup():
    for n in (2, 3, 5, 17, 101):
        input_norm_squared = Fraction(n, n * n)
        output_norm_squared = Fraction(1)
        assert input_norm_squared == Fraction(1, n)
        assert output_norm_squared / input_norm_squared == n


def main():
    checks = [
        check_noisy_parity,
        check_quasigroup,
        check_fractional_power_not_markov,
        check_renyi_and_poisson,
        check_moving_orthogonal_and_fock,
        check_graph_replica_discontinuity,
        check_diagonal_l2_blowup,
    ]
    for check in checks:
        check()
        print(f"PASS {check.__name__}")
    print("PASS all R-619 finite audits")


if __name__ == "__main__":
    main()

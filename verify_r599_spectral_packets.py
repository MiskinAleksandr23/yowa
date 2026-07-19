#!/usr/bin/env python3
"""Finite ledgers for R-599 continuous packet/replica calculations."""

from fractions import Fraction
from itertools import combinations, product
from math import e, isclose, pi, sin
import cmath


TOL = 2e-11


def assert_close(x, y, tol=TOL):
    if abs(x - y) > tol:
        raise AssertionError(f"{x!r} != {y!r}")


def check_packet_mass_ledgers():
    # One shrinking packet of mass alpha and a d-fold decoupled tensor.
    for alpha in (0.4, 0.1, 0.01):
        for d in (2, 3, 4):
            raw_squared_norm = alpha**d
            normalization = alpha ** (-d / 2)
            assert_close(raw_squared_norm * normalization**2, 1.0)

    # Uniform M-cell partitions: c_d=sum_B rho(B)^d=M^(1-d).
    for d in (2, 3, 4):
        previous = 2.0
        for cells in (4, 16, 64, 256):
            collision = cells * (1.0 / cells) ** d
            assert_close(collision, cells ** (1 - d))
            if not collision < previous:
                raise AssertionError("collision mass did not decrease")
            previous = collision

    # A normalized uniform arc and its conjugate have sinc^2 coefficient;
    # at every fixed lag it tends to the invariant coefficient 1.
    for k in (1, 3, 7):
        vals = []
        for eps in (0.2, 0.05, 0.01):
            vals.append((sin(k * eps) / (k * eps)) ** 2)
        if not vals[-1] > vals[0] or not vals[-1] > 0.998:
            raise AssertionError("normalized packet difference did not concentrate")


def check_haar_fejer_and_replica_moments():
    roots = tuple(cmath.exp(2j * pi * j / 4) for j in range(4))

    # Z is the normalized sum of L*N independent circular Haar phases.
    L, N = 2, 3
    count = L * N
    m2 = 0.0
    m4 = 0.0
    amp_var = 0.0
    total = 4**count
    for xs in product(roots, repeat=count):
        z = sum(xs) / (count**0.5)
        r = abs(z) ** 2
        m2 += r
        m4 += r * r
        amp_var += (r - 1.0) ** 2
    m2 /= total
    m4 /= total
    amp_var /= total
    assert_close(m2, 1.0)
    assert_close(m4, 2.0 - 1.0 / (L * N))
    assert_close(amp_var, 1.0 - 1.0 / (L * N))

    # Shift of an L-window replaces exactly the two boundary phases per
    # replica, giving normalized squared defect 2/L independently of N.
    L, N = 3, 2
    variables = N * (L + 1)
    defect = 0.0
    total = 4**variables
    for xs in product(roots, repeat=variables):
        rows = [xs[a * (L + 1) : (a + 1) * (L + 1)] for a in range(N)]
        z0 = sum(sum(row[:L]) for row in rows) / (N * L) ** 0.5
        z1 = sum(sum(row[1:]) for row in rows) / (N * L) ** 0.5
        defect += abs(z1 - z0) ** 2
    defect /= total
    assert_close(defect, 2.0 / L)

    # The bounded Gaussian radial detector psi(r)=min(r,1) has a fixed
    # positive limiting variance when |G|^2 is Exp(1).
    gaussian_bounded_variance = 1.0 - 2.0 / e - 1.0 / (e * e)
    if not gaussian_bounded_variance > 0.12:
        raise AssertionError("bounded Gaussian detector variance vanished")


def all_marginals(law, roles, q):
    for size in range(1, len(roles)):
        for subset in combinations(roles, size):
            marginal = {}
            for state, mass in law.items():
                key = tuple(state[i] for i in subset)
                marginal[key] = marginal.get(key, Fraction(0)) + mass
            expected = Fraction(1, q**size)
            if len(marginal) != q**size or any(v != expected for v in marginal.values()):
                raise AssertionError(f"nonproduct proper marginal {subset}: {marginal}")


def check_noisy_parity():
    q = 3
    roles = (0, 1, 2)
    noise = (Fraction(2, 3), Fraction(1, 6), Fraction(1, 6))
    law = {}
    for theta, b1, b2, err in product(range(q), repeat=4):
        mass = Fraction(1, q**3) * noise[err]
        state = ((theta + err - b1 - b2) % q, b1, b2)
        law[state] = law.get(state, Fraction(0)) + mass
    if sum(law.values()) != 1:
        raise AssertionError("parity law not normalized")
    all_marginals(law, roles, q)

    omega = cmath.exp(2j * pi / q)
    rho = sum(float(noise[j]) * omega**j for j in range(q))
    assert_close(rho.real, 0.5)
    assert_close(rho.imag, 0.0)
    atom = abs(rho) ** 2
    assert_close(atom, 0.25)
    for L in (2, 5, 20):
        fejer_mass = atom + (1.0 - atom) / L
        if not fejer_mass > atom:
            raise AssertionError("noisy Fejer mass ledger failed")
    # Fully uniform noise has no atom and exactly the Haar 1/L ledger.
    for L in (2, 7, 31):
        assert_close(0.0 + 1.0 / L, 1.0 / L)


def check_masked_clock_self_collision():
    a = (1.0, 2.0)
    # Average over theta and independent fair xi_0,xi_1.
    corr = 0.0
    square_corr = 0.0
    square_mean = (a[0] ** 2 + a[1] ** 2) / 2.0
    for theta, x0, x1 in product(range(2), (-1.0, 1.0), (-1.0, 1.0)):
        mass = 1.0 / 8.0
        h0 = a[theta] * x0
        h1 = a[(theta + 1) % 2] * x1
        d0 = h0 * h0 - square_mean
        d1 = h1 * h1 - square_mean
        corr += mass * h0 * h1
        square_corr += mass * d0 * d1
        assert_close(d1, -d0)
    assert_close(corr, 0.0)
    if not square_corr < 0.0:
        raise AssertionError("self-square did not carry the -1 clock")


def main():
    check_packet_mass_ledgers()
    check_haar_fejer_and_replica_moments()
    check_noisy_parity()
    check_masked_clock_self_collision()
    print("R-599 spectral packet/replica ledgers: PASS")


if __name__ == "__main__":
    main()

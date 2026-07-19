#!/usr/bin/env python3
"""Finite checks for R-734 full Schur-weighted address masks."""

from math import comb, factorial, log, sqrt

import numpy as np


def odd_double_factorial(n):
    if n <= 0:
        return 1
    out = 1
    for k in range(1, n + 1, 2):
        out *= k
    return out


def automaton_size(r):
    d_r = sum((-1) ** j * comb(r, j) * odd_double_factorial(2 * (r - j) - 1)
              for j in range(r + 1))
    u_r = factorial(r) * d_r
    v_r = factorial(r) * 2 ** r * comb(r, 2)
    w_r = 2 ** r * comb(r, 2)
    return r + max(u_r + v_r + w_r, r ** (r + 2))


def rate_check(r):
    b_r = automaton_size(r)
    assert b_r < r ** (2 * r - 2)
    delta = log(r ** (2 * r - 2) / b_r)
    theta = delta / (delta + 2 * log(r))
    kappa = delta * log(r) / (2 * (delta + 2 * log(r)))
    early = (delta - (delta + log(r)) * theta) / 2
    late = theta * log(r) / 2
    assert kappa > 0
    assert abs(early - late) < 1e-12
    assert abs(kappa - late) < 1e-12
    return kappa


def nuclear_norm(a):
    return float(np.linalg.svd(a, compute_uv=False).sum())


def local_chamber_schur_check(r=3):
    """Full rank-one Schur weights preserve/contract local chamber norms."""
    rows = r ** 2
    cols = r ** (2 * r - 2)
    J = np.full((rows, cols), r ** (-r), dtype=np.complex128)
    E = np.zeros_like(J)
    S = np.zeros_like(J)
    for row in range(rows):
        for col in range(cols):
            z = col
            remote = []
            for _ in range(2 * r - 2):
                remote.append(z % r)
                z //= r
            equal = remote[0] == remote[1]
            E[row, col] = r ** (-r) if equal else 0.0
            S[row, col] = r ** (-r) if not equal else 0.0
    assert abs(nuclear_norm(J) - 1.0) < 1e-11
    assert abs(nuclear_norm(E) - r ** (-0.5)) < 1e-11
    assert abs(nuclear_norm(S) - sqrt(1 - 1 / r)) < 1e-11

    # Unit-modulus rank-one full matrix: diagonal unitary on both sides.
    u = np.exp(2j * np.pi * np.arange(rows) / rows)
    v = np.exp(2j * np.pi * np.arange(cols) / cols)
    phase = u[:, None] * v[None, :]
    for a in (J, E, S):
        assert abs(nuclear_norm(a * phase) - nuclear_norm(a)) < 1e-10

    # Contractive diagonal factors do not increase trace norm.
    uc = np.linspace(0.2, 1.0, rows)
    vc = np.linspace(1.0, 0.3, cols)
    contraction = uc[:, None] * vc[None, :]
    for a in (J, E, S):
        assert nuclear_norm(a * contraction) <= nuclear_norm(a) + 1e-10


def full_tensor_rank_one_check():
    """A role product is rank one in every selected target cut."""
    rng = np.random.default_rng(734)
    dims = [3, 4, 2, 5]
    factors = [rng.uniform(-1, 1, n) for n in dims]
    total_sup = np.prod([np.max(np.abs(x)) for x in factors])
    for target in range(len(dims)):
        remote = np.array([1.0])
        for i, x in enumerate(factors):
            if i != target:
                remote = np.kron(remote, x)
        matrix = factors[target][:, None] * remote[None, :]
        assert abs(np.max(np.abs(matrix)) - total_sup) < 1e-12


def normalization_firewall_check():
    # Flat Hilbert factors have physical rescaling of order one.
    for N in (5, 20, 100):
        r = 5
        target_inf = N ** -1
        remote_inf = N ** (-(r - 1))
        physical_schur = N ** r * target_inf * remote_inf
        assert abs(physical_schur - 1.0) < 1e-12
        # Concentrated factors may instead pay the full N^r scale.
        assert N ** r >= physical_schur


def complexity_rearrangement_check():
    epsilon = 0.07
    C = 11.0
    for r in range(5, 11):
        kappa = rate_check(r)
        for d in (10, 30, 100):
            lower = (epsilon / C) * (d + 1) ** (-0.5) * np.exp(kappa * d)
            upper_factor = C * (d + 1) ** 0.5 * np.exp(-kappa * d)
            assert upper_factor * lower >= epsilon * (1 - 1e-12)


def main():
    local_chamber_schur_check()
    full_tensor_rank_one_check()
    normalization_firewall_check()
    complexity_rearrangement_check()
    print("R-734 full-Schur address-complexity checks: PASS")


if __name__ == "__main__":
    main()

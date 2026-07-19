#!/usr/bin/env python3
"""Executable finite checks for R-826.

The script checks only the finite algebra used in the report:
endpoint factoring, strict loss after kernel removal, and exact proper-face
productness of the outer parity mask.  It does not test graph origin or the
open interpolation/saturation gates.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def check_endpoint_factorization() -> None:
    q = 7
    payload = [
        ([2, -1, 0, 3, 1, 4, -2], [1, 0, -2, 2, 3, -1, 1]),
        ([0, 1, 1, -1, 2, 0, 3], [2, -2, 1, 0, 1, 3, -1]),
    ]

    def shift(f, n):
        return [f[(t + n) % q] for t in range(q)]

    def mulsum(left_shift, right_shift):
        out = [0] * q
        for f, g in payload:
            uf, ug = shift(f, left_shift), shift(g, right_shift)
            out = [a + b * c for a, b, c in zip(out, uf, ug)]
        return out

    for C in (4, 13, 40):
        for x in range(C + 1):
            lhs = mulsum(x, C - x)
            b_n = mulsum(0, C - 2 * x)
            rhs = shift(b_n, x)
            assert lhs == rhs


def check_kernel_removal_strict_loss() -> None:
    # Q=diag(0,3/5), h=(4,5), P_(ker Q)^perp h=(0,5).
    rho = Fraction(3, 5)
    h = (Fraction(4), Fraction(5))
    h0 = (Fraction(0), h[1])
    qh = (Fraction(0), rho * h[1])

    norm2 = lambda v: sum(x * x for x in v)
    assert qh == (0, 3)
    assert norm2(h) - norm2(qh) == 32
    assert norm2(h0) - norm2(qh) == 16
    bound = (rho ** -2 - 1) * norm2(qh)
    assert bound == 16

    # Every other exact response representative is h0+(z,0).
    for z in range(-8, 9):
        candidate = (Fraction(z), h0[1])
        assert norm2(candidate) >= norm2(h0)
        assert (Fraction(0), rho * candidate[1]) == qh


def outer_mask_law(k=3, m=5, p_plus=Fraction(3, 4)):
    law = defaultdict(Fraction)
    signs = (-1, 1)
    for shares in product(signs, repeat=k):
        x = 1
        for s in shares:
            x *= s
        p_shares = Fraction(1, 2) ** k
        for noise in product(signs, repeat=m):
            p_noise = Fraction(1)
            for e in noise:
                p_noise *= p_plus if e == 1 else 1 - p_plus
            w = tuple(x * e for e in noise)
            roles = tuple(shares) + (w,)
            law[roles] += p_shares * p_noise
    assert sum(law.values()) == 1
    return law


def marginal(law, indices):
    out = defaultdict(Fraction)
    for roles, prob in law.items():
        out[tuple(roles[i] for i in indices)] += prob
    return out


def check_outer_mask_proper_faces() -> None:
    k, m = 3, 5
    law = outer_mask_law(k=k, m=m)
    role_count = k + 1
    singles = [marginal(law, (i,)) for i in range(role_count)]

    # Every nonempty proper role subset has its exact product marginal.
    for mask in range(1, (1 << role_count) - 1):
        indices = tuple(i for i in range(role_count) if mask & (1 << i))
        actual = marginal(law, indices)
        supports = [tuple(key[0] for key in singles[i]) for i in indices]
        expected = defaultdict(Fraction)
        for values in product(*supports):
            prob = Fraction(1)
            for i, value in zip(indices, values):
                prob *= singles[i][(value,)]
            expected[values] = prob
        assert dict(actual) == dict(expected), (indices, actual, expected)

    # The full parity is positively, but not perfectly, decoded by majority.
    error = Fraction(0)
    for roles, prob in law.items():
        shares, w = roles[:k], roles[k]
        parity = 1
        for s in shares:
            parity *= s
        majority = 1 if sum(w) > 0 else -1
        if majority != parity:
            error += prob
    assert Fraction(0) < error < Fraction(1, 2)

    # Exact BSC majority errors strictly decrease along these odd depths.
    errors = []
    p_minus = Fraction(1, 4)
    for depth in (1, 3, 5, 7):
        err = Fraction(0)
        for noise in product((-1, 1), repeat=depth):
            prob = Fraction(1)
            for e in noise:
                prob *= (1 - p_minus) if e == 1 else p_minus
            if sum(noise) < 0:
                err += prob
        errors.append(err)
    assert all(a > b for a, b in zip(errors, errors[1:])), errors


def main() -> None:
    check_endpoint_factorization()
    check_kernel_removal_strict_loss()
    check_outer_mask_proper_faces()
    print("R826 endpoint factorization: PASS")
    print("R826 response-minimal strict-loss ledger: PASS")
    print("R826 outer-mask proper-face enumeration: PASS")
    print("R826 graph-origin/interpolation claims: NOT TESTED (open by design)")


if __name__ == "__main__":
    main()

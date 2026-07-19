#!/usr/bin/env python3
"""Finite algebra checks for R-569.

This is not a finite-model proof of multiple mixing.  It checks only the
Laurent, cellular, Fourier, and scalar identities explicitly labelled as
finite in cellular_coassoc_r569.md.
"""

from fractions import Fraction
from itertools import product


def add(p, q):
    """Addition in F_2[u,u^{-1}], represented by finite exponent sets."""
    return set(p) ^ set(q)


def mul(p, q):
    out = set()
    for a in p:
        for b in q:
            e = a + b
            if e in out:
                out.remove(e)
            else:
                out.add(e)
    return out


def divmod_f2(p, q):
    """Polynomial division for nonnegative exponents and monic q."""
    p, q = set(p), set(q)
    assert p and q and min(p) >= 0 and min(q) >= 0
    quotient = set()
    dq = max(q)
    while p and max(p) >= dq:
        shift = max(p) - dq
        quotient = add(quotient, {shift})
        p = add(p, {e + shift for e in q})
    return quotient, p


def reduce_mod_n(p, n):
    out = set()
    for e in p:
        a = e % n
        if a in out:
            out.remove(a)
        else:
            out.add(a)
    return out


def phi(p, x):
    n = len(x)
    p = reduce_mod_n(p, n)
    return tuple(prod_int(x[(t + e) % n] for e in p) for t in range(n))


def prod_int(xs):
    z = 1
    for x in xs:
        z *= x
    return z


def q_shape(s, m):
    """Separated s-term Q_m with Q_m == 1 modulo L_s."""
    # Small values keep the long-division check fast; the proof uses the
    # identical formula with any sequence M_m tending to infinity.
    M = 10 * (m + 1)
    if s % 2:
        return {(j + 1) * M for j in range(s)}
    exps = {3 * M + 1, 6 * M + 2}
    for j in range(s - 2):
        exps.add((j + 3) * 3 * M)
    assert len(exps) == s
    return exps


def phase_polynomial(s):
    return {0, 1} if s % 2 else {0, 1, 2}


def check_laurent_identities():
    one = {0}
    for s in range(2, 9):
        L = phase_polynomial(s)
        for m in range(1, 5):
            Q = q_shape(s, m)
            assert len(Q) == s
            assert min(abs(e) for e in Q) >= 10 * (m + 1)
            assert min(abs(a - b) for a in Q for b in Q if a != b) >= 9
            _, rem = divmod_f2(add(one, Q), L)
            assert not rem, (s, m, Q, rem)

        Qm, Qn = q_shape(s, 1), q_shape(s, 4)
        # Q_n(1+Q_m)+Q_m(1+Q_n)=Q_m+Q_n.
        lhs = add(mul(Qn, add(one, Qm)), mul(Qm, add(one, Qn)))
        assert lhs == add(Qm, Qn)
        assert mul(Qm, Qn) == mul(Qn, Qm)


def check_cellular_composition_and_phase():
    samples = list(product((-1, 1), repeat=6))
    P = {0, 1, 4}
    Q = {0, 2, 5}
    for x in samples:
        assert phi(P, phi(Q, x)) == phi(mul(P, Q), x)
        assert phi(Q, phi(P, x)) == phi(mul(Q, P), x)

    # On ker Phi_L, Q_m acts as the identity.  Period 6 accommodates both
    # L=1+u and L=1+u+u^2.
    for s in range(2, 7):
        L, Qm = phase_polynomial(s), q_shape(s, 2)
        kernel = [x for x in samples if phi(L, x) == (1,) * 6]
        assert len(kernel) == (2 if s % 2 else 4)
        for x in kernel:
            assert phi(Qm, x) == x


def check_scalar_couplings():
    # Common-Haar-phase cellular stress at one coordinate.  A is fair,
    # the B_i have mean beta, X=A B_0 and Y=A product_{i=1}^s B_i.
    beta = Fraction(1, 3)
    p = {1: (1 + beta) / 2, -1: (1 - beta) / 2}
    for s in range(2, 7):
        exy = Fraction(0)
        ex = Fraction(0)
        ey = Fraction(0)
        for A in (-1, 1):
            for bs in product((-1, 1), repeat=s + 1):
                prob = Fraction(1, 2)
                for b in bs:
                    prob *= p[b]
                X = A * bs[0]
                Y = A * prod_int(bs[1:])
                ex += prob * X
                ey += prob * Y
                exy += prob * X * Y
        assert ex == 0 and ey == 0
        rho = beta ** (s + 1)
        assert exy == rho
        # s-fold convolution of the coupling multiplies this character.
        assert rho ** s == beta ** (s * (s + 1))
        # Depth d of the convolution-power tower has exponent s^(d-1).
        for d in range(1, 5):
            assert rho ** (s ** (d - 1)) == beta ** (
                (s + 1) * s ** (d - 1)
            )

    # Memoryless BSC Fourier stress: gamma^(k) has root rho^k and
    # gamma-hat(P,R)=0 unless P=R, when it is rho^|P|.
    rho = Fraction(2, 5)
    supports = [set(), {0}, {0, 2}, {1, 3, 4}]
    for P in supports:
        for R in supports:
            predicted = rho ** len(P) if P == R else Fraction(0)
            # Direct one-site-factor product formula.
            direct = Fraction(1)
            for t in P | R:
                if (t in P) != (t in R):
                    direct = Fraction(0)
                    break
                direct *= rho
            assert direct == predicted


def main():
    check_laurent_identities()
    check_cellular_composition_and_phase()
    check_scalar_couplings()
    print("R-569 finite Laurent/cellular/scalar checks: PASS")


if __name__ == "__main__":
    main()

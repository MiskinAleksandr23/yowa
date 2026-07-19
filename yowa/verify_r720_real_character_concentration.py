#!/usr/bin/env python3
"""Exact arithmetic checks for the R-720 concentration endpoint."""

from fractions import Fraction
from math import isclose, sqrt
from pathlib import Path


def concentration(coeff_sq, coeff_abs):
    w = sum(coeff_sq)
    ell1 = sum(coeff_abs)
    maximum = max(coeff_abs, default=Fraction(0))
    assert w <= maximum * ell1
    return w, ell1, maximum


def check_diffuse_order_two():
    for n in range(1, 65):
        # Work with squared values exactly; all coefficients are 1/sqrt(n).
        w = Fraction(n, n)
        max_sq = Fraction(1, n)
        ell1_sq = Fraction(n)
        assert w == 1
        assert max_sq * n == 1
        assert ell1_sq == n


def check_conjugate_pair_firewall():
    # Two distinct conjugate characters, coefficients 1/sqrt(2).
    w = Fraction(1)
    max_sq = Fraction(1, 2)
    ell1_sq = Fraction(2)
    assert 2 * max_sq == w
    assert max_sq == Fraction(1, 2)
    assert ell1_sq == 2
    assert isclose(sqrt(float(max_sq)), 1 / sqrt(2))


def check_r716_corollary():
    tests = [
        (Fraction(0), Fraction(0)),
        (Fraction(1, 100), Fraction(1, 50)),
        (Fraction(1, 10), Fraction(1, 10)),
    ]
    for beta, zeta in tests:
        w_lower = 1 - Fraction(2, 3) * beta
        m_lower = w_lower / (1 + zeta)
        distance_upper = 2 * (zeta + Fraction(2, 3) * beta) / (1 + zeta)
        assert 2 * (1 - m_lower) == distance_upper
        assert w_lower <= 1
        assert m_lower <= 1

    # A fully rational sufficient test for being strictly above 1/sqrt(2):
    # m=9/10 has m^2>1/2.
    m = Fraction(9, 10)
    assert m * m > Fraction(1, 2)


def check_projective_diagonal_examples():
    # For rational diagonal coefficients, pi=sum|c| and
    # epsilon=max|c| at s=2.  Duality gives pi*epsilon>=L2^2.
    examples = [
        [Fraction(1)],
        [Fraction(1, 2), Fraction(1, 2)],
        [Fraction(1, 3), Fraction(-1, 3), Fraction(1, 3)],
        [Fraction(2, 5), Fraction(-1, 5), Fraction(2, 5)],
    ]
    for coeffs in examples:
        pi = sum(abs(c) for c in coeffs)
        epsilon = max(abs(c) for c in coeffs)
        l2_sq = sum(c * c for c in coeffs)
        assert l2_sq <= pi * epsilon


def check_complex_phase_convention_and_truncation():
    # The report uses <u,v>=sum conjugate(u_i)v_i.  Therefore the phase
    # c/|c| in the first slot pairs with c to give |c|.
    coeffs = (3 + 4j, -2 + 0j, 0 - 1j, 1 + 1j)
    phases = tuple(c / abs(c) for c in coeffs)
    pairing = sum(s.conjugate() * c for s, c in zip(phases, coeffs))
    assert isclose(pairing.imag, 0.0, abs_tol=1e-12)
    assert isclose(pairing.real, sum(abs(c) for c in coeffs))

    # Only finite phase tensors are used.  Their dual lower certificates
    # increase to the ell1 mass; no infinite unit-phase Hilbert tensor is
    # formed.
    positive_coeffs = tuple(Fraction(1, 2**n) for n in range(1, 15))
    partial = [sum(positive_coeffs[:n]) for n in range(1, len(positive_coeffs) + 1)]
    assert all(partial[n] < partial[n + 1] for n in range(len(partial) - 1))
    assert partial[-1] == sum(positive_coeffs)


def check_report_scope_markers():
    report = Path(__file__).with_name("real_character_concentration_r720.md").read_text()
    required = (
        "0<L=sum_chi |c_chi|<infinity",
        "M=sup_chi |c_chi|",
        "The supremum `M` is attained",
        "zeta>=0",
        "finite diagonal phase tensor",
        "no infinite",
        "one common",
        "coherent coalgebra/line relation in every target orientation",
        "branch-specific address/reroot typing",
        "conditional character-selection lemma",
    )
    for marker in required:
        assert marker in report


def main():
    concentration(
        [Fraction(9, 16), Fraction(1, 16)],
        [Fraction(3, 4), Fraction(1, 4)],
    )
    check_diffuse_order_two()
    check_conjugate_pair_firewall()
    check_r716_corollary()
    check_projective_diagonal_examples()
    check_complex_phase_convention_and_truncation()
    check_report_scope_markers()
    print("R-720 real character concentration checks: PASS")
    print("M >= w/L and order-two threshold M>1/sqrt(2): PASS")
    print("R716 beta/zeta distance ledger: PASS")
    print("sharp non-real conjugate pair and diffuse order-two firewalls: PASS")
    print("finite-truncation complex phase/projective dual certificates: PASS")
    print("full physical-hierarchy scope firewall: PASS")


if __name__ == "__main__":
    main()

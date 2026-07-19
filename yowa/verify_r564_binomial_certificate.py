#!/usr/bin/env python3
"""Finite F2 checks for R-564's binomial and affine certificates."""

from __future__ import annotations


def degree(p: int) -> int:
    return p.bit_length() - 1


def mul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def divmod_f2(a: int, b: int) -> tuple[int, int]:
    q = 0
    while a and degree(a) >= degree(b):
        shift = degree(a) - degree(b)
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def first_binomial_multiple(p: int, bound: int = 1 << 15) -> tuple[int, int]:
    assert p & 1
    for ell in range(1, bound + 1):
        q, rem = divmod_f2((1 << ell) | 1, p)
        if rem == 0:
            return ell, q
    raise AssertionError((p, bound))


def check_all_small() -> None:
    for d in range(1, 9):
        for p in range(1 << d, 1 << (d + 1)):
            if not p & 1:
                continue
            ell, q = first_binomial_multiple(p)
            assert mul(p, q) == ((1 << ell) | 1)


def check_affine_reduction() -> None:
    # P+q(P+1)=u^L in the Laurent ring.  P+1 can have a positive
    # valuation; its power of u is a unit and makes q genuinely Laurent.
    for d in range(1, 9):
        for p in range(1 << d, 1 << (d + 1)):
            if p == 1:
                continue
            s = p ^ 1
            low = (s & -s).bit_length() - 1
            reduced = s >> low
            ell, quotient = first_binomial_multiple(reduced)

            # q=1+u^(-low) quotient.  Represent Laurent polynomials by
            # their finite exponent supports for this exact check.
            q_support = {0}
            for exponent in range(quotient.bit_length()):
                if (quotient >> exponent) & 1:
                    shifted = exponent - low
                    if shifted in q_support:
                        q_support.remove(shifted)
                    else:
                        q_support.add(shifted)
            s_support = {
                exponent for exponent in range(s.bit_length()) if (s >> exponent) & 1
            }
            product_support: set[int] = set()
            for a in q_support:
                for b in s_support:
                    exponent = a + b
                    if exponent in product_support:
                        product_support.remove(exponent)
                    else:
                        product_support.add(exponent)
            p_support = {
                exponent for exponent in range(p.bit_length()) if (p >> exponent) & 1
            }
            lhs = p_support.symmetric_difference(product_support)
            assert lhs == {ell}, (p, low, ell, lhs)


def check_multiplicity_example() -> None:
    one_plus_u = 0b11
    cube = mul(mul(one_plus_u, one_plus_u), one_plus_u)
    assert divmod_f2((1 << 3) | 1, cube)[1] != 0
    assert divmod_f2((1 << 4) | 1, cube)[1] == 0


def main() -> None:
    check_all_small()
    check_affine_reduction()
    check_multiplicity_example()
    print("R-564 binomial-certificate ledgers: PASS")


if __name__ == "__main__":
    main()

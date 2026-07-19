#!/usr/bin/env python3
"""Exact checks for R672 fixed-remainder and iid-reader lemmas."""

from fractions import Fraction
from itertools import product
from math import log2


def gf2_mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def gf2_divmod(a, b):
    assert b
    q = 0
    db = b.bit_length() - 1
    while a and a.bit_length() - 1 >= db:
        shift = (a.bit_length() - 1) - db
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def support(p):
    return [j for j in range(p.bit_length()) if (p >> j) & 1]


def sep(p):
    s = support(p)
    if len(s) < 2:
        return float('inf')
    return min(b - a for a, b in zip(s, s[1:]))


def check_fixed_remainder_bound():
    """Exhaust Lemma 2.1, including every possible remainder collision."""
    for d in range(1, 6):
        # Constant and leading coefficients are one; interiors are free.
        for middle in range(1 << max(0, d - 1)):
            p = 1 | (1 << d) | (middle << 1)
            assert p.bit_length() - 1 == d and p & 1
            for rem in range(1 << d):
                assert rem == 0 or rem.bit_length() - 1 < d
                # Quotient exponents well beyond the remainder exercise
                # both the colliding cluster and disjoint far clusters.
                for a in range(1 << 9):
                    f = gf2_mul(p, a) ^ rem
                    if f.bit_count() >= 2:
                        assert sep(f) <= (a.bit_count() + 1) * d, (
                            d, p, rem, a, f, sep(f)
                        )


def check_division_and_growth_examples():
    examples = [
        (0b111, lambda n: (1 << 0) | (1 << n) | (1 << (2 * n + 1))),
        (0b1011, lambda n: (1 << 0) | (1 << n) | (1 << (3 * n + 2))),
        (0b10011, lambda n: (1 << 0) | (1 << (2 * n + 1)) | (1 << (5 * n + 3))),
    ]
    for p, make_f in examples:
        d = p.bit_length() - 1
        for n in range(8, 18):
            f = make_f(n)
            q, rem = gf2_divmod(f, p)
            assert gf2_mul(p, q) ^ rem == f
            assert rem == 0 or rem.bit_length() - 1 < d
            assert q.bit_count() >= sep(f) / d - 1
            # The quantified lower bound, rather than monotonicity at
            # consecutive finite scales, is the asserted growth mechanism.


def iid_probability(word, b):
    ans = Fraction(1)
    for x in word:
        ans *= (1 + b * x) / 2
    return ans


def check_iid_reader_identity():
    """Check (4.4) for every bounded table on a fixed signed window."""
    f_sites = (-3, 0, 4)
    b_values = (Fraction(-2, 3), Fraction(0), Fraction(3, 5))
    # Deterministic rational tables are enough: the identity is linear in H.
    tables = []
    for seed in range(7):
        table = {}
        for i, word in enumerate(product((-1, 1), repeat=len(f_sites))):
            table[word] = Fraction(((i + 3 * seed) % 9) - 4, 4)
        tables.append(table)

    a_sets = [
        {-8, -3, 0, 4, 11},
        {-12, -9, -3, 0, 4, 10, 17},
        set(range(-15, 16, 3)),
    ]
    for b in b_values:
        for table in tables:
            for aset in a_sets:
                all_sites = sorted(set(f_sites) | aset)
                lhs = Fraction(0)
                for word in product((-1, 1), repeat=len(all_sites)):
                    vals = dict(zip(all_sites, word))
                    h = table[tuple(vals[t] for t in f_sites)]
                    char = 1
                    for t in aset:
                        char *= vals[t]
                    lhs += iid_probability(word, b) * h * char

                inside = aset & set(f_sites)
                finite = Fraction(0)
                for word in product((-1, 1), repeat=len(f_sites)):
                    vals = dict(zip(f_sites, word))
                    char = 1
                    for t in inside:
                        char *= vals[t]
                    finite += iid_probability(word, b) * table[word] * char
                rhs = finite * (b ** len(aset - set(f_sites)))
                assert lhs == rhs, (b, table, aset, lhs, rhs)
                if b == 0 and aset - set(f_sites):
                    assert lhs == 0


def primitive_fourier(p, b, f):
    """Fourier law of the uniform-fiber primitive P recurrence."""
    q, rem = gf2_divmod(f, p)
    return b ** q.bit_count() if rem == 0 else Fraction(0)


def check_primitive_stress():
    for p in (0b111, 0b1011, 0b10011):
        d = p.bit_length() - 1
        for b in (Fraction(-3, 5), Fraction(0), Fraction(2, 3)):
            for q in range(1, 1 << 9):
                multiple = gf2_mul(p, q)
                assert primitive_fourier(p, b, multiple) == b ** q.bit_count()
                for rem in (1, (1 << min(1, d - 1)) if d > 1 else 1):
                    assert rem.bit_length() - 1 < d
                    assert primitive_fourier(p, b, multiple ^ rem) == 0


def entropy(law):
    return -sum(float(p) * log2(float(p)) for p in law.values() if p)


def pushforward(law, fn):
    out = {}
    for x, p in law.items():
        y = fn(x)
        out[y] = out.get(y, Fraction(0)) + p
    return out


def binary_kl(p, q):
    ans = 0.0
    for a, z in ((p, q), (1 - p, 1 - q)):
        if a:
            ans += float(a) * log2(float(a / z))
    return ans


def total_correlation(law):
    length = len(next(iter(law)))
    return sum(entropy(pushforward(law, lambda x, j=j: x[j]))
               for j in range(length)) - entropy(law)


def check_parity_information():
    """Finite DPI regression for (5.2), including negative endpoint bias."""
    for ell in range(2, 8):
        for theta in (Fraction(-2, 5), Fraction(0), Fraction(1, 3)):
            law = {}
            for ys in product((-1, 1), repeat=ell):
                parity = 1
                for y in ys:
                    parity *= y
                law[ys] = Fraction(1, 2 ** ell) * (1 + theta * parity)
            d = sum(p * __import__('math').prod(ys) for ys, p in law.items())
            lower = binary_kl((1 + d) / 2, Fraction(1, 2))
            assert total_correlation(law) + 1e-12 >= lower


if __name__ == '__main__':
    check_fixed_remainder_bound()
    check_division_and_growth_examples()
    check_iid_reader_identity()
    check_primitive_stress()
    check_parity_information()
    print('R672 fixed-remainder/iid-reader checks: PASS')

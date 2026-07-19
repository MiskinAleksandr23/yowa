#!/usr/bin/env python3
"""Executable ledgers for R-567's deterministic-translate audit.

The checks are finite algebraic shadows of the 4-adic Morton construction;
they do not claim to simulate an infinite random hypergraph.
"""

from fractions import Fraction


def a(k):
    return (2 * 4**k + 1) // 3


def trailing_ones(n):
    k = 0
    while (n >> k) & 1:
        k += 1
    return k


def morton(x, y, bits):
    return sum((((x >> b) & 1) + 2 * ((y >> b) & 1)) * 4**b
               for b in range(bits))


def split_base4(z, bits):
    x = y = 0
    for b in range(bits):
        digit = (z // 4**b) % 4
        x |= (digit & 1) << b
        y |= ((digit >> 1) & 1) << b
    return x, y


def capped_type(alpha, t, bits):
    x, y = split_base4((alpha + t) % (4**bits), bits)
    return trailing_ones(x), trailing_ones(y)


def check_carries():
    # Leave two spare bits so that neither increment overflows the ledger.
    for bits in range(2, 9):
        limit = 2 ** (bits - 1)
        for x in range(limit):
            for y in range(limit):
                k = trailing_ones(x)
                ell = trailing_ones(y)
                assert morton(x + 1, y, bits) - morton(x, y, bits) == a(k)
                assert morton(x, y + 1, bits) - morton(x, y, bits) == 2 * a(ell)
                assert a(k) % 2 == 1
                assert 2 * a(ell) % 2 == 0

    # Rerooting alpha to T alpha shifts the entire type environment.
    for bits in range(2, 7):
        modulus = 4**bits
        for alpha in range(0, modulus, max(1, modulus // 31)):
            for t in range(-20, 21):
                assert capped_type(alpha + 1, t, bits) == capped_type(alpha, t + 1, bits)


def check_local_degree():
    # Finite torus ledger for triangles {(i,j),(i+1,j),(i,j+1)}.
    for n in range(3, 12):
        counts = {(i, j): 0 for i in range(n) for j in range(n)}
        for i in range(n):
            for j in range(n):
                triangle = {(i, j), ((i + 1) % n, j), (i, (j + 1) % n)}
                assert len(triangle) == 3
                for vertex in triangle:
                    counts[vertex] += 1
        assert set(counts.values()) == {3}


def poly_mul(p, q):
    """Multiply F_2 polynomials encoded as bit masks."""
    out = 0
    while q:
        if q & 1:
            out ^= p
        q >>= 1
        p <<= 1
    return out


def poly_terms(p):
    return {i for i in range(p.bit_length()) if (p >> i) & 1}


def check_catalog_bezout():
    p00 = (1 << 0) | (1 << 1) | (1 << 2)
    p10 = (1 << 0) | (1 << 2) | (1 << 3)
    one_plus_u2 = (1 << 0) | (1 << 2)
    u = 1 << 1
    assert poly_mul(one_plus_u2, p00) ^ poly_mul(u, p10) == 1

    # Sample PID/binomial certificate: (1+u+u^2)(1+u)=1+u^3.
    assert poly_mul(p00, (1 << 0) | (1 << 1)) == (1 << 0) | (1 << 3)


def add_pair_sets(*sets):
    out = set()
    for values in sets:
        out.symmetric_difference_update(values)
    return out


def shift_pairs(values, di, dj):
    return {(i + di, j + dj) for i, j in values}


def check_wired_pascal_currents():
    # Q_N=sum_{j=0}^N (x+y)^j, with binomial coefficients reduced mod 2.
    xy = {(1, 0), (0, 1)}
    power = {(0, 0)}
    q = set()
    for n in range(33):
        q.symmetric_difference_update(power)
        pq = add_pair_sets(q, shift_pairs(q, 1, 0), shift_pairs(q, 0, 1))
        next_power = add_pair_sets(shift_pairs(power, 1, 0),
                                   shift_pairs(power, 0, 1))
        assert pq == ({(0, 0)} ^ next_power)
        assert all(i + j == n + 1 for i, j in next_power)
        power = next_power


def gf2_rank(rows):
    pivots = {}
    for row in rows:
        x = row
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    return len(pivots), pivots


def in_span(vector, pivots):
    x = vector
    while x:
        p = x.bit_length() - 1
        if p not in pivots:
            return False
        x ^= pivots[p]
    return True


def square_rows(n):
    rows = []
    for i in range(n - 1):
        for j in range(n - 1):
            bit = lambda x, y: 1 << (x * n + y)
            rows.append(bit(i, j) ^ bit(i + 1, j) ^ bit(i, j + 1))
    return rows


def quotient_polynomial_vectors(n):
    # x^i(1+x)^j as ordinary F_2 polynomial masks.
    one_plus_x = 0b11
    powers = [1]
    for _ in range(1, n):
        powers.append(poly_mul(powers[-1], one_plus_x))
    return [(powers[j] << i) for i in range(n) for j in range(n)]


def check_square_ranks_and_no_binomials():
    for n in range(2, 9):
        rank, pivots = gf2_rank(square_rows(n))
        assert rank == (n - 1) ** 2
        assert n * n - rank == 2 * n - 1

        quotient_rank, _ = gf2_rank(quotient_polynomial_vectors(n))
        assert quotient_rank == 2 * n - 1

        # No two square vertices become equal modulo the internal rows.
        for v in range(n * n):
            for w in range(v):
                assert not in_span((1 << v) ^ (1 << w), pivots)


def type_mass(m):
    # Sum theta_(k,l) over max(k,l)=m.
    total = Fraction(0)
    for k in range(m + 1):
        for ell in range(m + 1):
            if max(k, ell) == m:
                total += Fraction(1, 2 ** (k + ell + 2))
    return total


def exact_truncated_crossing_sum(n, cutoff=80):
    total = Fraction(0)
    for k in range(cutoff + 1):
        for ell in range(cutoff + 1):
            theta = Fraction(1, 2 ** (k + ell + 2))
            diameter = max(a(k), 2 * a(ell))
            total += theta * min(diameter, n)
    # The omitted type mass is less than 2^(-cutoff), hence its contribution
    # is negligible for the finite n used below.
    return float(total)


def check_square_root_mass_bound():
    assert sum((type_mass(m) for m in range(40)), Fraction(0)) < 1
    for m in range(30):
        assert type_mass(m) <= Fraction(2, 2**m)

    ratios = []
    for k in range(2, 14):
        n = 4**k
        crossing_sum = exact_truncated_crossing_sum(n)
        ratios.append(crossing_sum / (n ** 0.5))
        assert crossing_sum / n < 2.0 / (n ** 0.5) * 8
        channel_rank = 2 * 2**k - 1
        assert channel_rank == 2 * int(n**0.5) - 1
        assert channel_rank < n
        assert n <= 2**channel_rank - 1  # no pigeonhole collision
    assert max(ratios) < 8.0


def check_insertion_ledger():
    # A two-type certificate with loads (3,2) under insertion constants.
    kappa_1, kappa_2 = Fraction(1, 3), Fraction(2, 5)
    lower = kappa_1**3 * kappa_2**2
    assert lower == Fraction(4, 675)
    # Repeating q separated copies stays positive but loses uniformity.
    bounds = [lower**q for q in range(1, 8)]
    assert all(bounds[i + 1] < bounds[i] for i in range(len(bounds) - 1))


def main():
    check_carries()
    check_local_degree()
    check_catalog_bezout()
    check_wired_pascal_currents()
    check_square_ranks_and_no_binomials()
    check_square_root_mass_bound()
    check_insertion_ledger()
    print("R-567 deterministic-translate/end-charge ledgers: PASS")


if __name__ == "__main__":
    main()

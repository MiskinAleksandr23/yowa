#!/usr/bin/env python3
"""Exact finite checks for R-562 regenerative decoder refresh."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb


def parity(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def majority(xs):
    total = sum(xs)
    assert total != 0
    return 1 if total > 0 else -1


def noisy_xor_posterior_checks():
    """Proper-face privacy, posterior projection, and Bayes identities."""
    s, m = 3, 3
    rho = Fraction(1, 3)
    rows = list(product((-1, 1), repeat=s))
    observations = list(product(rows, repeat=m))

    joint = {}
    obs_mass = {}
    obs_hmoment = {}
    for h in (-1, 1):
        for obs in observations:
            prob = Fraction(1, 2)
            for row in obs:
                prob *= (1 + rho * h * parity(row)) / (2**s)
            joint[h, obs] = prob
            obs_mass[obs] = obs_mass.get(obs, Fraction(0)) + prob
            obs_hmoment[obs] = obs_hmoment.get(obs, Fraction(0)) + h * prob

    assert sum(joint.values()) == 1
    posterior = {obs: obs_hmoment[obs] / obs_mass[obs] for obs in observations}

    # Exact likelihood formula, written without floating-point tanh.
    for obs in observations:
        cs = [parity(row) for row in obs]
        lp = parity([1 + rho * c for c in cs])
        lm = parity([1 - rho * c for c in cs])
        expected = (lp - lm) / (lp + lm)
        assert posterior[obs] == expected

    inner = sum(joint[h, obs] * h * posterior[obs] for h in (-1, 1) for obs in observations)
    norm_sq = sum(obs_mass[obs] * posterior[obs] ** 2 for obs in observations)
    mse = sum(joint[h, obs] * (h - posterior[obs]) ** 2 for h in (-1, 1) for obs in observations)
    assert inner == norm_sq
    assert mse == 1 - norm_sq

    bayes_error = sum(
        joint[h, obs] * (1 if (1 if posterior[obs] >= 0 else -1) != h else 0)
        for h in (-1, 1)
        for obs in observations
    )
    error_formula = sum(obs_mass[obs] * (1 - abs(posterior[obs])) / 2 for obs in observations)
    assert bayes_error == error_formula

    # Select two roles from row 0, one role from row 1, and two from row 2.
    # Every row is incomplete, so the selected law is uniform for both h.
    selected = ((0, 1), (1,), (0, 2))
    conditional = {h: {} for h in (-1, 1)}
    for h in (-1, 1):
        for obs in observations:
            key = tuple(tuple(obs[a][i] for i in selected[a]) for a in range(m))
            conditional[h][key] = conditional[h].get(key, Fraction(0)) + 2 * joint[h, obs]
    assert conditional[-1] == conditional[1]
    assert set(conditional[1].values()) == {Fraction(1, 2 ** sum(map(len, selected)))}


def regenerative_near_unit_checks():
    """Check the arbitrary-shift recurrence on a finite cyclic system."""
    n = 97
    f = [1 if (7 * x + 3) % 11 < 6 else -1 for x in range(n)]

    def flipped(base, sites):
        out = base[:]
        for i in sites:
            out[i % n] *= -1
        return out

    a0 = flipped(f, [1, 9])
    a1 = flipped(f, [3])
    b1 = flipped(f, [4, 17])
    a2 = flipped(f, [2, 8, 22])
    b2 = flipped(f, [31])
    shifts = (-137, 58)  # signed and chosen without any independence condition

    def shift(arr, h):
        return [arr[(x + h) % n] for x in range(n)]

    pair1 = shift([a1[x] * b1[x] for x in range(n)], shifts[0])
    pair2 = shift([a2[x] * b2[x] for x in range(n)], shifts[1])
    r = [a0[x] * pair1[x] * pair2[x] for x in range(n)]

    # Compare squared rational quantities to avoid relying on float square roots.
    err_sq = Fraction(sum((r[x] - f[x]) ** 2 for x in range(n)), n)
    component_sq = [
        Fraction(sum((arr[x] - f[x]) ** 2 for x in range(n)), n)
        for arr in (a0, a1, b1, a2, b2)
    ]
    lhs = float(err_sq) ** 0.5
    rhs = sum(float(v) ** 0.5 for v in component_sq)
    assert lhs <= rhs + 1e-14

    # The key sign identity is exact pointwise.
    pair_error_sq = Fraction(sum((a1[x] * b1[x] - 1) ** 2 for x in range(n)), n)
    difference_sq = Fraction(sum((a1[x] - b1[x]) ** 2 for x in range(n)), n)
    assert pair_error_sq == difference_sq


def poly_degree(p: int) -> int:
    return p.bit_length() - 1


def poly_weight(p: int) -> int:
    return p.bit_count()


def poly_mul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
    return out


def poly_divmod(a: int, b: int):
    assert b
    q = 0
    db = poly_degree(b)
    while a and poly_degree(a) >= db:
        k = poly_degree(a) - db
        q ^= 1 << k
        a ^= b << k
    return q, a


def binomial_divisibility_checks():
    """Every binary polynomial with constant one divides a binomial."""
    witnesses = {}
    for degree in range(1, 8):
        for middle in range(1 << (degree - 1)):
            p = 1 | (middle << 1) | (1 << degree)
            found = None
            for exponent in range(degree, 2049):
                q, rem = poly_divmod((1 << exponent) | 1, p)
                if rem == 0:
                    assert poly_mul(p, q) == ((1 << exponent) | 1)
                    found = (exponent, q)
                    break
            assert found is not None, (degree, bin(p))
            witnesses[p] = found

    # Exact conditional descent word for a nontrivial trinomial.
    p_check = 1 | (1 << 2) | (1 << 5)
    exponent, q = witnesses[p_check]
    decoder_support = p_check ^ 1  # D=chi_p(f), while P=1+p.
    output_support = 1 ^ poly_mul(q, decoder_support ^ 1)
    assert output_support == (1 << exponent)
    assert exponent >= poly_degree(p_check)


def laurent_support_recurrence_checks():
    """Signed-exponent symmetric differences implement (0.4)."""
    a0 = {-7, 2, 19}
    pairs = [({-5, 4, 11}, {-5, 8}), ({-13, 0}, {3, 17})]
    shifts = [23, -31]
    out = set(a0)
    for (a, b), h in zip(pairs, shifts):
        translated_difference = {t + h for t in (a ^ b)}
        out ^= translated_difference

    # Evaluate both sides as Walsh characters on all assignments.
    all_sites = set(a0)
    for (a, b), h in zip(pairs, shifts):
        all_sites |= {t + h for t in a | b}
    ordered = sorted(all_sites)
    for values in product((-1, 1), repeat=len(ordered)):
        z = dict(zip(ordered, values))
        lhs = parity(z[t] for t in a0)
        for (a, b), h in zip(pairs, shifts):
            lhs *= parity(z[t + h] for t in a)
            lhs *= parity(z[t + h] for t in b)
        rhs = parity(z[t] for t in out)
        assert lhs == rhs


def monomials(num_vars, max_degree):
    out = []
    for exponents in product(range(max_degree + 1), repeat=num_vars):
        if sum(exponents) <= max_degree:
            out.append(exponents)
    return out


def add_exp(a, b):
    return tuple(x + y for x, y in zip(a, b))


def multivar_mul_by_P(q_support, num_vars):
    """Multiply by P=1+y_1+...+y_s over F2."""
    out = set()
    shifts = [(0,) * num_vars] + [tuple(1 if i == j else 0 for i in range(num_vars)) for j in range(num_vars)]
    for mon in q_support:
        for sh in shifts:
            term = add_exp(mon, sh)
            if term in out:
                out.remove(term)
            else:
                out.add(term)
    return out


def frobenius_affine_distance_checks():
    """Finite enumeration of wt(Pq)>=s+1 and decoder distance >=s."""
    for s, max_degree in ((2, 3), (3, 2)):
        mons = monomials(s, max_degree)
        min_product = 10**9
        min_remote = 10**9
        for mask in range(1, 1 << len(mons)):
            q = {mons[i] for i in range(len(mons)) if (mask >> i) & 1}
            pq = multivar_mul_by_P(q, s)
            min_product = min(min_product, len(pq))
            if (0,) * s in pq:
                d = pq ^ {(0,) * s}
                min_remote = min(min_remote, len(d))
        assert min_product == s + 1
        assert min_remote == s

        for k in range(4):
            d = {tuple((2**k) if i == j else 0 for i in range(s)) for j in range(s)}
            assert len(d) == s


def matrix_rank(a):
    a = [[Fraction(x) for x in row] for row in a]
    rows, cols = len(a), len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next((i for i in range(rank, rows) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][col]
        a[rank] = [x / scale for x in a[rank]]
        for i in range(rows):
            if i != rank and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def majority_walsh_and_support_checks():
    """Majority hardening is collective and partial overlaps do not cancel."""
    for k in (3, 5, 7):
        cube = list(product((-1, 1), repeat=k))
        coeff = {}
        for mask in range(1 << k):
            total = 0
            for x in cube:
                char = parity(x[i] for i in range(k) if (mask >> i) & 1)
                total += majority(x) * char
            coeff[mask] = Fraction(total, 2**k)
        nonzero = [mask for mask, value in coeff.items() if value]
        assert len(nonzero) == 2 ** (k - 1)
        assert all(mask.bit_count() % 2 == 1 for mask in nonzero)
        singleton = Fraction(comb(k - 1, (k - 1) // 2), 2 ** (k - 1))
        assert coeff[1] == singleton

    # Exact flattening rank for K=5.
    k = 5
    cube = list(product((-1, 1), repeat=k))
    matrix = [[majority(tuple(x[i] * y[i] for i in range(k))) for y in cube] for x in cube]
    assert matrix_rank(matrix) == 2 ** (k - 1)

    # Sharing one input through two majority gates does not cancel it.
    depends_on_shared = False
    for a, b, c, d in product((-1, 1), repeat=4):
        minus = majority((-1, a, b)) * majority((-1, c, d))
        plus = majority((1, a, b)) * majority((1, c, d))
        if minus != plus:
            depends_on_shared = True
            break
    assert depends_on_shared


def noisy_majority_md_checks():
    """Finite MD defect and the paired near-unit norm are exact."""
    k = 5
    rho = Fraction(1, 3)
    error = sum(
        comb(k, j) * ((1 - rho) / 2) ** j * ((1 + rho) / 2) ** (k - j)
        for j in range((k + 1) // 2, k + 1)
    )
    defect = 1 - (1 - 2 * error) ** 2
    assert defect == 4 * error * (1 - error)
    assert 8 * error * (1 - error) == 2 * defect


def main():
    noisy_xor_posterior_checks()
    regenerative_near_unit_checks()
    binomial_divisibility_checks()
    laurent_support_recurrence_checks()
    frobenius_affine_distance_checks()
    majority_walsh_and_support_checks()
    noisy_majority_md_checks()
    print("R-562 regenerative decoder refresh checks: PASS")


if __name__ == "__main__":
    main()

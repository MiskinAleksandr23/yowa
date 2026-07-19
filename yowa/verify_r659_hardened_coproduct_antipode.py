#!/usr/bin/env python3
"""Exact finite checks for hardened_coproduct_antipode_r659.md.

The checks use only the Python standard library and exact ``Fraction``
arithmetic.  They cover:

* noisy parity at every tested finite arity, including all proper faces;
* equivalence (not singularity) of fixed finite strict-soft replica laws;
* fresh-noise coassociativity/mediality and tree attenuation;
* conditional-iid posterior hardening at finite replica number;
* synchronized hidden-noise return versus independent Markov composition;
* the Gram multiplier A=C^*C and the positive-counit obstruction;
* an unattained norm-one product channel;
* finite compact-group convolution channels and their antipode identity;
* the ordinary counit at the hard noise law nu=delta_0;
* a medial Latin quasigroup with no two-sided identity;
* a balanced perfect secret whose support contains no Latin square;
* diagonal/product index-coupling total variation and cyclic-shift return.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb


SIGNS = (-1, 1)


def marginal(law, coordinates):
    out = defaultdict(Fraction)
    for point, mass in law.items():
        out[tuple(point[i] for i in coordinates)] += mass
    return dict(out)


def total_variation(p, q):
    keys = set(p) | set(q)
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in keys) / 2


def check_noisy_parity_all_arities():
    rho = Fraction(1, 2)
    for s in range(2, 7):
        r = s + 1
        law = {
            x: Fraction(1, 2**r) * (1 + rho * product_sign(x))
            for x in product(SIGNS, repeat=r)
        }
        assert sum(law.values(), Fraction()) == 1
        assert min(law.values()) > 0

        # Every proper coordinate marginal is the corresponding fair product.
        for size in range(r):
            for coordinates in combinations(range(r), size):
                expected = {
                    point: Fraction(1, 2**size)
                    for point in product(SIGNS, repeat=size)
                }
                assert marginal(law, coordinates) == expected

        # C chi(y)=E[X_0|Y=y]=rho*product(y).
        for y in product(SIGNS, repeat=s):
            denominator = sum(law[(x,) + y] for x in SIGNS)
            numerator = sum(x * law[(x,) + y] for x in SIGNS)
            assert numerator / denominator == rho * product_sign(y)

        # Applying C at every node at depth d produces rho^N_d.
        exponent = 0
        for depth in range(1, 6):
            exponent += s ** (depth - 1)
            assert exponent == (s**depth - 1) // (s - 1)
            assert abs(rho**exponent) < 1


def check_finite_strict_soft_equivalence():
    """A fixed finite strict-soft star is equivalent to product measure.

    The singular empirical-law separation occurs on the countable replica
    product, not at any fixed finite replica number.
    """

    rho = Fraction(1, 2)
    s = 2
    rows = tuple(product(SIGNS, repeat=s))

    def kernel(root, row):
        return Fraction(1, 2**s) * (1 + rho * root * product_sign(row))

    for k in range(1, 5):
        p_k = {}
        q_k = {}
        for row_tuple in product(rows, repeat=k):
            p_mass = sum(
                Fraction(1, 2)
                * product_fraction(kernel(root, row) for row in row_tuple)
                for root in SIGNS
            )
            q_mass = Fraction(1, len(rows) ** k)
            p_k[row_tuple] = p_mass
            q_k[row_tuple] = q_mass
        assert sum(p_k.values(), Fraction()) == 1
        assert sum(q_k.values(), Fraction()) == 1
        assert set(p_k) == set(q_k)
        assert all(p_k[x] > 0 and q_k[x] > 0 for x in p_k)


def product_fraction(values):
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def product_sign(values):
    ans = 1
    for value in values:
        ans *= value
    return ans


def noise_law(rho):
    return {1: (1 + rho) / 2, -1: (1 - rho) / 2}


def check_fresh_noise_coassociativity_and_mediality():
    rho = Fraction(1, 3)
    nu = noise_law(rho)

    # Binary stochastic multiplication is x*y=E*x*y.  Both bracketings of
    # three inputs use two independent noises and have the same law.
    for a, b, c in product(SIGNS, repeat=3):
        left = defaultdict(Fraction)
        right = defaultdict(Fraction)
        for e0, e1 in product(SIGNS, repeat=2):
            mass = nu[e0] * nu[e1]
            left[e0 * (e1 * a * b) * c] += mass
            right[e0 * a * (e1 * b * c)] += mass
        assert dict(left) == dict(right)

    # The row-first and column-first four-input laws use three fresh noises.
    for a, b, c, d in product(SIGNS, repeat=4):
        row = defaultdict(Fraction)
        column = defaultdict(Fraction)
        for e0, e1, e2 in product(SIGNS, repeat=3):
            mass = nu[e0] * nu[e1] * nu[e2]
            row[e0 * (e1 * a * b) * (e2 * c * d)] += mass
            column[e0 * (e1 * a * c) * (e2 * b * d)] += mass
        assert dict(row) == dict(column)


def bsc_posterior_energy(rho, k):
    """E[E[S|Z_1,...,Z_k]^2] for k BSC observations of a fair sign."""

    p = (1 + rho) / 2
    q = (1 - rho) / 2
    answer = Fraction()
    for plus in range(k + 1):
        # Likelihood of one particular pattern with ``plus`` + signs.
        like_pos = p**plus * q ** (k - plus)
        like_neg = q**plus * p ** (k - plus)
        pattern_mass = (like_pos + like_neg) / 2
        posterior_mean = (like_pos - like_neg) / (like_pos + like_neg)
        answer += comb(k, plus) * pattern_mass * posterior_mean**2
    return answer


def check_conditional_iid_hardening():
    rho = Fraction(1, 2)
    previous = Fraction()
    for k in range(1, 36):
        exact = bsc_posterior_energy(rho, k)
        # Squared form of the R-656 spectral-band linear-statistic bound.
        lower = Fraction(k) * rho**2 / (1 + (k - 1) * rho**2)
        assert lower <= exact < 1
        assert exact >= previous
        previous = exact
    assert previous > Fraction(99, 100)


def check_synchronized_environment_return():
    rho = Fraction(1, 2)
    nu = noise_law(rho)

    # A same-environment forward/inverse catalogue returns S exactly.
    sync = defaultdict(Fraction)
    independent = defaultdict(Fraction)
    for s, e, e_prime in product(SIGNS, repeat=3):
        base = Fraction(1, 2) * nu[e]
        z = s * e
        sync[(s, z * e)] += base * nu[e_prime]  # e_prime is unused.
        independent[(s, z * e_prime)] += base * nu[e_prime]
    diagonal = {(s, s): Fraction(1, 2) for s in SIGNS}
    assert dict(sync) == diagonal

    # Independent environments leave the BSC multiplier rho^2.
    correlation = sum(mass * x * y for (x, y), mass in independent.items())
    assert correlation == rho**2
    assert total_variation(diagonal, independent) == (1 - rho**2) / 2

    # Full s-role parity has deterministic divisions only when E is retained.
    for arity in range(2, 7):
        for y in product(SIGNS, repeat=arity):
            for e in SIGNS:
                x = e * product_sign(y)
                for i in range(arity):
                    returned = e * x * product_sign(y[:i] + y[i + 1 :])
                    assert returned == y[i]

    # On the sign character C has multiplier rho and A=C^*C has rho^2.
    assert rho * rho == Fraction(1, 4)
    assert rho * rho < 1

    # A positive state epsilon has |epsilon(chi)|<=1, so the binary counit
    # equation rho*epsilon(chi)=1 is impossible in the strict-soft case.
    assert abs(Fraction(1, rho)) > 1


def check_unattained_norm_one():
    # Coordinate Walsh multipliers approach one but none equals one.
    rhos = [Fraction(n + 1, n + 2) for n in range(1, 80)]
    assert all(0 < rho < 1 for rho in rhos)
    for cutoff in range(1, len(rhos) + 1):
        assert max(rhos[:cutoff]) == rhos[cutoff - 1] < 1
    assert 1 - rhos[-1] < Fraction(1, 80)

    # Every nonempty finite Walsh character is still contracted strictly.
    for indices in ((0,), (1, 3), (2, 5, 8), (20, 40, 60)):
        coefficient = Fraction(1)
        for index in indices:
            coefficient *= rhos[index]
        assert coefficient < 1

    # For each fixed finite replica count the coordinate posterior norm is
    # still unattained, while the supremum over coordinates is one.
    for k in (1, 2, 5):
        energies = [bsc_posterior_energy(rho, k) for rho in rhos]
        assert all(energy < 1 for energy in energies)
        assert energies == sorted(energies)


def compact_convolution_law(q, s, nu):
    law = defaultdict(Fraction)
    for ys in product(range(q), repeat=s):
        for e, noise_mass in enumerate(nu):
            x = (sum(ys) + e) % q
            law[(x,) + ys] += Fraction(1, q**s) * noise_mass
    return dict(law)


def check_compact_group_convolution():
    q = 3
    nu = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    for s in range(2, 5):
        law = compact_convolution_law(q, s, nu)
        r = s + 1
        assert sum(law.values(), Fraction()) == 1
        for size in range(r):
            for coordinates in combinations(range(r), size):
                expected = {
                    point: Fraction(1, q**size)
                    for point in product(range(q), repeat=size)
                }
                assert marginal(law, coordinates) == expected

    # Fresh-noise coassociativity on Z/3Z is literal convolution.
    for a, b, c in product(range(q), repeat=3):
        left = defaultdict(Fraction)
        right = defaultdict(Fraction)
        for e0, e1 in product(range(q), repeat=2):
            mass = nu[e0] * nu[e1]
            left[(a + b + c + e0 + e1) % q] += mass
            right[(a + b + c + e1 + e0) % q] += mass
        assert dict(left) == dict(right)

    # The soft antipode identity on all functions:
    # C_nu f(-x,x)=int f(e)dnu(e).  It is not a counit identity.
    f = (Fraction(2), Fraction(-3), Fraction(5, 2))
    noise_expectation = sum(nu[e] * f[e] for e in range(q))
    for x in range(q):
        value = sum(
            nu[e] * f[(e - x + x) % q]
            for e in range(q)
        )
        assert value == noise_expectation

    # Full support of nu makes sigma*nu full support for every nonzero
    # probability sigma, so no positive convolution counit can give delta_0.
    for point_mass in range(q):
        convolution = defaultdict(Fraction)
        for e in range(q):
            convolution[(point_mass + e) % q] += nu[e]
        assert len([mass for mass in convolution.values() if mass > 0]) == q


def check_hard_point_noise_counits():
    q = 5
    f = tuple(Fraction(3 * x - 4) for x in range(q))

    # nu=delta_0 gives the ordinary coproduct.  Evaluation at zero is a
    # two-sided counit, and inverse-diagonal multiplication gives f(0).
    def delta_zero(y, z):
        return f[(y + z) % q]

    for z in range(q):
        assert delta_zero(0, z) == f[z]
        assert delta_zero(z, 0) == f[z]
        assert delta_zero((-z) % q, z) == f[0]

    # For translated point noise delta_c, the counit is evaluation at -c.
    # The antipode-shaped noise state is evaluation at c; for q=5,c=1 the
    # two differ because 2c is nonzero.
    c = 1

    def delta_c(y, z):
        return f[(c + y + z) % q]

    for z in range(q):
        assert delta_c((-c) % q, z) == f[z]
        assert delta_c(z, (-c) % q) == f[z]
        assert delta_c((-z) % q, z) == f[c]
    assert any(delta_c(c, z) != f[z] for z in range(q))


def check_finite_quasigroup():
    def star(x, y):
        return (x + 2 * y) % 3

    universe = set(range(3))
    for x in range(3):
        assert {star(x, y) for y in range(3)} == universe
        assert {star(y, x) for y in range(3)} == universe
    for a, b, c, d in product(range(3), repeat=4):
        assert star(star(a, b), star(c, d)) == star(
            star(a, c), star(b, d)
        )
    assert any(
        star(star(a, b), c) != star(a, star(b, c))
        for a, b, c in product(range(3), repeat=3)
    )
    right_identities = [e for e in range(3) if all(star(x, e) == x for x in range(3))]
    left_identities = [e for e in range(3) if all(star(e, x) == x for x in range(3))]
    assert right_identities == [0]
    assert left_identities == []


SECRET_SUPPORT = (
    ((0, 2), (1, 3), (2, 3), (0, 1)),
    ((2, 3), (0, 2), (0, 1), (1, 3)),
    ((0, 1), (1, 3), (0, 2), (2, 3)),
    ((1, 3), (0, 2), (1, 3), (0, 2)),
)


def check_balanced_nonlatin_secret():
    # Every axis line contains two supported points.
    for x, y in product(range(4), repeat=2):
        assert len(SECRET_SUPPORT[x][y]) == 2
    for x, z in product(range(4), repeat=2):
        assert sum(z in SECRET_SUPPORT[x][y] for y in range(4)) == 2
    for y, z in product(range(4), repeat=2):
        assert sum(z in SECRET_SUPPORT[x][y] for x in range(4)) == 2

    # Enumerate supported permutation rows and show no four form a Latin square.
    supported_rows = []
    for x in range(4):
        rows = [
            row
            for row in permutations(range(4))
            if all(row[y] in SECRET_SUPPORT[x][y] for y in range(4))
        ]
        supported_rows.append(rows)
    assert [len(rows) for rows in supported_rows[:3]] == [2, 2, 2]
    latin = []
    for rows in product(*supported_rows):
        if all(len({rows[x][y] for x in range(4)}) == 4 for y in range(4)):
            latin.append(rows)
    assert latin == []

    # Conditional-law signatures distinguish all values of each share, so
    # this is not repaired merely by minimal sufficient compression.
    for role in range(3):
        signatures = []
        for value in range(4):
            signature = []
            for point in product(range(4), repeat=3):
                if point[role] != value:
                    continue
                signature.append(int(point[2] in SECRET_SUPPORT[point[0]][point[1]]))
            signatures.append(tuple(signature))
        assert len(set(signatures)) == 4


def index_coupling(partition, n):
    blocks = sorted(set(partition))
    out = defaultdict(Fraction)
    for labels in product(range(n), repeat=len(blocks)):
        assignment = dict(zip(blocks, labels))
        out[tuple(assignment[b] for b in partition)] += Fraction(1, n ** len(blocks))
    return dict(out)


def check_diagonal_fubini_and_cyclic_return():
    for d in range(2, 6):
        diagonal_partition = tuple(0 for _ in range(d))
        independent_partition = tuple(range(d))
        for n in range(2, 8):
            diagonal = index_coupling(diagonal_partition, n)
            independent = index_coupling(independent_partition, n)
            assert total_variation(diagonal, independent) == 1 - Fraction(n, n**d)

    # On one finite cyclic orbit, common-index inverse/forward averaging is I,
    # while independent averaging over both indices is projection to constants.
    n = 7
    f = tuple(Fraction(x * x - 3 * x + 2) for x in range(n))

    def shift(vector, amount):
        return tuple(vector[(x + amount) % n] for x in range(n))

    common = [shift(shift(f, m), -m) for m in range(n)]
    assert all(vector == f for vector in common)
    independent_average = []
    for x in range(n):
        value = sum(
            shift(shift(f, ell), -m)[x]
            for m, ell in product(range(n), repeat=2)
        ) / n**2
        independent_average.append(value)
    mean = sum(f, Fraction()) / n
    assert independent_average == [mean] * n


def main():
    check_noisy_parity_all_arities()
    check_finite_strict_soft_equivalence()
    check_fresh_noise_coassociativity_and_mediality()
    check_conditional_iid_hardening()
    check_synchronized_environment_return()
    check_unattained_norm_one()
    check_compact_group_convolution()
    check_hard_point_noise_counits()
    check_finite_quasigroup()
    check_balanced_nonlatin_secret()
    check_diagonal_fubini_and_cyclic_return()
    print("R659 hardened coproduct/antipode checks: PASS")


if __name__ == "__main__":
    main()

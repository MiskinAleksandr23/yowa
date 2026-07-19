#!/usr/bin/env python3
"""Finite exact checks for R-690.

The script verifies only the algebraic and finite probability statements
claimed in the report.  It does not treat finite computation as evidence for
the unrestricted multiple-mixing assertion.
"""

from __future__ import annotations

from itertools import combinations, product
from math import exp, isclose
from random import Random


Poly = frozenset[int]


def padd(a: Poly, b: Poly) -> Poly:
    return frozenset(set(a) ^ set(b))


def pshift(a: Poly, n: int) -> Poly:
    return frozenset(x + n for x in a)


def pmul(a: Poly, b: Poly) -> Poly:
    out: set[int] = set()
    for x in a:
        for y in b:
            z = x + y
            if z in out:
                out.remove(z)
            else:
                out.add(z)
    return frozenset(out)


def pnorm(a: Poly) -> Poly:
    assert a
    return pshift(a, -min(a))


def pdivmod(num: Poly, den: Poly) -> tuple[Poly, Poly]:
    """Polynomial division after both inputs have nonnegative exponents."""
    assert den and min(num, default=0) >= 0 and min(den) >= 0
    rem = set(num)
    quot: set[int] = set()
    dd = max(den)
    while rem and max(rem) >= dd:
        q = max(rem) - dd
        quot.add(q)
        for e in den:
            z = e + q
            if z in rem:
                rem.remove(z)
            else:
                rem.add(z)
    return frozenset(quot), frozenset(rem)


def sign_character(bits: tuple[int, ...], support: tuple[int, ...]) -> int:
    ans = 1
    for i in support:
        ans *= bits[i]
    return ans


def all_subchecks(p: Poly) -> list[Poly]:
    xs = sorted(p)
    out: list[Poly] = []
    for k in range(1, len(xs) + 1):
        for sub in combinations(xs, k):
            out.append(frozenset(sub))
    return out


def test_laurent_syzygies() -> None:
    rng = Random(690)
    for _ in range(100):
        a = frozenset(rng.sample(range(-30, 31), 3))
        b = frozenset(rng.sample(range(-30, 31), 4))
        assert pmul(a, b) == pmul(b, a)
        # The two sides of Phi_b Phi_a = Phi_a Phi_b have identical support.
        assert padd(pmul(a, b), pmul(b, a)) == frozenset()


def test_orbit_catalogue_hessian() -> None:
    shapes = [
        frozenset((-11, 0, 17)),
        frozenset((0, 9, 31)),
        frozenset((-7, 4, 28)),
    ]
    r = 3
    reps: set[Poly] = set()
    tops: set[Poly] = set()
    propers: set[Poly] = set()
    for p in shapes:
        tops.add(pnorm(p))
        for a in all_subchecks(p):
            q = pnorm(a)
            reps.add(q)
            if len(a) < r:
                propers.add(q)
    assert tops.isdisjoint(propers)
    reps = set(sorted(reps, key=lambda z: (len(z), sorted(z))))
    # Integrated fair covariance: sum_n 1[A = u^n B].  With normalized
    # representatives this is exactly the identity matrix.
    for a in reps:
        for b in reps:
            possible = range(min(a) - max(b) - 2, max(a) - min(b) + 3)
            count = sum(1 for n in possible if a == pshift(b, n))
            assert count == int(a == b)
        for n in range(-8, 9):
            if n:
                assert a != pshift(a, n)


def pure_top_law(r: int, rho: float) -> dict[tuple[int, ...], float]:
    law: dict[tuple[int, ...], float] = {}
    for x in product((-1, 1), repeat=r):
        top = 1
        for z in x:
            top *= z
        law[x] = (1.0 + rho * top) / (2**r)
    return law


def moment(law: dict[tuple[int, ...], float], support: tuple[int, ...]) -> float:
    return sum(p * sign_character(x, support) for x, p in law.items())


def test_pure_top_fourier_inversion() -> None:
    for r in range(3, 8):
        for rho in (-0.91, -0.2, 0.0, 0.37, 0.93):
            law = pure_top_law(r, rho)
            assert isclose(sum(law.values()), 1.0, abs_tol=1e-12)
            assert min(law.values()) >= -1e-14
            for k in range(1, r + 1):
                for s in combinations(range(r), k):
                    want = rho if k == r else 0.0
                    assert isclose(moment(law, s), want, abs_tol=1e-12)


def even_parity_gibbs(k: int, theta: float) -> dict[tuple[int, ...], float]:
    weights: dict[tuple[int, ...], float] = {}
    for z in product((-1, 1), repeat=k):
        parity = 1
        for x in z:
            parity *= x
        if parity == 1:
            weights[z] = exp(theta * sum(z))
    total = sum(weights.values())
    return {z: w / total for z, w in weights.items()}


def common_mean(law: dict[tuple[int, ...], float]) -> float:
    k = len(next(iter(law)))
    vals = [sum(p * z[i] for z, p in law.items()) for i in range(k)]
    assert max(vals) - min(vals) < 1e-12
    return vals[0]


def commutator_law(k: int, rho: float) -> dict[tuple[int, ...], float]:
    lo, hi = -30.0, 30.0
    for _ in range(120):
        mid = (lo + hi) / 2.0
        if common_mean(even_parity_gibbs(k, mid)) < rho:
            lo = mid
        else:
            hi = mid
    return even_parity_gibbs(k, (lo + hi) / 2.0)


def test_commutator_all_soft_means() -> None:
    for r in (3, 4, 7):
        k = 2 * r
        for rho in (-0.97, -0.41, 0.0, 0.23, 0.96):
            law = commutator_law(k, rho)
            assert isclose(common_mean(law), rho, abs_tol=2e-11)
            for z in law:
                parity = 1
                for x in z:
                    parity *= x
                assert parity == 1


def single_certificate_counterlaw(k: int, a: float) -> dict[tuple[int, ...], float]:
    assert k >= 2 and 0.0 <= a <= 1.0 - 1.0 / k + 1e-14
    a0 = 1.0 - 1.0 / k
    lam = a / a0
    states = list(product((-1, 1), repeat=k))
    law = {z: (1.0 - lam) / (2**k) for z in states}
    plus = (1,) * k
    law[plus] += lam / 2.0
    for i in range(k):
        z = [1] * k
        z[i] = -1
        law[tuple(z)] += lam / (2.0 * k)
    return law


def test_optimal_single_certificate() -> None:
    for k in range(2, 10):
        for frac in (0.0, 0.13, 0.7, 1.0):
            a = frac * (1.0 - 1.0 / k)
            law = single_certificate_counterlaw(k, a)
            assert isclose(sum(law.values()), 1.0, abs_tol=1e-12)
            means = [sum(p * z[i] for z, p in law.items()) for i in range(k)]
            assert all(isclose(x, a, abs_tol=1e-12) for x in means)
            parity_mean = 0.0
            for z, p in law.items():
                parity = 1
                for x in z:
                    parity *= x
                parity_mean += p * parity
            assert isclose(parity_mean, 0.0, abs_tol=1e-12)


def path_code_words(j_paths: int, k: int) -> list[tuple[int, ...]]:
    words: list[tuple[int, ...]] = []
    for y in product((0, 1), repeat=j_paths * k):
        parities = [sum(y[j * k : (j + 1) * k]) % 2 for j in range(j_paths)]
        if len(set(parities)) == 1:
            words.append(y)
    return words


def multi_path_counterlaw(j_paths: int, k: int, a: float) -> dict[tuple[int, ...], float]:
    words = path_code_words(j_paths, k)
    a0 = 1.0 - 1.0 / k
    lam = a / a0
    law = {y: (1.0 - lam) / len(words) for y in words}
    zero = (0,) * (j_paths * k)
    law[zero] += lam / 2.0
    # Conditional on logical one, put exactly one error in every path.
    choices = list(product(range(k), repeat=j_paths))
    for choice in choices:
        y = [0] * (j_paths * k)
        for j, loc in enumerate(choice):
            y[j * k + loc] = 1
        law[tuple(y)] += lam / (2.0 * len(choices))
    return law


def test_many_alternative_paths() -> None:
    for j_paths, k in ((2, 3), (3, 3), (4, 2)):
        for frac in (0.0, 0.4, 1.0):
            a = frac * (1.0 - 1.0 / k)
            law = multi_path_counterlaw(j_paths, k, a)
            assert isclose(sum(law.values()), 1.0, abs_tol=1e-12)
            e = j_paths * k
            means = []
            logical = 0.0
            for i in range(e):
                means.append(sum(p * (1 - 2 * y[i]) for y, p in law.items()))
            for y, p in law.items():
                pars = [sum(y[j * k : (j + 1) * k]) % 2 for j in range(j_paths)]
                assert len(set(pars)) == 1
                logical += p * (1 - 2 * pars[0])
            assert all(isclose(x, a, abs_tol=2e-12) for x in means)
            assert isclose(logical, 0.0, abs_tol=2e-12)
            # Exact code distance: one error in each of J paths.
            d = min(sum(y) for y in path_code_words(j_paths, k) if sum(y[:k]) % 2)
            assert d == j_paths
            assert isclose(d / e, 1.0 / k)


def test_growing_catalogue_degree_bound() -> None:
    rng = Random(691)
    for r in (3, 4, 6):
        for m_types in (1, 3, 9):
            for k in (5, 11):
                shapes: list[set[int]] = []
                for _ in range(m_types):
                    shapes.append(set(rng.sample(range(-40, 41), r)))
                translations = [set(range(k)) for _ in range(m_types)]
                # Search every coordinate which can be incident to a check.
                coords = set()
                for s, qs in zip(shapes, translations):
                    coords.update(a + q for a in s for q in qs)
                max_degree = 0
                for v in coords:
                    degree = 0
                    for s, qs in zip(shapes, translations):
                        degree += sum(1 for a in s if v - a in qs)
                    max_degree = max(max_degree, degree)
                assert max_degree <= r * m_types
                assert max_degree / (m_types * k) <= r / k + 1e-15


def test_anchored_star_compiler() -> None:
    for r, m_types in ((3, 3), (3, 4), (4, 3)):
        petals: list[tuple[int, ...]] = []
        cursor = 1
        for _ in range(m_types):
            petals.append(tuple(range(cursor, cursor + r - 1)))
            cursor += r - 1
        rows = [(0,) + a for a in petals]
        v_size = cursor
        for rho in (-0.83, -0.2, 0.0, 0.37, 0.91):
            law: dict[tuple[int, ...], float] = {}
            for x in product((-1, 1), repeat=v_size):
                density = 1.0
                for row in rows:
                    density *= 1.0 + rho * sign_character(x, row)
                law[x] = density / (2**v_size)
            assert min(law.values()) >= -1e-14
            assert isclose(sum(law.values()), 1.0, abs_tol=2e-11)
            # Every row is pure top.
            for row in rows:
                for k in range(1, r + 1):
                    for sub in combinations(row, k):
                        got = sum(p * sign_character(x, sub) for x, p in law.items())
                        want = rho if k == r else 0.0
                        assert isclose(got, want, abs_tol=3e-11)
            # Syndrome signs are iid: all subset moments are rho^|J|.
            for k in range(1, m_types + 1):
                for js in combinations(range(m_types), k):
                    got = 0.0
                    for x, p in law.items():
                        z = 1
                        for j in js:
                            z *= sign_character(x, rows[j])
                        got += p * z
                    assert isclose(got, rho**k, abs_tol=4e-11)
            anchor_mean = sum(p * x[0] for x, p in law.items())
            assert isclose(anchor_mean, 0.0, abs_tol=3e-11)
            for i, j in combinations(range(m_types), 2):
                pred_corr = sum(
                    p
                    * sign_character(x, petals[i])
                    * sign_character(x, petals[j])
                    for x, p in law.items()
                )
                assert isclose(pred_corr, rho * rho, abs_tol=4e-11)


def test_superlacunary_binomial_costs() -> None:
    # The exact R-433 quotients for N=2^k.
    for k in range(1, 5):
        n = 2**k
        p = frozenset((0, n, n * n))
        lag = n * (n * n - 1)
        q, rem = pdivmod(frozenset((0, lag)), p)
        assert not rem
        assert pmul(p, q) == frozenset((0, lag))
        assert len(q) == 3**k - 1
        assert all(j * n in q for j in range(n))
        assert len(q) >= n

    # Four-term product-binomial family: quotient weight pq.
    for p_exp, q_exp in ((3, 5), (5, 7), (5, 9)):
        assert p_exp % 2 and q_exp % 2
        shape = pmul(frozenset((0, p_exp)), frozenset((0, q_exp)))
        q1 = frozenset(p_exp * i for i in range(q_exp))
        q2 = frozenset(q_exp * j for j in range(p_exp))
        quot = pmul(q1, q2)
        assert len(quot) == p_exp * q_exp
        assert pmul(shape, quot) == frozenset((0, 2 * p_exp * q_exp))


def test_frobenius_cross_scale() -> None:
    d = frozenset((0, 1, 2))
    for m in range(1, 7):
        n = 2**m
        p = frozenset((0, n, 2 * n))
        p_next = frozenset((0, 2 * n, 4 * n))
        assert pmul(p, p) == p_next
        assert pmul(frozenset((0, n)), p) == frozenset((0, 3 * n))
        # d^(2^m) is the same Frobenius dilation.
        z = d
        for _ in range(m):
            z = pmul(z, z)
        assert z == p


def main() -> None:
    test_laurent_syzygies()
    test_orbit_catalogue_hessian()
    test_pure_top_fourier_inversion()
    test_commutator_all_soft_means()
    test_optimal_single_certificate()
    test_many_alternative_paths()
    test_growing_catalogue_degree_bound()
    test_anchored_star_compiler()
    test_superlacunary_binomial_costs()
    test_frobenius_cross_scale()
    print("R690 robust syndrome consistency checks: PASS")


if __name__ == "__main__":
    main()

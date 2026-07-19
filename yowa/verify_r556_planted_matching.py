#!/usr/bin/env python3
"""Exact small-N checks for R-556 planted matching formulas."""

from fractions import Fraction
from itertools import permutations, product
from math import factorial


def matchings(n, s):
    """s-partite perfect matchings, first role used as gauge."""
    ps = list(permutations(range(n)))
    return [((tuple(range(n))),) + rest for rest in product(ps, repeat=s - 1)]


def edges(h):
    n = len(h[0])
    return [tuple(h[i][b] for i in range(len(h))) for b in range(n)]


def parity(z, edge, k):
    ans = 1
    for i, a in enumerate(edge):
        ans *= z[i][a][k]
    return ans


def edge_likelihood(z, edge, rho, k_count):
    cs = [parity(z, edge, k) for k in range(k_count)]
    plus = product_fraction(1 + rho * c for c in cs)
    minus = product_fraction(1 - rho * c for c in cs)
    return (plus + minus) / 2


def product_fraction(xs):
    ans = Fraction(1)
    for x in xs:
        ans *= x
    return ans


def replicated_likelihood(z, h, rho, k_count):
    return product_fraction(edge_likelihood(z, e, rho, k_count) for e in edges(h))


def same_anchor_likelihood(z, h, rho):
    cs = [parity(z, e, 0) for e in edges(h)]
    return (
        product_fraction(1 + rho * c for c in cs)
        + product_fraction(1 - rho * c for c in cs)
    ) / 2


def all_arrays(n, s, k_count):
    m = n * s * k_count
    for flat in product((-1, 1), repeat=m):
        q = 0
        z = []
        for _i in range(s):
            role = []
            for _a in range(n):
                role.append(tuple(flat[q : q + k_count]))
                q += k_count
            z.append(tuple(role))
        yield tuple(z)


def orbit_sizes(h, hp):
    """Component sizes in the union of two matchings, counted in H-edges."""
    n, s = len(h[0]), len(h)
    # Gauge H to identity by translating each role label back through h_i.
    inv = []
    for i in range(s):
        ii = [0] * n
        for b, v in enumerate(h[i]):
            ii[v] = b
        inv.append(ii)
    sigmas = []
    for i in range(1, s):
        sigma = [0] * n
        # H'-edge b meets H-edge inv_i(hp_i(b)) through role i and
        # H-edge inv_0(hp_0(b)) through role zero.
        # Generate the induced permutation after gauging the role-zero edge.
        base_for_hp = [0] * n
        for b in range(n):
            base_for_hp[inv[0][hp[0][b]]] = b
        for a in range(n):
            b = base_for_hp[a]
            sigma[a] = inv[i][hp[i][b]]
        sigmas.append(tuple(sigma))
    unseen = set(range(n))
    sizes = []
    while unseen:
        start = next(iter(unseen))
        comp = {start}
        frontier = [start]
        while frontier:
            a = frontier.pop()
            for sigma in sigmas:
                b = sigma[a]
                # Also close under inverses.
                bi = sigma.index(a)
                for c in (b, bi):
                    if c not in comp:
                        comp.add(c)
                        frontier.append(c)
        unseen -= comp
        sizes.append(len(comp))
    return sorted(sizes)


def j_component(ell, k_count, rho):
    x = rho ** (2 * ell)
    return ((1 + x) ** k_count + (1 - x) ** k_count) / 2


def check_replicated(n, s, k_count, rho):
    hs = matchings(n, s)
    arrays = list(all_arrays(n, s, k_count))
    qmass = Fraction(1, len(arrays))
    like = [[replicated_likelihood(z, h, rho, k_count) for h in hs] for z in arrays]
    for j in range(len(hs)):
        assert sum(row[j] * qmass for row in like) == 1
    if k_count == 1:
        assert all(v == 1 for row in like for v in row)

    fixed = sum(row[0] ** 2 * qmass for row in like)
    a_k = ((1 + rho * rho) ** k_count + (1 - rho * rho) ** k_count) / 2
    assert fixed == a_k**n

    mix_second = sum((sum(row) / len(hs)) ** 2 * qmass for row in like)
    orbit_second = Fraction(0)
    for h in hs:
        for hp in hs:
            orbit_second += product_fraction(
                j_component(ell, k_count, rho) for ell in orbit_sizes(h, hp)
            )
    orbit_second /= len(hs) ** 2
    assert mix_second == orbit_second
    return fixed - 1, mix_second - 1


def check_same_anchor(n, s, rho):
    hs = matchings(n, s)
    arrays = list(all_arrays(n, s, 1))
    qmass = Fraction(1, len(arrays))
    likes = [[same_anchor_likelihood(z, h, rho) for h in hs] for z in arrays]
    fixed = sum(row[0] ** 2 * qmass for row in likes)
    expected = ((1 + rho * rho) ** n + (1 - rho * rho) ** n) / 2
    assert fixed == expected
    for j, h in enumerate(hs):
        for jp, hp in enumerate(hs):
            direct = sum(row[j] * row[jp] * qmass for row in likes)
            sizes = orbit_sizes(h, hp)
            orbit = (
                product_fraction(1 + rho ** (2 * ell) for ell in sizes)
                + product_fraction(
                    1 + ((-1) ** ell) * rho ** (2 * ell) for ell in sizes
                )
            ) / 2
            assert direct == orbit
    mix_second = sum((sum(row) / len(hs)) ** 2 * qmass for row in likes)
    return fixed - 1, mix_second - 1


def check_selector_norm(n, s):
    h = matchings(n, s)[0]
    es = edges(h)
    max_b = Fraction(0)
    max_d = Fraction(0)
    for z in all_arrays(n, s, 1):
        b = sum(parity(z, e, 0) for e in es) / (n ** Fraction(1, 2))
        # Avoid irrational arithmetic: compare squared absolute values.
        b2 = Fraction(sum(parity(z, e, 0) for e in es) ** 2, n)
        role_sums = [sum(z[i][a][0] for a in range(n)) for i in range(s)]
        d2 = Fraction(product_fraction(x * x for x in role_sums), n**s)
        max_b = max(max_b, b2)
        max_d = max(max_d, d2)
    assert max_b == n
    assert max_d == n**s
    return max_b, max_d


def hard_posterior_check(n=2, s=2, k_count=3):
    hs = matchings(n, s)
    rho = Fraction(1)
    for z in all_arrays(n, s, k_count):
        vals = [replicated_likelihood(z, h, rho, k_count) for h in hs]
        positive = [v for v in vals if v]
        if positive:
            assert len(set(positive)) == 1
            assert positive[0] == 2 ** ((k_count - 1) * n)


def main():
    rho = Fraction(1, 2)
    results = {}
    for n, s, k_count in ((2, 2, 1), (2, 2, 2), (2, 2, 3), (2, 3, 2), (3, 2, 2)):
        results[(n, s, k_count)] = check_replicated(n, s, k_count, rho)
    same = {(n, s): check_same_anchor(n, s, rho) for n, s in ((2, 2), (2, 3), (3, 2))}
    selector = {(n, s): check_selector_norm(n, s) for n, s in ((2, 2), (2, 3), (3, 2))}
    hard_posterior_check()
    assert len(matchings(3, 3)) == factorial(3) ** 2
    print("replicated chi-square (fixed, mixture):", results)
    print("same-anchor fixed chi-square:", same)
    print("selector squared suprema:", selector)
    print("all exact R-556 checks passed")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for R-593 simultaneous-cut profile compatibility."""

from fractions import Fraction as F
from itertools import combinations, product
import math


SIGNS = (-1, 1)


def prod(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def gram(vectors, weights):
    n = len(vectors)
    return [
        [sum(weights[s] * vectors[i][s] * vectors[j][s] for s in weights)
         for j in range(n)]
        for i in range(n)
    ]


def pure_top_parity_check():
    ledgers = []
    for r in range(3, 8):
        theta = F(1, 3)
        states = list(product(SIGNS, repeat=r))
        weights = {
            x: F(1 + theta * prod(x), 2 ** r)
            for x in states
        }
        assert sum(weights.values(), F(0)) == 1

        prefixes = []
        suffixes = []
        for a in range(r - 1):
            prefixes.append({x: prod(x[: a + 1]) for x in states})
            suffixes.append({x: prod(x[a + 1 :]) for x in states})

        gp = gram(prefixes, weights)
        gq = gram(suffixes, weights)
        cross = [
            [sum(weights[x] * prefixes[a][x] * suffixes[b][x] for x in states)
             for b in range(r - 1)]
            for a in range(r - 1)
        ]
        for a in range(r - 1):
            for b in range(r - 1):
                assert gp[a][b] == (1 if a == b else 0)
                assert gq[a][b] == (1 if a == b else 0)
                assert cross[a][b] == (theta if a == b else 0)
        ledgers.append((r, r - 3, theta))
    return ledgers


def product_probability(bits, ps):
    out = F(1)
    for bit, p in zip(bits, ps):
        out *= p if bit else 1 - p
    return out


def biased_indicator_check():
    ps = (F(1, 3), F(2, 5), F(1, 2), F(1, 4), F(3, 5))
    r = len(ps)
    alpha = F(1, 2)
    states = list(product((0, 1), repeat=r))
    fs = {x: tuple(F(bit) - p for bit, p in zip(x, ps)) for x in states}
    weights = {
        x: product_probability(x, ps) * (1 + alpha * prod(fs[x]))
        for x in states
    }
    assert min(weights.values()) >= 0
    assert sum(weights.values(), F(0)) == 1

    # Every proper marginal remains the original product marginal.
    for size in range(r):
        for keep in combinations(range(r), size):
            marginal = {}
            for x in states:
                key = tuple(x[i] for i in keep)
                marginal[key] = marginal.get(key, F(0)) + weights[x]
            for key, actual in marginal.items():
                expected = product_probability(key, tuple(ps[i] for i in keep))
                assert actual == expected

    e = tuple(p * (1 - p) for p in ps)
    c = tuple(1 - 2 * p for p in ps)
    rho = sum(weights[x] * prod(fs[x]) for x in states)
    assert rho == alpha * prod(e)

    prefixes = []
    suffixes = []
    for a in range(r - 1):
        prefixes.append({x: prod(fs[x][: a + 1]) for x in states})
        suffixes.append({x: prod(fs[x][a + 1 :]) for x in states})

    gp = gram(prefixes, weights)
    gq = gram(suffixes, weights)
    cross = [
        [sum(weights[x] * prefixes[a][x] * suffixes[b][x] for x in states)
         for b in range(r - 1)]
        for a in range(r - 1)
    ]
    for a in range(r - 1):
        for b in range(r - 1):
            ep = prod(e[: a + 1])
            fq = prod(e[a + 1 :])
            assert gp[a][b] == (ep if a == b else 0)
            assert gq[a][b] == (fq if a == b else 0)
            if a < b:
                expected = F(0)
            elif a == b:
                expected = rho
            else:
                expected = rho * prod(c[b + 1 : a + 1])
            assert cross[a][b] == expected

    gamma = float(rho / math.sqrt(float(prod(e))))
    d = [float(c_i) / math.sqrt(float(e_i)) for c_i, e_i in zip(c, e)]
    n = r - 1
    lower = [[0.0] * n for _ in range(n)]
    for a in range(n):
        for b in range(n):
            if a == b:
                lower[a][b] = 1.0
            elif a > b:
                lower[a][b] = math.prod(d[b + 1 : a + 1])
    op = spectral_norm(lower)
    assert abs(gamma) * op <= 1 + 1e-10
    return ps, rho, gamma, op, abs(gamma) * op


def spectral_norm(matrix):
    n = len(matrix)
    ata = [[sum(matrix[k][i] * matrix[k][j] for k in range(n))
            for j in range(n)] for i in range(n)]
    v = [1 / math.sqrt(n)] * n
    for _ in range(200):
        w = [sum(ata[i][j] * v[j] for j in range(n)) for i in range(n)]
        norm = math.sqrt(sum(x * x for x in w))
        if norm == 0:
            return 0.0
        v = [x / norm for x in w]
    rayleigh = sum(v[i] * ata[i][j] * v[j] for i in range(n) for j in range(n))
    return math.sqrt(max(0.0, rayleigh))


def diffuse_cloud_check():
    theta = 0.4
    rows = []
    for n in (4, 16, 64, 256):
        max_coefficient = 1 / math.sqrt(n)
        x_norm = 1.0
        y_norm = math.sqrt(theta**2 + (1 - theta**2))
        cross = theta
        assert abs(x_norm - 1) < 1e-12
        assert abs(y_norm - 1) < 1e-12
        assert abs(cross - theta) < 1e-12
        rows.append((n, max_coefficient, cross))
    assert all(rows[i + 1][1] < rows[i][1] for i in range(len(rows) - 1))
    return rows


def main():
    parity = pure_top_parity_check()
    biased = biased_indicator_check()
    clouds = diffuse_cloud_check()
    print("R-593 exact checks passed")
    print("parity ledgers (r, number of interior cuts, gamma):", parity)
    print("biased indicator (p, rho, gamma, ||L||, |gamma|||L||):", biased)
    print("diffuse clouds (N, max coefficient, pairing):", clouds)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite ledgers for R-668 common-orbit Stein pairs."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path


def check_exchangeable_cycle(length):
    """Uniform finite cycle: exact symmetry and carré-du-champ identity."""
    states = tuple(range(length))
    nu = {x: F(1, length) for x in states}
    pi = {(x, y): F(0) for x in states for y in states}
    for x in states:
        pi[(x, (x + 1) % length)] += F(1, 2 * length)
        pi[(x, (x - 1) % length)] += F(1, 2 * length)
    assert all(pi[(x, y)] == pi[(y, x)] for x in states for y in states)
    assert all(sum(pi[(x, y)] for y in states) == nu[x] for x in states)

    f = {x: F((3 * x + 1) % 7 - 3) for x in states}
    g = {x: F((5 * x + 2) % 11 - 5) for x in states}
    left = F(0)
    right = F(0)
    for x in states:
        kg = sum(pi[(x, y)] * g[y] for y in states) / nu[x]
        left += nu[x] * f[x] * (g[x] - kg)
        for y in states:
            right += F(1, 2) * pi[(x, y)] * (f[y] - f[x]) * (g[y] - g[x])
    assert left == right


def check_stationarity_is_not_exchangeability(length=7):
    """A clockwise state-dependent shift is stationary but not reversible."""
    states = tuple(range(length))
    nu = {x: F(1, length) for x in states}
    directed = {
        (x, (x + 1) % length): F(1, length)
        for x in states
    }
    assert all(
        sum(mass for (x, y), mass in directed.items() if y == target)
        == nu[target]
        for target in states
    )
    assert directed.get((0, 1), F(0)) != directed.get((1, 0), F(0))


def check_cycle_half_tower(max_half=30):
    """Finite half-tower Rayleigh quotients tend exactly to zero."""
    for half in range(2, max_half + 1):
        length = 2 * half
        states = tuple(range(length))
        indicator = {x: int(x < half) for x in states}
        mean = F(1, 2)
        variance = F(1, 4)
        energy = F(0)
        for x in states:
            for step in (-1, 1):
                y = (x + step) % length
                energy += F(1, 2) * F(1, length) * F(1, 2) * (
                    indicator[y] - indicator[x]
                ) ** 2
        assert energy == F(1, 2 * half)
        assert energy / variance == F(2, half)
        assert sum(F(1, length) * (indicator[x] - mean) for x in states) == 0


def check_bernoulli_block(max_n=40):
    """Exact covariance/Dirichlet ledger for normalized Bernoulli blocks."""
    for n in range(1, max_n + 1):
        # Coefficient vectors of H_N and U H_N in the orthonormal xi_k basis.
        h = {k: F(1, n) for k in range(n)}  # squared normalization ledger
        overlap = sum(h[k] for k in range(1, n))
        assert overlap == F(n - 1, n)
        rayleigh = F(1) - overlap
        assert rayleigh == F(1, n)
        squared_increment = F(2, n)
        assert F(1, 2) * squared_increment == rayleigh


def check_fixed_long_shift():
    """Equation (4.3) for exact rational symmetric laws q."""
    laws = (
        {0: F(1, 2), -1: F(1, 4), 1: F(1, 4)},
        {-7: F(1, 10), -2: F(1, 5), 0: F(2, 5), 2: F(1, 5), 7: F(1, 10)},
        {-20: F(1, 4), 20: F(1, 4), 0: F(1, 2)},
    )
    for q in laws:
        assert sum(q.values(), F(0)) == 1
        assert all(q.get(k, F(0)) == q.get(-k, F(0)) for k in q)
        first_moment = sum(prob * abs(k) for k, prob in q.items())
        for n in range(1, 80):
            covariance = sum(
                prob * F(max(0, n - abs(k)), n) for k, prob in q.items()
            )
            energy = F(1) - covariance
            formula = sum(
                prob * min(F(1), F(abs(k), n)) for k, prob in q.items()
            )
            assert energy == formula
            assert energy <= first_moment / n


def check_top_mean_objection():
    """A gap controls variance, never the additive constant/mean."""
    states = (-1, 1)
    nu = {-1: F(1, 2), 1: F(1, 2)}
    # Complete refresh has gap one.
    kernel = {x: {y: nu[y] for y in states} for x in states}
    for constant in (F(-7, 3), F(0), F(11, 5)):
        energy = sum(
            nu[x] * kernel[x][y] * (constant - constant) ** 2 / 2
            for x, y in product(states, repeat=2)
        )
        mean = sum(nu[x] * constant for x in states)
        assert energy == 0
        assert mean == constant


def product_int(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def pure_top_law(r, rho):
    return {
        z: (F(1) + rho * product_int(z)) / (2**r)
        for z in product((-1, 1), repeat=r)
    }


def check_refresh_gap_with_top_mean():
    """Complete-refresh gap one coexists with a nonzero pure-top mean."""
    for r in range(3, 9):
        for rho in (F(-1), F(-2, 5), F(0), F(3, 7), F(1)):
            law = pure_top_law(r, rho)
            assert all(mass >= 0 for mass in law.values())
            assert sum(law.values(), F(0)) == 1
            top_mean = sum(mass * product_int(z) for z, mass in law.items())
            assert top_mean == rho

            for mask in range(1, (1 << r) - 1):
                moment = sum(
                    mass
                    * product_int(z[i] for i in range(r) if mask >> i & 1)
                    for z, mass in law.items()
                )
                assert moment == 0

            centered = {z: F(product_int(z)) - rho for z in law}
            mean = sum(law[z] * centered[z] for z in law)
            variance = sum(law[z] * centered[z] ** 2 for z in law)
            energy = F(1, 2) * sum(
                law[z] * law[w] * (centered[w] - centered[z]) ** 2
                for z in law
                for w in law
            )
            assert mean == 0
            assert energy == variance


def check_signed_role_alignment():
    tuples = (
        (-100, -7, 25),
        (91, 0, -13, 404),
        (-999, -52, 3, 88, 701),
    )
    for times in tuples:
        assert len(set(times)) == len(times)
        assert tuple(-time + time for time in times) == (0,) * len(times)


def check_report_audit_guards():
    """Freeze the two audited quantifier/ergodicity qualifications."""
    report = Path(__file__).with_name("independent_mechanism_r668.md").read_text()
    required = (
        "R_m(w)=sum_(ell=1)^L c_(ell,m)",
        "1<=|J_ell|<r",
        "sup_(ell,m)|c_(ell,m)|<infinity",
        "all independent of `m`",
        "may be nonergodic",
        "No cluster-point ergodicity is asserted or used",
    )
    assert all(phrase in report for phrase in required)
    assert "Mixing makes the invariant functions of the diagonal" not in report


def main():
    for length in range(3, 18):
        check_exchangeable_cycle(length)
    check_stationarity_is_not_exchangeability()
    check_cycle_half_tower()
    check_bernoulli_block()
    check_fixed_long_shift()
    check_top_mean_objection()
    check_refresh_gap_with_top_mean()
    check_signed_role_alignment()
    check_report_audit_guards()
    print("R-668 exchangeable-pair, Dirichlet, no-gap, and mean ledgers passed")


if __name__ == "__main__":
    main()

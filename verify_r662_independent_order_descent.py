#!/usr/bin/env python3
"""Exact finite checks for R-662 toric overlap identities.

Only integer/Fraction arithmetic is used.  This checks the static stresses,
the complete Walsh ledgers, the collision theorem, and the primitive
finite-state Markov completion.
"""

from fractions import Fraction
from itertools import product
import random


def signs(n):
    return product((-1, 1), repeat=n)


def stress_weight(a, x, y, rho):
    chi = 1
    for z in a:
        chi *= z
    return Fraction(1, 2 ** (len(a) + 2)) * (1 + rho * chi * x + rho * chi * y)


def bethe_weight(a, x, y, rho):
    chi = 1
    for z in a:
        chi *= z
    return Fraction(1, 2 ** (len(a) + 2)) * (1 + rho * chi * x) * (1 + rho * chi * y)


def tau_weight(a, x, y, rho, tau):
    chi = 1
    for z in a:
        chi *= z
    return Fraction(1, 2 ** (len(a) + 2)) * (
        1 + rho * chi * x + rho * chi * y + tau * x * y
    )


def check_stress(r, rho):
    assert r >= 3 and abs(rho) <= Fraction(1, 2)
    rows = []
    for a in signs(r - 1):
        chi = 1
        for z in a:
            chi *= z
        for x, y in signs(2):
            w = stress_weight(a, x, y, rho)
            assert w >= 0
            rows.append((a, x, y, chi, w))
    assert sum(row[-1] for row in rows) == 1
    assert sum(w * chi * x for a, x, y, chi, w in rows) == rho
    assert sum(w * chi * y for a, x, y, chi, w in rows) == rho
    assert sum(w * x * y for a, x, y, chi, w in rows) == 0

    # Every nonempty Walsh coefficient other than the two selected r-faces
    # is zero.
    variables = r + 1
    selected = {(1 << r) - 1, ((1 << (r - 1)) - 1) | (1 << r)}
    coeff = {}
    for mask in range(1, 1 << variables):
        total = Fraction(0)
        for a, x, y, chi, w in rows:
            vals = tuple(a) + (x, y)
            mon = 1
            for i, val in enumerate(vals):
                if mask >> i & 1:
                    mon *= val
            total += w * mon
        coeff[mask] = total
        assert total == (rho if mask in selected else 0)

    # Conditional covariance is exactly -rho^2.
    for a in signs(r - 1):
        cells = {(x, y): stress_weight(a, x, y, rho) for x, y in signs(2)}
        mass = sum(cells.values())
        ex = sum(Fraction(x) * w for (x, y), w in cells.items()) / mass
        ey = sum(Fraction(y) * w for (x, y), w in cells.items()) / mass
        exy = sum(Fraction(x * y) * w for (x, y), w in cells.items()) / mass
        cov = exy - ex * ey
        det = (cells[(1, 1)] * cells[(-1, -1)]
               - cells[(1, -1)] * cells[(-1, 1)]) / (mass * mass)
        assert cov == -rho * rho
        assert cov == 4 * det


def check_bethe(r, rho):
    rows = []
    for a in signs(r - 1):
        chi = 1
        for z in a:
            chi *= z
        for x, y in signs(2):
            w = bethe_weight(a, x, y, rho)
            assert w >= 0
            rows.append((a, x, y, chi, w))
    assert sum(row[-1] for row in rows) == 1
    assert sum(w * chi * x for a, x, y, chi, w in rows) == rho
    assert sum(w * chi * y for a, x, y, chi, w in rows) == rho
    assert sum(w * x * y for a, x, y, chi, w in rows) == rho * rho


def check_tau_family(r, rho, tau):
    rows = []
    for a in signs(r - 1):
        chi = 1
        for z in a:
            chi *= z
        for x, y in signs(2):
            rows.append((a, x, y, chi, tau_weight(a, x, y, rho, tau)))
    feasible = 2 * abs(rho) - 1 <= tau <= 1
    assert all(row[-1] >= 0 for row in rows) == feasible
    if feasible:
        assert sum(row[-1] for row in rows) == 1
        assert sum(w * chi * x for a, x, y, chi, w in rows) == rho
        assert sum(w * chi * y for a, x, y, chi, w in rows) == rho
        assert sum(w * x * y for a, x, y, chi, w in rows) == tau


def check_biased_hoeffding(r):
    # A genuinely biased two-point base: mu(+)=1/5, h(+)=2 and
    # mu(-)=4/5, h(-)=-1/2 have exactly mean zero and L2 norm one.
    mu = {-1: Fraction(4, 5), 1: Fraction(1, 5)}
    h = {-1: Fraction(-1, 2), 1: Fraction(2)}
    assert sum(mu[x] * h[x] for x in (-1, 1)) == 0
    assert sum(mu[x] * h[x] ** 2 for x in (-1, 1)) == 1
    alpha = Fraction(1, 100)
    beta = Fraction(-1, 125)
    tau = Fraction(0)
    rows = []
    for vals in signs(r + 1):
        core, x, y = vals[:r - 1], vals[r - 1], vals[r]
        base = Fraction(1)
        big_h = Fraction(1)
        for z in core:
            base *= mu[z]
            big_h *= h[z]
        base *= mu[x] * mu[y]
        density = 1 + alpha * big_h * h[x] + beta * big_h * h[y] + tau * h[x] * h[y]
        assert density > 0
        rows.append((core, x, y, big_h, base * density))
    assert sum(row[-1] for row in rows) == 1
    assert sum(w * big_h * h[x] for core, x, y, big_h, w in rows) == alpha
    assert sum(w * big_h * h[y] for core, x, y, big_h, w in rows) == beta
    assert sum(w * h[x] * h[y] for core, x, y, big_h, w in rows) == tau


def weak_compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, parts - 1):
            yield (first,) + tail


def conditional_sign_moments(counts):
    """Return E X, E Y, E XY for (++,+-,-+,--) integer cell counts."""
    total = sum(counts)
    assert total > 0
    pp, pm, mp, mm = map(Fraction, counts)
    total = Fraction(total)
    ex = (pp + pm - mp - mm) / total
    ey = (pp - pm + mp - mm) / total
    exy = (pp - pm - mp + mm) / total
    return ex, ey, exy


def check_robust_instance(conditionals, atom_weights, chis, alpha, beta):
    """Check the stronger exact L1 bound (1.8), hence corrected (1.7)."""
    assert Fraction(-1) <= alpha <= Fraction(1)
    assert Fraction(-1) <= beta <= Fraction(1)
    assert sum(atom_weights) == 1
    exy = Fraction(0)
    delta = Fraction(0)
    ell_x = Fraction(0)
    ell_y = Fraction(0)
    for counts, weight, chi in zip(conditionals, atom_weights, chis):
        a, b, conditional_xy = conditional_sign_moments(counts)
        exy += weight * conditional_xy
        delta += weight * abs(conditional_xy - a * b)
        ell_x += weight * abs(a - alpha * chi)
        ell_y += weight * abs(b - beta * chi)
    lhs = abs(alpha * beta)
    rhs_general = abs(exy) + delta + ell_x + abs(alpha) * ell_y
    rhs_box_l1 = abs(exy) + delta + ell_x + ell_y
    assert lhs <= rhs_general <= rhs_box_l1


def check_robust_inequality():
    # The omitted coefficient hypothesis really matters: the old boxed form
    # fails for A trivial, chi=1, X=Y=0, alpha=beta=3.
    alpha = beta = Fraction(3)
    erroneous_lhs = abs(alpha * beta)
    erroneous_rhs = abs(Fraction(0)) + Fraction(0) + abs(alpha) + abs(beta)
    assert erroneous_lhs == 9 and erroneous_rhs == 6
    assert erroneous_lhs > erroneous_rhs
    # The unrestricted general bound (1.8) remains correct in this example.
    assert erroneous_lhs <= abs(alpha) + abs(alpha) * abs(beta)

    # Exhaust every pair of two-atom conditional 2x2 tables with denominator
    # three, and a rational grid of bounded response coefficients.
    tables = tuple(weak_compositions(3, 4))
    grid = tuple(Fraction(i, 2) for i in range(-2, 3))
    for first in tables:
        for second in tables:
            for bounded_alpha in grid:
                for bounded_beta in grid:
                    check_robust_instance(
                        (first, second),
                        (Fraction(1, 2), Fraction(1, 2)),
                        (-1, 1),
                        bounded_alpha,
                        bounded_beta,
                    )

    # Seeded random exact-rational checks add nonuniform A-laws, varying
    # denominators, and coefficients off the preceding half-grid.
    rng = random.Random(662)
    for _ in range(1000):
        atom_count = rng.randint(1, 4)
        raw_weights = [rng.randint(1, 12) for _ in range(atom_count)]
        weight_total = sum(raw_weights)
        atom_weights = tuple(Fraction(w, weight_total) for w in raw_weights)
        conditionals = []
        chis = []
        for _atom in range(atom_count):
            denominator = rng.randint(1, 15)
            cuts = sorted(rng.sample(range(denominator + 3), 3))
            # Stars-and-bars map, allowing zero cells, with exact total.
            bars = (-1,) + tuple(cuts) + (denominator + 3,)
            counts = tuple(bars[i + 1] - bars[i] - 1 for i in range(4))
            assert sum(counts) == denominator
            conditionals.append(counts)
            chis.append(rng.choice((-1, 1)))
        bounded_alpha = Fraction(rng.randint(-20, 20), 20)
        bounded_beta = Fraction(rng.randint(-20, 20), 20)
        check_robust_instance(
            tuple(conditionals), atom_weights, tuple(chis),
            bounded_alpha, bounded_beta,
        )


def overlap_count(shape, d):
    s = set(shape)
    return len(s.intersection({x + d for x in s}))


def check_collision_criterion(max_r=8):
    # Exhaust small normalized subsets and verify: r-1 self-overlap implies AP.
    from itertools import combinations
    for r in range(3, max_r + 1):
        for shape in combinations(range(0, r + 4), r):
            for d in range(1, r + 4):
                if overlap_count(shape, d) == r - 1:
                    assert tuple(shape) == tuple(shape[0] + j * d for j in range(r))
                # Explicit negative-displacement regression.
                assert overlap_count(shape, d) == overlap_count(shape, -d)


def parity_window(z, start, r):
    out = 1
    for i in range(r):
        out *= z[start + i]
    return out


def window_weight(z, r, k, rho):
    assert len(z) == r + k
    return Fraction(1, 2 ** len(z)) * (
        1 + rho * sum(parity_window(z, j, r) for j in range(k + 1))
    )


def marginal_table(r, k, rho):
    n = r + k
    return {z: window_weight(z, r, k, rho) for z in signs(n)}


def check_window_law(r, k, rho):
    assert (k + 1) * abs(rho) < 1
    law = marginal_table(r, k, rho)
    assert all(w > 0 for w in law.values())
    assert sum(law.values()) == 1

    # Full Fourier ledger: exactly the k+1 consecutive r-window characters.
    n = r + k
    selected = {
        sum(1 << (j + i) for i in range(r))
        for j in range(k + 1)
    }
    for mask in range(1, 1 << n):
        coeff = Fraction(0)
        for z, w in law.items():
            mon = 1
            for i, val in enumerate(z):
                if mask >> i & 1:
                    mon *= val
            coeff += w * mon
        assert coeff == (rho if mask in selected else 0)

    # Prefix and suffix (after reindexing) coincide.
    prefix = {}
    suffix = {}
    for z, w in law.items():
        prefix[z[:-1]] = prefix.get(z[:-1], Fraction(0)) + w
        suffix[z[1:]] = suffix.get(z[1:], Fraction(0)) + w
    assert prefix == suffix

    # Canonical de Bruijn transition: rows sum to one and prefix is stationary.
    transitions = {}
    for state, mass in prefix.items():
        row = {}
        for new_bit in (-1, 1):
            block = state + (new_bit,)
            nxt = block[1:]
            prob = law[block] / mass
            assert 0 < prob < 1
            row[nxt] = prob
        assert sum(row.values()) == 1
        transitions[state] = row

    incoming = {state: Fraction(0) for state in prefix}
    for state, row in transitions.items():
        for nxt, prob in row.items():
            incoming[nxt] += prefix[state] * prob
    assert incoming == prefix

    # The state graph is irreducible; an all-plus self-loop makes it primitive.
    start = next(iter(prefix))
    reached = {start}
    frontier = [start]
    while frontier:
        state = frontier.pop()
        for nxt in transitions[state]:
            if nxt not in reached:
                reached.add(nxt)
                frontier.append(nxt)
    assert len(reached) == len(prefix)
    plus = (1,) * (n - 1)
    assert plus in transitions[plus]

    # Every adjacent (r+1)-block marginal is the exact two-face stress.
    for j in range(k):
        local = {}
        for z, w in law.items():
            key = z[j:j + r + 1]
            local[key] = local.get(key, Fraction(0)) + w
        for key, w in local.items():
            core = key[1:r]
            expected = stress_weight(core, key[0], key[r], rho)
            assert w == expected


def check_lane_clock(d):
    # Symbolically verify T_D^D=(R,...,R) for the lane permutation/counter.
    state = tuple((lane, 0) for lane in range(d))
    for _ in range(d):
        first = state[0]
        state = state[1:] + ((first[0], first[1] + 1),)
    assert state == tuple((lane, 1) for lane in range(d))


def main():
    check_robust_inequality()
    for r in range(3, 9):
        for rho in (Fraction(-1, 2), Fraction(-1, 3), Fraction(0),
                    Fraction(1, 5), Fraction(1, 2)):
            check_stress(r, rho)
            check_bethe(r, rho)
        for rho in (Fraction(-2, 5), Fraction(1, 5), Fraction(2, 5)):
            for tau in (2 * abs(rho) - 1, Fraction(0), rho * rho,
                        Fraction(1), 2 * abs(rho) - Fraction(6, 5),
                        Fraction(6, 5)):
                check_tau_family(r, rho, tau)
    for r in (3, 4):
        check_biased_hoeffding(r)
    check_collision_criterion()
    for r in range(3, 7):
        check_window_law(r, 1, Fraction(1, 5))
        check_window_law(r, 2, Fraction(1, 5))
    check_window_law(3, 2, Fraction(-1, 5))
    for d in range(1, 13):
        check_lane_clock(d)
    print("R-662 robust-bound, toric, tau-family, biased-Hoeffding, collision, Markov, and lane checks passed")


if __name__ == "__main__":
    main()

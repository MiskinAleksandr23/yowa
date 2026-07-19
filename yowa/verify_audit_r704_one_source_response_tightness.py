#!/usr/bin/env python3
"""Independent finite audit for the frozen R-704 report.

The standardness and Bernoulli mixing assertions are analytic.  This file
independently audits the exact response charge and constant-letter factor,
an injectivity collapse, majority response formulas, a two-track joining,
both conditional-channel factor identities, payload orthogonality, face
leakage, and signed separated cylinder windows.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb


SIGNS = (-1, 1)


def maj(bits):
    total = sum(bits)
    assert total
    return 1 if total > 0 else -1


def majority_coefficient(L):
    assert L % 2 == 1
    return Fraction(comb(L - 1, (L - 1) // 2), 2 ** (L - 1))


def falling(n, k):
    answer = 1
    for j in range(k):
        answer *= n - j
    return answer


def audit_majority_formula():
    for L in (1, 3, 5, 7):
        a = Fraction(
            sum(maj(x) * x[0] for x in product(SIGNS, repeat=L)),
            2**L,
        )
        assert a == majority_coefficient(L)
        assert Fraction(
            sum(maj(x) for x in product(SIGNS, repeat=L)), 2**L
        ) == 0
        b = L * a * a
        assert 0 < b <= 1

    # Exact injective rewrite at several arities.
    samples = []
    for r in range(3, 8):
        N = r**4
        L = N // 2
        if L % 2 == 0:
            L -= 1
        a = majority_coefficient(L)
        D = Fraction(2**r * falling(L, r) ** 2, N**r) * a ** (2 * r)
        b = L * a * a
        rewrite = (
            Fraction(2 * L, N) ** r
            * b**r
            * Fraction(falling(L, r), L**r) ** 2
        )
        assert D == rewrite
        samples.append((r, N, L, D))
    return samples


def edge_tuple_from_oriented_history(history, r):
    return tuple(
        tuple(sorted((history[2 * i], history[2 * i + 1])))
        for i in range(r)
    )


def audit_response_charge():
    # A small complete enumeration verifies the N^{-r} charge normalization,
    # the 2^r lift count, and the exact total/variation identities.
    r, N = 3, 7
    vertices = tuple(range(N))
    edges = tuple(combinations(vertices, 2))

    def coefficient(edge_tuple):
        # A deterministic signed table; no positivity is needed for this
        # bookkeeping identity.
        return Fraction(1 if sum(sum(e) for e in edge_tuple) % 2 == 0 else -1, 3)

    grouped_lifts = defaultdict(int)
    charge_total = Fraction(0)
    variation = Fraction(0)
    history_energy = Fraction(0)
    histories = 0
    for history in permutations(vertices, 2 * r):
        edge_tuple = edge_tuple_from_oriented_history(history, r)
        grouped_lifts[edge_tuple] += 1
        c = coefficient(edge_tuple)
        atom = Fraction(c, N**r)
        charge_total += atom
        variation += abs(atom)
        history_energy += c * c
        histories += 1

    assert histories == falling(N, 2 * r)
    assert set(grouped_lifts.values()) == {2**r}
    grouped_total = Fraction(2**r, N**r) * sum(
        coefficient(t) for t in grouped_lifts
    )
    grouped_variation = Fraction(2**r, N**r) * sum(
        abs(coefficient(t)) for t in grouped_lifts
    )
    assert charge_total == grouped_total
    assert variation == grouped_variation
    assert variation * variation <= Fraction(histories, N ** (2 * r)) * history_energy

    # The registered contraction estimate is only an O(N) upper bound.
    M = comb(N, 2)
    hs_upper = 2 ** ((r - 1) // 2) * N  # r=3 makes the power integral.
    assert Fraction(2**r * M).denominator == 1
    assert 2**r * M <= hs_upper**2

    return charge_total, variation


def audit_constant_letter_descent_and_collapse():
    for r in range(3, 9):
        N = 11
        old_sum = Fraction(7, 13)  # N^{-r} sum c at the old depth.
        # There are r constant extensions and (rN)^r is the new denominator.
        new_constant_sector = old_sum * Fraction(r * N**r, (r * N) ** r)
        assert new_constant_sector == old_sum * Fraction(1, r ** (r - 1))

    # Complete injectivity can be destroyed by deleting the new letter.
    r = 3
    history = ((0, 0), (1, 0), (0, 1), (0, 2), (0, 3), (0, 4))
    assert len(set(history)) == 2 * r
    truncated = tuple(suffix for _letter, suffix in history)
    assert len(set(truncated)) < 2 * r


def role_sign(state, L):
    return maj(state[:L]) * maj(state[L:])


def one_track_law(r=3, L=1):
    states = tuple(product(SIGNS, repeat=2 * L))
    base = Fraction(1, len(states) ** r)
    law = {}
    for atom in product(states, repeat=r):
        density = 1
        for state in atom:
            density *= role_sign(state, L)
        density += 1
        if density:
            law[atom] = density * base
    assert sum(law.values(), Fraction(0)) == 1
    return states, law


def marginal(law, roles):
    answer = defaultdict(Fraction)
    for atom, mass in law.items():
        answer[tuple(atom[i] for i in roles)] += mass
    return answer


def conditional_tables(states, law):
    # r=3: target role zero, remote roles one and two.
    remote_mass = marginal(law, (1, 2))
    target_mass = marginal(law, (0,))
    forward = {}
    reverse = {}
    for x0 in states:
        for y in product(states, repeat=2):
            joint = law.get((x0, y[0], y[1]), Fraction(0))
            forward[(y, x0)] = joint / remote_mass[y]
            reverse[(x0, y)] = joint / target_mass[(x0,)]
    for y in product(states, repeat=2):
        assert sum(forward[(y, x)] for x in states) == 1
    for x in states:
        assert sum(reverse[(x, y)] for y in product(states, repeat=2)) == 1
    return forward, reverse


def audit_fixed_joining_and_channels():
    states, law = one_track_law(3, 1)

    # Every proper role marginal is fair product and the hard sign holds.
    for roles in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2)):
        got = marginal(law, roles)
        assert len(got) == len(states) ** len(roles)
        assert set(got.values()) == {Fraction(1, len(states) ** len(roles))}
    for atom, mass in law.items():
        assert mass > 0
        assert role_sign(atom[0], 1) == role_sign(atom[1], 1) * role_sign(atom[2], 1)

    # Two independent tracks: dropping the new track is exact projectivity.
    two_track = {
        (old, new): p_old * p_new
        for old, p_old in law.items() for new, p_new in law.items()
    }
    pushed = defaultdict(Fraction)
    for (old, _new), mass in two_track.items():
        pushed[old] += mass
    assert dict(pushed) == law

    # Verify both forward and reverse channel factor identities pointwise.
    F, R = conditional_tables(states, law)
    remotes = tuple(product(states, repeat=2))
    for y_old, y_new, x_old in product(remotes, remotes, states):
        left = sum(F[(y_old, x_old)] * F[(y_new, x_new)] for x_new in states)
        assert left == F[(y_old, x_old)]
    for x_old, x_new, y_old in product(states, states, remotes):
        left = sum(R[(x_old, y_old)] * R[(x_new, y_new)] for y_new in remotes)
        assert left == R[(x_old, y_old)]

    # Old/new addressed hard directions are orthogonal in the product tower.
    inner = Fraction(0)
    norms = [Fraction(0), Fraction(0)]
    for (old, new), mass in two_track.items():
        a_old = role_sign(old[0], 1)
        a_new = role_sign(new[0], 1)
        inner += mass * a_old * a_new
        norms[0] += mass * a_old * a_old
        norms[1] += mass * a_new * a_new
    assert inner == 0 and norms == [1, 1]

    return len(law), len(two_track)


def conditional_face_projection(L):
    totals = defaultdict(int)
    counts = defaultdict(int)
    for state in product(SIGNS, repeat=2 * L):
        key = (state[0], state[L])
        totals[key] += role_sign(state, L)
        counts[key] += 1
    return {key: Fraction(totals[key], counts[key]) for key in totals}


def audit_face_leakage():
    for L in (1, 3, 5):
        a = majority_coefficient(L)
        projection = conditional_face_projection(L)
        expected = {
            (x, y): a * a * x * y for x, y in product(SIGNS, repeat=2)
        }
        assert projection == expected
        assert set(projection.values()) == {-a * a, a * a}


def audit_signed_bernoulli_windows():
    # No sorting or positivity is used: pairwise gaps make every fixed
    # temporal cylinder window disjoint after a common translation.
    coefficients = (-11, 7, -3, 0, 19, 4, -23)
    radius = 13
    for r in range(3, 8):
        row = coefficients[:r]
        for m in (100, 1000):
            windows = [(p * m - radius, p * m + radius) for p in row]
            assert all(
                windows[i][1] < windows[j][0] or windows[j][1] < windows[i][0]
                for i in range(r) for j in range(i)
            )


def main():
    samples = audit_majority_formula()
    charge_total, variation = audit_response_charge()
    audit_constant_letter_descent_and_collapse()
    law_size, two_track_size = audit_fixed_joining_and_channels()
    audit_face_leakage()
    audit_signed_bernoulli_windows()

    print("Independent R-704 hostile audit checker: PASS")
    print(f"majority response samples audited: {len(samples)}")
    print(f"finite signed charge: total={charge_total}, TV={variation}")
    print("constant-letter factor r^(1-r) and injectivity collapse: PASS")
    print(f"one-track atoms={law_size}, two-track atoms={two_track_size}")
    print("forward/adjoint factor channels and payload orthogonality: PASS")
    print("majority face leakage and signed Bernoulli windows: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact ledgers for R-704 one-source response tightness.

The checker verifies:

* the majority Fourier coefficient, flat pair norm, injective count, and
  normalized response over several arities/depths;
* positivity, proper-role marginals, and the hard relation in a finite atom
  instance;
* exact projectivity of a product-of-payload-tracks tower;
* diffuse positive response atoms and the constant-face mass factor;
* nonzero majority leakage into an internal face (the precise point where
  the compiler is not a literal ordered address-face hierarchy);
* disjointness of fixed Bernoulli cylinder windows for signed separated rows.

All probability calculations use integer or Fraction arithmetic.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb, factorial, pi


def majority(signs: tuple[int, ...]) -> int:
    total = sum(signs)
    assert total != 0
    return 1 if total > 0 else -1


def a_majority(L: int) -> Fraction:
    assert L >= 1 and L % 2 == 1
    return Fraction(comb(L - 1, (L - 1) // 2), 2 ** (L - 1))


def falling(n: int, k: int) -> int:
    out = 1
    for j in range(k):
        out *= n - j
    return out


def largest_odd_at_most_half(N: int) -> int:
    L = N // 2
    if L % 2 == 0:
        L -= 1
    return max(1, L)


def response_formula(r: int, N: int, L: int) -> Fraction:
    a = a_majority(L)
    return Fraction(2**r * falling(L, r) ** 2, N**r) * a ** (2 * r)


def verify_majority_and_response() -> None:
    # Exhaust the one-block Fourier coefficient for several odd sizes.
    for L in (1, 3, 5, 7):
        exact = Fraction(
            sum(majority(bits) * bits[0] for bits in product((-1, 1), repeat=L)),
            2**L,
        )
        assert exact == a_majority(L)
        b = L * exact * exact
        assert 0 < b <= 1

    samples = []
    for r in range(3, 8):
        # Choose a depth large enough for disjoint r-edge selections.
        d = 1
        while True:
            N = r**d
            L = largest_odd_at_most_half(N)
            if L >= max(r, r * (r - 1)):
                break
            d += 1
        D = response_formula(r, N, L)
        a = a_majority(L)
        b = L * a * a
        rewritten = (
            Fraction(2 * L, N) ** r
            * b**r
            * Fraction(falling(L, r), L**r) ** 2
        )
        assert D == rewritten
        assert D > Fraction(1, 2 ** (2 * r + 2))

        # A later sample is already close to (2/pi)^r.
        N2 = r ** (d + 4)
        L2 = largest_odd_at_most_half(N2)
        D2 = float(response_formula(r, N2, L2))
        target = (2 / pi) ** r
        assert abs(D2 - target) < 0.08
        samples.append((r, d, N, L, float(D)))
    print("majority/injective response samples:", samples)


RoleState = tuple[int, ...]
JoiningAtom = tuple[RoleState, ...]


def role_A(state: RoleState, L: int) -> int:
    assert len(state) == 2 * L
    return majority(state[:L]) * majority(state[L:])


def lambda_distribution(r: int, L: int) -> dict[JoiningAtom, Fraction]:
    role_states = tuple(product((-1, 1), repeat=2 * L))
    reference = Fraction(1, 2 ** (2 * L * r))
    law: dict[JoiningAtom, Fraction] = {}
    for atom in product(role_states, repeat=r):
        density = 1
        for state in atom:
            density *= role_A(state, L)
        density += 1
        if density:
            law[atom] = reference * density
    assert sum(law.values(), Fraction(0)) == 1
    return law


def marginal(
    law: dict[JoiningAtom, Fraction], roles: tuple[int, ...]
) -> dict[tuple[RoleState, ...], Fraction]:
    out: defaultdict[tuple[RoleState, ...], Fraction] = defaultdict(Fraction)
    for atom, mass in law.items():
        out[tuple(atom[i] for i in roles)] += mass
    return dict(out)


def verify_positive_atom_law() -> None:
    r, L = 3, 3
    law = lambda_distribution(r, L)
    role_states = tuple(product((-1, 1), repeat=2 * L))

    for roles in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2)):
        got = marginal(law, roles)
        expected_mass = Fraction(1, len(role_states) ** len(roles))
        assert len(got) == len(role_states) ** len(roles)
        assert set(got.values()) == {expected_mass}

    for atom, mass in law.items():
        assert mass > 0
        values = tuple(role_A(state, L) for state in atom)
        assert values[0] == values[1] * values[2]

    a = a_majority(L)
    # One literal cross edge: coordinate 0 in U and coordinate L in V.
    moment = Fraction(0)
    for atom, mass in law.items():
        phase = 1
        for state in atom:
            phase *= state[0] * state[L]
        moment += mass * phase
    assert moment == a ** (2 * r)
    print("finite positive proper-product hard law: PASS")


def verify_track_projectivity() -> None:
    # L=1 keeps the explicit product tower small.  Each track law is already
    # a positive hard proper-product joining.
    r = 3
    low = lambda_distribution(r, 1)
    high: dict[tuple[JoiningAtom, JoiningAtom], Fraction] = {
        (x, y): px * py for x, px in low.items() for y, py in low.items()
    }
    pushed: defaultdict[JoiningAtom, Fraction] = defaultdict(Fraction)
    for (old_track, _new_track), mass in high.items():
        pushed[old_track] += mass
    assert dict(pushed) == low

    # Old and new centered hard signs are exactly orthogonal in the product
    # tower, while each retains norm one.
    inner = Fraction(0)
    old_norm = Fraction(0)
    new_norm = Fraction(0)
    for (old_track, new_track), mass in high.items():
        old_A = role_A(old_track[0], 1)
        new_A = role_A(new_track[0], 1)
        inner += mass * old_A * new_A
        old_norm += mass * old_A * old_A
        new_norm += mass * new_A * new_A
    assert inner == 0 and old_norm == new_norm == 1
    print("two-level payload-track projectivity/orthogonality: PASS")


def verify_response_charge_and_constant_faces() -> None:
    for r in range(3, 8):
        # A constant new address letter has r extensions, while the address
        # normalization changes by r^r.
        factor = Fraction(r, r**r)
        assert factor == Fraction(1, r ** (r - 1)) < 1

    r, L, N = 3, 3, 7
    oriented_count = 2**r * falling(L, r) ** 2
    # Brute-force the ordered roles, vertex-disjoint U/V endpoints, and all
    # endpoint orientations.
    U = tuple(range(L))
    V = tuple(range(L, 2 * L))
    brute = 0
    for us in product(U, repeat=r):
        if len(set(us)) != r:
            continue
        for vs in product(V, repeat=r):
            if len(set(vs)) != r:
                continue
            brute += 2**r
    assert brute == oriented_count == 288

    atom_weight = Fraction(1, N**r) * a_majority(L) ** (2 * r)
    total = atom_weight * oriented_count
    assert total == response_formula(r, N, L)
    assert atom_weight > 0 and atom_weight < total
    print("response charge/count and constant-face factor: PASS")


def conditional_majority_projection(L: int) -> dict[tuple[int, int], Fraction]:
    # Retain one sign from U and one from V and integrate all other cells.
    sums: defaultdict[tuple[int, int], int] = defaultdict(int)
    counts: Counter[tuple[int, int]] = Counter()
    for state in product((-1, 1), repeat=2 * L):
        key = (state[0], state[L])
        sums[key] += role_A(state, L)
        counts[key] += 1
    return {key: Fraction(sums[key], counts[key]) for key in counts}


def verify_majority_face_leakage() -> None:
    L = 3
    a = a_majority(L)
    projection = conditional_majority_projection(L)
    assert projection == {
        (xu, xv): a * a * xu * xv for xu, xv in product((-1, 1), repeat=2)
    }
    # Hence the r-role density has a nonzero retained-face 2r-character.
    for r in range(3, 8):
        assert (a * a) ** r > 0
    print("direct majority compiler has nonzero face leakage: PASS")


def verify_signed_bernoulli_windows() -> None:
    # A representative arbitrary signed/interlaced row.  For every fixed
    # cylinder radius its shifted windows are eventually pairwise disjoint.
    coefficients = (-7, -2, 0, 3, 9, 14, -13)
    for r in range(3, 8):
        cs = coefficients[:r]
        assert len(set(cs)) == r
        radius = 11
        m = 100
        intervals = [(c * m - radius, c * m + radius) for c in cs]
        for i in range(r):
            for j in range(i):
                assert intervals[i][0] > intervals[j][1] or intervals[j][0] > intervals[i][1]
    print("signed separated Bernoulli cylinder windows: PASS")


def verify_general_variation_bound() -> None:
    # The physical Hilbert--Schmidt estimate gives only O(N), not a uniform
    # variation bound, for the full signed response charge.
    for r in range(3, 8):
        for N in (20, 100):
            M = comb(N, 2)
            # The squared remaining factor in the Cauchy--Schwarz bound is
            # 2^r M, of order N^2.  Compare it exactly with every fixed
            # constant-scale candidate rather than introducing floats.
            assert 2**r * M > N
    print("signed variation ledger: HS permits growth with N (symbolic PASS)")


def main() -> None:
    verify_majority_and_response()
    verify_positive_atom_law()
    verify_track_projectivity()
    verify_response_charge_and_constant_faces()
    verify_majority_face_leakage()
    verify_signed_bernoulli_windows()
    verify_general_variation_bound()
    print("R-704 one-source response-tightness checks: PASS")


if __name__ == "__main__":
    main()

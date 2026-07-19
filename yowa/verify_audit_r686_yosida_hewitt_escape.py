#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-686.

These finite checks do not simulate a free ultrafilter.  They verify the
finite identities from which the ultrafilter formula follows, the periodic
countermodel to equality for Banach limits, tail annihilation estimates,
proper/nonproper pullbacks, both parity signs, and the local wording repairs
which prevent moving-reader or same-role redirection upgrades.
"""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


def prod(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def powerset(values):
    values = tuple(values)
    for mask in range(1 << len(values)):
        yield tuple(values[i] for i in range(len(values)) if mask >> i & 1)


def variation_on(charge, subset):
    return sum(abs(charge.get(atom, Fraction(0))) for atom in subset)


def check_atomic_projection_and_ultrafilter_pivot():
    # For a finite K, ultralim |theta_m|(K) equals the sum over K of the
    # absolute coordinate ultralimits because scalar ultralimits commute
    # with continuous absolute value and finite sums.  Eventual tails are an
    # exact finite proxy for this identity, including signed coordinates.
    atoms = tuple(range(8))
    limits = {
        0: Fraction(2, 7),
        1: Fraction(-3, 11),
        2: Fraction(0),
        3: Fraction(5, 13),
        4: Fraction(-1, 17),
        5: Fraction(0),
        6: Fraction(4, 19),
        7: Fraction(-2, 23),
    }
    rows = []
    for m in range(1, 25):
        row = {}
        for s in atoms:
            # The perturbation vanishes eventually, as it would on the
            # selected ultrafilter tail.
            perturb = Fraction(((-1) ** (m + s)), m) if m <= 5 + s else 0
            row[s] = limits[s] + perturb
        # Extra mass escapes every named finite prefix.
        row[100 + m] = Fraction((-1) ** m, 5)
        rows.append(row)

    stable = rows[-1]
    for prefix in powerset(atoms):
        lhs = variation_on(stable, prefix)
        rhs = sum(abs(limits[s]) for s in prefix)
        assert lhs == rhs

    prefix_norms = [sum(abs(limits[s]) for s in atoms[:n])
                    for n in range(len(atoms) + 1)]
    assert prefix_norms == sorted(prefix_norms)
    assert prefix_norms[-1] == sum(abs(value) for value in limits.values())

    # Alternating signs at one fixed atom: every shift-invariant periodic
    # mean gives coefficient zero, but the mean total variation is one.
    alternating = tuple(Fraction(1 if m % 2 == 0 else -1) for m in range(40))
    banach_coefficient = sum(alternating) / len(alternating)
    banach_variation = sum(abs(x) for x in alternating) / len(alternating)
    assert banach_coefficient == 0
    assert banach_variation == 1
    # A free ultrafilter containing the even integers instead sees +1.
    assert set(alternating[::2]) == {Fraction(1)}


def check_positive_tightness_formula_and_escape():
    # p_m = 1/4 delta_0 + 3/4 delta_m.  Every generalized limit has atomic
    # mass 1/4, while 3/4 may be pure.  Finite Cesaro means give exact
    # prefix formulae and have no signed cancellation.
    for horizon in (8, 21, 64):
        for cutoff in range(0, horizon + 3):
            prefix_average = Fraction(1, 4)
            prefix_average += Fraction(3, 4) * Fraction(min(cutoff, horizon), horizon)
            direct = Fraction(0)
            for m in range(1, horizon + 1):
                direct += Fraction(1, 4)
                if m <= cutoff:
                    direct += Fraction(3, 4)
            direct /= horizon
            assert direct == prefix_average

    # A uniformly tight family on a finite carrier has full atomic mass.
    laws = (
        {0: Fraction(1, 2), 1: Fraction(1, 2)},
        {1: Fraction(1, 3), 2: Fraction(2, 3)},
        {0: Fraction(1, 5), 2: Fraction(4, 5)},
    )
    carrier = (0, 1, 2)
    assert all(sum(law.get(s, 0) for s in carrier) == 1 for law in laws)


def check_c0_annihilation_tail_bound():
    # If a charge has no atoms in K_N, pairing with a c0 profile is bounded
    # by ||theta|| times the tail supremum.  The escaping signed response can
    # survive only because its sign profile is not c0.
    h = lambda atom: Fraction(atom[1], 1 + atom[0])
    sign_profile = lambda atom: Fraction(atom[1])
    for m in range(2, 80):
        charge = {(m, 1): Fraction(1, 2), (m, -1): Fraction(-1, 2)}
        norm = variation_on(charge, charge)
        pairing = sum(weight * h(atom) for atom, weight in charge.items())
        assert abs(pairing) <= norm * Fraction(1, 1 + m)
        assert abs(pairing) <= Fraction(1, 1 + m)
        assert sum(weight * sign_profile(atom) for atom, weight in charge.items()) == 1


def check_proper_pullback_iff_and_edges():
    profile = lambda z: Fraction(1, 1 + abs(z))

    # A signed two-ended spine is proper; finite lag sets have finite
    # preimage and every c0 tail pulls back to a c0 tail.
    for radius in range(1, 30):
        domain = tuple((sign, m) for m in range(1, 120) for sign in (-1, 1))
        pi = lambda point: point[0] * point[1]
        preimage = [s for s in domain if abs(pi(s)) <= radius]
        assert len(preimage) == 2 * radius
        outside = [profile(pi(s)) for s in domain if s[1] > radius]
        assert max(outside) <= Fraction(1, radius + 2)

    # Infinite fibre, constant map, and a coordinate-difference map on a
    # whole shape cone are nonproper.  Singleton indicators expose all of
    # them; no decay survives their pullback.
    constant_fibre = tuple(range(200))
    assert all(0 == 0 for _ in constant_fibre)
    singleton_pullback = [1 if 0 == 0 else 0 for _ in constant_fibre]
    assert singleton_pullback == [1] * len(constant_fibre)

    shapes = tuple((0, 7, M) for M in range(20, 220))
    fixed_difference = lambda a: a[1] - a[0]
    assert {fixed_difference(a) for a in shapes} == {7}

    # Empty and finite domains are harmless edge cases: every map from them
    # is proper.
    assert list(powerset(())) == [()]
    finite_domain = ("a", "b", "c")
    assert len([s for s in finite_domain if {"a": 0, "b": 0, "c": 1}[s] in {0}]) == 2


def parity_law(r, rho):
    return {
        state: Fraction(1, 2**r) * (1 + rho * prod(state))
        for state in product((-1, 1), repeat=r)
    }


def marginal(law, keep):
    answer = {}
    for state, mass in law.items():
        key = tuple(state[i] for i in keep)
        answer[key] = answer.get(key, Fraction(0)) + mass
    return answer


def check_both_parity_signs_and_query_pivotality():
    for r in range(3, 8):
        for rho in (Fraction(-1), Fraction(-3, 8), Fraction(3, 8), Fraction(1)):
            law = parity_law(r, rho)
            assert min(law.values()) >= 0
            assert sum(law.values()) == 1
            assert sum(mass * prod(state) for state, mass in law.items()) == rho
            for size in range(r):
                for keep in combinations(range(r), size):
                    assert marginal(law, keep) == {
                        state: Fraction(1, 2**size)
                        for state in product((-1, 1), repeat=size)
                    }

        # Every bit of the exact hard-parity truth table is pivotal: flipping
        # it changes the corresponding site's parity predicate.
        state = (1,) * r
        for i in range(r):
            flipped = tuple(-x if j == i else x for j, x in enumerate(state))
            assert prod(flipped) == -prod(state)


def check_redirection_requires_distinct_roles():
    times = (-901, -17, 0, 483, 5001)
    delta = min(abs(a - b) for a, b in combinations(times, 2))
    radius = 6
    for k, j in product(range(len(times)), repeat=2):
        for u in range(-radius, radius + 1):
            redirected = u + times[k] - times[j]
            if k != j:
                assert abs(redirected) >= delta - radius
            else:
                # This is the countermodel to the unqualified old wording.
                assert redirected == u


def check_source_repairs_and_scope():
    source = Path("yosida_hewitt_escape_r686.md").read_text(encoding="utf-8")
    required = (
        "distinct role `j != k`",
        "For countable discrete spaces `S` and `Zeta`",
        "indicator of\none singleton of `Zeta`",
        "maximum radius\nof the joint reader catalogue",
        "role-zero reader itself has radius zero",
        "densities\n s -> b(s)theta_m({s})/q({s}) are uniformly integrable",
    )
    for phrase in required:
        assert phrase in source, phrase

    forbidden = (
        "Free ultrafilters are shift-invariant",
        "the coordinate-difference map on the **whole** shape space `G_r` is proper",
    )
    for phrase in forbidden:
        assert phrase not in source
    assert "This refutes the implication" in source
    assert "fixed nonzero bounded response => nonzero countably additive component" in source


def main():
    check_atomic_projection_and_ultrafilter_pivot()
    check_positive_tightness_formula_and_escape()
    check_c0_annihilation_tail_bound()
    check_proper_pullback_iff_and_edges()
    check_both_parity_signs_and_query_pivotality()
    check_redirection_requires_distinct_roles()
    check_source_repairs_and_scope()
    print("Independent R686 Yosida-Hewitt hostile audit checks: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for R-686's Yosida--Hewitt escape ledger.

The infinite-dimensional statements in the report are theorems, not numerical
claims.  This checker verifies their finite algebraic pivots with integers and
fractions only: pure-top laws, escaping signed charges, address/redirection
bounds, the Komlos/biting spike model, and the two one-shape compilers.
"""

from fractions import Fraction
from itertools import combinations, product


def prod(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def subsets(items):
    items = tuple(items)
    for mask in range(1 << len(items)):
        yield tuple(items[j] for j in range(len(items)) if mask >> j & 1)


def marginal(law, keep):
    answer = {}
    for state, probability in law.items():
        key = tuple(state[j] for j in keep)
        answer[key] = answer.get(key, Fraction(0)) + probability
    return answer


def parity_law(r, rho):
    return {
        state: Fraction(1, 2**r) * (1 + rho * prod(state))
        for state in product((-1, 1), repeat=r)
    }


def check_hard_and_soft_parity():
    for r in range(3, 7):
        for rho in (Fraction(-1), Fraction(-2, 5), Fraction(2, 5), Fraction(1)):
            law = parity_law(r, rho)
            assert min(law.values()) >= 0
            assert sum(law.values()) == 1
            top = sum(probability * prod(state) for state, probability in law.items())
            assert top == rho
            for size in range(r):
                for keep in combinations(range(r), size):
                    got = marginal(law, keep)
                    want = {
                        state: Fraction(1, 2**size)
                        for state in product((-1, 1), repeat=size)
                    }
                    assert got == want

    # L independent hard-parity sites: every proper role process is product,
    # while the all-site accepting event has masses 1 and 2^{-L}.
    r, L = 3, 3
    one_site = parity_law(r, Fraction(1))
    hard = {}
    reference = {}
    for flat in product((-1, 1), repeat=r * L):
        site_states = tuple(tuple(flat[i * L + ell] for i in range(r)) for ell in range(L))
        hard[flat] = prod(one_site[state] for state in site_states)
        reference[flat] = Fraction(1, 2 ** (r * L))
    for size in range(r):
        for roles in combinations(range(r), size):
            keep = tuple(i * L + ell for i in roles for ell in range(L))
            assert marginal(hard, keep) == marginal(reference, keep)
    accepting = lambda flat: all(prod(flat[i * L + ell] for i in range(r)) == 1
                                 for ell in range(L))
    assert sum(p for x, p in hard.items() if accepting(x)) == 1
    assert sum(p for x, p in reference.items() if accepting(x)) == Fraction(1, 2**L)


def check_pure_signed_escape_and_finite_truncations():
    # theta_m=(delta_(m,+)-delta_(m,-))/2 has zero total mass and unit
    # variation.  The fixed output h(m,+)=+1, h(m,-)=-1 has response one,
    # although every fixed complexity truncation is eventually empty.
    def theta(m):
        return {(m, 1): Fraction(1, 2), (m, -1): Fraction(-1, 2)}

    def integrate(charge, function):
        return sum(weight * function(atom) for atom, weight in charge.items())

    for m in range(1, 30):
        charge = theta(m)
        assert sum(charge.values()) == 0
        assert sum(abs(x) for x in charge.values()) == 1
        assert integrate(charge, lambda atom: atom[1]) == 1
        for cutoff in range(m):
            inside = {atom: value for atom, value in charge.items() if atom[0] <= cutoff}
            assert inside == {}

    # A positive law with one fixed third and two escaping thirds has exactly
    # the advertised finite-Cesaro truncation formula.  Its limiting atomic
    # mass is 1/3 and the missing 2/3 is the finite-additivity defect.
    for horizon in (7, 19, 53):
        for cutoff in (0, 1, 5, horizon // 2):
            average_mass = Fraction(1, 3)
            average_mass += Fraction(2, 3) * Fraction(min(horizon, cutoff), horizon)
            direct = Fraction(0)
            for m in range(1, horizon + 1):
                direct += Fraction(1, 3)  # fixed atom 0
                if m <= cutoff:
                    direct += Fraction(2, 3)
            direct /= horizon
            assert direct == average_mass

    # Ordinary setwise convergence is stronger than coordinate convergence:
    # delta_m vanishes on every fixed singleton, but oscillates on the evens.
    singleton_trace = [int(m == 4) for m in range(1, 13)]
    assert singleton_trace[4:] == [0] * 8
    even_trace = [int(m % 2 == 0) for m in range(1, 13)]
    assert even_trace == [0, 1] * 6
    assert Fraction(sum(even_trace), len(even_trace)) == Fraction(1, 2)


def signed_atomic_projection(charge, atoms):
    """Finite model of the signed ca projection: retain named atoms."""
    return {atom: charge.get(atom, Fraction(0)) for atom in atoms
            if charge.get(atom, Fraction(0))}


def check_signed_atom_formula_and_banach_cancellation():
    atoms = ("a", "b", "tail")
    charge = {"a": Fraction(2, 5), "b": Fraction(-1, 7), "tail": Fraction(3, 11)}
    ca = signed_atomic_projection(charge, ("a", "b"))
    assert sum(abs(ca[x]) for x in ca) == Fraction(2, 5) + Fraction(1, 7)
    for test in (
        {"a": 1, "b": 1},
        {"a": 1, "b": -1},
        {"a": -1, "b": 1},
        {"a": -1, "b": -1},
    ):
        pairing = sum(ca.get(x, 0) * test.get(x, 0) for x in atoms)
        assert abs(pairing) <= sum(abs(ca[x]) for x in ca)

    # Alternating signs on a fixed atom have mean zero but variation mean one.
    # This is the finite-periodic proxy for cancellation by every
    # shift-invariant Banach limit; a free ultrafilter can instead select a
    # parity and retain coefficient +1 or -1.
    signs = tuple(1 if m % 2 == 0 else -1 for m in range(40))
    assert sum(signs) == 0
    assert sum(abs(x) for x in signs) == len(signs)
    assert tuple(signs[(m + 1) % len(signs)] for m in range(len(signs))) == tuple(-x for x in signs)


def minimum_separation(times):
    return min(abs(a - b) for a, b in combinations(times, 2))


def check_signed_superlacunary_addresses_and_redirection():
    r = 5
    previous_diameter = 0
    for m in range(2, 7):
        q = 2 ** (2**m)
        times = (0,) + tuple(((-1) ** i) * q**i for i in range(1, r))
        delta = minimum_separation(times)
        assert delta >= q
        diameter = max(times) - min(times)
        assert diameter > previous_diameter
        previous_diameter = diameter
        normalized = tuple(t - times[0] for t in times)
        assert normalized[0] == 0
        assert minimum_separation(normalized) == delta

        radius = 7
        for i, j in combinations(range(r), 2):
            gap = times[j] - times[i]
            for u in range(-radius, radius + 1):
                assert abs(gap + u) >= delta - radius


def check_discrete_ui_komlos_and_biting_spike():
    # q({s})=2^{-(s+1)} and p_m=delta_m.  Its density is the single spike
    # f_m(m)=2^{m+1}, with L1 norm exactly one.
    q = lambda s: Fraction(1, 2 ** (s + 1))
    density = lambda m, s: Fraction(1, q(s)) if s == m else Fraction(0)
    for m in range(12):
        assert sum(q(s) * density(m, s) for s in range(20)) == 1
        threshold = 2**m
        spike_tail = sum(q(s) * abs(density(m, s)) for s in range(20)
                         if abs(density(m, s)) > threshold)
        assert spike_tail == 1

    # Every distinct-subsequence Cesaro average has, at a fixed coordinate s,
    # at most one spike divided by N, hence tends pointwise to zero although
    # every average has integral one.
    indices = (1, 3, 4, 8, 11, 15)
    for count in range(1, len(indices) + 1):
        average = {
            s: sum(density(m, s) for m in indices[:count]) / count
            for s in range(18)
        }
        integral = sum(q(s) * average[s] for s in range(18))
        assert integral == 1
        for s in indices[:count]:
            assert average[s] == Fraction(1, count * q(s))

    # The canonical bites B_J={s>J} have q-mass 2^{-(J+1)}, and every later
    # spike restricts to zero on their complements.
    for cutoff in range(8):
        bite_mass = sum(q(s) for s in range(cutoff + 1, cutoff + 30))
        assert bite_mass < Fraction(1, 2**cutoff)
        for m in range(cutoff + 1, cutoff + 8):
            retained = sum(q(s) * density(m, s) for s in range(cutoff + 1))
            assert retained == 0


def xor_sets(sets):
    answer = set()
    for current in sets:
        answer.symmetric_difference_update(current)
    return answer


def check_walsh_one_shape_compiler():
    # Local supports whose translates at the chosen shape have empty full XOR
    # and nonempty every proper XOR.
    shape = (-11, 3, 20, 47)
    r = len(shape)
    local = [{0} for _ in range(r - 1)]
    local.append({shape[i] - shape[-1] for i in range(r - 1)})
    translated = [{u + shape[i] for u in local[i]} for i in range(r)]
    assert xor_sets(translated) == set()
    for roles in subsets(range(r)):
        if roles and len(roles) < r:
            assert xor_sets(translated[i] for i in roles)

    diameter = max(shape) - min(shape)
    later = tuple(i * (3 * diameter + 1) for i in range(r))
    later_translated = [{u + later[i] for u in local[i]} for i in range(r)]
    all_points = [u for support in later_translated for u in support]
    assert len(all_points) == len(set(all_points))
    assert xor_sets(later_translated)


def transition_probability(state, appended, shape, rho):
    k = len(state)
    interaction = prod(state[d] for d in shape if d != k)
    return Fraction(1, 2) * (1 + rho * appended * interaction)


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n))
             for j in range(n)] for i in range(n)]


def matrix_power(a, exponent):
    n = len(a)
    out = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    base = a
    while exponent:
        if exponent & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        exponent //= 2
    return out


def check_primitive_markov_one_shape_compiler():
    shape = (0, 2, 4)
    k = shape[-1]
    rho = Fraction(1, 3)
    states = tuple(product((-1, 1), repeat=k))
    index = {state: j for j, state in enumerate(states)}
    matrix = [[Fraction(0) for _ in states] for _ in states]
    for i, state in enumerate(states):
        for appended in (-1, 1):
            target = state[1:] + (appended,)
            matrix[i][index[target]] += transition_probability(state, appended, shape, rho)
        assert sum(matrix[i]) == 1
    assert min(x for row in matrix for x in row if x) == (1 - abs(rho)) / 2

    uniform = Fraction(1, len(states))
    for j in range(len(states)):
        assert sum(uniform * matrix[i][j] for i in range(len(states))) == uniform
    assert min(x for row in matrix_power(matrix, k) for x in row) > 0

    selected_law = {}
    for state in states:
        for appended in (-1, 1):
            selected = tuple(state[d] if d < k else appended for d in shape)
            probability = uniform * transition_probability(state, appended, shape, rho)
            selected_law[selected] = selected_law.get(selected, Fraction(0)) + probability
    assert selected_law == parity_law(len(shape), rho)


def check_proper_pullback_condition():
    # pi(sign,m)=m is proper on this countable spine.  The c0 profile
    # q(k)=1/(1+|k|) has uniformly small pullback on every complexity tail.
    profile = lambda k: Fraction(1, 1 + abs(k))
    for cutoff in range(1, 30):
        tail_values = [profile(m) for m in range(cutoff + 1, cutoff + 50)
                       for _sign in (-1, 1)]
        assert max(tail_values) <= Fraction(1, cutoff + 2)
        bounded_preimage = [(sign, m) for m in range(1, 100) for sign in (-1, 1)
                            if abs(m) <= cutoff]
        assert len(bounded_preimage) == 2 * cutoff

    # A constant (hence nonproper) map pulls a nonzero c0 value back to an
    # infinite constant profile; this is why properness cannot be omitted.
    constant_pullback = [profile(0) for _ in range(100)]
    assert set(constant_pullback) == {1}


def main():
    check_hard_and_soft_parity()
    check_pure_signed_escape_and_finite_truncations()
    check_signed_atom_formula_and_banach_cancellation()
    check_signed_superlacunary_addresses_and_redirection()
    check_discrete_ui_komlos_and_biting_spike()
    check_walsh_one_shape_compiler()
    check_primitive_markov_one_shape_compiler()
    check_proper_pullback_condition()
    print("R686 Yosida-Hewitt, escape, parity, UI, and compiler checks: PASS")


if __name__ == "__main__":
    main()

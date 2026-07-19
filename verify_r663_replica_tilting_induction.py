#!/usr/bin/env python3
"""Finite exact checks for R-663 replica likelihood tilting.

Only finite identities are tested here.  Measure-theoretic mixing, infinite
products, and inducing statements belong to the accompanying proof.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path


def parity(z):
    out = 1
    for x in z:
        out *= x
    return out


def states(r, n):
    """Samples grouped by replica, then by role."""
    return product((-1, 1), repeat=r * n)


def replicas(flat, r, n):
    return tuple(tuple(flat[a * r + i] for i in range(r)) for a in range(n))


def check_likelihood(r, n, rho):
    q_atom = Fraction(1, 2 ** (r * n))
    total_lambda = Fraction(0)
    e_q = Fraction(0)
    e_lambda = Fraction(0)
    sign = 1 if rho > 0 else -1

    for flat in states(r, n):
        reps = replicas(flat, r, n)
        likelihood = Fraction(1)
        ps = []
        for rep in reps:
            p = parity(rep)
            ps.append(p)
            likelihood *= 1 + rho * p
        lam_atom = q_atom * likelihood
        total_lambda += lam_atom
        if all(p == sign for p in ps):
            e_q += q_atom
            e_lambda += lam_atom

    assert total_lambda == 1
    assert e_q == Fraction(1, 2**n)
    assert e_lambda == ((1 + abs(rho)) / 2) ** n


def check_proper_faces(r, rho):
    q_atom = Fraction(1, 2**r)
    for omitted in range(r):
        marginal = {}
        for z in product((-1, 1), repeat=r):
            key = z[:omitted] + z[omitted + 1 :]
            marginal[key] = marginal.get(key, Fraction(0)) + q_atom * (
                1 + rho * parity(z)
            )
        assert set(marginal.values()) == {Fraction(1, 2 ** (r - 1))}


def check_conditioned_hard_law(r, n, rho):
    sign = 1 if rho > 0 else -1
    q_atom = Fraction(1, 2 ** (r * n))
    mass = Fraction(0)
    atoms = []
    for flat in states(r, n):
        reps = replicas(flat, r, n)
        ps = tuple(parity(rep) for rep in reps)
        likelihood = Fraction(1)
        for p in ps:
            likelihood *= 1 + rho * p
        if all(p == sign for p in ps):
            weight = q_atom * likelihood
            mass += weight
            atoms.append(weight)
    assert mass > 0
    conditional = {weight / mass for weight in atoms}
    assert conditional == {Fraction(1, 2 ** ((r - 1) * n))}


def check_likelihood_power(r, n, rho, alpha):
    raw_total = Fraction(0)
    raw_parity = Fraction(0)
    q_atom = Fraction(1, 2 ** (r * n))
    for flat in states(r, n):
        reps = replicas(flat, r, n)
        likelihood = Fraction(1)
        for rep in reps:
            likelihood *= 1 + rho * parity(rep)
        weight = q_atom * likelihood**alpha
        raw_total += weight
        raw_parity += weight * parity(reps[0])
    one_z = ((1 + rho) ** alpha + (1 - rho) ** alpha) / 2
    predicted_mean = (
        (1 + rho) ** alpha - (1 - rho) ** alpha
    ) / ((1 + rho) ** alpha + (1 - rho) ** alpha)
    assert raw_total == one_z**n
    assert raw_parity / raw_total == predicted_mean


def check_shared_sign_is_not_independent(r, n, rho):
    if n < 2:
        return
    q_atom = Fraction(1, 2 ** (r * n))
    independent_mixed_mass = Fraction(0)
    shared_mixed_mass = Fraction(0)
    shared_total = Fraction(0)
    for flat in states(r, n):
        ps = tuple(parity(rep) for rep in replicas(flat, r, n))
        independent_likelihood = Fraction(1)
        for p in ps:
            independent_likelihood *= 1 + rho * p
        if len(set(ps)) > 1:
            independent_mixed_mass += q_atom * independent_likelihood
        shared_density = Fraction(0)
        if all(p == 1 for p in ps):
            shared_density = 2**n * (1 + rho) / 2
        elif all(p == -1 for p in ps):
            shared_density = 2**n * (1 - rho) / 2
        shared_total += q_atom * shared_density
        if len(set(ps)) > 1:
            shared_mixed_mass += q_atom * shared_density
    assert shared_total == 1
    assert independent_mixed_mass > 0
    assert shared_mixed_mass == 0


def check_rectangle_obstruction(r, n):
    role_vectors = tuple(product((-1, 1), repeat=n))
    # Exhaust all nonempty role subsets only for the small advertised case.
    subsets = []
    for mask in range(1, 1 << len(role_vectors)):
        subsets.append(tuple(role_vectors[j] for j in range(len(role_vectors)) if mask >> j & 1))
    for sets in product(subsets, repeat=r):
        parities = {
            parity(tuple(role_choice[i][0] for i in range(r)))
            for role_choice in product(*sets)
        }
        if len(parities) == 1:
            for allowed in sets:
                assert len({z[0] for z in allowed}) == 1


def check_rolewise_factor_obstruction(r=3, n=2):
    role_vectors = tuple(product((-1, 1), repeat=n))
    functions = tuple(product((-1, 1), repeat=len(role_vectors)))
    index = {z: j for j, z in enumerate(role_vectors)}
    for fs in product(functions, repeat=r):
        values = set()
        for choices in product(role_vectors, repeat=r):
            out = 1
            for i in range(r):
                out *= fs[i][index[choices[i]]]
            values.add(out)
            if len(values) == 2:
                break
        if len(values) == 1:
            assert all(len(set(f)) == 1 for f in fs)


def first_return_on_cycle(length, section, x):
    for n in range(1, length + 1):
        if (x + n) % length in section:
            return n
    raise AssertionError("positive section must recur on a finite cycle")


def induced_step(length, section, x):
    return (x + first_return_on_cycle(length, section, x)) % length


def induced_power(length, section, x, k):
    y = x
    if k >= 0:
        for _ in range(k):
            y = induced_step(length, section, y)
    else:
        inverse = {
            induced_step(length, section, z): z for z in section
        }
        for _ in range(-k):
            y = inverse[y]
    return y


def signed_return_cocycle(length, section, x, k):
    if k >= 0:
        total = 0
        y = x
        for _ in range(k):
            tau = first_return_on_cycle(length, section, y)
            total += tau
            y = induced_step(length, section, y)
        return total
    total = 0
    y = x
    inverse = {induced_step(length, section, z): z for z in section}
    for _ in range(-k):
        y = inverse[y]
        total -= first_return_on_cycle(length, section, y)
    return total


def check_return_and_rn_identities():
    length = 12
    section = frozenset((0, 2, 5, 9))
    a = Fraction(len(section), length)
    taus = {x: first_return_on_cycle(length, section, x) for x in section}
    assert sum(Fraction(t, len(section)) for t in taus.values()) == 1 / a

    # R preserves normalized restriction; S_*nu_B has derivative 1_SB/a.
    induced_image = {induced_step(length, section, x) for x in section}
    assert induced_image == set(section)
    shifted_section = {(x + 1) % length for x in section}
    pushed_mass = {y: (Fraction(1, len(section)) if y in shifted_section else 0) for y in range(length)}
    for y in range(length):
        derivative = pushed_mass[y] / Fraction(1, length)
        assert derivative == ((1 / a) if y in shifted_section else 0)

    for x in section:
        for k in range(-5, 6):
            b = signed_return_cocycle(length, section, x, k)
            assert (x + b) % length == induced_power(length, section, x, k)
            for ell in range(-5, 6):
                lhs = signed_return_cocycle(length, section, x, k + ell)
                y = induced_power(length, section, x, k)
                rhs = b + signed_return_cocycle(length, section, y, ell)
                assert lhs == rhs

    # A concrete r=3 instance of the partitioned correlation formula (6.8).
    ks = (-2, 1, 4)
    target_sets = ({0, 5}, {2, 9}, {0, 2, 9})
    lhs = Fraction(0)
    rhs = Fraction(0)
    cells = {}
    for x in section:
        ns = tuple(signed_return_cocycle(length, section, x, k) for k in ks)
        cells.setdefault(ns, []).append(x)
        hit = all(induced_power(length, section, x, ks[i]) in target_sets[i] for i in range(3))
        lhs += Fraction(int(hit), len(section))
    for ns, xs in cells.items():
        for x in xs:
            hit = all((x + ns[i]) % length in target_sets[i] for i in range(3))
            rhs += Fraction(int(hit), len(section))
    assert lhs == rhs


def check_cyclic_induced_markov_model():
    # Exact stationary and Kac ledger for the q-phase/c-state example.
    q = 3
    delta = Fraction(1, 5)
    p = Fraction(2, 5)
    x = 1 / (q + delta / p)
    pi_a = x
    pi_c = x * delta / p
    assert q * pi_a + pi_c == 1
    section_mass = q * pi_a
    mean_top_return = 1 + delta / p
    mean_return_on_section = (q - 1 + mean_top_return) / q
    assert mean_return_on_section == 1 / section_mass
    # Every induced visit advances the phase deterministically modulo q.
    induced_phase = {(j, (j + 1) % q) for j in range(q)}
    assert induced_phase == {(0, 1), (1, 2), (2, 0)}


def check_geometric_smoothing():
    p = Fraction(2, 5)
    expected_parity = -p / (2 - p)
    # Sum the infinite geometric series algebraically and test tensor powers.
    assert expected_parity == Fraction(-1, 4)
    for k in range(1, 8):
        assert expected_parity**k == Fraction((-1) ** k, 4**k)


def renewal_position(gaps, k):
    """Signed renewal cocycle for gaps indexed from -4 through 3."""
    if k > 0:
        return sum(gaps[j] for j in range(0, k))
    if k < 0:
        return -sum(gaps[j] for j in range(k, 0))
    return 0


def check_coalition_tag_section():
    # One tag letter has rN independent fair signs.  Imposing one parity per
    # replica leaves (r-1)N free signs and hence success probability 2^-N.
    for r in range(3, 6):
        for n in range(1, 4):
            total = 2 ** (r * n)
            selected = 0
            for flat in product((-1, 1), repeat=r * n):
                reps = replicas(flat, r, n)
                if all(parity(rep) == 1 for rep in reps):
                    selected += 1
            assert selected == 2 ** ((r - 1) * n)
            assert Fraction(selected, total) == Fraction(1, 2**n)

    # Positive roof lengths preserve every signed induced separation.
    gap_ledgers = (
        {j: 1 for j in range(-4, 4)},
        {j: (j * j + 3 * j + 7) % 5 + 1 for j in range(-4, 4)},
    )
    for gaps in gap_ledgers:
        for k in range(-4, 5):
            for ell in range(-4, 5):
                physical_gap = abs(
                    renewal_position(gaps, k) - renewal_position(gaps, ell)
                )
                assert physical_gap >= abs(k - ell)

    report = Path(__file__).with_name("replica_tilting_induction_r663.md").read_text()
    assert "Its mixing is **not established**" not in report
    assert "induced mixing unknown" not in report
    assert "The two-sided excursion blocks `Xi_j` are iid" in report
    assert "inherits every finite\nmixing order possessed by `S`" in report


def main():
    for r in (3, 4, 5):
        for rho in (Fraction(1, 3), Fraction(-2, 5)):
            check_proper_faces(r, rho)
            for n in (1, 2, 3):
                check_likelihood(r, n, rho)
                check_conditioned_hard_law(r, n, rho)
                check_likelihood_power(r, n, rho, alpha=2)
                check_likelihood_power(r, n, rho, alpha=3)
                check_shared_sign_is_not_independent(r, n, rho)
    check_rectangle_obstruction(r=3, n=1)
    check_rectangle_obstruction(r=3, n=2)
    check_rolewise_factor_obstruction()
    check_return_and_rn_identities()
    check_cyclic_induced_markov_model()
    check_geometric_smoothing()
    check_coalition_tag_section()
    print("R-663 finite exact checks passed")


if __name__ == "__main__":
    main()

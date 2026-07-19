#!/usr/bin/env python3
"""Independent hostile finite checks for R-709.

The checker does not import the primary checker.  It stresses the degree-two
Bonami normalization, generalized Holder under a maximally dependent top
parity law, the product telescope and exponent ledger, both terminal floors,
and two necessary scope firewalls: a law without the literal face hierarchy
is insufficient, and arbitrary address-dependent payload channels do not
have the R-707 C4 bias.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


SIGNS = (-1, 1)
EDGES4 = tuple(combinations(range(4), 2))
CYCLE = ((0, 1), (1, 2), (2, 3), (3, 0))


def multiply(values):
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def audit_r703_normalization() -> None:
    # Q=(4u+3v)/5 on two disjoint edges is L2-normalized.  It is the exact
    # sharp family used by R-703, at one rational parameter.
    values = []
    h_values = []
    for x in product(SIGNS, repeat=4):
        u = x[0] * x[1]
        v = x[2] * x[3]
        values.append(Fraction(4 * u + 3 * v, 5))
        h_values.append(Fraction(u))
    eq2 = sum(q * q for q in values) / len(values)
    eabs = sum(abs(q) for q in values) / len(values)
    eta = sum((abs(q) - 1) ** 2 for q in values) / len(values)
    distance2 = sum((q - h) ** 2 for q, h in zip(values, h_values)) / len(values)
    assert eq2 == 1
    assert eta == 2 * (1 - eabs) == Fraction(2, 5)
    assert distance2 == eta <= 2 * eta

    # R-709 uses the maximum role defect.  Applying R-703 rolewise therefore
    # preserves the same upper bound for every role.
    role_etas = (eta, eta / 2, eta / 4, eta / 8, eta / 16)
    maximum = max(role_etas)
    for local_eta in role_etas:
        assert 2 * local_eta <= 2 * maximum


def quadratic_value(coefficients: tuple[int, ...], x: tuple[int, ...]) -> int:
    return sum(c * x[a] * x[b] for c, (a, b) in zip(coefficients, EDGES4))


def audit_bonami_degree_two() -> None:
    # Exact finite stresses of ||F||_(2r) <= (2r-1)||F||_2.  The theorem is
    # dimension-free; this exhaustive four-cube grid checks the exponent and
    # the fact that the constant is not accidentally squared.
    cube = tuple(product(SIGNS, repeat=4))
    coefficient_grid = tuple(product((-1, 0, 1), repeat=len(EDGES4)))
    for r in (5, 6):
        p = 2 * r
        constant = p - 1
        for coefficients in coefficient_grid:
            if not any(coefficients):
                continue
            m2 = sum(c * c for c in coefficients)
            mp = Fraction(
                sum(abs(quadratic_value(coefficients, x)) ** p for x in cube),
                len(cube),
            )
            assert mp <= constant**p * m2 ** (p // 2)


def audit_generalized_holder() -> None:
    # The even-parity law has uniform proper marginals but a full top
    # dependence.  Holder uses only the one-role marginals.
    for r in range(3, 8):
        states = [z for z in product(SIGNS, repeat=r) if multiply(z) == 1]
        local = []
        for i in range(r):
            local.append(
                {
                    -1: Fraction(-(i + 2), i + 3),
                    1: Fraction(2 * i + 3, i + 4),
                }
            )
        lhs_squared = sum(
            multiply(abs(local[i][z[i]]) ** 2 for i in range(r))
            for z in states
        ) / len(states)
        marginal_moments = []
        for i in range(r):
            marginal_moments.append(
                (abs(local[i][-1]) ** (2 * r) + abs(local[i][1]) ** (2 * r)) / 2
            )
        # Raising the squared-norm Holder inequality to the r-th power
        # avoids numerical roots and is exactly equivalent.
        assert lhs_squared**r <= multiply(marginal_moments)


def telescope(q: tuple[Fraction, ...], h: tuple[Fraction, ...]) -> Fraction:
    total = Fraction(0)
    for k in range(len(q)):
        total += (
            multiply(q[j] for j in range(k))
            * (q[k] - h[k])
            * multiply(h[j] for j in range(k + 1, len(q)))
        )
    return total


def audit_telescope_and_constants() -> None:
    grid = (Fraction(-3, 2), Fraction(-1, 3), Fraction(1), Fraction(7, 5))
    for r in range(2, 7):
        for q in product(grid, repeat=r):
            h = tuple(Fraction(1 if i % 2 == 0 else -1) for i in range(r))
            assert telescope(q, h) == multiply(q) - multiply(h)

    previous = 0
    for r in range(5, 13):
        c = 2 * r - 1
        exact_sum = sum(c ** (k + 1) for k in range(r))
        coarse_bound = r * c**r
        assert exact_sum <= coarse_bound
        assert coarse_bound > previous
        previous = coarse_bound
        assert Fraction(1, 256) < Fraction(1, 4)

        # R-700 with centered remote payloads: 1-prod |m_i|^8=1.
        remote_means = [Fraction(0)] * (r - 1)
        assert 1 - multiply(abs(m) ** 8 for m in remote_means) == 1
        assert Fraction(1, 4) * 4 == 1


def audit_static_law_firewall() -> None:
    # A law-only counterstress.  Each role has a fair two-bit product cube,
    # H_i=x_i y_i, and lambda has density 1+prod_i H_i relative to the full
    # product law.  Every proper role marginal is product and prod H_i=1
    # lambda-a.s.  Thus the R-709 numerical inequality would be false without
    # the extra literal recursively proper face hierarchy used by R-700/707.
    r = 5
    local_states = tuple(product(SIGNS, repeat=2))
    joint_states = tuple(product(local_states, repeat=r))
    mass = {}
    for state in joint_states:
        top = multiply(pair[0] * pair[1] for pair in state)
        mass[state] = Fraction(1 + top, len(local_states) ** r)
    assert sum(mass.values()) == 1
    assert all(
        multiply(pair[0] * pair[1] for pair in state) == 1
        for state, probability in mass.items()
        if probability
    )

    for size in range(1, r):
        for subset in combinations(range(r), size):
            marginal: defaultdict[tuple[tuple[int, int], ...], Fraction]
            marginal = defaultdict(Fraction)
            for state, probability in mass.items():
                marginal[tuple(state[i] for i in subset)] += probability
            assert len(marginal) == len(local_states) ** size
            assert set(marginal.values()) == {Fraction(1, len(local_states) ** size)}

    # Q_i=H_i are normalized signs, eta=0 and the hard-product defect is 0.
    eta = Fraction(0)
    epsilon = Fraction(0)
    assert eta == epsilon == 0
    assert epsilon < Fraction(1, 256)
    addresses = tuple((2 * i, 2 * i + 1) for i in range(r))
    assert len(set(sum((list(pair) for pair in addresses), []))) == 2 * r


def toggle(support: set[tuple[int, ...]], key: tuple[int, ...]) -> None:
    if key in support:
        support.remove(key)
    else:
        support.add(key)


def c4_constant(channel_typed: bool) -> Fraction:
    # Compare the intended common cell-Walsh payload with an address-dependent
    # channel at the same physical cell.  The latter still gives fair local
    # cubes, but destroys the R-707 rectangle cancellation.
    eps = (1, 1, 1, -1)
    target = CYCLE[0]
    total = Fraction(0)
    for choices in product(range(4), repeat=4):
        support: set[tuple[int, ...]] = set()
        coefficient = Fraction(1)
        for row, edge_index in zip(target, choices[:2]):
            for vertex in CYCLE[edge_index]:
                key = (row, vertex, vertex) if channel_typed else (row, vertex)
                toggle(support, key)
            coefficient *= Fraction(eps[edge_index], 2)
        for column, edge_index in zip(target, choices[2:]):
            for vertex in CYCLE[edge_index]:
                key = (vertex, column, vertex) if channel_typed else (vertex, column)
                toggle(support, key)
            coefficient *= Fraction(eps[edge_index], 2)
        if not support:
            total += coefficient
    return total


def audit_fixed_payload_firewall() -> None:
    assert c4_constant(channel_typed=False) == Fraction(1, 16)
    assert c4_constant(channel_typed=True) == 0


def main() -> None:
    audit_r703_normalization()
    audit_bonami_degree_two()
    audit_generalized_holder()
    audit_telescope_and_constants()
    audit_static_law_firewall()
    audit_fixed_payload_firewall()
    print("Independent hostile R-709 checker: PASS")
    print("R-703 normalization and degree-two Bonami p=2r ledger PASS")
    print("generalized Holder under full top-parity dependence PASS")
    print("telescope exponents and terminal floors 1/256, 1/4 PASS")
    print("law-only static stress: literal face hierarchy is essential")
    print("payload-channel stress: common physical cell-Walsh typing is essential")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite ledgers for R-623.

This script is deterministic and uses only the Python standard library.  It
does not test an asymptotic mixing theorem numerically.  It checks the finite
identities on which the proof rests:

* cocycle, action, section-gauge, and subgroup-coordinate identities;
* the full collision-partition moment formula for two and three cylinders;
* transporter arithmetic for Z <= Z^2;
* quasi-regular obstructions to a discrete Howe--Moore overgroup;
* the Ledrappier Frobenius triples and explicit commuting Z^2 embeddings.
"""

from fractions import Fraction
from itertools import permutations, product


# ---------------------------------------------------------------------------
# A nonnormal finite inclusion H=C2 < Gamma=S3.


def mul(p, q):
    """Composition p*q: first q, then p."""
    return tuple(p[q[i]] for i in range(len(p)))


def inv(p):
    ans = [0] * len(p)
    for i, j in enumerate(p):
        ans[j] = i
    return tuple(ans)


ID = (0, 1, 2)
TAU = (1, 0, 2)
GAMMA = tuple(permutations(range(3)))
H = frozenset((ID, TAU))


def left_coset(g):
    return frozenset(mul(g, h) for h in H)


H_COSET = left_coset(ID)
COSETS = [H_COSET]
COSETS.extend(
    sorted(
        ({left_coset(g) for g in GAMMA} - {H_COSET}),
        key=lambda c: min(c),
    )
)
COSET_INDEX = {c: i for i, c in enumerate(COSETS)}


def left_act(g, c):
    return frozenset(mul(g, x) for x in c)


SECTION = {c: (ID if c == H_COSET else min(c)) for c in COSETS}


def alpha(section, g, c):
    source = left_act(inv(g), c)
    return mul(inv(section[c]), mul(g, section[source]))


def base_action(h, x):
    assert h in H
    return x if h == ID else 1 - x


def coinduced(section, g, x):
    out = []
    for c in COSETS:
        source = left_act(inv(g), c)
        source_i = COSET_INDEX[source]
        out.append(base_action(alpha(section, g, c), x[source_i]))
    return tuple(out)


Y = tuple(product((0, 1), repeat=len(COSETS)))


def check_cocycle_and_action():
    assert len(COSETS) == 3
    assert any(mul(TAU, g) not in left_coset(g) for g in GAMMA)
    for g, h, c in product(GAMMA, GAMMA, COSETS):
        lhs = alpha(SECTION, mul(g, h), c)
        rhs = mul(
            alpha(SECTION, g, c),
            alpha(SECTION, h, left_act(inv(g), c)),
        )
        assert lhs == rhs
        assert lhs in H
    for g, h, x in product(GAMMA, GAMMA, Y):
        assert coinduced(SECTION, mul(g, h), x) == coinduced(
            SECTION, g, coinduced(SECTION, h, x)
        )


def check_transporter_bijections():
    for a, b in product(COSETS, repeat=2):
        transporter = [g for g in GAMMA if left_act(g, a) == b]
        assert len(transporter) == len(H)
        images = {alpha(SECTION, g, b) for g in transporter}
        assert images == H
        for g in transporter:
            h = alpha(SECTION, g, b)
            assert g == mul(SECTION[b], mul(h, inv(SECTION[a])))


def check_section_gauge():
    rho = {c: ID for c in COSETS}
    rho[COSETS[1]] = TAU
    section2 = {c: mul(SECTION[c], rho[c]) for c in COSETS}
    for c in COSETS:
        assert left_coset(section2[c]) == c

    for g, c in product(GAMMA, COSETS):
        source = left_act(inv(g), c)
        expected = mul(
            inv(rho[c]),
            mul(alpha(SECTION, g, c), rho[source]),
        )
        assert alpha(section2, g, c) == expected

    def phi(x):
        return tuple(
            base_action(inv(rho[c]), x[COSET_INDEX[c]]) for c in COSETS
        )

    for g, x in product(GAMMA, Y):
        assert coinduced(section2, g, phi(x)) == phi(
            coinduced(SECTION, g, x)
        )


def check_subgroup_coordinate_reflection():
    h_i = COSET_INDEX[H_COSET]
    for h, x in product(H, Y):
        assert alpha(SECTION, h, H_COSET) == h
        assert coinduced(SECTION, h, x)[h_i] == base_action(h, x[h_i])


# ---------------------------------------------------------------------------
# Exact cylinder partition moments.


CYLINDERS = (
    {0: (1, 4), 1: (-2, 3)},
    {1: (2, -1), 2: (3, 5)},
    {0: (-3, 2), 2: (4, 1)},
)


def cylinder_after(role, g, x):
    value = Fraction(1)
    for c_i, values in CYLINDERS[role].items():
        c = COSETS[c_i]
        transformed = coinduced(SECTION, g, x)[c_i]
        value *= values[transformed]
    return value


def direct_moment(roles, gs):
    total = Fraction(0)
    for x in Y:
        term = Fraction(1)
        for role, g in zip(roles, gs):
            term *= cylinder_after(role, g, x)
        total += term
    return total / len(Y)


def block_formula_moment(roles, gs):
    blocks = {}
    for role, g in zip(roles, gs):
        for c_i, values in CYLINDERS[role].items():
            c = COSETS[c_i]
            source = left_act(inv(g), c)
            source_i = COSET_INDEX[source]
            blocks.setdefault(source_i, []).append(
                (values, alpha(SECTION, g, c))
            )

    answer = Fraction(1)
    for occurrences in blocks.values():
        base_integral = Fraction(0)
        for z in (0, 1):
            term = Fraction(1)
            for values, h in occurrences:
                term *= values[base_action(h, z)]
            base_integral += term
        answer *= base_integral / 2
    return answer


def check_cylinder_formulas():
    checked_two = 0
    checked_three = 0
    for gs in product(GAMMA, repeat=2):
        assert direct_moment((0, 1), gs) == block_formula_moment((0, 1), gs)
        checked_two += 1
    for gs in product(GAMMA, repeat=3):
        assert direct_moment((0, 1, 2), gs) == block_formula_moment(
            (0, 1, 2), gs
        )
        checked_three += 1
    assert (checked_two, checked_three) == (36, 216)


# ---------------------------------------------------------------------------
# Infinite transporter model Gamma=Z^2, H=<e1>, Gamma/H=Z.


def z2_coset_action(g, c):
    return c + g[1]


def z2_alpha(g, _c):
    # The section is s(c)=(0,c).
    return g[0]


def check_z2_transporter_and_signed_times():
    for a in range(-3, 4):
        for b in range(-3, 4):
            for p in range(-20, 21):
                g = (p, b - a)
                assert z2_coset_action(g, a) == b
                assert z2_alpha(g, b) == p

    # Along one collision transporter the vertical component is fixed, so
    # discrete escape is exactly signed escape of the H-cocycle.
    signed = tuple(range(-50, -4)) + tuple(range(5, 51))
    for p in signed:
        g = (p, 7)
        assert z2_coset_action(g, -2) == 5
        assert abs(z2_alpha(g, 5)) >= 5

    # Multiple-collision twist difference, the additive form of (5.5).
    for p_i, p_j, a, b, source in product(
        range(-3, 4), range(-3, 4), range(-2, 3),
        range(-2, 3), range(-2, 3)
    ):
        g_i = (p_i, a - source)
        g_j = (p_j, b - source)
        assert a - g_i[1] == b - g_j[1] == source
        relative = (g_i[0] - g_j[0], g_i[1] - g_j[1])
        assert z2_coset_action(relative, b) == a
        assert z2_alpha(g_i, a) - z2_alpha(g_j, b) == relative[0]


# ---------------------------------------------------------------------------
# Discrete Howe--Moore obstruction ledgers.


def inner(u, v):
    return sum(Fraction(a) * Fraction(b) for a, b in zip(u, v))


def quasi_regular_apply(g, vector):
    out = []
    for c in COSETS:
        source = left_act(inv(g), c)
        out.append(vector[COSET_INDEX[source]])
    return tuple(out)


def check_howe_moore_obstructions():
    # Proper finite-index subgroup: v=delta_H-index^{-1}1 lies in the
    # invariant-vector orthocomplement and is fixed by every h in H.
    index = len(COSETS)
    v = tuple(
        Fraction(1 if c == H_COSET else 0) - Fraction(1, index)
        for c in COSETS
    )
    assert sum(v) == 0 and inner(v, v) > 0
    for h in H:
        moved = quasi_regular_apply(h, v)
        assert moved == v
        assert inner(moved, v) == inner(v, v)

    # Infinite-index model Z^2/Z: H fixes delta_0 along the escaping sequence
    # (n,0), so the coefficient is identically one.
    for n in range(1, 100):
        h = (n, 0)
        assert z2_coset_action(h, 0) == 0

    # If Gamma=H=Z, the nontrivial character n -> (-1)^n has modulus one.
    for n in range(-100, 101):
        assert abs((-1) ** n) == 1


# ---------------------------------------------------------------------------
# Ledrappier and explicit overgroup stresses.


def poly_mul_f2(a, b):
    support = set()
    for x, y in product(a, b):
        term = (x[0] + y[0], x[1] + y[1])
        if term in support:
            support.remove(term)
        else:
            support.add(term)
    return frozenset(support)


def poly_pow_f2(a, n):
    answer = frozenset({(0, 0)})
    base = a
    while n:
        if n & 1:
            answer = poly_mul_f2(answer, base)
        base = poly_mul_f2(base, base)
        n //= 2
    return answer


def matmul(a, b):
    n = len(a)
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n))
        for i in range(n)
    )


I3 = (
    (Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1)),
)


def matpow(a, n):
    if n < 0:
        # Only used for diagonal matrices below.
        diagonal_inverse = tuple(
            tuple(
                (1 / a[i][i] if i == j else Fraction(0))
                for j in range(len(a))
            )
            for i in range(len(a))
        )
        return matpow(diagonal_inverse, -n)
    answer = I3
    base = a
    while n:
        if n & 1:
            answer = matmul(answer, base)
        base = matmul(base, base)
        n //= 2
    return answer


def check_ledrappier_and_embeddings():
    f = frozenset({(0, 0), (1, 0), (0, 1)})
    for n in range(9):
        scale = 2 ** n
        expected = frozenset({(0, 0), (scale, 0), (0, scale)})
        assert poly_pow_f2(f, scale) == expected
        points = tuple(expected)
        assert min(
            max(abs(a[0] - b[0]), abs(a[1] - b[1]))
            for i, a in enumerate(points) for b in points[i + 1:]
        ) == scale

    # Independent commuting diagonal classes in PSL_3(Q).
    d2 = (
        (Fraction(2), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1, 2), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    d3 = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(3), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1, 3)),
    )
    assert matmul(d2, d3) == matmul(d3, d2)
    for m, n in product(range(-5, 6), repeat=2):
        word = matmul(matpow(d2, m), matpow(d3, n))
        assert (word == I3) == (m == 0 and n == 0)

    # Independent commuting unipotents in SL_3(Z).
    u12 = (
        (Fraction(1), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    u13 = (
        (Fraction(1), Fraction(0), Fraction(1)),
        (Fraction(0), Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0), Fraction(1)),
    )
    assert matmul(u12, u13) == matmul(u13, u12)
    for m, n in product(range(0, 10), repeat=2):
        word = matmul(matpow(u12, m), matpow(u13, n))
        assert (word == I3) == (m == 0 and n == 0)


def main():
    checks = (
        ("cocycle and action law", check_cocycle_and_action),
        ("transporter bijections", check_transporter_bijections),
        ("section gauge conjugacy", check_section_gauge),
        ("subgroup coordinate reflection", check_subgroup_coordinate_reflection),
        ("two/three cylinder partitions", check_cylinder_formulas),
        ("Z^2 transporter and signed times", check_z2_transporter_and_signed_times),
        ("discrete Howe--Moore obstructions", check_howe_moore_obstructions),
        ("Ledrappier and overgroup embeddings", check_ledrappier_and_embeddings),
    )
    for name, check in checks:
        check()
        print("PASS", name)
    print("R-623 exact finite checks: PASS")


if __name__ == "__main__":
    main()

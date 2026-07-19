#!/usr/bin/env python3
"""Exact finite checks for R-618.

Only rational arithmetic is used.  The script checks the noisy-parity and
finite affine stresses, tensor chi-square hardening, and the primitive
finite-state recurrence whose one separated triple is exactly noisy parity.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product


Dist = dict[tuple[int, ...], Fraction]


def marginal(p: Dist, keep: tuple[int, ...]) -> Dist:
    out: defaultdict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for x, mass in p.items():
        out[tuple(x[i] for i in keep)] += mass
    return dict(out)


def tensor(p: Dist, n: int) -> Dist:
    out: Dist = {(): Fraction(1)}
    for _ in range(n):
        nxt: defaultdict[tuple[int, ...], Fraction] = defaultdict(Fraction)
        for x, px in out.items():
            for y, py in p.items():
                nxt[x + y] += px * py
        out = dict(nxt)
    return out


def chi_square(p: Dist, q: Dist) -> Fraction:
    assert set(p) <= set(q)
    return sum((p.get(x, 0) - qx) ** 2 / qx for x, qx in q.items())


def total_variation(p: Dist, q: Dist) -> Fraction:
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in set(p) | set(q)) / 2


def uniform_signs(r: int) -> Dist:
    return {x: Fraction(1, 2**r) for x in product((-1, 1), repeat=r)}


def noisy_parity(r: int, rho: Fraction) -> Dist:
    assert r >= 3 and -1 <= rho <= 1
    return {
        x: Fraction(1, 2**r) * (1 + rho * product_value(x))
        for x in product((-1, 1), repeat=r)
    }


def product_value(x: tuple[int, ...]) -> int:
    ans = 1
    for value in x:
        ans *= value
    return ans


def check_noisy_parity() -> None:
    r, rho = 4, Fraction(2, 5)
    p, q = noisy_parity(r, rho), uniform_signs(r)
    assert sum(p.values()) == 1
    for k in range(r):
        keep = tuple(i for i in range(r) if i != k)
        assert marginal(p, keep) == uniform_signs(r - 1)
    assert sum(Fraction(product_value(x)) * px for x, px in p.items()) == rho
    assert chi_square(p, q) == rho * rho
    assert total_variation(p, q) == abs(rho) / 2

    # Anchor-versus-remotes conditional channel: all remote Walsh characters
    # vanish except the full parity, which is sent to rho times the anchor.
    for subset_mask in range(1 << (r - 1)):
        for anchor in (-1, 1):
            numerator = Fraction(0)
            denominator = Fraction(0)
            for x, px in p.items():
                if x[0] != anchor:
                    continue
                walsh = product_value(
                    tuple(x[j + 1] for j in range(r - 1) if subset_mask & (1 << j))
                )
                numerator += px * walsh
                denominator += px
            conditional = numerator / denominator
            expected = rho * anchor if subset_mask == (1 << (r - 1)) - 1 else (
                Fraction(1) if subset_mask == 0 else Fraction(0)
            )
            assert conditional == expected

    # Tensor likelihood identity: 1+chi^2 tensorizes multiplicatively.
    for n in (1, 2, 3):
        pn, qn = tensor(p, n), tensor(q, n)
        assert chi_square(pn, qn) == (1 + rho * rho) ** n - 1


def uniform_q(q: int, r: int) -> Dist:
    return {x: Fraction(1, q**r) for x in product(range(q), repeat=r)}


def noisy_affine(q: int, theta: Fraction) -> Dist:
    """(1-theta) product + theta Law(A,B,A+B mod q)."""
    out = uniform_q(q, 3)
    for x in out:
        out[x] *= 1 - theta
    for a, b in product(range(q), repeat=2):
        x = (a, b, (a + b) % q)
        out[x] += theta * Fraction(1, q * q)
    return out


def check_noisy_affine() -> None:
    q0, theta = 5, Fraction(3, 7)
    p, prod = noisy_affine(q0, theta), uniform_q(q0, 3)
    for keep in ((0, 1), (0, 2), (1, 2)):
        assert marginal(p, keep) == uniform_q(q0, 2)
    assert chi_square(p, prod) == theta * theta * (q0 - 1)
    assert total_variation(p, prod) == theta * Fraction(q0 - 1, q0)

    # Given (B,Z), every centered f(A) is returned as theta*f(Z-B).
    centered_basis = []
    for a0 in range(q0 - 1):
        centered_basis.append(tuple(1 if a == a0 else (-1 if a == q0 - 1 else 0)
                                    for a in range(q0)))
    for f in centered_basis:
        assert sum(f) == 0
        for b, z in product(range(q0), repeat=2):
            denom = sum(p[(a, b, z)] for a in range(q0))
            cond = sum(p[(a, b, z)] * f[a] for a in range(q0)) / denom
            assert cond == theta * f[(z - b) % q0]


def recurrence_transition_probability(
    state: tuple[int, ...], appended: int, n: int, rho: Fraction
) -> Fraction:
    assert len(state) == 2 * n
    return (1 + rho * appended * state[0] * state[n]) / 2


def check_primitive_recurrence(n: int, rho: Fraction) -> None:
    states = tuple(product((-1, 1), repeat=2 * n))
    uniform = Fraction(1, len(states))

    # Uniform stationarity, checked by exact incoming column sums.
    for target in states:
        incoming_mass = Fraction(0)
        for first in (-1, 1):
            source = (first,) + target[:-1]
            incoming_mass += uniform * recurrence_transition_probability(
                source, target[-1], n, rho
            )
        assert incoming_mass == uniform

    # The de Bruijn support is irreducible: appending the target word reaches
    # it from every source in exactly 2n positive-probability steps.
    for source in states:
        for target in states:
            current = source
            path_probability = Fraction(1)
            for bit in target:
                path_probability *= recurrence_transition_probability(current, bit, n, rho)
                current = current[1:] + (bit,)
            assert current == target and path_probability > 0

    # The all-plus state has a positive self-loop, hence irreducible +
    # aperiodic.  Its stationary Markov shift is therefore mixing.
    plus = (1,) * (2 * n)
    assert recurrence_transition_probability(plus, 1, n, rho) > 0

    # Its (X_0,X_N,X_2N) law is exactly noisy parity.
    triple: defaultdict[tuple[int, int, int], Fraction] = defaultdict(Fraction)
    for state in states:
        for appended in (-1, 1):
            prob = recurrence_transition_probability(state, appended, n, rho)
            triple[(state[0], state[n], appended)] += uniform * prob
    assert dict(triple) == noisy_parity(3, rho)


def affine_recurrence_probability(
    state: tuple[int, ...], appended: int, n: int, q: int, theta: Fraction
) -> Fraction:
    predicted = (state[0] + state[n]) % q
    return (1 - theta) / q + theta * int(appended == predicted)


def check_primitive_affine_recurrence(n: int, q: int, theta: Fraction) -> None:
    states = tuple(product(range(q), repeat=2 * n))
    uniform = Fraction(1, len(states))
    for target in states:
        incoming_mass = Fraction(0)
        for first in range(q):
            source = (first,) + target[:-1]
            incoming_mass += uniform * affine_recurrence_probability(
                source, target[-1], n, q, theta
            )
        assert incoming_mass == uniform
    for source in states:
        for target in states:
            current = source
            path_probability = Fraction(1)
            for symbol in target:
                path_probability *= affine_recurrence_probability(
                    current, symbol, n, q, theta
                )
                current = current[1:] + (symbol,)
            assert current == target and path_probability > 0
    zero = (0,) * (2 * n)
    assert affine_recurrence_probability(zero, 0, n, q, theta) > 0
    triple: defaultdict[tuple[int, int, int], Fraction] = defaultdict(Fraction)
    for state in states:
        for appended in range(q):
            prob = affine_recurrence_probability(state, appended, n, q, theta)
            triple[(state[0], state[n], appended)] += uniform * prob
    assert dict(triple) == noisy_affine(q, theta)


def main() -> None:
    check_noisy_parity()
    print("PASS noisy parity: proper faces, likelihood, TV, channel, tensors")
    check_noisy_affine()
    print("PASS noisy affine: pair faces, likelihood, TV, soft channel")
    for n in (1, 2, 3, 4):
        check_primitive_recurrence(n, Fraction(1, 3))
    print("PASS primitive recurrences N=1..4: stationarity, mixing support, exact spike")
    for n in (1, 2):
        check_primitive_affine_recurrence(n, 3, Fraction(2, 5))
    print("PASS affine recurrences N=1..2: stationarity, mixing support, exact affine law")


if __name__ == "__main__":
    main()

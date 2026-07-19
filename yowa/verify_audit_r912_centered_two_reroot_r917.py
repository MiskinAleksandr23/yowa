#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-912 bundle.

The checker pins every primary artifact and verifies independent finite
shadows of the reroot identities, simultaneous Bessel firewall, conditional
expectation conjugacy, Fourier/convolution convention, positive residual
measure, zero-entropy two-sided prediction, and the centered four-cycle
strict-tail firewall.

It does not prove the open mixing remote-to-local deficit, G_2, triple
mixing, or Rokhlin's universal multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r912_centered_two_reroot_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r912_centered_two_reroot_attack.py"
PRIMARY_MANIFEST = ROOT / "centered_two_reroot_attack_r912.sha256"
AUDIT_REPORT = ROOT / "audit_r912_centered_two_reroot_r917.md"

PRIMARY_MANIFEST_SHA = (
    "6e8468cd81cc4a0db94f2e49b45b946eb43e80f749110945eb1b0dec2b44a4b5"
)
PRIMARY_REPORT_SHA = (
    "d8b61edb516b711ad6ad2c2d062326fc42a44020861c01dd5d9289dedbfedd41"
)
PRIMARY_CHECKER_SHA = (
    "194ebab3d5f17b0b99b44bdf8e511ac2e24dc79a79000b5be092ee62b056a278"
)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_primary_freeze() -> None:
    assert digest(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    assert digest(PRIMARY_REPORT) == PRIMARY_REPORT_SHA
    assert digest(PRIMARY_CHECKER) == PRIMARY_CHECKER_SHA
    for raw_line in PRIMARY_MANIFEST.read_text(encoding="utf-8").splitlines():
        expected, name = raw_line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, name


Vector = dict[int, F]


def shift(vector: Vector, amount: int) -> Vector:
    return {index + amount: value for index, value in vector.items()}


def inner(first: Vector, second: Vector) -> F:
    return sum(
        (value * second.get(index, F(0)) for index, value in first.items()),
        F(0),
    )


def add(first: Vector, second: Vector) -> Vector:
    answer = dict(first)
    for index, value in second.items():
        answer[index] = answer.get(index, F(0)) + value
    return {index: value for index, value in answer.items() if value}


def check_reroot_and_simultaneous_bessel_scope() -> None:
    """An independent sparse bilateral model with all four moving families."""
    alpha, beta = F(5, 13), F(12, 13)
    theta = alpha * alpha
    eta = {0: alpha}
    rows = []
    for j in range(1, 9):
        scale = 10 ** (5 * j)
        a = 3 * scale
        d = 19 * scale
        b = a + d
        escape = 211 * scale
        xi = add(eta, {escape: beta})
        fshape = shift(xi, -a)
        gshape = shift(xi, -b)
        ptest = shift(eta, -a)
        qtest = shift(eta, -b)
        assert shift(gshape, d) == fshape
        assert shift(fshape, a) == xi == shift(gshape, b)
        assert inner(xi, xi) == 1
        assert inner(fshape, ptest) == theta
        assert inner(gshape, qtest) == theta
        rows.append((xi, fshape, gshape, ptest, qtest))

    # Strict Gram survives while every one of the four natural families is
    # orthogonal (hence Bessel).  This is stronger than merely small Gram
    # row sums after recursive thinning.
    for left, right in combinations(range(len(rows)), 2):
        assert inner(rows[left][0], rows[right][0]) == theta
        for family in range(1, 5):
            assert inner(rows[left][family], rows[right][family]) == 0

    # Cross-row summability may be made exact in this sparse shadow.
    for left, right in combinations(range(len(rows)), 2):
        for family_left in range(1, 5):
            for family_right in range(1, 5):
                assert inner(rows[left][family_left],
                             rows[right][family_right]) == 0


def u_function(values: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(values)
    return tuple(values[(point + amount) % size] for point in range(size))


def u_partition(labels: tuple[int, ...], amount: int) -> tuple[int, ...]:
    size = len(labels)
    return tuple(labels[(point + amount) % size] for point in range(size))


def conditional_expectation(
    values: tuple[F, ...], labels: tuple[int, ...]
) -> tuple[F, ...]:
    sums: dict[int, F] = {}
    counts: dict[int, int] = {}
    for value, label in zip(values, labels):
        sums[label] = sums.get(label, F(0)) + value
        counts[label] = counts.get(label, 0) + 1
    means = {label: sums[label] / counts[label] for label in sums}
    return tuple(means[label] for label in labels)


def check_exact_conditional_conjugacy() -> None:
    size = 15
    gshape = tuple(F(value) for value in (
        8, -3, 1, 7, -9, 4, 0, 6, -2, 11, -5, 3, 10, -7, 2
    ))
    root = (0, 1, 0, 2, 3, 2, 1, 4, 4, 0, 3, 1, 2, 4, 3)
    a, d, b = -4, 6, 2
    fshape = u_function(gshape, d)
    xi = u_function(fshape, a)
    assert xi == u_function(gshape, b)

    qa = u_partition(root, -a)
    qb = u_partition(root, -b)
    ef = conditional_expectation(fshape, qa)
    eg = conditional_expectation(gshape, qb)
    exi = conditional_expectation(xi, root)
    assert u_function(ef, a) == exi
    assert u_function(eg, b) == exi
    assert u_function(eg, d) == ef


C = tuple[F, F]
ZERO: C = (F(0), F(0))
ONE: C = (F(1), F(0))
I: C = (F(0), F(1))


def cadd(left: C, right: C) -> C:
    return (left[0] + right[0], left[1] + right[1])


def cmul(left: C, right: C) -> C:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def cconj(value: C) -> C:
    return (value[0], -value[1])


def cscale(weight: F, value: C) -> C:
    return (weight * value[0], weight * value[1])


ROOTS: tuple[C, ...] = (ONE, I, (F(-1), F(0)), (F(0), F(-1)))


def cpow(value: C, exponent: int) -> C:
    answer = ONE
    for _ in range(exponent % 4):
        answer = cmul(answer, value)
    return answer


def fourier(weights: tuple[F, ...], n: int) -> C:
    answer = ZERO
    for root, weight in zip(ROOTS, weights):
        answer = cadd(answer, cscale(weight, cpow(root, n)))
    return answer


def circular_convolution(
    first: tuple[F, ...], second: tuple[F, ...]
) -> tuple[F, ...]:
    return tuple(
        sum(
            (first[left] * second[(out - left) % 4]
             for left in range(4)),
            F(0),
        )
        for out in range(4)
    )


def polynomial_value(coefficients: tuple[C, ...], root: C) -> C:
    answer = ZERO
    for exponent, coefficient in enumerate(coefficients):
        answer = cadd(answer, cmul(coefficient, cpow(root, exponent)))
    return answer


def squared_modulus(value: C) -> F:
    return value[0] * value[0] + value[1] * value[1]


def check_spectral_convention_domination_and_residual() -> None:
    mu_phi = (F(1, 10), F(2, 10), F(3, 10), F(4, 10))
    mu_psi = (F(4, 13), F(3, 13), F(5, 13), F(1, 13))
    nu = circular_convolution(mu_phi, mu_psi)
    assert sum(nu, F(0)) == 1

    # With hat(mu)(n)=<U^n f,f>, circle convolution multiplies the
    # coefficients, including the non-real n=1 coefficient.
    for n in range(-7, 8):
        assert fourier(nu, n) == cmul(fourier(mu_phi, n),
                                     fourier(mu_psi, n))

    fractions = (F(1, 5), F(2, 5), F(3, 5), F(4, 5))
    mu_eta = tuple(weight * fraction
                   for weight, fraction in zip(nu, fractions))
    omega = tuple(weight - part for weight, part in zip(nu, mu_eta))
    theta = sum(mu_eta, F(0))
    assert F(0) < theta < F(1)
    assert all(F(0) <= part <= weight
               for part, weight in zip(mu_eta, nu))
    assert all(value >= 0 for value in omega)
    assert sum(omega, F(0)) == 1 - theta
    for n in range(-7, 8):
        assert cadd(fourier(mu_eta, n), fourier(omega, n)) == fourier(nu, n)

    # Direct polynomial norm tests of mu_eta <= nu.
    polynomials = (
        (ONE, I),
        ((F(2), F(-1)), (F(-3), F(2)), (F(1), F(4))),
        (ZERO, ONE, (F(-2), F(1)), I),
    )
    for coefficients in polynomials:
        eta_norm = sum(
            (weight * squared_modulus(polynomial_value(coefficients, root))
             for weight, root in zip(mu_eta, ROOTS)),
            F(0),
        )
        nu_norm = sum(
            (weight * squared_modulus(polynomial_value(coefficients, root))
             for weight, root in zip(nu, ROOTS)),
            F(0),
        )
        assert eta_norm <= nu_norm


def entropy_of_partition(labels: tuple[object, ...]) -> float:
    from math import log

    counts: dict[int, int] = {}
    for label in labels:
        counts[label] = counts.get(label, 0) + 1
    size = len(labels)
    return -sum((count / size) * log(count / size) for count in counts.values())


def joined_names(
    base: tuple[int, ...], offsets: tuple[int, ...]
) -> tuple[tuple[int, ...], ...]:
    size = len(base)
    return tuple(
        tuple(base[(point + offset) % size] for offset in offsets)
        for point in range(size)
    )


def conditional_entropy_from_names(
    target: tuple[object, ...], predictor: tuple[object, ...]
) -> float:
    joint = tuple((left, right) for left, right in zip(target, predictor))
    return entropy_of_partition(joint) - entropy_of_partition(predictor)


def check_two_sided_zero_entropy_prediction_shadow() -> None:
    # A finite zero-entropy orbit shadow: L=7 determines every N-block from
    # either side.  It only checks the prediction/index ledger, not mixing.
    base = (0, 1, 1, 0, 2, 1, 0)
    for n in (1, 3, 8, 19):
        target = joined_names(base, tuple(range(0, n)))
        past = joined_names(base, tuple(range(-7, 0)))
        future = joined_names(base, tuple(range(n, n + 7)))
        assert abs(conditional_entropy_from_names(target, past)) < 1e-12
        assert abs(conditional_entropy_from_names(target, future)) < 1e-12

    endpoints = tuple(value for j in range(1, 7)
                      for value in (4 * 1000**j, 44 * 1000**j))
    n, radius = 31, 7
    neighborhoods = [set(range(center - radius, center + n + radius))
                     for center in endpoints]
    for first, second in combinations(neighborhoods, 2):
        assert first.isdisjoint(second)


def biased_mass(sign: int, mean: F) -> F:
    return (1 + mean * sign) / 2


def check_centered_four_cycle_strict_tail_firewall() -> None:
    f = (1, 1, -1, -1)
    g = (1, -1, 1, -1)
    h = tuple(left * right for left, right in zip(f, g))
    assert sum(f) == sum(g) == sum(h) == 0
    p, q = F(-2, 5), F(3, 7)
    theta = p * p * q * q
    rows = 5
    mass_total = F(0)
    phi_mean = psi_mean = F(0)
    packet_mean = [F(0) for _ in range(rows)]
    packet_gram = [[F(0) for _ in range(rows)] for _ in range(rows)]
    phi_gram = [[F(0) for _ in range(rows)] for _ in range(rows)]
    conditional_packet = {z: F(0) for z in range(4)}

    for z in range(4):
        for bs in product((-1, 1), repeat=rows):
            for cs in product((-1, 1), repeat=rows):
                mass = F(1, 4)
                for value in bs:
                    mass *= biased_mass(value, p)
                for value in cs:
                    mass *= biased_mass(value, q)
                mass_total += mass
                phi_mean += mass * f[z] * bs[0]
                psi_mean += mass * g[z] * cs[0]
                packets = tuple(h[z] * bs[row] * cs[row]
                                for row in range(rows))
                conditional_packet[z] += 4 * mass * packets[0]
                for left in range(rows):
                    packet_mean[left] += mass * packets[left]
                    for right in range(rows):
                        packet_gram[left][right] += (
                            mass * packets[left] * packets[right]
                        )
                        phi_gram[left][right] += (
                            mass * f[z] * bs[left] * f[z] * bs[right]
                        )

    assert mass_total == 1
    assert phi_mean == psi_mean == 0
    assert all(value == 0 for value in packet_mean)
    assert conditional_packet == {z: p * q * h[z] for z in range(4)}
    assert sum((F(1, 4) * value * value
                for value in conditional_packet.values()), F(0)) == theta
    for left in range(rows):
        assert packet_gram[left][left] == 1
        for right in range(rows):
            if left != right:
                assert packet_gram[left][right] == theta
                assert phi_gram[left][right] == p * p > 0
    assert packet_gram[0][2] - theta * packet_gram[0][1] == \
        theta * (1 - theta) > 0

    endpoints = []
    for j in range(1, 9):
        a, b = 4 * 1000**j, 44 * 1000**j
        assert a % 4 == b % 4 == 0
        assert b - a == 40 * 1000**j
        endpoints.extend((a, b))
    assert len(endpoints) == len(set(endpoints))
    for cutoff in range(1, 8):
        old = endpoints[:2 * cutoff]
        new = endpoints[2 * cutoff:]
        assert min(abs(left - right) for left in old for right in new) >= \
            3956 * 1000 ** (cutoff - 1)

    # The common secret is visibly a nonmixing four-cycle mode.
    for n in range(1, 8):
        shifted_f = tuple(f[(z + 4 * n) % 4] for z in range(4))
        assert shifted_f == f
        assert sum((left * right for left, right in zip(f, shifted_f))) == 4


def check_audit_scope() -> None:
    text = AUDIT_REPORT.read_text(encoding="utf-8")
    required = (
        "PASS",
        "mu_eta <= nu",
        "same projection in two coordinate charts",
        "mixing is exactly the missing hypothesis",
        "G_2 remains open",
        "No counterexample is claimed",
    )
    for token in required:
        assert token in text, token


def main() -> None:
    check_primary_freeze()
    check_reroot_and_simultaneous_bessel_scope()
    check_exact_conditional_conjugacy()
    check_spectral_convention_domination_and_residual()
    check_two_sided_zero_entropy_prediction_shadow()
    check_centered_four_cycle_strict_tail_firewall()
    check_audit_scope()
    print("R-917 hostile audit of frozen R-912: PASS")
    print("Open: mixing remote-to-local deficit, G_2, triple mixing, theorem")


if __name__ == "__main__":
    main()

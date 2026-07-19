#!/usr/bin/env python3
"""Independent deterministic checks for the hostile R-923 audit.

These are algebra/provenance checks.  They do not prove Host's theorem,
original-space multiplicity descent, G_2, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY_MANIFEST = ROOT / "spectral_multiplicity_attack_r921.sha256"
REPORT = ROOT / "audit_r921_spectral_multiplicity_r923.md"

PINNED = {
    "spectral_multiplicity_attack_r921.sha256":
        "24ada43150e7d3af11fab5ef9edfc2550e77ca0bbdc81b42db4b063d69d36a0b",
    "r921_spectral_multiplicity_attack.md":
        "8703ea2165f26019ab06e582b0771e474c0a9d9e1a034d9914282d40b0d130ae",
    "verify_r921_spectral_multiplicity_attack.py":
        "96f2cc5801022f5dabe3cd883e805a3e2a5f44faf80bd7f23cca64f2f805e768",
    "centered_two_reroot_attack_r912.sha256":
        "6e8468cd81cc4a0db94f2e49b45b946eb43e80f749110945eb1b0dec2b44a4b5",
    "audit_centered_two_reroot_r917.sha256":
        "5eded2c44318d77bf4d81005b5e1215760b9b399c6c796def7850c86a23b3a9b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)
    manifest = PRIMARY_MANIFEST.read_text(encoding="utf-8")
    assert PINNED["r921_spectral_multiplicity_attack.md"] in manifest
    assert PINNED["verify_r921_spectral_multiplicity_attack.py"] in manifest


Vector = dict[int, F]


def shift(vector: Vector, amount: int) -> Vector:
    return {index + amount: value for index, value in vector.items()}


def add(first: Vector, second: Vector) -> Vector:
    result = dict(first)
    for index, value in second.items():
        result[index] = result.get(index, F(0)) + value
        if result[index] == 0:
            del result[index]
    return result


def inner(first: Vector, second: Vector) -> F:
    return sum(
        (value * second.get(index, F(0)) for index, value in first.items()),
        F(0),
    )


def check_finite_windows_and_triangular_escape() -> None:
    # A nontrivial cyclic seed; far translates have exactly its diagonal
    # spectral window and are mutually all-shift orthogonal on that window.
    seed = {0: F(3, 5), 2: F(4, 5)}
    count, window = 11, 23
    vectors = [shift(seed, 10_000 * (j + 1)) for j in range(count)]
    for vector in vectors:
        for n in range(-window, window + 1):
            assert inner(shift(vector, n), vector) == inner(shift(seed, n), seed)
    for first, second in combinations(vectors, 2):
        for n in range(-window, window + 1):
            assert inner(shift(first, n), second) == 0
            assert inner(shift(second, n), first) == 0

    # Finite shadows of the triangular ultrapower construction.  Every
    # column is later than the row number; for any fixed shift it eventually
    # lies in the controlled window.  eta is invisible on that window.
    eta = {0: F(7, 11)}
    residual_seed = {0: F(6, 11)}
    for m in range(2, 18):
        phases = [10**6 * m + k * (10 * m + 100) for k in range(1, m + 1)]
        assert min(phases) > m
        row = [shift(residual_seed, phase) for phase in phases]
        for first, second in combinations(row, 2):
            for n in range(-m, m + 1):
                assert inner(shift(first, n), second) == 0
        for residual in row:
            for n in range(-m, m + 1):
                assert inner(shift(eta, n), residual) == 0
                expected = F(36, 121) if n == 0 else F(0)
                assert inner(shift(residual, n), residual) == expected


def check_general_support_and_proportional_firewall() -> None:
    # For a general density split, cyclic supports need not agree.
    p = (F(1), F(3, 4), F(1, 4), F(0))
    q = tuple(F(1) - value for value in p)
    eta_support = {index for index, value in enumerate(p) if value > 0}
    residual_support = {index for index, value in enumerate(q) if value > 0}
    assert eta_support == {0, 1, 2}
    assert residual_support == {1, 2, 3}
    assert eta_support != residual_support
    assert eta_support | residual_support == set(range(4))

    # Proportional Haar/Laurent split: common vector and every residual are
    # cyclic for the same bilateral multiplicity-one channel.
    alpha, beta = F(5, 13), F(12, 13)
    theta = alpha * alpha
    eta = {0: alpha}
    residual_seed = {0: beta}
    packets: list[tuple[Vector, Vector, int]] = []
    for j in range(1, 8):
        phase = 1000**j
        residual = shift(residual_seed, phase)
        packet = add(eta, residual)
        assert inner(packet, packet) == 1
        assert inner(eta, eta) == theta
        assert shift(residual, -phase) == residual_seed
        assert shift(residual_seed, phase) == residual
        packets.append((packet, residual, phase))
    for first, second in combinations(packets, 2):
        assert inner(first[0], second[0]) == theta
        assert inner(first[1], second[1]) == 0


def check_reroot_arithmetic() -> None:
    alpha, beta = F(8, 17), F(15, 17)
    eta = {0: alpha}
    for j in range(1, 7):
        m = 1000**j
        a, b, phase = m, 3 * m, 5 * m
        x = add(eta, {phase: beta})
        fshape = shift(x, -a)
        gshape = shift(x, -b)
        assert set(fshape) == {-m, 4 * m}
        assert set(gshape) == {-3 * m, 2 * m}
        assert shift(gshape, b - a) == fshape
        assert shift(fshape, a) == x
        assert shift(gshape, b) == x


Gaussian = tuple[int, int]


def gadd(x: Gaussian, y: Gaussian) -> Gaussian:
    return (x[0] + y[0], x[1] + y[1])


def gmul(x: Gaussian, y: Gaussian) -> Gaussian:
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gconj(x: Gaussian) -> Gaussian:
    return (x[0], -x[1])


def gproduct(values: tuple[Gaussian, ...]) -> Gaussian:
    result = (1, 0)
    for value in values:
        result = gmul(result, value)
    return result


def center(values: tuple[Gaussian, ...]) -> tuple[Gaussian, ...]:
    total = (0, 0)
    for value in values:
        total = gadd(total, value)
    return values + ((-total[0], -total[1]),)


def u(values: tuple[Gaussian, ...], amount: int) -> tuple[Gaussian, ...]:
    size = len(values)
    return tuple(values[(index + amount) % size] for index in range(size))


def pointwise(first: tuple[Gaussian, ...], second: tuple[Gaussian, ...]) -> tuple[Gaussian, ...]:
    return tuple(gmul(x, y) for x, y in zip(first, second))


def inner_sum(first: tuple[Gaussian, ...], second: tuple[Gaussian, ...]) -> Gaussian:
    total = (0, 0)
    for x, y in zip(first, second):
        total = gadd(total, gmul(x, gconj(y)))
    return total


def check_complex_literal_collision() -> None:
    phi = center(((2, 1), (-3, 2), (1, -4), (4, 0), (-2, -1), (3, 3), (0, -2)))
    psi = center(((-1, 3), (2, -2), (4, 1), (-3, -1), (1, 2), (0, -4), (2, 0)))
    assert len(phi) == len(psi) == 8
    assert center(phi[:-1]) == phi
    assert center(psi[:-1]) == psi
    for n, d_i, d_j in ((1, 3, 6), (-2, 5, 1), (3, -4, 2)):
        f_i = pointwise(phi, u(psi, d_i))
        f_j = pointwise(phi, u(psi, d_j))
        lhs = inner_sum(u(f_i, n), f_j)
        rhs = (0, 0)
        for values in zip(u(phi, n), phi, u(psi, n + d_i), u(psi, d_j)):
            term = gproduct((values[0], gconj(values[1]), values[2], gconj(values[3])))
            rhs = gadd(rhs, term)
        assert lhs == rhs, (n, d_i, d_j, lhs, rhs)


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "PASS WITH ONE SCOPE QUALIFICATION",
        "cyc(V,sqrt(p))",
        "j(k,m)>m",
        "genuinely countably infinite multiplicity in the",
        "arbitrary prescribed split: one ambient multiplicity-one model; PASS",
        "common and residual spaces always coincide:                  FALSE",
        "literal aligned coefficient (5.3);                           PASS",
        "Host forces an unlocalized ambient AC component on failure;  PASS",
        "G_2, triple mixing, universal multiple mixing;               OPEN",
        "counterexample;                                               NOT CLAIMED",
    )
    for token in required:
        assert token in text, token


def main() -> None:
    check_provenance()
    check_finite_windows_and_triangular_escape()
    check_general_support_and_proportional_firewall()
    check_reroot_arithmetic()
    check_complex_literal_collision()
    check_report_scope()
    print("R-923 hostile audit of R-921: PASS WITH SCOPE QUALIFICATION")
    print("Open: original-space descent/spatialization, literal 3-block release, G_2")


if __name__ == "__main__":
    main()

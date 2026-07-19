#!/usr/bin/env python3
"""Deterministic exact checks for R-912.

The checker verifies finite shadows of the bilateral-shift Bessel firewall,
conditional-expectation reroot conjugacy, the centered four-cycle strict-tail
firewall, superlacunary endpoint arithmetic, and the Fourier-coefficient
product underlying the spectral convolution lemma.

It does not prove the open mixing remote-to-local deficit, G_2, triple
mixing, or the universal multiple-mixing statement.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r912_centered_two_reroot_attack.md"

PINNED = {
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
    "audit_scalar_z_interval_entropy_r906.sha256":
        "e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vector = dict[int, F]


def shift(vector: Vector, amount: int) -> Vector:
    """Bilateral U^amount for U e_n=e_(n+1)."""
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
        if not answer[index]:
            del answer[index]
    return answer


def check_bilateral_shift_bessel_firewall() -> None:
    alpha, beta = F(3, 5), F(4, 5)
    theta = alpha * alpha
    eta = {0: alpha}
    rows = []

    for j in range(7):
        scale = 1000**j
        a = 4 * scale
        d = 40 * scale
        b = a + d
        s = 400 * scale
        xi = add(eta, {s: beta})
        fshape = shift(xi, -a)
        gshape = shift(xi, -b)
        ptest = shift(eta, -a)
        qtest = shift(eta, -b)

        assert shift(gshape, d) == fshape
        assert shift(fshape, a) == xi
        assert shift(gshape, b) == xi
        assert inner(xi, xi) == 1
        assert inner(fshape, ptest) == theta
        assert inner(gshape, qtest) == theta
        rows.append((a, b, d, s, xi, fshape, gshape, ptest, qtest))

    # Exact strict Gram and orthonormal individual shape families.
    for i, j in combinations(range(len(rows)), 2):
        assert inner(rows[i][4], rows[j][4]) == theta
        assert inner(rows[i][5], rows[j][5]) == 0
        assert inner(rows[i][6], rows[j][6]) == 0

    # The endpoint test vectors form one orthogonal (hence Bessel) union.
    tests = [row[index] for row in rows for index in (7, 8)]
    for first, second in combinations(tests, 2):
        assert inner(first, second) == 0
    assert all(inner(test, test) == theta for test in tests)

    # Every non-root support coordinate of xi, F and G escapes in the
    # displayed tail, the finite shadow of their claimed weak limits.
    assert len({row[3] for row in rows}) == len(rows)
    assert min(abs(index) for row in rows[2:] for index in row[5]) > 1000
    assert min(abs(index) for row in rows[2:] for index in row[6]) > 1000


def u_on_function(values: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(values)
    return tuple(values[(x + amount) % size] for x in range(size))


def u_on_partition(labels: tuple[int, ...], amount: int) -> tuple[int, ...]:
    size = len(labels)
    return tuple(labels[(x + amount) % size] for x in range(size))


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


def check_conditional_reroot_conjugacy() -> None:
    # A completely nontrivial finite conditional expectation.  The identity
    # is measure-theoretic and does not need mixing.
    size = 12
    gshape = tuple(F(value) for value in (3, -2, 5, 1, -4, 7,
                                          0, 6, -3, 2, 8, -5))
    root_partition = (0, 0, 1, 2, 1, 2, 2, 0, 3, 3, 1, 3)
    a, d = 2, 3
    b = a + d
    fshape = u_on_function(gshape, d)
    xi = u_on_function(fshape, a)
    assert xi == u_on_function(gshape, b)

    a_partition = u_on_partition(root_partition, -a)
    b_partition = u_on_partition(root_partition, -b)
    ef = conditional_expectation(fshape, a_partition)
    eg = conditional_expectation(gshape, b_partition)
    exi = conditional_expectation(xi, root_partition)

    assert u_on_function(ef, a) == exi
    assert u_on_function(eg, b) == exi
    assert u_on_function(eg, d) == ef


def biased_mass(sign: int, mean: F) -> F:
    return (1 + mean * sign) / 2


def check_four_cycle_centered_strict_firewall() -> None:
    f = (1, 1, -1, -1)
    g = (1, -1, 1, -1)
    h = tuple(x * y for x, y in zip(f, g))
    assert sum(f) == sum(g) == sum(h) == 0
    assert all(value * value == 1 for value in f + g + h)

    p, q = F(1, 2), F(1, 3)
    theta = p * p * q * q
    rows = 4

    # This is the exact limiting proper-time law supplied by an all-order
    # mixing base: remote B and C signs are independent with their fixed
    # biased marginals, while the four-cycle coordinate is common.
    mass_total = F(0)
    mean_phi = mean_psi = F(0)
    eta_by_z = {z: F(0) for z in range(4)}
    packet_means = [F(0) for _ in range(rows)]
    packet_grams = [[F(0) for _ in range(rows)] for _ in range(rows)]
    same_reader_grams = [[F(0) for _ in range(rows)] for _ in range(rows)]

    for z in range(4):
        for bs in product((-1, 1), repeat=rows):
            for cs in product((-1, 1), repeat=rows):
                mass = F(1, 4)
                mass *= prod(
                    (biased_mass(value, p) for value in bs), start=F(1)
                )
                mass *= prod(
                    (biased_mass(value, q) for value in cs), start=F(1)
                )
                mass_total += mass
                mean_phi += mass * f[z] * bs[0]
                mean_psi += mass * g[z] * cs[0]
                packets = [h[z] * bs[row] * cs[row] for row in range(rows)]
                eta_by_z[z] += mass * packets[0] * 4
                for i in range(rows):
                    packet_means[i] += mass * packets[i]
                    for j in range(rows):
                        packet_grams[i][j] += mass * packets[i] * packets[j]
                        same_reader_grams[i][j] += (
                            mass * (f[z] * bs[i]) * (f[z] * bs[j])
                        )

    assert mass_total == 1
    assert mean_phi == mean_psi == 0
    assert all(value == 0 for value in packet_means)
    assert eta_by_z == {z: p * q * h[z] for z in range(4)}
    assert sum((F(1, 4) * value * value for value in eta_by_z.values()), F(0)) == theta

    for i in range(rows):
        assert packet_grams[i][i] == 1
        for j in range(rows):
            if i != j:
                assert packet_grams[i][j] == theta
                # The firewall visibly fails mixing on an individual reader.
                assert same_reader_grams[i][j] == p * p

    # Exact Schur covariance in the limiting row law.
    schur = packet_grams[0][2] - theta * packet_grams[0][1]
    assert schur == theta * (1 - theta) > 0


def check_superlacunary_arithmetic() -> None:
    endpoints = []
    gaps = []
    for j in range(8):
        scale = 1000**j
        a = 4 * scale
        d = 40 * scale
        b = 44 * scale
        assert b - a == d
        assert a % 4 == b % 4 == d % 4 == 0
        endpoints.append((a, b))
        gaps.append(d)
    for previous, current in zip(gaps, gaps[1:]):
        assert current == 1000 * previous
    flat = [value for row in endpoints for value in row]
    assert len(flat) == len(set(flat))
    for tail in range(1, len(endpoints)):
        earlier = [value for row in endpoints[:tail] for value in row]
        later = [value for row in endpoints[tail:] for value in row]
        assert min(abs(x - y) for x in earlier for y in later) >= 3956 * 1000 ** (tail - 1)


def sign_pair_law(correlation: F):
    """Centered fair sign pair (X_0,X_n) with a prescribed correlation."""
    return {
        (x, y): F(1 + correlation * x * y, 4)
        for x, y in product((-1, 1), repeat=2)
    }


def check_spectral_coefficient_product() -> None:
    # In the d->infinity mixing limit, the phi cluster and psi cluster are
    # independent.  Their product correlation is exactly the product of
    # the two reader correlations, which is the Fourier coefficient of the
    # convolution of their normalized spectral measures.
    for r, s in ((F(1, 3), F(-2, 5)), (F(0), F(4, 7)),
                 (F(-3, 4), F(-1, 6))):
        phi_law = sign_pair_law(r)
        psi_law = sign_pair_law(s)
        direct = F(0)
        phi_corr = psi_corr = F(0)
        for (phi_0, phi_n), pmass in phi_law.items():
            phi_corr += pmass * phi_0 * phi_n
            for (psi_0, psi_n), qmass in psi_law.items():
                direct += pmass * qmass * (phi_0 * psi_0) * (phi_n * psi_n)
        for (psi_0, psi_n), qmass in psi_law.items():
            psi_corr += qmass * psi_0 * psi_n
        assert phi_corr == r
        assert psi_corr == s
        assert direct == r * s == phi_corr * psi_corr


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "mu_eta<=nu",
        "G_R912-centered-two-reroot-remote-to-local-deficit",
        "remote-to-local transport across a moving superlacunary gap;       OPEN",
        "counterexample to mixing implying triple mixing;                   NOT CLAIMED",
        "the two rerootings do not produce two different spectral",
        "It is **not** a counterexample",
        "Saleski",
    )
    for token in required:
        assert token in text, token


def main() -> None:
    check_pins()
    check_bilateral_shift_bessel_firewall()
    check_conditional_reroot_conjugacy()
    check_four_cycle_centered_strict_firewall()
    check_superlacunary_arithmetic()
    check_spectral_coefficient_product()
    check_report_scope()
    print("R-912 centered two-reroot checks: PASS")
    print("Open: mixing remote-to-local/temporal-redundancy deficit, G_2, theorem")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent hostile checks for the repaired R-787 bundle.

This checker pins the frozen primary, rederives the relative-square and
grouped-face identities over exact complex Gaussian rationals, checks a
covariant finite model for the source-face intertwining, fully enumerates a
finite positive pairwise-independent sign stress, and verifies the
multiplicity-one Gram firewall.  It does not certify the Host--Assani
theorem, the measure-theoretic ergodic-component reduction, existence of a
singular mixing system, the open graph-origin grouped release, or universal
multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r787_cantor_common_secret_spectral_attack.md"
AUDIT = ROOT / "audit_r787_cantor_common_secret_spectral_hostile.md"

PINNED = {
    "r787_cantor_common_secret_spectral_attack.md":
        "12762c7e96c982f06a7e2a754ac391dc946a9f96183fe8e91dbd7b2ea27517de",
    "verify_r787_cantor_common_secret_spectral_attack.py":
        "eaec39a0c6b56dcf706450350261560b7c4ac2af3fd5788b8df5f203da8b06f1",
    "cantor_common_secret_spectral_attack_r787.sha256":
        "a563cf5712bfcb6ea4a6e1fd9ddbf0184f30c8e9fc0ebd7b1d34ae6a1b089e89",
    "r771_anchored_incidence_spectral_channel_attack.md":
        "52b1c850ee3de6b99d2ace8d8c8b37ef94e3b2eb366ddecde8ba49f6e8f7756e",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Gaussian = tuple[Fraction, Fraction]
ZERO: Gaussian = (Fraction(0), Fraction(0))


def gadd(left: Gaussian, right: Gaussian) -> Gaussian:
    return (left[0] + right[0], left[1] + right[1])


def gneg(value: Gaussian) -> Gaussian:
    return (-value[0], -value[1])


def gmul(left: Gaussian, right: Gaussian) -> Gaussian:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def gscale(weight: Fraction, value: Gaussian) -> Gaussian:
    return (weight * value[0], weight * value[1])


def gconj(value: Gaussian) -> Gaussian:
    return (value[0], -value[1])


def gabs2(value: Gaussian) -> Fraction:
    return value[0] ** 2 + value[1] ** 2


def gsum(terms) -> Gaussian:
    total = ZERO
    for term in terms:
        total = gadd(total, term)
    return total


def shift(values: tuple[Gaussian, ...], amount: int) -> tuple[Gaussian, ...]:
    size = len(values)
    return tuple(values[(index + amount) % size] for index in range(size))


def conditional(
    kernel: tuple[Fraction, ...], values: tuple[Gaussian, ...]
) -> Gaussian:
    return gsum(gscale(weight, value) for weight, value in zip(kernel, values))


def check_complex_relative_square_and_grouped_face() -> None:
    mu = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
    kernels = (
        (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6), Fraction(0)),
        (Fraction(1, 5), Fraction(3, 10), Fraction(1, 10), Fraction(2, 5)),
        (Fraction(1, 4), Fraction(1, 8), Fraction(3, 8), Fraction(1, 4)),
    )
    assert sum(mu) == 1
    assert all(sum(kernel) == 1 for kernel in kernels)

    f: tuple[Gaussian, ...] = (
        (Fraction(2), Fraction(1)),
        (Fraction(-1), Fraction(3, 2)),
        (Fraction(3, 4), Fraction(-5, 3)),
        (Fraction(-2, 5), Fraction(7, 4)),
    )
    g: tuple[Gaussian, ...] = (
        (Fraction(-2, 3), Fraction(1, 5)),
        (Fraction(4, 3), Fraction(-2)),
        (Fraction(1, 2), Fraction(5, 4)),
        (Fraction(3), Fraction(-1, 6)),
    )

    def q(a: int, b: int, z: int) -> Gaussian:
        fa = shift(f, a)
        gb = shift(g, b)
        return conditional(
            kernels[z], tuple(gmul(fa[x], gb[x]) for x in range(len(f)))
        )

    # Pointwise identity E[(W^aF)(W^bG)|z]=q*conjugate(q).
    for a in range(-5, 6):
        for b in range(-5, 6):
            fa = shift(f, a)
            gb = shift(g, b)
            for z, kernel in enumerate(kernels):
                lifted = ZERO
                for x in range(len(f)):
                    for xp in range(len(f)):
                        left = gmul(fa[x], gb[x])
                        right = gconj(gmul(fa[xp], gb[xp]))
                        lifted = gadd(
                            lifted,
                            gscale(kernel[x] * kernel[xp], gmul(left, right)),
                        )
                q_value = q(a, b, z)
                assert lifted == (gabs2(q_value), Fraction(0))

    rho_a = {
        (x, xp): sum(
            mu[z] * kernels[z][x] * kernels[z][xp]
            for z in range(len(mu))
        )
        for x in range(len(f))
        for xp in range(len(f))
    }
    assert sum(rho_a.values()) == 1

    # Exact endpoint coefficient int F W^nG = ||Q[f U^n g]||^2.
    for n in range(-9, 10):
        gn = shift(g, n)
        grouped = ZERO
        for x in range(len(f)):
            for xp in range(len(f)):
                f_pair = gmul(f[x], gconj(f[xp]))
                g_pair = gmul(gn[x], gconj(gn[xp]))
                grouped = gadd(
                    grouped,
                    gscale(rho_a[(x, xp)], gmul(f_pair, g_pair)),
                )
        norm = sum(mu[z] * gabs2(q(0, n, z)) for z in range(len(mu)))
        assert grouped == (norm, Fraction(0))


def check_covariant_source_faces() -> None:
    # A finite covariant source--remote joining on the cyclic group Z/7Z.
    # It is not a mixing model; it certifies only invariance/intertwining.
    size = 7
    noise = (
        Fraction(1, 2), Fraction(1, 3), Fraction(1, 6),
        Fraction(0), Fraction(0), Fraction(0), Fraction(0),
    )

    def kernel(z: int, x: int) -> Fraction:
        return noise[(x - z) % size]

    phi = tuple(Fraction(((5 * z + 2) % 9) - 4) for z in range(size))
    h = {
        (x, xp): Fraction((3 * x * x + 5 * xp + 2 * x * xp + 1) % 13 - 6)
        for x in range(size)
        for xp in range(size)
    }

    def jh(z: int) -> Fraction:
        return sum(
            kernel(z, x) * kernel(z, xp) * h[(x, xp)]
            for x in range(size)
            for xp in range(size)
        )

    for a in range(-10, 11):
        direct = sum(
            Fraction(1, size) * phi[z] * kernel(z, x) * kernel(z, xp)
            * h[((x + a) % size, (xp + a) % size)]
            for z in range(size)
            for x in range(size)
            for xp in range(size)
        )
        intertwined = sum(
            Fraction(1, size) * phi[z] * jh((z + a) % size)
            for z in range(size)
        )
        assert direct == intertwined

    rho_a = {
        (x, xp): sum(
            Fraction(1, size) * kernel(z, x) * kernel(z, xp)
            for z in range(size)
        )
        for x in range(size)
        for xp in range(size)
    }
    for a in range(-4, 5):
        for x in range(size):
            for xp in range(size):
                assert rho_a[(x, xp)] == rho_a[((x + a) % size, (xp + a) % size)]

    h1 = h
    h2 = {
        (x, xp): Fraction((7 * x + 4 * xp * xp + x * xp + 3) % 17 - 8)
        for x in range(size)
        for xp in range(size)
    }
    for a in range(-5, 6):
        for b in range(-5, 6):
            left = sum(
                rho_a[(x, xp)]
                * h1[((x + a) % size, (xp + a) % size)]
                * h2[((x + b) % size, (xp + b) % size)]
                for x in range(size)
                for xp in range(size)
            )
            n = b - a
            right = sum(
                rho_a[(x, xp)] * h1[(x, xp)]
                * h2[((x + n) % size, (xp + n) % size)]
                for x in range(size)
                for xp in range(size)
            )
            assert left == right


def sign_rows(length: int):
    return tuple(product((-1, 1), repeat=length))


def check_positive_pairwise_independent_stress() -> None:
    # Rational finite shadow: sqrt(1+delta h) is represented directly by
    # amplitudes 2/3 (seven phases) and 4/3 (five phases).
    amplitudes = (Fraction(2, 3),) * 7 + (Fraction(4, 3),) * 5
    h_values = tuple(amplitude**2 - 1 for amplitude in amplitudes)
    assert sum(h_values) == 0
    assert max(abs(value) for value in h_values) < 1
    alpha = Fraction(1, 2)
    assert alpha * max(amplitudes) < 1

    length = 3
    signs = sign_rows(length)
    joint: dict[tuple[tuple[int, ...], tuple[int, ...]], Fraction] = {
        (a, c): Fraction(0) for a in signs for c in signs
    }

    for phase in range(len(amplitudes)):
        local = tuple(amplitudes[(phase + j) % len(amplitudes)] for j in range(length))
        for epsilon in signs:
            source_weight = Fraction(1, len(amplitudes) * len(signs))
            for a in signs:
                marginal_a = Fraction(0)
                for c in signs:
                    conditional_probability = Fraction(1)
                    for j in range(length):
                        r_j = alpha * epsilon[j] * local[j]
                        factor = Fraction(1, 4) * (1 + a[j] * c[j] * r_j)
                        assert factor > 0
                        conditional_probability *= factor
                    marginal_a += conditional_probability
                    joint[(a, c)] += source_weight * conditional_probability
                # Every complete A word is fair even after fixing the source.
                assert marginal_a == Fraction(1, 2**length)

            for c in signs:
                marginal_c = Fraction(0)
                for a in signs:
                    conditional_probability = Fraction(1)
                    for j in range(length):
                        r_j = alpha * epsilon[j] * local[j]
                        conditional_probability *= Fraction(1, 4) * (
                            1 + a[j] * c[j] * r_j
                        )
                    marginal_c += conditional_probability
                assert marginal_c == Fraction(1, 2**length)

    # The two complete remote words have the fair product law.
    target = Fraction(1, 2 ** (2 * length))
    assert all(probability == target for probability in joint.values())
    assert sum(joint.values()) == 1

    epsilon_rows = sign_rows(length)
    variance = Fraction(0)
    count = 0
    for phase in range(len(amplitudes)):
        for epsilon in epsilon_rows:
            q0 = alpha * epsilon[0] * amplitudes[phase]
            variance += q0**2
            count += 1
    variance /= count
    assert variance == alpha**2

    for lag in range(1, length):
        correlation = Fraction(0)
        count = 0
        for phase in range(len(amplitudes)):
            for epsilon in epsilon_rows:
                q0 = alpha * epsilon[0] * amplitudes[phase]
                qn = alpha * epsilon[lag] * amplitudes[
                    (phase + lag) % len(amplitudes)
                ]
                correlation += q0 * qn
                count += 1
        assert correlation / count == 0

    for amplitude, h_value in zip(amplitudes, h_values):
        for epsilon in (-1, 1):
            q_value = alpha * epsilon * amplitude
            assert q_value**2 - variance == alpha**2 * h_value


def check_complex_rank_one_firewall() -> None:
    y: tuple[Gaussian, ...] = (
        (Fraction(1), Fraction(2)),
        (Fraction(-3, 2), Fraction(1, 4)),
        (Fraction(2, 3), Fraction(-5, 4)),
        (Fraction(7, 5), Fraction(3, 2)),
    )
    filters: tuple[tuple[Gaussian, ...], ...] = (
        ((Fraction(1), Fraction(0)), (Fraction(2), Fraction(1)),
         (Fraction(-1), Fraction(2)), (Fraction(3), Fraction(-1))),
        ((Fraction(2), Fraction(-1)), (Fraction(0), Fraction(1)),
         (Fraction(4), Fraction(1, 2)), (Fraction(-2), Fraction(3))),
        ((Fraction(-1), Fraction(3)), (Fraction(5), Fraction(-2)),
         (Fraction(1, 3), Fraction(4)), (Fraction(2), Fraction(2))),
        ((Fraction(3, 2), Fraction(1)), (Fraction(-1), Fraction(-1)),
         (Fraction(2), Fraction(-3)), (Fraction(5), Fraction(1, 4))),
        ((Fraction(4), Fraction(-2)), (Fraction(3), Fraction(5)),
         (Fraction(-2), Fraction(1)), (Fraction(1), Fraction(-4))),
    )

    for point in range(len(y)):
        fibers = [gmul(flt[point], y[point]) for flt in filters]
        gram = [
            [gmul(fibers[i], gconj(fibers[j])) for j in range(len(fibers))]
            for i in range(len(fibers))
        ]
        assert any(gabs2(value) != 0 for value in fibers)
        for i in range(len(fibers)):
            for j in range(len(fibers)):
                determinant = gadd(
                    gmul(gram[i][i], gram[j][j]),
                    gneg(gmul(gram[i][j], gram[j][i])),
                )
                assert determinant == ZERO


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()

    primary_required = (
        "Grouped endpoint product alone is not asserted to be equivalent",
        "`W` on `(A,rho_A)` need not be mixing",
        "The component reduction above is automatic",
        "-> grouped endpoint marginal is nonproduct",
        "positive PI self-joining",
        "missing rank-Gram identity",
        "No universal multiple-mixing theorem",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "PASS after one material scope repair",
        "Exact relative-square lift",
        "Host--Assani hypotheses and contrapositive",
        "automatic endpoint-component reduction",
        "What positivity closes, and what it does not",
        "Positive pairwise-independent stress",
        "Multiplicity-one firewall",
        "NOT PROVED",
        "OPEN.",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "<=> supply the missing grouped endpoint-product",
        "R-787 proves universal multiple mixing",
        "the grouped graph release is proved",
        "grouped endpoint product alone is equivalent to the gate",
        "OR the required grouped ergodic reduction fails",
    )
    for marker in forbidden:
        assert marker not in primary
        assert marker not in audit


def main() -> None:
    check_pins()
    check_complex_relative_square_and_grouped_face()
    check_covariant_source_faces()
    check_positive_pairwise_independent_stress()
    check_complex_rank_one_firewall()
    check_scope_contract()
    print("R-787 hostile audit checks: PASS")
    print("Certified: complex lift/faces, covariant finite intertwining, PI positivity/independence, rank-one firewall")
    print("Scope: Host--Assani hypotheses audited; graph-origin grouped release remains OPEN")


if __name__ == "__main__":
    main()

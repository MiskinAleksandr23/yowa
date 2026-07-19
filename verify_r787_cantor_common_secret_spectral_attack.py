#!/usr/bin/env python3
"""Finite exact checks for R-787.

The checker certifies the relative-square identities, the grouped-face
coefficient, a finite character audit of the positive PI stress, the
AC-amplitude/singular-square algebra, and the rank-one multiplicity
firewall.  It does not certify Host's harmonic-analysis theorem, existence
of a singular mixing transformation, a cofinal graph-WOT release, or the
open multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r787_cantor_common_secret_spectral_attack.md"

PINNED = {
    "r771_anchored_incidence_spectral_channel_attack.md":
        "52b1c850ee3de6b99d2ace8d8c8b37ef94e3b2eb366ddecde8ba49f6e8f7756e",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "G_Cantor-grouped-square-spectral-release",
        "y=P_ac y",
        "W on rho_A need not mix",
        "positive PI stress",
        "rank-Gram identity",
        "Grouped endpoint product alone is not asserted to be equivalent",
        "The component reduction above is automatic",
        "P_sing y!=0",
        "No universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in text, phrase


def shift(vector: tuple[Fraction, ...], amount: int) -> tuple[Fraction, ...]:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def check_relative_square() -> None:
    # A finite conditional kernel kappa_z on a three-point remote space.
    mu = (Fraction(2, 5), Fraction(3, 5))
    kernels = (
        (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10)),
    )
    for kernel in kernels:
        assert sum(kernel) == 1

    f = (Fraction(2), Fraction(-1), Fraction(3, 2))
    g = (Fraction(-2, 3), Fraction(4, 3), Fraction(1, 2))

    def q(a: int, b: int, z: int) -> Fraction:
        fa = shift(f, a)
        gb = shift(g, b)
        return sum(kernels[z][x] * fa[x] * gb[x] for x in range(3))

    # Pointwise conditional relative-square identity (1.5).
    for a in range(-4, 5):
        for b in range(-4, 5):
            fa = shift(f, a)
            gb = shift(g, b)
            for z in range(2):
                lifted = sum(
                    kernels[z][x] * kernels[z][xp]
                    * fa[x] * fa[xp] * gb[x] * gb[xp]
                    for x in range(3)
                    for xp in range(3)
                )
                assert lifted == q(a, b, z) ** 2

    # rho_A is the marginal of the relative square.
    rho_a = {
        (x, xp): sum(mu[z] * kernels[z][x] * kernels[z][xp] for z in range(2))
        for x in range(3)
        for xp in range(3)
    }
    assert sum(rho_a.values()) == 1

    # Exact grouped endpoint coefficient (1.11).
    f_pair = {(x, xp): f[x] * f[xp] for x in range(3) for xp in range(3)}
    for n in range(-7, 8):
        gn = shift(g, n)
        g_pair = {(x, xp): gn[x] * gn[xp] for x in range(3) for xp in range(3)}
        grouped = sum(
            rho_a[(x, xp)] * f_pair[(x, xp)] * g_pair[(x, xp)]
            for x in range(3)
            for xp in range(3)
        )
        q_norm = sum(mu[z] * q(0, n, z) ** 2 for z in range(2))
        assert grouped == q_norm


def powerset(size: int):
    for mask in range(1 << size):
        yield frozenset(index for index in range(size) if mask & (1 << index))


def check_positive_pi_stress() -> None:
    # Rational specialization of (3.4): a^2=1+h, with mean a^2=1.
    # Seven phases use a=2/3 and five phases use a=4/3.
    amplitudes = (Fraction(2, 3),) * 7 + (Fraction(4, 3),) * 5
    h_values = tuple(a * a - 1 for a in amplitudes)
    assert sum(a * a for a in amplitudes) / len(amplitudes) == 1
    assert sum(h_values) == 0
    assert max(abs(h) for h in h_values) <= 1

    alpha = Fraction(1, 2)
    assert max(alpha * a for a in amplitudes) < 1

    # Four displayed time coordinates suffice for the complete character
    # check.  Average over every independent source-sign configuration and
    # every phase of the auxiliary source system.
    time_count = 4
    epsilon_rows = tuple(itertools.product((-1, 1), repeat=time_count))

    def remote_character(i_set: frozenset[int], j_set: frozenset[int]) -> Fraction:
        total = Fraction(0)
        count = 0
        for phase in range(len(amplitudes)):
            local_a = tuple(amplitudes[(phase + j) % len(amplitudes)] for j in range(time_count))
            for epsilon in epsilon_rows:
                # Conditional independence over time.  A singleton A or C
                # factor has zero conditional mean; a paired A_j C_j has r_j.
                if i_set != j_set:
                    conditional = Fraction(0)
                else:
                    conditional = Fraction(1)
                    for j in i_set:
                        conditional *= alpha * epsilon[j] * local_a[j]
                total += conditional
                count += 1
        return total / count

    for i_set in powerset(time_count):
        for j_set in powerset(time_count):
            value = remote_character(i_set, j_set)
            if not i_set and not j_set:
                assert value == 1
            else:
                assert value == 0

    # The conditional amplitude is q_j=alpha*epsilon_j*a_j.  Its nonzero
    # lag correlations vanish by the private Bernoulli signs, while its
    # variance is alpha^2: the finite shadow of Haar spectrum.
    for lag in range(1, time_count):
        correlation = Fraction(0)
        count = 0
        for phase in range(len(amplitudes)):
            for epsilon in epsilon_rows:
                q0 = alpha * epsilon[0] * amplitudes[phase]
                qn = alpha * epsilon[lag] * amplitudes[(phase + lag) % len(amplitudes)]
                correlation += q0 * qn
                count += 1
        assert correlation / count == 0

    variance = sum(alpha * alpha * a * a for a in amplitudes) / len(amplitudes)
    assert variance == alpha * alpha

    # Squaring deletes the Bernoulli Haar carrier and exposes h pointwise.
    for amplitude, h in zip(amplitudes, h_values):
        for epsilon in (-1, 1):
            q_value = alpha * epsilon * amplitude
            assert q_value * q_value - variance == alpha * alpha * h


def check_rank_one_firewall() -> None:
    # At each spectral point every channel is a scalar multiple of one
    # fiber vector.  All 2x2 Gram minors therefore vanish although the
    # catalogue contains several distinct nonzero vectors.
    y = (Fraction(1), Fraction(2), Fraction(3), Fraction(5))
    filters = (
        (Fraction(1), Fraction(1), Fraction(1), Fraction(1)),
        (Fraction(1), Fraction(-1), Fraction(2), Fraction(0)),
        (Fraction(3), Fraction(1), Fraction(-1), Fraction(2)),
        (Fraction(2), Fraction(0), Fraction(1), Fraction(-2)),
    )
    for point in range(len(y)):
        fiber = [flt[point] * y[point] for flt in filters]
        gram = [[fiber[i] * fiber[j] for j in range(len(fiber))] for i in range(len(fiber))]
        assert any(gram[i][i] != 0 for i in range(len(fiber)))
        for i in range(len(fiber)):
            for j in range(len(fiber)):
                for k in range(len(fiber)):
                    for ell in range(len(fiber)):
                        assert gram[i][j] * gram[k][ell] == gram[i][ell] * gram[k][j]


def main() -> None:
    check_pins()
    check_report_scope()
    check_relative_square()
    check_positive_pi_stress()
    check_rank_one_firewall()
    print("R-787 exact finite checks: PASS")
    print("Certified: relative-square/grouped-face algebra, PI character stress, square band loss, rank-one Gram firewall")
    print("Not certified: Host theorem, singular mixing construction, grouped graph release, or universal multiple mixing")


if __name__ == "__main__":
    main()

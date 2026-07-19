#!/usr/bin/env python3
"""Deterministic finite checks for R-905.

The checker verifies the arbitrary-marginal top perturbation, exact
pairwise independence and strict response, the shared-root parity Walsh
formula and sharp pure-reader bound, the nonseparable replica average, and
finite cyclic shadows of the irrational-rotation joining.

It does not prove a noisy de la Rue theorem for a mixing zero-entropy
same-one-T off-diagonal graph cluster, triple mixing, universal multiple
mixing, or the existence of a graph counterexample.
"""

from __future__ import annotations

from cmath import exp, pi
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r905_noisy_delarue_attack.md"

PINNED = {
    "entropy_schur_gate_direct_attack_repaired_r879.sha256":
        "071ac22420565b10f13eff3f282fa1f955fa1ae7ea743fa88d340a2a514e234f",
    "audit_repaired_entropy_schur_gate_direct_r891.sha256":
        "c6e15ed0211434f5362dafc5837160b12ebc692c3d3dcda195f1e045fe2d5e33",
    "shared_source_replica_purification_attack_repaired_r890.sha256":
        "bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
    "replica_rank_one_extraction_attack_r900.sha256":
        "ab24fba0d530d5ec6a560bfe179a2613f5ae27c69a8ed2648dadcec0b7e10fee",
    "audit_replica_rank_one_extraction_r902.sha256":
        "7ca38adef18ac35bb5cf64f5c83fde4e39eb7181dcf0cec1f4cba297f4302aac",
    "scalar_z_interval_entropy_attack_r904.sha256":
        "3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_arbitrary_marginal_top_perturbation() -> None:
    # A deliberately nonuniform common marginal and a centered sign reader.
    pi_law = (F(1, 2), F(1, 3), F(1, 6))
    reader = (F(1), F(-1), F(-1))
    epsilon = F(1, 3)
    assert sum(pi_law, F(0)) == 1
    assert sum((p * value for p, value in zip(pi_law, reader)), F(0)) == 0
    assert len(set(pi_law)) == 3

    law = {}
    for x, y, z in product(range(3), repeat=3):
        top = reader[x] * reader[y] * reader[z]
        mass = pi_law[x] * pi_law[y] * pi_law[z] * (1 + epsilon * top)
        assert mass > 0
        law[(x, y, z)] = mass
    assert sum(law.values(), F(0)) == 1

    expected_pair = {
        (x, y): pi_law[x] * pi_law[y]
        for x, y in product(range(3), repeat=2)
    }
    for indices in ((0, 1), (0, 2), (1, 2)):
        assert marginal(law, indices) == expected_pair

    triple = sum(
        mass * reader[x] * reader[y] * reader[z]
        for (x, y, z), mass in law.items()
    )
    norm2 = sum(p * value * value for p, value in zip(pi_law, reader))
    assert norm2 == 1
    assert triple == epsilon * norm2**3 == epsilon

    # Conditional response of v(x,y)=a(x)b(y) is epsilon*c(z).
    for z in range(3):
        response = sum(
            law[(x, y, z)] * reader[x] * reader[y]
            for x, y in product(range(3), repeat=2)
        ) / pi_law[z]
        assert response == epsilon * reader[z]
    theta = epsilon**2
    assert 0 < theta < 1


def walsh(signs, mask: int) -> int:
    value = 1
    for index, sign in enumerate(signs):
        if mask & (1 << index):
            value *= sign
    return value


def walsh_reader(signs, coefficients) -> F:
    return sum(
        (coefficient * walsh(signs, mask)
         for mask, coefficient in enumerate(coefficients)),
        F(0),
    )


def parity_joint(rows: int, rho: F):
    law = {}
    for root in (-1, 1):
        for ys in product((-1, 1), repeat=rows):
            for zs in product((-1, 1), repeat=rows):
                mass = F(1, 2)
                for y, z in zip(ys, zs):
                    mass *= F(1, 4) * (1 + rho * root * y * z)
                assert mass > 0
                law[(root, ys, zs)] = mass
    assert sum(law.values(), F(0)) == 1
    return law


def check_parity_walsh_and_pure_bound() -> None:
    rows = 4
    rho = F(2, 5)
    law = parity_joint(rows, rho)
    size = 1 << rows

    catalogues = (
        (
            tuple(F(((7 * mask + 1) % 11) - 5, 7) for mask in range(size)),
            tuple(F(((5 * mask + 3) % 13) - 6, 9) for mask in range(size)),
        ),
        (
            tuple(F(1) if mask == 1 else F(0) for mask in range(size)),
            tuple(F(1) if mask == 1 else F(0) for mask in range(size)),
        ),
        (
            tuple(F((-1) ** mask, mask + 1) for mask in range(size)),
            tuple(F((mask % 3) - 1, mask + 2) for mask in range(size)),
        ),
    )

    for fhat, ghat in catalogues:
        direct = sum(
            mass * root * walsh_reader(ys, fhat) * walsh_reader(zs, ghat)
            for (root, ys, zs), mass in law.items()
        )
        predicted = sum(
            (rho ** mask.bit_count()) * fhat[mask] * ghat[mask]
            for mask in range(size)
            if mask.bit_count() % 2 == 1
        )
        assert direct == predicted

        f_norm2 = sum(value * value for value in fhat)
        g_norm2 = sum(value * value for value in ghat)
        assert direct * direct <= rho * rho * f_norm2 * g_norm2

    # The odd-sector diagonal singular weights are rho^|S| and their
    # maximum is rho, attained exactly on singleton Walsh characters.
    odd_weights = {
        mask: rho ** mask.bit_count()
        for mask in range(1, size)
        if mask.bit_count() % 2 == 1
    }
    assert max(odd_weights.values()) == rho
    assert all(weight == rho for mask, weight in odd_weights.items()
               if mask.bit_count() == 1)

    # Dictatorship attains the pure coefficient bound exactly.
    dictatorship = sum(
        mass * root * ys[0] * zs[0]
        for (root, ys, zs), mass in law.items()
    )
    assert dictatorship == rho

    # Yet the two full remote role bundles are not independent for m>=2.
    cross = sum(
        mass * ys[0] * ys[1] * zs[0] * zs[1]
        for (_, ys, zs), mass in law.items()
    )
    assert cross == rho * rho
    assert sum(mass * ys[0] * ys[1]
               for (_, ys, _), mass in law.items()) == 0
    assert sum(mass * zs[0] * zs[1]
               for (_, _, zs), mass in law.items()) == 0


def check_replica_average_and_finite_support() -> None:
    rho = F(2, 5)
    for rows in range(1, 8):
        law = parity_joint(rows, rho)
        average_norm2 = sum(
            mass * F(sum(y * z for y, z in zip(ys, zs)), rows) ** 2
            for (_, ys, zs), mass in law.items()
        )
        expected = rho * rho + (1 - rho * rho) / rows
        assert average_norm2 == expected

        for root in (-1, 1):
            response = sum(
                2 * mass * F(sum(y * z for y, z in zip(ys, zs)), rows)
                for (a, ys, zs), mass in law.items() if a == root
            )
            assert response == rho * root
        ratio2 = rho * rho / expected
        assert ratio2 < 1
        if rows > 1:
            previous = rho * rho / (
                rho * rho + (1 - rho * rho) / (rows - 1)
            )
            assert ratio2 > previous

        # Every packet-parity word has positive likelihood under both roots,
        # so no finite exact decoder of the root exists.
        for hs in product((-1, 1), repeat=rows):
            plus = prod((F(1 + rho * h, 2) for h in hs), start=F(1))
            minus = prod((F(1 - rho * h, 2) for h in hs), start=F(1))
            assert plus > 0 and minus > 0


def finite_circle_joining(q: int, beta: F):
    assert q % 2 == 1
    graph = {}
    product_law = {}
    for u, v, w in product(range(q), repeat=3):
        product_law[(u, v, w)] = F(1, q**3)
        if w == (2 * v - u) % q:
            graph[(u, v, w)] = F(1, q**2)
    law = {
        point: (1 - beta) * product_law[point] + beta * graph.get(point, F(0))
        for point in product_law
    }
    assert sum(law.values(), F(0)) == 1
    return law


def check_rotation_joining_finite_shadows() -> None:
    beta = F(2, 5)
    for q in (5, 7, 11):
        law = finite_circle_joining(q, beta)
        pair_mass = F(1, q**2)
        for indices in ((0, 1), (0, 2), (1, 2)):
            got = marginal(law, indices)
            assert len(got) == q**2
            assert all(mass == pair_mass for mass in got.values())

        floor = (1 - beta) * F(1, q**3)
        assert all(mass >= floor > 0 for mass in law.values())

        # The graph relation is equivariant under the common +1 rotation.
        for u, v in product(range(q), repeat=2):
            w = (2 * v - u) % q
            assert (w + 1) % q == (2 * ((v + 1) % q) - ((u + 1) % q)) % q

        # Character chi_-1(u) chi_2(v) conjugate(chi_1(w)) has expectation
        # beta: it is one on the graph component and averages to zero on the
        # independent product component.
        omega = exp(2j * pi / q)
        correlation = sum(
            float(mass) * omega ** ((-u + 2 * v - w) % q)
            for (u, v, w), mass in law.items()
        )
        assert abs(correlation - float(beta)) < 1e-12

        # Conditional W|U,V is never a point mass when beta<1.
        for u, v in product(range(q), repeat=2):
            conditional = {
                w: law[(u, v, w)] / pair_mass for w in range(q)
            }
            assert sum(conditional.values(), F(0)) == 1
            assert all(mass > 0 for mass in conditional.values())
            assert max(conditional.values()) < 1

    # A rational mechanical-word shadow has Sturmian complexity n+1 below
    # the approximation scale.  The report uses the exact irrational fact.
    q, step, interval = 89, 34, 34
    sequence = tuple(
        1 if (time * step) % q >= q - interval else 0
        for time in range(q)
    )
    for length in range(1, 9):
        words = {
            tuple(sequence[(start + offset) % q] for offset in range(length))
            for start in range(q)
        }
        assert len(words) == length + 1, (length, len(words))


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Theorem 3.5",
        "uniform block law and common integer extensions",
        "lambda_e(x,y,z)=pi(x)pi(y)pi(z)",
        "sum_(|S| odd) rho^|S| fhat(S)ghat(S)",
        "injective/pure-tensor",
        "W=2V-U mod 1",
        "no nontrivial periodic factor",
        "The joining `lambda_G` is not",
        "Law(W|U=u,V=v)=(1-beta)m+beta delta_(2v-u)",
        "not mixing",
        "G_R905-same-T-fixed-syntax-hardening",
        "G_scalar-Z-fixed-palette-below-gap-Schur-tensorization(2)",
        "R-904 FIXED-PALETTE UNIFORM MOVING COMPLEXITY INCORPORATED",
        "6H(P_[0,N))=o(N)",
        "uniform-complexity half of the moving",
        "linear block MI / conditional innovation;               OPEN",
        "or the stronger positive-density conditional-innovation",
        "it is enough, more strongly",
        "uniformly bound the hard decoder with a growing",
        "same-one-T fully separated",
        "same-one-T graph counterexample;                         NONE",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "mixing zero-entropy strict firewall is constructed",
        "pairwise independence implies uniform block law",
        "triple mixing from twofold mixing;                       PROVED",
        "universal finite-order mixing;                           PROVED",
        "same-one-T graph counterexample;                         PROVED",
        "G_R905-same-T-fixed-channel-information-release",
        "moving below-gap family additionally needs the independent",
        "equivalently positive-density conditional",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_arbitrary_marginal_top_perturbation()
    check_parity_walsh_and_pure_bound()
    check_replica_average_and_finite_support()
    check_rotation_joining_finite_shadows()
    check_report_scope()
    print("R-905 exact finite checks: PASS")
    print("Noisy de la Rue inference from stationary PI data: FALSE")
    print("Mixing same-one-T off-diagonal strict release: OPEN")


if __name__ == "__main__":
    main()

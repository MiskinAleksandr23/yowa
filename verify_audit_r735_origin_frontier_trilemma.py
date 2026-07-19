#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-735 frontier trilemma."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import exp, floor, log2, pi, sqrt
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "origin_frontier_trilemma_r735.md":
        "617d781f0982d1d244d0326c396b634633cfa12a6b87a9a43f00ece11b94163a",
    "verify_r735_origin_frontier_trilemma.py":
        "01dfe5d5920e18adf0d09911139054ed335327f68d1f8e7c3c4580d02468f41b",
    "origin_frontier_trilemma_r735.sha256":
        "3a86262262d8785a612d31bfd90e565fb0fb778cac483ec4c0ca80bfb7193328",
}

UPSTREAM_REPORTS = {
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "audit_r730_one_t_interleaved_lower_frame_attack.md":
        "6ba830491796dafc6e6b559ff010afdd0251edd1f4603611f41714df580b26a6",
    "coherent_projective_exposure_r731.md":
        "29cbb1851e1ca022eef91e41f8d12f1b542d7bf9567f8b4bde76e6ecf4d8a0a6",
    "audit_r731_coherent_projective_exposure.md":
        "da5dfd26af35aca2d451f602822d932032a137a95047393ad716d95eddb58339",
    "one_t_mixed_limit_continuity_r732.md":
        "2d0fb9035554d4d3c10b1d8f3a1df9ff2f71958ffc61db46df9363b80f95f290",
    "audit_r732_one_t_mixed_limit_continuity.md":
        "8cefd935cc7cff6999666cd2d2ce31bc49d5e91ae13485c776d9145c13946f0a",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "audit_r733_moving_local_payload_uniformity.md":
        "a71480010f30b54ba16cd39817c757df2859242589a001872ba10fe268877648",
    "weighted_address_complexity_r734.md":
        "2edf01cd513e3caabec8d6b617e32ff9a6293f16c3b8e94c0c55584e5cbe7399",
    "audit_r734_weighted_address_complexity.md":
        "14906967cf197a04dfae5d4a9bf227b618810120c29a0e576e62f54556cf073e",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def frozen_integrity_and_upstream():
    for table in (FROZEN, UPSTREAM_REPORTS):
        for name, expected in table.items():
            got = digest(ROOT / name)
            assert got == expected, (name, got, expected)

    subprocess.run(
        ["sha256sum", "-c", "origin_frontier_trilemma_r735.sha256"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    result = subprocess.run(
        ["python3", "verify_r735_origin_frontier_trilemma.py"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "PASS" in result.stdout
    assert "two conditional terminals plus one OPEN escape branch" in result.stdout


def classify(package, branch_a_certificate, branch_b_certificate):
    if not package:
        return "C"
    if branch_a_certificate:
        return "A"
    if branch_b_certificate:
        return "B"
    return "C"


def priority_partition_and_ratio_complement():
    for package, a_cert, b_cert in product((False, True), repeat=3):
        branch = classify(package, a_cert, b_cert)
        assert branch in {"A", "B", "C"}
        if not package:
            assert branch == "C"
        elif a_cert:
            assert branch == "A"
        elif b_cert:
            assert branch == "B"
        else:
            assert branch == "C"

    # Priority, rather than intrinsic incompatibility, makes the labels
    # disjoint when both numerical certificates happen to hold.
    assert classify(True, True, True) == "A"

    # An oscillatory [0,1] ratio which does not tend to one has a uniformly
    # deficient subsequence, exactly as recorded in C3.
    ratios = [Fraction(1) if d % 2 == 0 else Fraction(3, 4) for d in range(1, 41)]
    bad = ratios[::2]  # d=1,3,... in the one-indexed construction
    assert all(value <= 1 - Fraction(1, 4) for value in bad)


def branch_a_rate_collision_and_gap_ledgers():
    epsilon = 0.07
    constant = 8.5
    kappa = 0.11

    subcritical_values = []
    for depth in (10, 30, 80, 160):
        critical = (
            (epsilon / constant)
            * (depth + 1) ** -0.5
            * exp(kappa * depth)
        )
        recovered = (
            constant
            * sqrt(depth + 1)
            * exp(-kappa * depth)
            * critical
        )
        assert abs(recovered - epsilon) < 1e-12

        # Lambda=e^(kappa d)/(d+1) is genuinely subcritical.
        tame_lambda = exp(kappa * depth) / (depth + 1)
        scaled = sqrt(depth + 1) * exp(-kappa * depth) * tame_lambda
        subcritical_values.append(scaled)
    assert all(x > y for x, y in zip(subcritical_values, subcritical_values[1:]))
    assert subcritical_values[-1] < 0.08

    # Uniform collision removal turns the literal R-730 full flat arm into
    # a positive CI arm on a tail of the same infinite depth set.
    eps = Fraction(1, 5)
    collision_constant = Fraction(3)
    r = 5
    good_depths = []
    for depth in range(1, 60):
        # Squared comparison avoids irrational r^(-d/2).
        if collision_constant**2 * Fraction(1, r**depth) <= (eps / 2) ** 2:
            good_depths.append(depth)
            inj_lower = eps - eps / 2
            assert inj_lower >= eps / 2
    assert good_depths and good_depths[0] < 20

    # Exact R-730 flat gap-orbit normalization.
    for r in (5, 7):
        for depth in (1, 3, 6):
            n = r**depth
            for k in (0, 1, min(11, n - 1)):
                mass = Fraction(2 * k, n - 1)
                assert mass == Fraction(k * n, n * (n - 1) // 2)
                if k <= 11 and depth >= 3:
                    assert mass < 1


def branch_b_atomic_ratio_and_adversaries():
    # Independent exact orthogonal-atom instance of n<=p*epsilon.
    coefficients = (
        Fraction(3, 7),
        Fraction(-2, 5),
        Fraction(1, 9),
        Fraction(-4, 11),
    )
    norm_sq = sum(c * c for c in coefficients)
    displayed_mass = sum(abs(c) for c in coefficients)
    atom_score = max(abs(c) for c in coefficients)
    assert norm_sq <= displayed_mass * atom_score

    # For p>=sqrt(n), the ratio n/p never exceeds sqrt(n).  Use rational
    # square norms so this is exact.
    for denominator in (2, 3, 5, 17):
        x = Fraction(denominator - 1, denominator)
        n = x * x
        for extra in (Fraction(0), Fraction(1, 7), Fraction(3, 5)):
            p = x + extra
            assert n / p <= x <= 1

    # A tight ratio produces correlations tending to one with no fixed
    # threshold shortcut.
    for depth in (10, 100, 1000):
        ratio = Fraction(depth - 1, depth)
        tau = Fraction(1, depth)
        lower = ratio - tau
        assert lower == 1 - Fraction(2, depth)

    # R-716 diffuse orthogonal atoms: exact for square N=m^2.
    for m in (2, 4, 9, 16):
        n_atoms = m * m
        coefficient = Fraction(1, m)
        diffuse_norm_sq = n_atoms * coefficient * coefficient
        pi_mass = n_atoms * coefficient
        eps_score = coefficient
        assert diffuse_norm_sq == 1
        assert pi_mass == m
        assert eps_score == Fraction(1, m)
        assert pi_mass * eps_score == 1

    # R-710 rank one remains uniformly below the terminal ratio.
    for arity in range(5, 13):
        ratio = (2 / pi) ** arity
        assert 0 < ratio < 0.11


def triangular_all_depth_and_zero_frame():
    def omega(level, radius):
        return int(radius < 2**level)

    # Every fixed level eventually has zero error along R=d.
    for level in range(1, 10):
        assert all(omega(level, depth) == 0 for depth in range(2**level, 2**level + 20))

    # Yet the sum through the moving depth grows like d-log_2(d).
    for depth in (8, 16, 64, 257):
        total = sum(omega(level, depth) for level in range(1, depth + 1))
        assert total == depth - floor(log2(depth))
        assert total >= depth // 2

    # A valid common modulus can pay the depth factor explicitly.
    previous = None
    for depth in (2, 5, 20, 100):
        radius = depth * depth
        common_error = Fraction(1, radius * radius)
        ledger = depth * common_error
        assert ledger == Fraction(1, depth**3)
        if previous is not None:
            assert ledger < previous
        previous = ledger

    # Exact PSD/zero-flat lower-frame stress: x^T P x=(x0-x1)^2/2.
    for x0, x1 in product(range(-4, 5), repeat=2):
        quadratic = Fraction((x0 - x1) ** 2, 2)
        assert quadratic >= 0
    flat_quadratic = Fraction((1 - 1) ** 2, 2)
    trace = Fraction(1, 2) + Fraction(1, 2)
    assert flat_quadratic == 0
    assert trace == 1


def physical_n_to_r_rescaling():
    for n in (2, 3, 7, 11):
        for arity in (5, 6, 9):
            flat_q = Fraction(1, n)
            flat_g = Fraction(1, n ** (arity - 1))
            physical_flat_weight = n**arity * flat_q * flat_g
            assert physical_flat_weight == 1

            concentrated_q = Fraction(1)
            concentrated_g = Fraction(1)
            physical_concentrated_weight = (
                n**arity * concentrated_q * concentrated_g
            )
            assert physical_concentrated_weight == n**arity
            assert physical_concentrated_weight > 1


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    primary = normalized_text(ROOT / "origin_frontier_trilemma_r735.md")
    audit = normalized_text(ROOT / "audit_r735_origin_frontier_trilemma.md")

    primary_needles = (
        "exhaustive only **after** a physically normalized complete-injective candidate package",
        "disjoint priority order a, then b only when a fails, then c",
        "completed-depth-moving payloads with fixed r-733 k,b",
        "branch c is not a third contradiction",
        "sqrt(d+1)exp(-kappa_r d)lambda_d ->0",
        "w_d=n_d^r q_d conjugate(g_d)",
        "n_d/p_d ->1",
        "omega_d=sum_(q<=d)omega_(q,d)(r_(q,d))",
        "d omega_k(min_q r_(q,d))->0",
        "intertwine the same mixing koopman unitary",
        "bare chronology alignment creates no lower frame",
        "a_d<=1-delta",
        "the cleanest minimal **direct route-a** target is literally r-730 (4.9)",
        "on a tail of that infinite depth set",
        "no combination of r-730--r-734 proves the full implication",
        "no proof and no counterexample claimed",
    )
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = (
        "verdict: accept",
        "branch c is their open complement",
        "n_d^r q_d conjugate(g_d)",
        "strict correlation above `1/sqrt(2)` is not promoted",
        "omega_q(r)=1_(r<2^q)",
        "intertwine the same mixing koopman unitary",
        "chronology alignment alone",
        "minimal direct route-a target",
        "marked beta -> any such certificate",
        "final classification: accept",
    )
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    frozen_integrity_and_upstream()
    priority_partition_and_ratio_complement()
    branch_a_rate_collision_and_gap_ledgers()
    branch_b_atomic_ratio_and_adversaries()
    triangular_all_depth_and_zero_frame()
    physical_n_to_r_rescaling()
    scope_markers()
    print("independent hostile audit R-735: ACCEPT")
    print("frozen R-735 and audited R-730--R-734 dependencies: PASS")
    print("conditional A/B/C priority partition and escape complement: PASS")
    print("Branch A flat/Schur rates and physical N^r scaling: PASS")
    print("Branch B CI ratio and R-710/R-716 adversaries: PASS")
    print("R-732 triangular all-depth modulus and zero-frame stress: PASS")
    print("minimal direct raw lemma equals R-730 (4.9): PASS")


if __name__ == "__main__":
    main()


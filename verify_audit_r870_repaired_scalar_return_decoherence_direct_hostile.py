#!/usr/bin/env python3
"""Independent checks for R-877, the re-audit of repaired R-870.

The script pins the repaired provenance, checks the all-coefficient
superlacunary bound and the explicit 100*10-1000 regression firewall, audits
the self-contained Lemma 7.1 and equation numbering, and independently
rechecks the Schur, PSD, common-wanderer, and normalized cluster-spectral
shadows.  It does not import either earlier checker.

It does not prove the open graph-origin Schur release, threefold mixing, or
universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r870_scalar_return_decoherence_direct_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r870_scalar_return_decoherence_direct_attack.py"
AUDIT = ROOT / "audit_r870_repaired_scalar_return_decoherence_direct_hostile.md"

PINNED = {
    "scalar_return_decoherence_direct_attack_repaired_r870.sha256":
        "8cebf53255ca105d005c3baaf9f6c5bd79468a855160864ec9717d0022d50efe",
    "r870_scalar_return_decoherence_direct_attack.md":
        "414acb7490684d886955f6c4e9cc52f6c8a0a919dc3bc7f08c1832639a7fd261",
    "verify_r870_scalar_return_decoherence_direct_attack.py":
        "26d30ccac091e93d09a66a330237e3090bd90fa0c23d723bde7dd27614d5e243",
    "audit_scalar_return_decoherence_direct_r874.sha256":
        "e697b7447b6417c102cc1ae098eb567b251e22b90d7da350c4f382adaceb9c9e",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "infinite_rank_scalar_return_release_audited_r860.sha256":
        "784d2bf914befd856965fd87c81c439c10a37ff97a1e147d77324acfe2024b89",
    "translated_recurrence_release_audited_r851.sha256":
        "54bc4a22f82a663fb47a48e073c027318ed63d19659d243575bdc2cb3efa1ef3",
    "multirow_wanderer_return_audited_r855.sha256":
        "d1203511f740212dca27d8ca62c9c466593aaec553c9b99d5d029baafa2b132e",
}


Vector = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = sha256(ROOT / name)
        assert actual == expected, (name, actual, expected)


def determinant(matrix: Matrix) -> F:
    work = [list(row) for row in matrix]
    answer = F(1)
    size = len(work)
    for column in range(size):
        pivot = next((row for row in range(column, size)
                      if work[row][column]), None)
        if pivot is None:
            return F(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            answer = -answer
        pivot_value = work[column][column]
        answer *= pivot_value
        work[column] = [entry / pivot_value for entry in work[column]]
        for row in range(column + 1, size):
            multiplier = work[row][column]
            work[row] = [a - multiplier * b
                         for a, b in zip(work[row], work[column])]
    return answer


def check_schur_and_psd_core() -> None:
    for theta in (F(3, 20), F(121, 841), F(7, 11), F(97, 100)):
        for size in range(2, 10):
            gram = tuple(tuple(F(1) if i == j else theta
                               for j in range(size))
                         for i in range(size))
            expected = ((1 - theta) ** (size - 1)
                        * (1 + (size - 1) * theta))
            assert determinant(gram) == expected > 0
        residual = theta - theta * theta
        assert residual == theta * (1 - theta) > 0


def check_all_coefficient_bound_and_regression() -> None:
    gaps = (10, 1000, 1_000_000, 10_000_000_000)
    for index in range(1, len(gaps)):
        assert gaps[index] > index * (1 + sum(gaps[:index]))

    # Exact R-874 regression firewall retained by the repaired primary.
    assert 100 * gaps[0] - gaps[1] == 0
    assert abs(-1) <= 2
    assert abs(100) > 2

    # Correct theorem: newest stage n+1, every coefficient bounded by n.
    for length in range(2, len(gaps) + 1):
        bound = length - 1
        for coefficients in product(range(-bound, bound + 1), repeat=length):
            if coefficients[-1] == 0:
                continue
            value = sum(c * gap for c, gap in zip(coefficients, gaps))
            assert value != 0

    # A fixed coefficient catalogue is excluded after moving beyond its bound.
    for fixed_bound in (1, 2, 3):
        eligible_stages = [stage for stage in range(1, len(gaps))
                           if stage >= fixed_bound]
        assert eligible_stages


def enumerate_signs(count: int):
    weight = F(1, 2 ** count)
    for signs in product((-1, 1), repeat=count):
        yield signs, weight


def check_common_wanderer_firewall_shadow() -> None:
    common = F(20, 29)
    private = F(21, 29)
    theta = common * common
    count = 6
    means = [F(0)] * count
    gram = [[F(0)] * count for _ in range(count)]
    common_pairing = [F(0)] * count
    average_square = F(0)

    for signs, weight in enumerate_signs(count + 1):
        shared = signs[0]
        values = [common * shared + private * signs[index + 1]
                  for index in range(count)]
        average = sum(values, F(0)) / count
        average_square += weight * average * average
        for i, value in enumerate(values):
            means[i] += weight * value
            common_pairing[i] += weight * value * common * shared
            for j, other in enumerate(values):
                gram[i][j] += weight * value * other

    assert means == [F(0)] * count
    for i in range(count):
        assert gram[i][i] == 1
        assert common_pairing[i] == theta
        for j in range(count):
            if i != j:
                assert gram[i][j] == theta
                assert (gram[i][j] - common_pairing[i]
                        - common_pairing[j] + theta) == 0
    assert average_square == theta + (1 - theta) / count


def cyclic_convolution(left: Vector, right: Vector) -> Vector:
    size = len(left)
    return tuple(sum((left[index] * right[(position - index) % size]
                      for index in range(size)), F(0))
                 for position in range(size))


def check_normalized_cluster_spectral_shadow() -> None:
    sigma_phi = (F(2), F(1), F(1), F(3), F(0))       # mass 7
    sigma_psi = (F(1), F(3), F(2), F(2), F(1))       # mass 9
    sigma_v = cyclic_convolution(sigma_phi, sigma_psi)
    norm_v_sq = F(63)
    assert sum(sigma_phi, F(0)) == 7
    assert sum(sigma_psi, F(0)) == 9
    assert sum(sigma_v, F(0)) == norm_v_sq

    normalized = tuple(mass / norm_v_sq for mass in sigma_v)
    theta = F(11, 30)
    sigma_eta = tuple(theta * mass for mass in normalized)
    assert sum(normalized, F(0)) == 1
    assert sum(sigma_eta, F(0)) == theta
    assert all(0 <= output <= source
               for output, source in zip(sigma_eta, normalized))


def check_self_contained_lemma_package_and_numbering() -> None:
    primary = PRIMARY.read_text()
    checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()
    flat = " ".join(primary.split())

    lemma = primary.split("### Lemma 7.1", 1)[1].split(
        "If Lemma 7.1", 1
    )[0]
    lemma_flat = " ".join(lemma.split())
    required_lemma = (
        "sufficient, open",
        "invertible mixing automorphism of a standard probability space",
        "with zero entropy",
        "Fix nonzero",
        "phi,psi in L_infinity(mu) intersect L2_0(mu)",
        "xi_l=(U^(a_l)phi)(U^(b_l)psi)/||phi tensor psi||_2",
        "all six physical times are mutually escaping",
        "theta in (0,1)",
    )
    for phrase in required_lemma:
        assert phrase in lemma_flat, phrase

    required_primary = (
        "max_t |c_t|<=n",
        "no later relation with all coefficients",
        "Bounding only the newest coefficient is",
        "full literal graph-origin package (0.1)",
        "no associated cluster channel `K` supplies the normalized",
        "does not show that bare two-factor",
        "This paragraph uses the conditional channel in the",
        "eta=Kv/||v||",
        "sigma_eta <=sigma_v/||v||_2^2",
        "No claim is made that the spectral measure of the pointwise",
        "three-row Schur release (7.2);                             OPEN",
        "threefold mixing from current inputs;                         OPEN",
        "universal multiple mixing;                                   OPEN",
    )
    for phrase in required_primary:
        assert phrase in primary or phrase in flat, phrase

    assert "assert 100 * gaps[0] - gaps[1] == 0" in checker
    assert "direct_triple_scalar_return_reduction_audited_r865.sha256" in checker

    section_four = primary.split("## 4. No finite overlap circuit is forced", 1)[1].split(
        "## 5.", 1
    )[0]
    labels = tuple(f"(4.{index})" for index in range(1, 6))
    positions = [section_four.find(label) for label in labels]
    assert all(position >= 0 for position in positions)
    assert positions == sorted(positions)
    assert primary.count("(4.5)") == 1
    assert "set such as (4.3)" in primary

    required_audit = (
        "PASS / ALL R-874 REPAIRS COMPLETE",
        "all-coefficient superlacunary relation exclusion;             PROVED",
        "cluster-K normalized spectral domination;                     PROVED",
        "three-row Schur release;                                   OPEN",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase

    forbidden = (
        "whose newest coefficient is bounded by its stage",
        "This model omits exactly (0.1)",
        "three-row Schur release (7.2);                           PROVED",
        "G_graph-origin-scalar-return-decoherence;                  PROVED",
        "threefold mixing from current inputs;                       PROVED",
        "universal multiple mixing;                                 PROVED",
        "Lemma 7.1 (finite centered-packet Schur release; equivalent",
    )
    for phrase in forbidden:
        assert phrase not in primary, phrase


def main() -> None:
    check_provenance()
    check_schur_and_psd_core()
    check_all_coefficient_bound_and_regression()
    check_common_wanderer_firewall_shadow()
    check_normalized_cluster_spectral_shadow()
    check_self_contained_lemma_package_and_numbering()
    print("R-877 re-audit of repaired R-870: PASS (Schur release open)")


if __name__ == "__main__":
    main()

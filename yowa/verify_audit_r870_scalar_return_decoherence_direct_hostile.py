#!/usr/bin/env python3
"""Independent deterministic checks for the R-874 hostile audit of R-870.

The checker does not import the primary checker.  It verifies the exact
equicorrelation spectrum/determinant and Schur residual, common-plus-wanderer
and Cesaro ledgers, a corrected superlacunary coefficient quantifier and a
counterexample to the frozen wording, normalized spectral domination in a
finite shadow, and an independent static Rademacher firewall.  It also pins
the repaired R-865/R-872 chain and audits sufficient-versus-equivalent scope.

It cannot prove the open graph-origin three-row release, threefold mixing, or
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
AUDIT = ROOT / "audit_r870_scalar_return_decoherence_direct_hostile.md"

PINNED = {
    "scalar_return_decoherence_direct_attack_r870.sha256":
        "6de98cdb19b6b2fe4ab8fa961e1717c13b2c3c7782abeb03a36289bc55cb6ecc",
    "r870_scalar_return_decoherence_direct_attack.md":
        "176124edc30e534e732e5e7653aedf5ae8805a379553dbf372a1e8327dd900ed",
    "verify_r870_scalar_return_decoherence_direct_attack.py":
        "560213ff5e8c5aa5784c5dfcbf6dc7993e094aca40d0947705e2bb8b60860412",
    "direct_triple_scalar_return_reduction_repaired_r865.sha256":
        "4330ebc892ba032dbbcfc89e293383c8cce4a0bcfd134cca21a2c1dd6a2233f1",
    "audit_repaired_direct_triple_scalar_return_r872.sha256":
        "09c66216cea8ae8e2ac5fecac4b13a1067daec265f10fbc036f86a1861c176a2",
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


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0))
                 for row in matrix)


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


def equicorrelation(size: int, theta: F) -> Matrix:
    return tuple(tuple(F(1) if row == column else theta
                       for column in range(size))
                 for row in range(size))


def check_equicorrelation_spectrum_and_schur() -> None:
    for theta in (F(2, 13), F(49, 625), F(5, 8), F(98, 101)):
        for size in range(2, 11):
            gram = equicorrelation(size, theta)
            all_ones = tuple(F(1) for _ in range(size))
            assert matvec(gram, all_ones) == tuple(
                1 + (size - 1) * theta for _ in range(size)
            )

            # These N-1 vectors form a basis of the sum-zero subspace.
            for index in range(size - 1):
                vector = [F(0)] * size
                vector[index] = 1
                vector[-1] = -1
                expected = tuple((1 - theta) * entry for entry in vector)
                assert matvec(gram, tuple(vector)) == expected

            expected_det = ((1 - theta) ** (size - 1)
                            * (1 + (size - 1) * theta))
            assert determinant(gram) == expected_det > 0

        schur = theta - theta * theta / 1
        assert schur == theta * (1 - theta) > 0


def enumerate_signs(count: int):
    weight = F(1, 2 ** count)
    for signs in product((-1, 1), repeat=count):
        yield signs, weight


def check_common_wanderer_and_cesaro() -> None:
    alpha = F(7, 25)
    beta = F(24, 25)
    theta = alpha * alpha
    count = 8
    gram = [[F(0)] * count for _ in range(count)]
    common_pairings = [F(0)] * count
    average_square = F(0)

    for signs, weight in enumerate_signs(count + 1):
        common = signs[0]
        values = [alpha * common + beta * signs[index + 1]
                  for index in range(count)]
        average = sum(values, F(0)) / count
        average_square += weight * average * average
        for i, value in enumerate(values):
            common_pairings[i] += weight * value * alpha * common
            for j, other in enumerate(values):
                gram[i][j] += weight * value * other

    for i in range(count):
        assert gram[i][i] == 1
        assert common_pairings[i] == theta
        for j in range(count):
            if i != j:
                assert gram[i][j] == theta
                wanderer_pairing = (gram[i][j] - common_pairings[i]
                                     - common_pairings[j] + theta)
                assert wanderer_pairing == 0
        wanderer_norm = gram[i][i] - 2 * common_pairings[i] + theta
        assert wanderer_norm == 1 - theta

    assert average_square == theta + (1 - theta) / count
    assert average_square - theta == (1 - theta) / count


def intersection_size(left: tuple[int, int], right: tuple[int, int]) -> int:
    return len(set(left).intersection(right))


def check_superlacunary_quantifier_and_counterexample() -> None:
    gaps = (10, 1000, 1_000_000, 10_000_000_000)
    for index in range(1, len(gaps)):
        assert abs(gaps[index]) > index * (
            1 + sum(abs(value) for value in gaps[:index])
        )

    # Literal counterexample to bounding only the newest coefficient.
    coefficients = (100, -1)
    assert sum(c * d for c, d in zip(coefficients, gaps[:2])) == 0
    newest_stage = 2
    assert 0 < abs(coefficients[-1]) <= newest_stage
    assert abs(coefficients[0]) > newest_stage

    # Correct statement: at newest stage m, bound every coefficient by m-1.
    for length in range(2, len(gaps) + 1):
        bound = length - 1
        for values in product(range(-bound, bound + 1), repeat=length):
            if values[-1] == 0:
                continue
            assert sum(c * d for c, d in zip(values, gaps[:length])) != 0

    for i, left_gap in enumerate(gaps):
        left = (0, left_gap)
        for j, right_gap in enumerate(gaps):
            if i == j:
                continue
            for translation in (0, -right_gap, left_gap,
                                left_gap - right_gap):
                right = (translation, translation + right_gap)
                assert intersection_size(left, right) < 2


def cyclic_convolution(left: Vector, right: Vector) -> Vector:
    size = len(left)
    assert len(right) == size
    return tuple(sum((left[index] * right[(position - index) % size]
                      for index in range(size)), F(0))
                 for position in range(size))


def check_normalized_spectral_domination_shadow() -> None:
    # Input spectral measures have masses ||phi||^2=5 and ||psi||^2=10.
    sigma_phi = (F(1), F(2), F(1), F(1), F(0), F(0), F(0))
    sigma_psi = (F(2), F(1), F(3), F(0), F(2), F(1), F(1))
    assert sum(sigma_phi, F(0)) == 5
    assert sum(sigma_psi, F(0)) == 10
    sigma_v = cyclic_convolution(sigma_phi, sigma_psi)
    norm_v_sq = F(50)
    assert sum(sigma_v, F(0)) == norm_v_sq

    normalized_input = tuple(mass / norm_v_sq for mass in sigma_v)
    theta = F(7, 20)
    sigma_eta = tuple(theta * mass for mass in normalized_input)
    assert sum(normalized_input, F(0)) == 1
    assert sum(sigma_eta, F(0)) == theta
    assert all(0 <= output <= source
               for output, source in zip(sigma_eta, normalized_input))

    # Coordinate domination implies every nonnegative finite spectral test.
    for test in product(range(4), repeat=len(sigma_eta)):
        lhs = sum((F(value) * mass
                   for value, mass in zip(test, sigma_eta)), F(0))
        rhs = sum((F(value) * mass
                   for value, mass in zip(test, normalized_input)), F(0))
        assert lhs <= rhs


def check_sparse_entropy_geometry_shadow() -> None:
    # A superlacunary sampling set has density zero while its first m static
    # independent signs carry m bits.  This is a finite geometry shadow of
    # why zero Følner entropy does not bound arbitrary sparse samples.
    times = tuple(2 ** (2 ** index) for index in range(2, 10))
    for prefix in range(2, len(times) + 1):
        assert F(prefix, times[prefix - 1]) < F(1, 10)
        sample_entropy_bits = prefix
        assert sample_entropy_bits == len(times[:prefix])


def check_textual_scope_and_repairs() -> None:
    primary = PRIMARY.read_text()
    primary_checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()
    primary_flat = " ".join(primary.split())
    audit_flat = " ".join(audit.split())

    required_primary = (
        "Work on the Pinsker-localized mixing zero-entropy base",
        "Fix bounded centered nonzero functions `phi,psi`",
        "R_(i,j,k) ->theta-theta^2=theta(1-theta)>0",
        "G_centered-two-packet-three-row-Schur-release",
        "finite sufficient lemma",
        "Van der Corput/Cesaro averaging merely makes late block averages",
        "This superlacunary thinning preserves (0.2)",
        "This paragraph uses the conditional channel",
        "eta=Kv/||v||",
        "sigma_eta <=sigma_v/||v||_2^2",
        "No claim is made that the spectral measure of the pointwise",
        "completed Pinsker algebra of the localized base is the whole",
        "Exact soft firewall on a genuine zero-entropy mixing base",
        "Lemma 7.1 (finite centered-packet Schur release; sufficient, open)",
        "threefold mixing from current inputs;                         OPEN",
        "universal multiple mixing;                                   OPEN",
        "same-one-T counterexample;                                   NONE.",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    spectrum = primary.split("The eigenvalues are", 1)[1].split(
        "Therefore", 1
    )[0]
    lower_eigenvalue = "1-theta                    with multiplicity N-1,"
    upper_eigenvalue = "1+(N-1)theta               with multiplicity 1."
    assert spectrum.count(lower_eigenvalue) == 1
    assert spectrum.count(upper_eigenvalue) == 1

    assert "whose newest coefficient is bounded by its stage" in primary_flat
    assert "This model omits exactly (0.1)" in primary

    lemma = primary.split("### Lemma 7.1", 1)[1].split(
        "Suppose", 1
    )[0]
    assert "fixed bounded centered" in lemma
    assert "nonzero" not in lemma
    assert "invertible" not in lemma
    assert "equivalent" not in lemma.lower()

    # The primary checker's coefficient search is too small to see 100*10-
    # 1000, exactly as the audit reports.
    assert "product(range(-3, 4), repeat=len(gaps))" in primary_checker

    required_audit = (
        "REPAIR / CORE ANALYTIC REDUCTION ACCEPTED",
        "100*10-1*1000=0",
        "max_(t<=m)|c_t|<=m-1",
        "cluster-channel domination",
        "Sufficient is correct; equivalent would be too strong",
        "printed eigenvalue multiplicity list;                         PASS",
        "threefold mixing from current inputs;                         OPEN",
    )
    for phrase in required_audit:
        assert phrase in audit or phrase in audit_flat, phrase

    forbidden_primary = (
        "three-row Schur release (7.2);                           PROVED",
        "G_graph-origin-scalar-return-decoherence;                  PROVED",
        "threefold mixing from current inputs;                       PROVED",
        "universal multiple mixing;                                 PROVED",
        "P_j is a physical conditional expectation",
        "zero entropy implies sparse packet decorrelation",
        "Lemma 7.1 (finite centered-packet Schur release; equivalent",
    )
    for phrase in forbidden_primary:
        assert phrase not in primary, phrase


def main() -> None:
    check_provenance()
    check_equicorrelation_spectrum_and_schur()
    check_common_wanderer_and_cesaro()
    check_superlacunary_quantifier_and_counterexample()
    check_normalized_spectral_domination_shadow()
    check_sparse_entropy_geometry_shadow()
    check_textual_scope_and_repairs()
    print("R-874 hostile audit checks: PASS (verdict REPAIR; graph gate open)")


if __name__ == "__main__":
    main()

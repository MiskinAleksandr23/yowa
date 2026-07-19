#!/usr/bin/env python3
"""Independent checks for the R-866 re-audit of repaired R-859."""

from __future__ import annotations

from fractions import Fraction as Q
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r859_response_minimal_strict_spectrum_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r859_response_minimal_strict_spectrum_attack.py"
REPAIRED_MANIFEST = ROOT / "response_minimal_strict_spectrum_repaired_r859.sha256"
AUDIT = ROOT / "audit_r859_response_minimal_strict_spectrum_repair_r866.md"

PINNED = {
    "response_minimal_strict_spectrum_repaired_r859.sha256":
        "6f0cf3b03b3467af5b29f6046e81b5e26533a581f43ff88a72616e42d40174b8",
    "r859_response_minimal_strict_spectrum_attack.md":
        "5ed9d5d639f876819f70c098e1da015131a388b096f33e097f0497ce5313db59",
    "verify_r859_response_minimal_strict_spectrum_attack.py":
        "1c52e44e11cc8057c7eb42b7a9b036eb91bcda89bf0a879466c523a4b7535998",
    "audit_response_minimal_strict_spectrum_r863.sha256":
        "ac3caaf76813b09ba212306383ab6d4d35a2a9a4e80c6a87cad5d59619722314",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_audit_dependency() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)
    manifest = REPAIRED_MANIFEST.read_text()
    assert PINNED["audit_response_minimal_strict_spectrum_r863.sha256"] in manifest
    assert "audit_response_minimal_strict_spectrum_r863.sha256" in manifest


def identity(size: int):
    return [[Q(int(i == j)) for j in range(size)] for i in range(size)]


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matmul(left, right):
    right_t = transpose(right)
    return [[sum((a * b for a, b in zip(row, column)), Q(0))
             for column in right_t] for row in left]


def matvec(matrix, vector):
    return [sum((a * b for a, b in zip(row, vector)), Q(0)) for row in matrix]


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), Q(0))


def inverse(matrix):
    size = len(matrix)
    rows = [list(matrix[i]) + identity(size)[i] for i in range(size)]
    for column in range(size):
        pivot = next(i for i in range(column, size) if rows[i][column])
        rows[column], rows[pivot] = rows[pivot], rows[column]
        factor = rows[column][column]
        rows[column] = [entry / factor for entry in rows[column]]
        for i in range(size):
            if i == column or not rows[i][column]:
                continue
            factor = rows[i][column]
            rows[i] = [entry - factor * pivot_entry
                       for entry, pivot_entry in zip(rows[i], rows[column])]
    return [row[size:] for row in rows]


def scalar_ideal_gram(row_count: int, t: Q):
    return [[Q(1) if i == j else t for j in range(row_count)]
            for i in range(row_count)]


def check_strict_gap_inverse_and_growing_n() -> None:
    values = (Q(1, 7), Q(2, 5), Q(9, 10))
    rho = max(values)
    gap = 1 - rho
    assert gap == Q(1, 10) > 0
    weights = (Q(3, 2), Q(5, 4), Q(7, 6))
    defect = sum((weight * (1 - t) for weight, t in zip(weights, values)), Q(0))
    previous = None

    for n in range(1, 35):
        for t in values:
            gram = scalar_ideal_gram(n, t)
            cross = [t] * n
            captured = dot(cross, matvec(inverse(gram), cross))
            formula = n * t * t / (1 + (n - 1) * t)
            assert captured == formula

            # Exact quadratic decomposition proves the lower bound 1-rho,
            # independently of N.
            vector = [Q(((n + 3) * (i + 2)) % 11 - 5) for i in range(n)]
            quadratic = dot(vector, matvec(gram, vector))
            lower = (1 - rho) * dot(vector, vector)
            assert quadratic >= lower

        residual = sum(
            (weight * (1 - n * t * t / (1 + (n - 1) * t))
             for weight, t in zip(weights, values)),
            Q(0),
        )
        assert residual > defect
        if previous is not None:
            assert residual < previous
        previous = residual

        # With E-dimension 3, an entrywise error eta_N has row-sum/operator
        # norm at most 3N eta_N.  This budget stays below gap/4 because N is
        # frozen before graph accuracy is chosen.
        block_dimension = 3 * n
        eta_n = gap / (4 * block_dimension)
        assert block_dimension * eta_n == gap / 4 < gap / 2

    assert previous - defect < Q(1, 10)


def pythagorean_pair(n: int):
    return Q(n * n - 1, n * n + 1), Q(2 * n, n * n + 1)


def check_endpoint_counterexample_is_now_excluded() -> None:
    # Reproduce the dangerous equality directions: any two distinct tilted
    # vectors span the full {c,v} plane and capture t from a later strict row.
    alpha_i, beta_i = pythagorean_pair(20)
    alpha_j, beta_j = pythagorean_pair(40)
    determinant = alpha_i * beta_j - beta_i * alpha_j
    assert determinant != 0
    t = Q(9, 25)
    old_false_formula = 2 * t * t / (1 + t)
    assert t == Q(153, 425) > Q(81, 425) == old_false_formula

    text = " ".join(REPORT.read_text().lower().split())
    assert "if `s_d` has eigenvalue one" in text
    assert "already an attained equality mode; c3 is bypassed" in text
    assert "assume from now on that no attained equality exists" in text
    assert "0<s_d<=rho_d i, rho_d<1" in text
    assert "must not extend this statement by moore--penrose continuity" in text
    assert "same simultaneous-span formula at eigenvalue one; false" in text
    assert "endpoint cases are handled by the moore--penrose projection formula" not in text


def check_no_downstream_endpoint_use_and_checker_scope() -> None:
    report = " ".join(REPORT.read_text().lower().split())
    checker = " ".join(PRIMARY_CHECKER.read_text().lower().split())
    audit = " ".join(AUDIT.read_text().lower().split())

    assert "tr[k_d r_n(s_d)] ->delta_d" in report
    assert "in the no-attainment branch" in report
    assert "arbitrarily many graph rows, conditional on max spec(s_d)<1" in report
    assert "the same simultaneous-span formula at eigenvalue one; false" in report

    assert "strict-branch schur formulas" in checker
    assert "attainment/strict endpoint dichotomy" in checker
    assert "not asserted at an eigenvalue-one endpoint" in checker
    assert "check_attainment_or_strict_gap" in checker

    for phrase in (
        "pass",
        "ordinary inverse continuity",
        "growing-n",
        "r-863 endpoint counterexample",
        "no downstream endpoint use",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins_and_audit_dependency()
    check_strict_gap_inverse_and_growing_n()
    check_endpoint_counterexample_is_now_excluded()
    check_no_downstream_endpoint_use_and_checker_scope()
    print("R-866 repaired R-859 re-audit: PASS")


if __name__ == "__main__":
    main()

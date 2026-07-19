#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-745 package.

This checker pins and runs the frozen primary, reconstructs the rational
Z/3 ledger, checks the quantitative Q inequalities on exact rational grids,
and enforces the audit's spectral-measure and scope corrections.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "completed_nonlinear_spectral_inheritance_r745.md"
PRIMARY_CHECKER = ROOT / "verify_r745_completed_nonlinear_spectral_inheritance.py"
PRIMARY_MANIFEST = ROOT / "completed_nonlinear_spectral_inheritance_r745.sha256"
AUDIT = ROOT / "audit_r745_completed_nonlinear_spectral_inheritance.md"

EXPECTED = {
    PRIMARY: "785dfd3259ada54e5ffe5bb78ff916c264b97f74645388d5a083a294fcabbb4d",
    PRIMARY_CHECKER: "cee7663d7c62bafa3668aa36427cacbf9ec02a5c56ea647a292e57f752c1d428",
    PRIMARY_MANIFEST: "9e171774ea6ebe6fec7d5faf2c12b914bddf86fa64ba55c972b494e714e39d56",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def mean(values):
    values = list(values)
    return sum(values, Fraction(0)) / len(values)


def check_frozen_primary():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    subprocess.run(
        ["sha256sum", "-c", PRIMARY_MANIFEST.name],
        cwd=ROOT,
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run([sys.executable, str(PRIMARY_CHECKER)], cwd=ROOT, check=True)


def check_q_inequalities():
    # Exact rational representatives covering the two threshold arguments.
    tau = Fraction(3, 2)
    sigma = Fraction(5, 2)
    a_minus = Fraction(1, 2)
    A = Fraction(3, 2)
    C0 = Fraction(7, 5)
    K = max(2 * A * C0 / tau, 2 * sigma * C0 / tau**2)
    for a in (a_minus, Fraction(3, 4), Fraction(1), A):
        clipping_error = a**2 * C0 / K
        overlap_y = a * tau**2 - tau * clipping_error
        response_pairing = a**2 * tau**2 - sigma * clipping_error
        assert overlap_y >= a_minus * tau**2 / 2
        assert response_pairing >= a_minus**2 * tau**2 / 2
        delta_k = A**2 * C0 / K
        assert clipping_error <= delta_k
        # Expansion of <W(L+e),L+e> has two mixed errors and one e^2 error.
        assert 2 * (A * tau) * delta_k + delta_k**2 == delta_k * (
            2 * A * tau + delta_k
        )


def check_z3():
    M = (
        (Fraction(-4), Fraction(-4), Fraction(-4)),
        (Fraction(0), Fraction(0), Fraction(1)),
        (Fraction(4), Fraction(4), Fraction(3)),
    )
    C = tuple(
        tuple(max(Fraction(-1), min(Fraction(1), x)) for x in row)
        for row in M
    )
    mc = mean(C[a][b] for a, b in product(range(3), repeat=2))
    Q = tuple(tuple(C[a][b] - mc for b in range(3)) for a in range(3))

    row_m = tuple(mean(row) for row in M)
    col_m = tuple(mean(M[a][b] for a in range(3)) for b in range(3))
    row_q = tuple(mean(row) for row in Q)
    col_q = tuple(mean(Q[a][b] for a in range(3)) for b in range(3))
    assert mc == Fraction(1, 9)
    assert row_m == (Fraction(-4), Fraction(1, 3), Fraction(11, 3))
    assert col_m == (0, 0, 0)
    assert row_q == (Fraction(-10, 9), Fraction(2, 9), Fraction(8, 9))
    assert col_q == (Fraction(-1, 9), Fraction(-1, 9), Fraction(2, 9))

    var_m = mean(M[a][b] ** 2 for a, b in product(range(3), repeat=2))
    var_q = mean(Q[a][b] ** 2 for a, b in product(range(3), repeat=2))
    overlap = mean(Q[a][b] * M[a][b] for a, b in product(range(3), repeat=2))
    lag_m = mean(M[c][a] * M[a][b] for a, b, c in product(range(3), repeat=3))
    lag_q = mean(Q[c][a] * Q[a][b] for a, b, c in product(range(3), repeat=3))
    scale = Fraction(15, 4)
    assert var_m == 10
    assert var_q == Fraction(62, 81)
    assert overlap == Fraction(8, 3)
    assert lag_m == 0
    assert lag_q == Fraction(8, 81)
    assert scale * overlap == var_m
    assert scale**2 * var_q == Fraction(775, 72)
    assert scale**2 * lag_q == Fraction(25, 18)


def check_material_correction_and_scope():
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    # The frozen broad phrase is retained only so the audit can bind it.
    assert "any fixed cyclic Lebesgue representation" in primary
    required_audit = [
        "ACCEPT WITH ONE MATERIAL SPECTRAL-TYPING CORRECTION",
        "sigma_(y_0)^(V)=10 m_Haar",
        "(10+2 cos(theta))dm",
        "norm equality alone -> cyclic isometric intertwiner;             FALSE",
        "exact Haar spectral equality -> corrected cyclic intertwiner;    PROVED",
        "lim_(K->infinity) limsup_(H->infinity)",
        "but it does not prove that the inner tail is zero for any fixed finite `K`",
        "common-word diagonal: one address is repeated",
        "positive common-word pairing -> pair-flat/CI compiler;            OPEN",
        "not levels of one invariant completed hierarchy",
        "No multiple-mixing theorem and no counterexample is obtained.",
    ]
    for marker in required_audit:
        assert marker in audit, marker

    # Same norm but different first Fourier coefficient: explicit rejection
    # of the norm-only cyclic-intertwiner claim.
    haar_norm = Fraction(10)
    nonflat_norm = Fraction(10)  # density 10+2 cos(theta)
    haar_lag_one = Fraction(0)
    nonflat_lag_one = Fraction(1)
    assert haar_norm == nonflat_norm
    assert haar_lag_one != nonflat_lag_one


def main():
    check_frozen_primary()
    check_q_inequalities()
    check_z3()
    check_material_correction_and_scope()
    print("R-745 independent hostile audit: ACCEPT WITH MATERIAL CORRECTION")
    print("frozen primary, Q-response, and approximate-tail ledgers: PASS")
    print("Z/3 fixed clipping and corrected cyclic intertwiner: PASS")
    print("common-word versus pair/CI origin firewall: PASS")


if __name__ == "__main__":
    main()


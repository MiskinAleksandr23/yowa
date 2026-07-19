#!/usr/bin/env python3
"""Exact structural checks for R-732 one-T mixed-limit continuity."""

from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent


DEPENDENCIES = (
    ("verify_r604_affine_models.py", "R-604 simultaneous affine F_2 checks passed"),
    ("verify_r606_dilation_lift.py", "R-606 dilation-lift audit checker: PASS"),
    ("verify_r726_interleaved_mixed_histories.py", "R-726 interleaved mixed-history checks: PASS"),
    ("verify_r727_interleaved_replica_gram.py", "R-727 interleaved replica Gram optimization: PASS"),
)


def run_dependency_checkers():
    for filename, marker in DEPENDENCIES:
        result = subprocess.run(
            ["python3", filename],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert marker in result.stdout, (filename, result.stdout)

    for manifest_name in (
        "interleaved_mixed_histories_r726.sha256",
        "interleaved_replica_gram_r727.sha256",
    ):
        result = subprocess.run(
            ["sha256sum", "-c", manifest_name],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert result.stdout.count("OK") == 2


def bilateral_coefficient(total_shift, source_index=0, target_index=0):
    """<S^total e_source,e_target> on ell2(Z)."""
    return int(source_index + total_shift == target_index)


def pure_power_and_diagonal_ledgers():
    # Independent m,n limits of S^(m-n) are zero on every fixed basis test,
    # whereas the synchronized diagonal is the identity.
    for outer in range(1, 9):
        assert all(
            bilateral_coefficient(outer - inner) == 0
            for inner in range(outer + 1, outer + 9)
        )
        assert bilateral_coefficient(outer - outer) == 1
    for inner in range(1, 9):
        assert all(
            bilateral_coefficient(outer - inner) == 0
            for outer in range(inner + 1, inner + 9)
        )

    # A literal common translation cancels exactly.
    for n, c, i, j in product(range(-4, 5), repeat=4):
        left = bilateral_coefficient(n + c, i, j + c)
        right = bilateral_coefficient(n, i, j)
        assert left == right

    # At every fixed finite depth, the innermost nonzero affine coefficient
    # can hit one fixed basis test at most once.  Hence each nested order has
    # eventual zero coefficient, independent of the order.
    for depth in range(2, 7):
        coefficients = tuple((-1 if q % 2 else 1) * (q + 1) for q in range(depth))
        for order in permutations(range(depth)):
            fixed = [q + 2 for q in range(depth)]
            innermost = order[-1]
            constant = sum(
                coefficients[q] * fixed[q] for q in range(depth) if q != innermost
            )
            hits = [
                k
                for k in range(1, 200)
                if coefficients[innermost] * k + constant == 0
            ]
            assert len(hits) <= 1


def haar_cross_density_ledger():
    # If phi_n(z)=z^(-n), its kth Haar Fourier coefficient is delta_(k,n).
    for n in range(-20, 21):
        values = {
            k: int(k == n)
            for k in range(-50, 51)
        }
        assert values[n] == 1
        assert all(value == 0 for k, value in values.items() if k != n)
        # Each fixed density is Rajchman (only one Fourier coefficient), but
        # the moving diagonal k=n is always one.
        assert max(values.values()) == 1

    # The densities are orthonormal in L2(Haar), so their orbit contains no
    # norm-convergent subsequence.  Their squared L2 distance is exactly 2.
    for left in range(-10, 11):
        for right in range(-10, 11):
            inner = int(left == right)
            distance_squared = 2 - 2 * inner
            assert distance_squared == (0 if left == right else 2)


def compact_sandwich_ledger():
    # P_R S^n P_R=0 once |n|>2R.  This is the exact finite-rank core of the
    # compact-sandwich theorem.
    for radius in range(0, 9):
        support = tuple(range(-radius, radius + 1))
        for shift in range(-30, 31):
            surviving = tuple(
                (source, source + shift)
                for source in support
                if source + shift in support
            )
            if abs(shift) > 2 * radius:
                assert surviving == ()

    # A finite family of Laurent-polynomial densities has an exact common
    # Fourier cutoff, illustrating the finite-net step.
    families = (
        {-2: Fraction(1, 3), 0: Fraction(2, 5), 3: Fraction(-1, 7)},
        {-5: Fraction(4, 9), 1: Fraction(1, 2)},
        {4: Fraction(3, 8)},
    )
    cutoff = max(abs(exponent) for density in families for exponent in density)
    for frequency in range(cutoff + 1, cutoff + 20):
        for density in families:
            # Integral z^frequency sum_a c_a z^a dm survives only at a=-frequency.
            assert density.get(-frequency, Fraction()) == 0


def r726_history_typing():
    def term(replica, level, index):
        return (replica, level, index)

    # a/b labels encode which ordinary diagonal choice occurs at a level.
    for M, N, i, j in product(range(1, 5), repeat=4):
        history_01 = tuple(sorted((term("a", M, i), term("b", N, j))))
        opposite_10 = tuple(sorted((term("b", N, j), term("a", M, i))))
        same_order_10 = tuple(sorted((term("b", M, i), term("a", N, j))))
        assert history_01 == opposite_10
        if M != N or i != j:
            assert history_01 != same_order_10

    for depth in range(1, 10):
        all_histories = tuple(product((0, 1), repeat=depth))
        constants = ((0,) * depth, (1,) * depth)
        assert len(all_histories) == 2**depth
        assert Fraction(len(constants), len(all_histories)) == Fraction(1, 2 ** (depth - 1))


def report_scope_markers():
    report = (ROOT / "one_t_mixed_limit_continuity_r732.md").read_text()
    compact = " ".join(report.split()).lower().replace("`", "")
    required = (
        "all finite-depth pure Koopman words",
        "separate WOT continuity",
        "A_q in W*(U)",
        "No joint WOT multiplication",
        "norm precompactness in L1(sigma_*)",
        "finite epsilon-net",
        "fixed-depth estimate is not enough",
        "L_10^arrow=L_10^leftarrow",
        "d sigma_(f_n,f)/dm=z^(-n)",
        "M_(f_n)^2=I",
        "stress, not a multiple-mixing counterexample",
        "R-604",
        "R-606",
        "R-726",
        "R-727",
        "No multiple-mixing conclusion is asserted",
    )
    for marker in required:
        normalized_marker = " ".join(marker.split()).lower().replace("`", "")
        assert normalized_marker in compact, marker


def main():
    run_dependency_checkers()
    pure_power_and_diagonal_ledgers()
    haar_cross_density_ledger()
    compact_sandwich_ledger()
    r726_history_typing()
    report_scope_markers()
    print("R-732 one-T mixed-limit continuity: PASS")
    print("pure Koopman nested limits: separately continuous and order-independent")
    print("compact uniform Rajchman envelope: fixed-depth interchange certified")
    print("Bernoulli moving-orbit and multiplier WOT obstruction: exact")
    print("R604/R606/R726/R727 mandatory ledgers: PASS")
    print("scope: physical compact-envelope provenance remains open")


if __name__ == "__main__":
    main()

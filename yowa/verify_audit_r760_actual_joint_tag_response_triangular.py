#!/usr/bin/env python3
"""Independent hostile checks for corrected R-760E Route E."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r760_actual_joint_tag_response_triangular.md"
AUDIT = ROOT / "audit_r760_actual_joint_tag_response_triangular.md"
FROZEN = {
    "r760_actual_joint_tag_response_triangular.md":
        "207eb2abdd7b95af166f751e25fffcb8ad3bdaf9e5313c755495567c23d14452",
    "verify_r760_actual_joint_tag_response_triangular.py":
        "603df29e698efe98a34697a1fc365e62288b87c5e7d3518aa812ea8b7db13a52",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_and_dependencies() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "actual_joint_tag_response_triangular_r760.sha256",
        "direct_der_r758.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r760_actual_joint_tag_response_triangular.py",
        "verify_r758_direct_der.py",
        "verify_self_audit_r758_direct_der.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def check_beta_fixed_level_scope() -> None:
    beta0 = Fraction(4, 5)
    beta = beta0
    lower_bounds = []
    for level in range(10):
        expected = beta0 ** (2**level)
        assert beta == expected > 0
        lower_bounds.append(beta)
        beta *= beta

    # Every fixed level is positive, but there is no uniform-in-level lower
    # bound in the displayed recursion when beta0<1.
    assert all(lower_bounds[j + 1] < lower_bounds[j]
               for j in range(len(lower_bounds) - 1))
    assert lower_bounds[-1] < Fraction(1, 10**40)


def check_prefix_dilution() -> None:
    q2 = Fraction(11, 7)
    reader_budget = Fraction(13, 5)
    for arity in (5, 6, 9):
        for depth in range(2, 10):
            total_words = arity**depth
            for prefix in range(depth + 1):
                prefix_words = arity**prefix
                projected = Fraction(prefix_words, total_words) * q2
                expected = q2 / arity ** (depth - prefix)
                assert projected == expected

                # Squared Cauchy response bound B times projected energy.
                response_square_bound = reader_budget * projected
                assert response_square_bound == (
                    reader_budget * q2 / arity ** (depth - prefix)
                )

            # Any fixed K-cell linear span loses K/N of the flat energy.
            for fixed_cells in (1, 2, 7):
                if fixed_cells <= total_words:
                    energy = Fraction(fixed_cells, total_words) * q2
                    assert energy <= Fraction(fixed_cells, arity**depth) * q2

    # A fixed response threshold bounds the missing suffix length.
    arity = 6
    threshold_square = Fraction(1, arity**4)
    allowed = [gap for gap in range(15)
               if Fraction(1, arity**gap) >= threshold_square]
    assert allowed == [0, 1, 2, 3, 4]


def check_simultaneous_rectangle_triangularity() -> None:
    stages = 18
    c_star = Fraction(3, 5)
    grouped = {j: c_star + Fraction(j, 10000)
               for j in range(1, stages + 1)}
    errors = {n: Fraction(1, 4 ** (n + 2))
              for n in range(1, stages + 1)}

    # Stress both sides of each allowed rectangle error independently.
    means: dict[tuple[int, int], Fraction] = {}
    for n in range(1, stages + 1):
        for j in range(1, n + 1):
            sign = 1 if (3 * n + j) % 2 else -1
            means[n, j] = grouped[j] + sign * errors[n]
            assert abs(means[n, j] - grouped[j]) <= errors[n]
        assert means[n, n] >= c_star - errors[n]

    for j in range(1, stages + 1):
        ell = max(
            max(Fraction(0), means[j, j] - means[n, j])
            for n in range(j, stages + 1)
        )
        assert ell <= errors[j] + max(errors[n] for n in range(j, stages + 1))
        assert ell <= 2 * errors[j]

    increments = []
    for n in range(1, stages):
        increment = max(
            abs(means[n + 1, j] - means[n, j])
            for j in range(1, n + 1)
        )
        assert increment <= errors[n] + errors[n + 1]
        increments.append(increment)
    assert sum(increments, Fraction(0)) < Fraction(1, 10)

    # Concrete finite-family rectangle proxy: one common sufficiently late
    # singleton product rectangle controls every old finite array at once.
    for family_size in range(1, 12):
        tail = 1000 * family_size
        worst_error = max(
            sum(Fraction(1, tail + coordinate + 1)
                for coordinate in range(2 * depth))
            for depth in range(1, family_size + 1)
        )
        assert worst_error < Fraction(1, 400)


def check_legal_sorting_firewall() -> None:
    # p(n)=(0,n,2n): prior signed-gap spread is 4n and the next adjacent
    # digit-gap class separation is only the next scale.
    for first, second in ((100, 101), (101, 100)):
        prior_spread = 4 * first
        next_separation = second
        assert next_separation < prior_spread

    # Current symmetric total survives point-dependent sorting; an old
    # natural-prefix cylinder generally does not.
    points = (
        ((9, 1), (2, 0), (5, 0)),
        ((1, 0), (8, 1), (4, 0)),
    )
    for levels in points:
        current = sum(mark for _scale, mark in levels)
        old_prefix = levels[0][1]
        sorted_levels = tuple(sorted(levels))
        assert sum(mark for _scale, mark in sorted_levels) == current
        if levels[0] != sorted_levels[0]:
            # At least one displayed point changes the old cylinder.
            assert old_prefix != sorted_levels[0][1] or levels == points[1]


def check_tightness_and_suffix_quantifiers() -> None:
    # Cofinal first-coordinate blocks escape every fixed finite set.
    blocks = {n: tuple(range(20 * n, 20 * n + 5)) for n in range(1, 80)}
    for cutoff in (5, 30, 100, 400):
        finite = set(range(cutoff))
        late = cutoff // 20 + 2
        assert all(not finite.intersection(blocks[n])
                   for n in range(late, 80))

    # Rotating best child: best suffix response is one at every depth, but a
    # fixed branch (fixed first child) responds at only one depth.
    for depth in range(1, 100):
        assert max(int(child == depth) for child in range(1, 101)) == 1
    for first_child in range(1, 100):
        responses = tuple(int(first_child == depth) for depth in range(1, 101))
        assert sum(responses) == 1


def check_corrected_der_equivalence_scope() -> None:
    # DER -> tight point laws with exactly stable old responses.
    branch = tuple((5 * index + 1) % 3 for index in range(60))

    def response(prefix: tuple[int, ...]) -> Fraction:
        return Fraction(3, 4) + Fraction(sum(prefix) % 2, 10)

    current = []
    for j in range(1, 30):
        old = response(branch[:j])
        current.append(old)
        for n in range(j, 40):
            assert response(branch[:n][:j]) == old
    assert min(current) >= Fraction(3, 4)

    # Corrected material boundary: positive K_j=1/j, tight point laws and
    # ell=0 do not yield a uniform DER constant on any infinite subsequence.
    weak = tuple(Fraction(1, j) for j in range(1, 500))
    assert all(value > 0 for value in weak)
    assert weak[-1] < Fraction(1, 400)
    for j, value in enumerate(weak[:50], start=1):
        later_old_values = tuple(value for _n in range(j, 100))
        assert max(max(Fraction(0), value - item) for item in later_old_values) == 0


def check_scope_text() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    for phrase in (
        "one constant `c_0>0`",
        "mere pointwise positivity is not equivalent to DER",
        "necessary but far from sufficient scalar diagnostic",
        "best continuation has response one at every depth",
        "simultaneously preserve all previously frozen response means",
        "G_legal-rect",
        "strictly stronger than (5.5)",
        "uniform current lower bound",
        "No unrestricted lower frame",
    ):
        assert phrase in primary, phrase

    for phrase in (
        "ACCEPT after two material scope corrections",
        "Individually positive",
        "rotating-child example",
        "finite coupled scalar arrays",
        "containment qualifier is material",
        "not yet a theorem",
        "one common lower bound",
        "neither multiple mixing nor a graph counterexample",
    ):
        assert phrase in audit, phrase

    forbidden = (
        "mere positivity is equivalent to DER",
        "(5.5) is equivalent to tightness",
        "G_legal-rect;                                                    PROVED",
        "Route E proves multiple mixing",
        "graph counterexample is obtained",
    )
    combined = primary + audit
    for phrase in forbidden:
        assert phrase not in combined, phrase


def main() -> None:
    check_frozen_and_dependencies()
    check_beta_fixed_level_scope()
    check_prefix_dilution()
    check_simultaneous_rectangle_triangularity()
    check_legal_sorting_firewall()
    check_tightness_and_suffix_quantifiers()
    check_corrected_der_equivalence_scope()
    check_scope_text()
    print("Independent corrected R-760E hostile audit: PASS")


if __name__ == "__main__":
    main()

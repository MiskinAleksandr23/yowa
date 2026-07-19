#!/usr/bin/env python3
"""Independent hostile checks for R-763 legal-band chronology attack."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r763_legal_band_chronology_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r763_legal_band_chronology_attack.py"
AUDIT = ROOT / "audit_r763_legal_band_chronology_attack.md"

FROZEN = {
    "r763_legal_band_chronology_attack.md":
        "41e15077f38004d067d259f5dedddb7325be7e9b825913d39834efdf68f54175",
    "verify_r763_legal_band_chronology_attack.py":
        "48175242e207d5552116a2d17d80d8c371ccd3a0d666b7fbf04227140b5a9562",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "legal_band_chronology_attack_r763.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(PRIMARY_CHECKER)],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "R-763 legal-band chronology checks: PASS" in proc.stdout


def gaps(digits: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted({right - left for left in digits for right in digits}))


def gap_spread(digits: tuple[int, ...]) -> int:
    values = gaps(digits)
    return values[-1] - values[0]


def amplified_digits(a: int, b: int, s: int) -> tuple[int, ...]:
    return tuple(i * a for i in range(1, s + 1)) + tuple(
        i * b for i in range(1, s + 1)
    )


def check_arithmetic_r730_typing() -> None:
    # For p_i(n)=in, persistent original-row gap classes are indexed by
    # the slope j-i.  The zero class is precisely the loops.
    for r in (5, 6, 8):
        classes: dict[int, list[tuple[int, int]]] = {}
        for left, right in product(range(r), repeat=2):
            classes.setdefault(right - left, []).append((left, right))
        assert classes[0] == [(i, i) for i in range(r)]
        assert all(len(edges) <= r for edges in classes.values())

        s = r - 1
        kappa = 2 * (s - 1)
        for a1 in (1, 7, 31, 100):
            for b1 in (1, 3, 17):
                digits = amplified_digits(a1, b1, s)
                B1 = gap_spread(digits)
                assert B1 >= kappa * b1
                assert (s - 1) * b1 in gaps(digits)
                assert -(s - 1) * b1 in gaps(digits)

                for a2 in (1, 7, 40, 1000):
                    if a2 > B1:
                        assert a2 > kappa * b1

        # Coarse condition is necessary, not sufficient.  A large left
        # scale makes the true first-level spread much larger.
        b1 = 1
        a1 = 100
        a2 = kappa + 1
        B1 = gap_spread(amplified_digits(a1, b1, s))
        assert a2 > kappa * b1
        assert not (a2 > B1)

    # In the amplified row, the loop/adjacent-left class difference is
    # a_M and hence cannot be eventually constant.
    a_sequence = tuple(M * M + M for M in range(1, 100))
    assert all(a_sequence[i + 1] > a_sequence[i] for i in range(len(a_sequence) - 1))
    assert len(set(a_sequence[-20:])) == 20


def triangular(kappa: int, a: int, b: int) -> int:
    return int(kappa * b >= a)


def check_triangular_limits_and_quantifier_gap() -> None:
    for kappa in (1, 4, 6, 10):
        for a in range(1, 80):
            b0 = (a + kappa - 1) // kappa
            assert all(triangular(kappa, a, b) == 1
                       for b in range(b0, b0 + 30))
        for b in range(1, 80):
            a0 = kappa * b + 1
            assert all(triangular(kappa, a, b) == 0
                       for a in range(a0, a0 + 30))

        # The strict legal band is globally cofinal in the product cone.
        for H in range(1, 100):
            b = H
            a = kappa * H + 1
            assert min(a, b) >= H
            assert kappa * b < a
            assert triangular(kappa, a, b) == 0

        # It is not recursively cofinal in grouped order a then b: once a
        # is fixed, every legal b is bounded above.
        for a in range(1, 100):
            legal_b = tuple(b for b in range(1, 500) if kappa * b < a)
            cap = (a - 1) // kappa
            assert all(b <= cap for b in legal_b)
            assert not any(b > cap for b in legal_b)

    # A finite-point realization clause makes the final telescope valid.
    c = Fraction(3, 4)
    for depth in range(2, 30):
        Q = depth * (depth - 1) // 2
        losses = tuple(Fraction(1, depth**4) for _ in range(Q))
        approximation = Fraction(1, depth**2)
        physical = c - sum(losses, Fraction(0)) - approximation
        assert physical >= c - Fraction(3, 2 * depth**2)
        if depth >= 4:
            assert physical > 0


def mean(values: tuple[int | Fraction, ...]) -> Fraction:
    return sum((Fraction(value) for value in values), Fraction(0)) / len(values)


def exact_expected_abs_sum(N: int) -> Fraction:
    return Fraction(
        sum(comb(N, plus) * abs(2 * plus - N) for plus in range(N + 1)),
        2**N,
    )


def check_majority_scale() -> None:
    for N in (3, 5, 7, 9, 11):
        configurations = tuple(product((-1, 1), repeat=N))
        totals = tuple(sum(config) for config in configurations)
        labels = tuple(1 if total > 0 else -1 for total in totals)
        beta = mean(tuple(abs(total) for total in totals)) / N
        assert beta == exact_expected_abs_sum(N) / N
        assert beta * beta <= Fraction(1, N)

        for word in range(N):
            assert mean(tuple(
                config[word] * label
                for config, label in zip(configurations, labels)
            )) == beta

        for left in range(N):
            for right in range(N):
                if left == right:
                    continue
                bare = mean(tuple(
                    config[left] * config[right] for config in configurations
                ))
                assert bare == 0
                assert bare - beta * beta == -beta * beta

        collective = (N - 1) * beta * beta
        assert collective > Fraction(1, 3)

    target = 2 / math.pi
    errors = []
    for N in (21, 51, 101, 201, 401):
        beta = float(exact_expected_abs_sum(N) / N)
        collective = (N - 1) * beta * beta
        errors.append(abs(collective - target))
    assert errors[-1] < 0.01
    assert errors[-1] < errors[0]


def check_r478_scope() -> None:
    source = (ROOT / "vertex_line_threshold_r478.md").read_text(encoding="utf-8")
    for marker in (
        "b_(d,v)->0                 for every 2<=v<2r",
        "At `v=2r` every source vertex has degree one",
        "The endpoint `v=2r` is explicitly excluded",
        "O_r(N^(v/2-r))",
        "bounded centered base observable",
    ):
        assert marker in source, marker


def check_r438_support_scope() -> None:
    for s in (2, 4, 7):
        for depth in range(1, 12):
            full = (2 * s) ** depth
            subset = 2 * s**depth
            assert Fraction(subset, full) == Fraction(1, 2 ** (depth - 1))

            # Support fraction alone gives no small-norm estimate: a vector
            # with squared coefficient 1/subset on that subset has norm one.
            squared_norm = subset * Fraction(1, subset)
            assert squared_norm == 1

    source = (ROOT / "transpose_symmetric_grid_moments_r438.md").read_text(
        encoding="utf-8"
    )
    for marker in (
        "coefficient tensors invariant under a permutation of the depth",
        "uniform complete-grid tensor",
        "A general outer-face\ntest or a moving marked array has no such protection",
        "Theorem 3.1 (complete-grid fourth identity)",
    ):
        assert marker in source, marker


def check_psd_typing() -> None:
    # A real PSD Gram matrix must be symmetric.  The chronology array is
    # not symmetric on any nontrivial cut (including kappa=1).
    for kappa in (1, 4, 6):
        size = 12
        matrix = tuple(
            tuple(triangular(kappa, a, b) for b in range(1, size + 1))
            for a in range(1, size + 1)
        )
        assert any(matrix[a][b] != matrix[b][a]
                   for a in range(size) for b in range(size))

    # The auxiliary equality kernel in block-name space is PSD: its
    # quadratic form is a sum of coordinate-group squares.
    for labels in product(range(3), repeat=5):
        coefficients = (Fraction(-2), Fraction(-1), Fraction(0), Fraction(1), Fraction(2))
        quadratic = sum(
            coefficients[i] * coefficients[j] * int(labels[i] == labels[j])
            for i in range(5) for j in range(5)
        )
        grouped = sum(
            sum(coefficients[i] for i in range(5) if labels[i] == label) ** 2
            for label in range(3)
        )
        assert quadratic == grouped
        assert quadratic >= 0


def check_text_and_scope() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    # The current source explicitly closes both defects found in the first
    # audit revision.
    assert "**barely band-admissible**" in primary
    assert "This is only a feasibility condition" in primary
    assert "simultaneous response-weighted band realization" in primary
    assert "max_(0<=k<=Q)|C_(d,k)(z)-L_(d,k)|<epsilon" in primary
    assert "(2Q+1)epsilon_d" in primary
    assert "No positive-semidefinite claim is\nmade for the rectangular array" in primary
    assert "proves no PSD property for the rectangular\n`(a,b)`-array" in primary

    for marker in (
        "Verdict: ACCEPT AFTER REVISION",
        "simultaneous response-weighted\nrealization actually used in the proof",
        "for every lower-tail vector H and epsilon>0",
        "This is a quantifier countermodel",
        "The matrix `(H_kappa(a,b))_(a,b)` is not even symmetric",
        "conditional on applying\nthe R-425/R-730 construction to this shape",
        "individual off-word residual is `O(1/N)`",
        "explicitly excludes `v=2R`",
        "The ratio (4.1) alone is not an energy estimate",
        "10.1070/SM1993v075n02ABEH003391",
        "G_band-swap;                                               OPEN",
        "G_split;                                                   OPEN",
        "neither proves nor disproves multiple mixing",
        "No audited defect remains",
    ):
        assert marker in audit, marker

    forbidden = (
        "R-763 proves G_band-swap",
        "p_i(n)=in is a graph counterexample",
        "Ryzhikov proves G_band-swap",
        "support ratio proves response decay",
        "the majority residual contradicts pairwise mixing",
        "multiple mixing is false",
    )
    lowered = audit.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_frozen_primary()
    check_arithmetic_r730_typing()
    check_triangular_limits_and_quantifier_gap()
    check_majority_scale()
    check_r478_scope()
    check_r438_support_scope()
    check_psd_typing()
    check_text_and_scope()
    print("PASS verify_audit_r763_legal_band_chronology_attack")
    print("VERDICT ACCEPT AFTER REVISION")
    print("simultaneous same-point band quantifier and PSD scope: PASS")


if __name__ == "__main__":
    main()

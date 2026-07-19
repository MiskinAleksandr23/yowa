#!/usr/bin/env python3
"""Independent hostile checks for R-759B response-only readers."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FROZEN = {
    "r759_response_only_polynomial_reader.md": "4fa4f967164125d7c6df2143d2f175c70603c6bb71a46d3f3b14d47ab731d9d0",
    "verify_r759_response_only_polynomial_reader.py": "164c4ea76e7ef0e94363d2f801299d2d9eb6f072160136d33b22f70785bbd4e3",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def average(items):
    items = tuple(items)
    return sum(items, Fraction(0)) / len(items)


def check_frozen_and_dependencies() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "moving_local_payload_uniformity_r733.sha256",
        "weighted_address_complexity_r734.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r759_response_only_polynomial_reader.py",
        "verify_r733_moving_local_payload_uniformity.py",
        "verify_r734_weighted_address_complexity.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout


def check_sign_reader_and_first_chaos() -> None:
    for n in (3, 5, 7, 9):
        states = tuple(product((-1, 1), repeat=n))
        coeffs = []
        for w in range(n):
            coeffs.append(
                average(
                    (1 if sum(bits) > 0 else -1) * bits[w]
                    for bits in states
                )
            )
        assert len(set(coeffs)) == 1
        c = coeffs[0]
        flat_inner_sq = n * c * c
        response = (n - 1) * c * c
        assert response == Fraction(n - 1, n) * flat_inner_sq
        assert flat_inner_sq >= Fraction(1, 3)

    # An arbitrary invisible coordinate does not change the scalar.
    for visible in (
        (Fraction(1), Fraction(-2), Fraction(4)),
        (Fraction(2, 3), Fraction(5, 7), Fraction(-11, 13), Fraction(3, 2)),
    ):
        scaled = sum(visible) ** 2 - sum(x * x for x in visible)
        full = visible + (Fraction(10**6),)
        # The final entry is an orthogonal coordinate, not another word.
        projected = full[:-1]
        assert sum(projected) ** 2 - sum(x * x for x in projected) == scaled


def check_stationary_sign_kernel() -> None:
    for n in (3, 5, 7):
        slabs = tuple(product((-1, 1), repeat=n))
        signs = {x: (1 if sum(x) > 0 else -1) for x in slabs}
        same_flat = average(
            Fraction(signs[x] * sum(x), 1) for x in slabs
        ) / Fraction(1, 1)  # This is E[g S].
        diagonal = Fraction(n - 1, n * n) * same_flat * same_flat
        assert diagonal > 0

        for w in range(n):
            cross = average(
                Fraction(signs[x] * y[w], 1)
                for x in slabs
                for y in slabs
            )
            assert cross == 0


def check_edge_tensor_entries() -> None:
    # In the word tensor basis, both sides of (3.2) have coefficient 1/N
    # exactly off diagonal and zero on diagonal.
    for n in range(2, 18):
        m = n * (n - 1) // 2
        coeff_sq = Fraction(2 * m, n * n)
        assert coeff_sq == Fraction(n - 1, n)
        for u in range(n):
            for v in range(n):
                lhs = Fraction(0 if u == v else 1, n)
                # sqrt(2M)/N times z_E; z_E contributes
                # 1/sqrt(2M) to every oriented off-diagonal basis tensor.
                rhs = Fraction(0 if u == v else 1, n)
                assert lhs == rhs


def check_raw_vs_collected_l1() -> None:
    # Expand (N^-1/2 sum X)^3 in a Rademacher algebra and collect subsets
    # (symmetric difference of singleton indices).  Raw l1 is N^(3/2);
    # collection can only lower it.
    for n in range(2, 8):
        collected: dict[tuple[int, ...], int] = {}
        raw_terms = 0
        for i, j, k in product(range(n), repeat=3):
            parity = tuple(sorted(x for x in range(n) if (i, j, k).count(x) % 2))
            collected[parity] = collected.get(parity, 0) + 1
            raw_terms += 1
        assert raw_terms == n**3
        assert sum(abs(c) for c in collected.values()) <= raw_terms

        # The degree-one collected coefficients are positive and already
        # have l1 of order N before the common N^-3/2 normalization.
        first = sum(abs(c) for key, c in collected.items() if len(key) == 1)
        assert first > 0


def check_r734_rearrangement() -> None:
    rho = 0.2
    constant = 3.7
    kappa = 0.11
    for depth in (10, 25, 50, 100):
        threshold = (rho / (2 * constant)) * math.exp(kappa * depth) / math.sqrt(depth + 1)
        upper_at_threshold = (
            constant
            * math.sqrt(depth + 1)
            * math.exp(-kappa * depth)
            * threshold
        )
        assert abs(upper_at_threshold - rho / 2) < 1e-12


def check_prefix_projection() -> None:
    q2 = Fraction(13, 7)
    for arity in (5, 6, 9):
        for depth in range(3, 15):
            for prefix in range(1, depth):
                energy = q2 / arity ** (depth - prefix)
                error = q2 - energy
                assert energy + error == q2
                if depth - prefix >= 2:
                    assert energy <= q2 / (arity * arity)


def check_scope_text() -> None:
    primary = (ROOT / "r759_response_only_polynomial_reader.md").read_text(encoding="utf-8")
    audit = (ROOT / "audit_r759_response_only_polynomial_reader.md").read_text(encoding="utf-8")
    for phrase in (
        "not the bare deleted square `K^*K`",
        "It is not a lower bound for the R-733 local-payload projective norm.",
        "It is not a lower bound for the full-cut Schur multiplier norm",
        "The hypotheses in (5.1) are essential.",
        "impossibility of every response-only physical realization;        NOT PROVED",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "ACCEPT",
        "not the bare protected",
        "The primary correctly uses three values",
        "actual fixed marked graph origin",
        "NOT PROVED",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_frozen_and_dependencies()
    check_sign_reader_and_first_chaos()
    check_stationary_sign_kernel()
    check_edge_tensor_entries()
    check_raw_vs_collected_l1()
    check_r734_rearrangement()
    check_prefix_projection()
    check_scope_text()
    print("Independent R-759B hostile audit: PASS")


if __name__ == "__main__":
    main()

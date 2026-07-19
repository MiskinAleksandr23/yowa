#!/usr/bin/env python3
"""Independent hostile checks for frozen R-763 polynomial compiler."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r763_rank_one_polynomial_compiler.md"
FROZEN = {
    "r763_rank_one_polynomial_compiler_audit.md":
        "45e329dd43d9c846bbee0de105997753bb58cd23d9beed0d5c223d1c48581a0a",
    "verify_r763_rank_one_polynomial_compiler_audit.py":
        "7ea9d3b9f6ff8dc9e2bec415eb6abb28d3f774677b85b0f2ed47f240ae9ba719",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "rank_one_polynomial_compiler_audit_r763.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r763_rank_one_polynomial_compiler_audit.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def configurations(N: int) -> tuple[tuple[int, ...], ...]:
    return tuple(product((-1, 1), repeat=N))


def check_external_projection_and_markov_failure() -> None:
    for N in range(2, 15):
        sigma2 = Fraction(9, 7)
        entries = [[sigma2 / N for _ in range(N)] for _ in range(N)]
        total = sum(sum(row, Fraction(0)) for row in entries) / N
        diagonal = sum(entries[u][u] for u in range(N)) / N
        assert total == sigma2
        assert diagonal == sigma2 / N
        assert total - diagonal == sigma2 * Fraction(N - 1, N)

    configs = configurations(2)
    w = tuple(sum(config) for config in configs)
    f = tuple(Fraction(int(config == (1, 1))) for config in configs)
    pairing = sum(value * direction for value, direction in zip(f, w)) / len(configs)
    norm2 = sum(direction * direction for direction in w) / len(configs)
    projected = tuple(pairing * direction / norm2 for direction in w)
    assert projected == tuple(Fraction(x + y, 4) for x, y in configs)
    assert min(projected) == Fraction(-1, 2)
    assert sum(w) == 0  # the projection kills constants


def raw_and_centered(N: int, diagonal: bool) -> tuple[list[list[Fraction]], list[list[Fraction]]]:
    states = configurations(N)
    pairs = ((left, left) for left in states) if diagonal else product(states, repeat=2)
    denominator = len(states) if diagonal else len(states) ** 2
    raw = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    centered = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    for left, right in pairs:
        left_sum, right_sum = sum(left), sum(right)
        for u in range(N):
            left_scaled = left[u] * left_sum
            for w in range(N):
                right_scaled = right[w] * right_sum
                raw[u][w] += Fraction(left_scaled * right_scaled, denominator * N)
                centered[u][w] += Fraction(
                    (left_scaled - 1) * (right_scaled - 1), denominator * N
                )
    return raw, centered


def ledger(matrix: list[list[Fraction]]) -> tuple[Fraction, Fraction]:
    N = len(matrix)
    total = sum(sum(row, Fraction(0)) for row in matrix) / N
    diagonal = sum(matrix[u][u] for u in range(N)) / N
    return total, diagonal


def check_product_and_diagonal_ledgers() -> None:
    for N in range(2, 7):
        raw_product, centered_product = raw_and_centered(N, False)
        assert ledger(raw_product) == (Fraction(1), Fraction(1, N))
        assert all(value == 0 for row in centered_product for value in row)

        raw_diagonal, centered_diagonal = raw_and_centered(N, True)
        assert ledger(raw_diagonal) == (3 - Fraction(2, N), Fraction(1))
        assert ledger(centered_diagonal) == (
            2 - Fraction(2, N), 1 - Fraction(1, N)
        )


def check_signed_multiplier_and_budgets() -> None:
    for N in range(2, 10):
        states = configurations(N)
        values = []
        matrix = [[Fraction(0) for _ in range(N)] for _ in range(N)]
        for state in states:
            S = sum(state)
            m = (Fraction(S * S, N) - 1) / 2 + Fraction(1, N)
            expansion = Fraction(1, N) + sum(
                (Fraction(state[u] * state[w], N)
                 for u, w in combinations(range(N), 2)), Fraction(0)
            )
            assert m == expansion
            values.append(m)
            for u in range(N):
                for w in range(N):
                    matrix[u][w] += Fraction(state[u] * state[w], len(states)) * m

        assert all(matrix[u][w] == Fraction(1, N)
                   for u in range(N) for w in range(N))
        assert sum(values, Fraction(0)) / len(values) == Fraction(1, N)
        assert max(values) == Fraction(N - 1, 2) + Fraction(1, N)
        if N >= 4:
            assert min(values) < 0

        M = N * (N - 1) // 2
        assert Fraction(M, N) == Fraction(N - 1, 2)
        assert Fraction(M, N * N) == Fraction(N - 1, 2 * N)
        assert Fraction(N - 1, 1) / Fraction(math.isqrt(N * N), 1) == Fraction(N - 1, N)


def check_self_contraction_and_r753_constant() -> None:
    for N in range(2, 20):
        state = tuple(1 if u % 3 else -1 for u in range(N))
        S = sum(state)
        for u in range(N):
            assert state[u] * S - 1 == sum(
                state[u] * state[a] for a in range(N) if a != u
            )

    previous = None
    for N in range(3, 100):
        M = N * (N - 1) // 2
        factor = N / (2 * math.sqrt(M))
        assert math.isclose(factor, math.sqrt(N / (2 * (N - 1))),
                            rel_tol=1e-15, abs_tol=1e-15)
        assert factor > 1 / math.sqrt(2)
        if previous is not None:
            assert factor < previous
        previous = factor
    assert abs(previous - 1 / math.sqrt(2)) < 0.004


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, with two binding scope clarifications",
        "bounded or at least to have the relevant\n`L4` integrability",
        "does not turn the centered polynomial",
        "neither unital nor positivity\npreserving",
        "product-law baseline",
        "T_poly=3-2/N",
        "nominal off-word entry",
        "||m_N||_infinity=(N-1)/2+1/N",
        "pair coefficient ell1=M/N=(N-1)/2",
        "liminf_d Q_(d,all)>=tau/sqrt(2)",
        "G_square-excess",
        "G_split OPEN",
        "no graph counterexample claim",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "raw fourth moment proves G_square-excess",
        "the rank-one projection is Markov",
        "the centered compiler has uniform projective mass",
        "G_split is proved",
        "multiple mixing is false",
    )
    for marker in forbidden:
        assert marker not in text, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_external_projection_and_markov_failure()
    check_product_and_diagonal_ledgers()
    check_signed_multiplier_and_budgets()
    check_self_contraction_and_r753_constant()
    check_scope_text()
    print("R-763 rank-one polynomial compiler hostile audit: PASS")
    print("verdict: ACCEPT; G_square-excess and G_split remain conditional/open")


if __name__ == "__main__":
    main()

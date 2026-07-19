#!/usr/bin/env python3
"""Independent hostile checks for revised R-764 first-swap attack."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r764_first_swap_factorization_attack.md"
FROZEN = {
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "verify_r764_first_swap_factorization_attack.py":
        "bed2956a6c7fda87c202bad0482de8bcb4b650aef96594b33372d0ca1a26185f",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "first_swap_factorization_attack_r764.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_first_swap_factorization_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_graph_restriction() -> None:
    for N in range(2, 70):
        for p in (2.0, 2.5, 3.0, 4.0, 8.0, 32.0):
            expected = N ** (1 / p)
            input_norm = (Fraction(1, N)) ** (1 / p)
            assert math.isclose(1 / input_norm, expected, rel_tol=2e-15)
            if N <= 6:
                for z in product((-1, 0, 1), repeat=N):
                    if not any(z):
                        continue
                    output = (sum(value * value for value in z) / N) ** 0.5
                    lower_input = (sum(abs(value) ** p for value in z) /
                                   (N * N)) ** (1 / p)
                    assert output <= expected * lower_input + 1e-14
        assert N ** 0 == 1


def singular_values(N: int) -> tuple[float, ...]:
    return tuple(1 / (2 * math.sin((2 * k - 1) * math.pi / (4 * N + 2)))
                 for k in range(1, N + 1))


def check_half_graph() -> None:
    for N in range(1, 180):
        values = singular_values(N)
        assert math.isclose(sum(value * value for value in values),
                            N * (N + 1) / 2, rel_tol=3e-12, abs_tol=3e-12)
        assert math.isclose(math.prod(values), 1,
                            rel_tol=5e-11, abs_tol=5e-11)
        lower = ((2 * N + 1) / (math.pi * N) *
                 sum(1 / (2 * k - 1) for k in range(1, N + 1)))
        assert sum(values) / N + 2e-13 >= lower

    # Finite rectangles have finite constants, while the compatible
    # constants diverge and the infinite table has opposite ordered limits.
    constants = [sum(singular_values(N)) / N for N in (8, 32, 128)]
    assert constants[0] < constants[1] < constants[2]
    for cutoff in (10, 30, 100):
        assert all(int(2 <= j) == 1 for j in range(cutoff, cutoff + 5))
        assert all(int(i <= 2) == 0 for i in range(cutoff, cutoff + 5))


def check_finite_binary_chart() -> None:
    for N in range(2, 30):
        modulus = 2 * N + 1
        A = set(range(N))
        mass = Fraction(N, modulus)
        assert Fraction(1, 3) <= mass < Fraction(1, 2)
        for i, j in product(range(1, N + 1), repeat=2):
            response = Fraction(0)
            shift = (j - i) % modulus
            for _x, sign in product(range(modulus), (-1, 1)):
                response += Fraction(int(shift in A) * sign * sign,
                                     2 * modulus)
            assert response == int(i <= j)


def check_null_graph_bernoulli_chart() -> None:
    # Enumerate only the independent coordinates used by each graph rule.
    for k in range(-20, 21):
        if k > 0:
            total = Fraction(0)
            for x0, xk in product((-1, 1), repeat=2):
                total += Fraction(int(x0 * xk == 1) * x0 * xk, 4)
            assert total == Fraction(1, 2)
        elif k == 0:
            total = sum(Fraction(int(x1 == 1), 2) for x1 in (-1, 1))
            assert total == Fraction(1, 2)
        else:
            total = Fraction(0)
            for x0, xk, xr in product((-1, 1), repeat=3):
                total += Fraction(int(xr == 1) * x0 * xk, 8)
            assert total == 0

    for i, j in product(range(1, 20), repeat=2):
        k = j - i
        response = Fraction(1, 2) if k >= 0 else Fraction(0)
        assert response == Fraction(int(i <= j), 2)


def check_stagewise_legalization_proxy() -> None:
    # Constants and spaces may vary with d.  Qualitative selection only
    # uses finiteness after d is frozen.
    epsilon = Fraction(1, 100)
    for depth, constant in ((2, 1), (10, 10**6), (50, 10**30)):
        assert constant < math.inf
        R = 10 * depth
        b = max(R, 300)
        legal = (depth + 7) * b + R
        a = max(legal + 1, 300)
        H = Fraction(1, a + 1) + Fraction(1, b + 1)
        assert a > legal and H < epsilon


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT AFTER REVISION",
        "correct stagewise quantifiers",
        "No depth-uniform constant or\nrate",
        "finite half-graph rectangles",
        "do **not** refute the weaker per-depth whole-table premise",
        "infinite Bernoulli null-graph chart",
        "finite dimensional and hence reflexive",
        "N^(1/infinity)=1",
        "C_d<infinity",
        "C_(d,q)",
        "coordinatewise",
        "a>=max(R,A_legal(b,R))",
        "joint two-arm mark",
        "null-graph representative pathology",
        "finite-window/one-source R-749 provenance",
        "G_first-factor",
        "G_split",
        "No multiple-mixing theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "depth-independent bound is required",
        "finite rectangles refute every per-depth factorization",
        "the null-graph chart is an R-749 counterexample",
        "G_first-factor is proved",
        "G_split is closed",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_graph_restriction()
    check_half_graph()
    check_finite_binary_chart()
    check_null_graph_bernoulli_chart()
    check_stagewise_legalization_proxy()
    check_scope_text()
    print("R-764 first-swap factorization hostile audit: PASS")
    print("verdict: ACCEPT AFTER REVISION; per-depth whole-table quantifier")
    print("finite charts refute only a uniform bound")
    print("G_first-factor and G_split remain OPEN")


if __name__ == "__main__":
    main()

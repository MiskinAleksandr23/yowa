#!/usr/bin/env python3
"""Frozen-input checks for the R-759 hostile self-audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FROZEN = {
    "r759_uniform_integrability_lower_frame.md": "df5709cc85dbfb581310f18c5b0ac35d6f7a16e1ce8e7fd8fb564ca28b62ab32",
    "verify_r759_uniform_integrability_lower_frame.py": "814d369c14794983e11e2f368481c8b0b1a02a8d8a61c10a018157a35ee86b63",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name


def check_primary() -> None:
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r759_uniform_integrability_lower_frame.py")],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=True,
    )
    assert "PASS" in proc.stdout


def check_marked_vs_unmarked_sources() -> None:
    # Independent variant M=9.  Check E[m|A]=0 and E[A_e|m]=0 while
    # E[m A_e B_e] has positive normalized sum.
    m_size = 9
    by_a: dict[tuple[int, ...], int] = {}
    a_by_mark = {(mark, edge): 0 for mark in (-1, 1) for edge in range(m_size)}
    response = 0
    total_configs = 0
    for a in product((-1, 1), repeat=m_size):
        for b in product((-1, 1), repeat=m_size):
            f = [a[e] * b[e] for e in range(m_size)]
            mark = 1 if sum(f) > 0 else -1
            by_a[a] = by_a.get(a, 0) + mark
            for edge in range(m_size):
                a_by_mark[(mark, edge)] += a[edge]
            response += mark * sum(f)
            total_configs += 1
    assert all(value == 0 for value in by_a.values())
    assert all(value == 0 for value in a_by_mark.values())
    assert response > 0


def check_pair_chaos_variant() -> None:
    # Exact L4 fourth moments for the edge chaos at N=11,12.
    for n in (11, 12):
        m = Fraction(n * (n - 1), 2)
        fourth = Fraction(0)
        for signs in product((-1, 1), repeat=n):
            numerator = sum(signs) ** 2 - n
            fourth += Fraction(numerator**4, 16 * m * m)
        fourth /= 2**n
        assert 1 <= fourth <= 15


def check_audit_scope() -> None:
    text = (ROOT / "self_audit_r759_uniform_integrability_lower_frame.md").read_text(encoding="utf-8")
    for phrase in (
        "SELF-AUDIT ACCEPT",
        "not an independent agent audit",
        "unique iid directing source",
        "The mark is not measurable on this source.",
        "the arms are no longer conditionally iid",
        "protected Cartesian L2 lower frame;                    OPEN",
    ):
        assert phrase in text, phrase


def main() -> None:
    check_frozen()
    check_primary()
    check_marked_vs_unmarked_sources()
    check_pair_chaos_variant()
    check_audit_scope()
    print("R-759 hostile self-audit checks: PASS")


if __name__ == "__main__":
    main()

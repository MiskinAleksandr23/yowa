#!/usr/bin/env python3
"""Independent finite audit for frozen R-760G.

Checks hashes and scope, reruns the primary checker, and independently
audits transport, flag/tail, blocking, projective order, fibre tightness,
and the incompatible-best-suffix firewall.  It edits no files.
"""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r760_sliding_window_fusion_firewall.md"
PRIMARY_CHECKER = ROOT / "verify_r760_sliding_window_fusion_firewall.py"
AUDIT = ROOT / "audit_r760_sliding_window_fusion_firewall.md"

FROZEN = {
    PRIMARY: "3c9eaf75ecba7223536e90ae0e787796e2d8e820528a47ca86d38fada816282c",
    PRIMARY_CHECKER: "14361411583450a5172bb42f029cbfa65e440674d40088cac3835001780f9a2e",
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_and_scope() -> None:
    for path, expected in FROZEN.items():
        assert digest(path) == expected, path.name

    proc = subprocess.run(
        [sys.executable, str(PRIMARY_CHECKER)],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "PASS" in proc.stdout

    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    for marker in (
        "ell_j^win",
        "=a_(j,j)",
        "finite-rank flag bound",
        "The linear tail is zero",
        "sorting does preserve the **current** scalar",
        "Condition (6.3) is necessary, but it is not sufficient",
        "H_d(x_(d,m))=1_(m=d)",
        "preservation of the entire old-response vector",
        "still-open **joint** tight response-vector fusion",
    ):
        assert marker in primary, marker

    for marker in (
        "INDEPENDENT AUDIT ACCEPT, AFTER A MATERIAL SCOPE REPAIR",
        "ell_d^win=a_(d,d)",
        "state alphabet whose effective rank grows",
        "nothing automatic about a nonlinear tail",
        "nodewise best-suffix limsup",
        "actual one-T hierarchy",
        "OPEN",
    ):
        assert marker in audit, marker

    combined = primary + "\n" + audit
    for forbidden in (
        "nodewise positive best suffix\n+ -> compatible response branch;                               PROVED",
        "actual one-T hierarchy\n+ -> that joint extension;                                     PROVED",
        "No multiple-mixing theorem and no graph counterexample is claimed.\n+No multiple-mixing theorem",
    ):
        assert forbidden not in combined, forbidden


def check_transport_and_blocking() -> None:
    for r in range(2, 10):
        for base_depth in range(1, 9):
            for prefix_depth in range(base_depth + 1):
                base = Fraction(17, 11) / r ** (base_depth - prefix_depth)
                for later_depth in range(base_depth, base_depth + 10):
                    later = Fraction(17, 11) / r ** (later_depth - prefix_depth)
                    assert later == base / r ** (later_depth - base_depth)
                    assert later <= base

        for blocks in ((1,), (2, 3), (1, 4, 2, 3)):
            ratio = Fraction(1)
            for width in blocks:
                ratio /= r**width
            assert ratio == Fraction(1, r ** sum(blocks))


def gram(rho: Fraction, j: int, k: int) -> Fraction:
    return rho ** abs(j - k)


def check_flag_and_tail() -> None:
    # r=4 makes rho exact and rational.
    rho = Fraction(1, 2)
    bound = (1 + rho) / (1 - rho)
    assert bound == 3

    for size in range(1, 35):
        for row in range(size):
            row_sum = sum((gram(rho, row, col) for col in range(size)), Fraction(0))
            assert row_sum <= bound

    # Innovation g_n=f_n-rho f_(n-1) is orthogonal to the entire past.
    for n in range(1, 20):
        norm = 1 - 2 * rho * gram(rho, n, n - 1) + rho * rho
        assert norm == 1 - rho * rho
        for old in range(n):
            inner = gram(rho, n, old) - rho * gram(rho, n - 1, old)
            assert inner == 0

    # Exact projection of f_j onto the tail beginning at N.
    for old in range(8):
        for start in range(old + 1, 15):
            coefficient = rho ** (start - old)
            for future in range(start, 22):
                assert (
                    gram(rho, old, future)
                    - coefficient * gram(rho, start, future)
                ) == 0
            assert coefficient * coefficient == Fraction(1, 4 ** (start - old))


def check_projective_order_and_fibres() -> None:
    for depth in range(2, 10):
        values = tuple(range(depth + 1))
        reverse_after_prefix = values[:-1][::-1]
        prefix_after_reverse = values[::-1][:-1]
        assert reverse_after_prefix != prefix_after_reverse

    # Sorting preserves a symmetric current statistic but changes which
    # designated subset an old cylinder reads.
    values = (8, 1, 5)
    current = sum(values)
    sorted_values = tuple(sorted(values))
    assert sum(sorted_values) == current
    assert sum(values[:2]) != sum(sorted_values[:2])

    # Appending a new minimum changes the sorted prefix; appending a new
    # maximum preserves it.
    old = (3, 7, 10)
    assert tuple(sorted(old + (12,)))[: len(old)] == tuple(sorted(old))
    assert tuple(sorted(old + (1,)))[: len(old)] != tuple(sorted(old))

    # Finite-state pushforwards can be constant while every physical fibre
    # point escapes all finite sets.
    number_states = 4
    for cutoff in range(1, 40):
        for state in range(number_states):
            point = cutoff + 1 + ((state - cutoff - 1) % number_states)
            assert point > cutoff
            assert point % number_states == state


def check_incompatible_best_suffix() -> None:
    def response(depth: int, first_child: int) -> int:
        return int(depth == first_child)

    for depth in range(1, 60):
        assert max(response(depth, child) for child in range(1, depth + 2)) == 1
        fresh_child = depth
        for old_depth in range(1, depth):
            assert response(old_depth, old_depth) == 1
            assert response(old_depth, fresh_child) == 0

    for fixed_child in range(1, 40):
        history = [response(depth, fixed_child) for depth in range(1, 100)]
        assert sum(history) == 1
        assert not any(history[fixed_child:])

    for finite_cutoff in range(1, 40):
        assert all(child > finite_cutoff for child in range(finite_cutoff + 1, finite_cutoff + 20))


def main() -> None:
    check_frozen_and_scope()
    check_transport_and_blocking()
    check_flag_and_tail()
    check_projective_order_and_fibres()
    check_incompatible_best_suffix()
    print("Independent R-760G sliding-window audit: PASS")
    print("canonical window attenuation and compactification no-gos: PASS")
    print("bare best suffix is necessary only; joint tight response-vector gate: OPEN")


if __name__ == "__main__":
    main()

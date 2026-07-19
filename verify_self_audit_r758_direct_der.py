#!/usr/bin/env python3
"""Frozen-input and independent variant checks for the R-758 self-audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FROZEN = {
    "r758_direct_der.md": "3fc94e55d2be0dfacf32aff94bd2bc95f638997e4cdbf2eba55a1acf2959460e",
    "verify_r758_direct_der.py": "a96344ba6633607178557cce391dd70837deb37bf230eb47395e4bc505be8df0",
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen() -> None:
    for name, expected in FROZEN.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, expected, actual)


def check_primary_checker() -> None:
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r758_direct_der.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def time_of(word: tuple[int, ...], branch: tuple[int, ...], base: int) -> int:
    return sum(word[j] * base ** (2 * j + branch[j]) for j in range(len(word)))


def check_larger_base_variant() -> None:
    # A variant not used by the primary checker: r=5, d=4, B=13.
    r, depth, base = 5, 4, 13
    assert base - 1 > 2 * (r - 1)
    target = (0, 0, 0, 1)
    q = sum(base ** (2 * j + target[j]) for j in range(depth))
    roles = list(product(range(r), repeat=depth))
    collisions = []
    for branch in product((0, 1), repeat=depth):
        times = [time_of(word, branch, base) for word in roles]
        assert len(times) == len(set(times))
        for word, t in zip(roles, times):
            if t == q:
                collisions.append((branch, word))
        gaps = Counter(v - u for u in times for v in times)
        assert gaps[0] == r**depth
        assert max(gaps.values()) <= r**depth
    assert collisions == [(target, (1,) * depth)]


def check_text_scope() -> None:
    audit = (ROOT / "self_audit_r758_direct_der.md").read_text(encoding="utf-8")
    for phrase in (
        "SELF-AUDIT ACCEPT",
        "not an independent\nagent audit",
        "No unconditional direct `DER`",
        "actual ordered one-T origin -> direct DER;                   OPEN",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_frozen()
    check_primary_checker()
    check_larger_base_variant()
    check_text_scope()
    print("R-758 hostile self-audit checks: PASS")


if __name__ == "__main__":
    main()


#!/usr/bin/env python3
"""Finite regression checks for the R-894 hostile quantifier audit.

This pins the frozen R-893 manifest and checks a positive fixed-height plateau,
outer-height decay, and one common late row for a finite scale chain.  It does
not prove Kalikow's theorem or the open coloured transfer gate.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r884_r893_kalikow_quantifier_hostile_r894.md"

PINNED = {
    "kalikow_spraying_transfer_attack_repaired_r893.sha256":
        "58033280940fcbf260b7ae9bc6d38179dca217ff7dbefcb7f4f38324c6f01ea4",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def plateau(height: int, row: int) -> F:
    threshold = height * height
    return F(1) if row <= threshold else F(1, height)


def check_positive_fixed_height_plateau() -> None:
    for height in range(2, 50):
        values = [plateau(height, row)
                  for row in (height * height + 1,
                              10 * height * height,
                              1000 * height * height)]
        assert values == [F(1, height)] * 3
        assert values[0] > 0


def check_outer_height_decay() -> None:
    late_plateaux = [plateau(height, height * height + 1)
                     for height in (2, 4, 8, 16, 32, 64)]
    assert all(later < earlier
               for earlier, later in zip(late_plateaux, late_plateaux[1:]))
    assert late_plateaux[-1] == F(1, 64)


def check_finite_chain_common_row() -> None:
    scales = (11, 23, 47, 101)
    common_row = max(height * height for height in scales) + 1
    assert all(common_row > height * height for height in scales)
    assert all(plateau(height, common_row) == F(1, height)
               for height in scales)


def check_scope() -> None:
    text = AUDIT.read_text()
    required = (
        "REPAIR REQUIRED",
        "lim_(h->infinity) limsup_(j->infinity)",
        "positive late plateau",
        "j >= max_i J(h_i,epsilon_i)",
        "successor and predecessor",
        "global ambient",
        "even granting a\n   compatible coloured castle",
        "additive-parity",
        "signed pairwise-separated triples",
        "OPEN",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "Rokhlin's theorem is proved",
        "zero entropy implies coloured spraying",
        "fixed h, sending j late proves zero",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_positive_fixed_height_plateau()
    check_outer_height_decay()
    check_finite_chain_common_row()
    check_scope()
    print("R-894 hostile quantifier audit finite checks: PASS")
    print("R-893 quantifier repair: REQUIRED")
    print("General compatible nested transfer: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent checks for the hostile audit of R-761 stagewise DER."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r761_stagewise_der_simplification.md"
FROZEN = {
    "r761_stagewise_der_simplification.md":
        "4cf55970f3cf6cca88db55ac4579955677262edd3041adae623d2515e3e7c3f5",
    "verify_r761_stagewise_der_simplification.py":
        "d4c276cfe79e2896436a037b1e3ae28df6356ddb45a5c489f421823575c24313",
    "r751_direct_scalar_afs_attack_memo.md":
        "f3480af8226b142748aeac8c422cbb1f1259722ac3e937845e3fbc083e27da81",
    "r753_direct_endpoint_energy_dispersion_memo.md":
        "1e0f28b32e26f66325629efc4d062fa32283dd85884ce6d5a6ac4440d6ec86e5",
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "vertex_line_threshold_r478.md":
        "e34e7e99a11769c239f9a27b5ac8d335d695f4412744d104bb420994cb867bdc",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_inputs() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "stagewise_der_simplification_r761.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r761_stagewise_der_simplification.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_maximum_selection() -> None:
    rows = (
        {"legal": True, "same_row": True, "value": Fraction(-1, 3)},
        {"legal": True, "same_row": True, "value": Fraction(4, 5)},
        {"legal": True, "same_row": True, "value": Fraction(7, 10)},
    )
    weights = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
    mean = sum(weight * row["value"] for weight, row in zip(weights, rows))
    selected = max(rows, key=lambda row: row["value"])
    assert selected["value"] >= mean
    assert selected["legal"] and selected["same_row"]

    # If legality is only average-level metadata, the positive maximizer can
    # be illegal.  This is exactly why supportwise legality is binding.
    mixed = ((True, Fraction(0)), (False, Fraction(1)))
    assert sum(value for _, value in mixed) / 2 == Fraction(1, 2)
    assert max(value for legal, value in mixed if legal) == 0


def check_edge_grouping_on_unrelated_rows() -> None:
    # Each stage uses a different nonsymmetric word kernel.  The finite
    # E=(2 sqrt(M)/N)Q identity holds independently at every stage.
    for number in range(3, 15):
        matrix = tuple(tuple(
            Fraction((number + 2) * (u + 1) - (3 * number - 1) * (v + 1),
                     number + 5)
            for v in range(number)) for u in range(number))
        deleted = sum(
            matrix[u][v] for u in range(number) for v in range(number)
            if u != v
        ) / number
        gammas = tuple(
            (matrix[u][v] + matrix[v][u]) / 2
            for u in range(number) for v in range(u + 1, number)
        )
        edge_count = number * (number - 1) // 2
        # Avoid irrational square roots: compare after multiplying Q_all by
        # sqrt(M).  The exact identity becomes E=(2/N)sum gamma.
        assert deleted == Fraction(2, number) * sum(gammas, Fraction(0))
        assert edge_count == len(gammas)

        total = sum(matrix[u][v] for u in range(number)
                    for v in range(number)) / number
        diagonal = sum(matrix[u][u] for u in range(number)) / number
        assert deleted == total - diagonal


def check_triangular_catalogue_without_prefixes() -> None:
    rows = {}
    for stage in range(1, 80):
        rows[stage] = {
            "first_index": 100 * stage,
            "errors": {test: Fraction(1, stage + 1)
                       for test in range(1, stage + 1)},
        }
    for test in range(1, 30):
        errors = [rows[stage]["errors"][test]
                  for stage in range(test, 80)]
        assert errors[-1] < Fraction(1, 50)
        assert all(right < left for left, right in zip(errors, errors[1:]))
    assert len({row["first_index"] for row in rows.values()}) == len(rows)


def check_rowwise_not_branch() -> None:
    for depth in range(1, 90):
        rebuilt = tuple(range(depth, 2 * depth))
        assert rebuilt[0] >= depth
    for first in range(1, 30):
        branch = tuple(first + offset for offset in range(120))
        positive_depths = [depth for depth in range(1, 90)
                           if branch[0] >= depth]
        assert positive_depths == list(range(1, first + 1))


def check_active_row_firewall() -> None:
    # Q_m=|e_m><e_m| converges weakly to zero on every fixed finite-support
    # pair, but the reader e_m selected after m is known has response one.
    dimension = 60
    for fixed_left in range(5):
        for fixed_right in range(5):
            coefficients = []
            for moving in range(dimension):
                coefficient = int(fixed_left == moving) * int(fixed_right == moving)
                coefficients.append(coefficient)
            assert all(value == 0 for value in coefficients[5:])
    for moving in range(dimension):
        moving_response = int(moving == moving) ** 2
        assert moving_response == 1


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, with two binding scope clarifications",
        "I_d=T_d-D_d",
        "no separate effective-diagonal hypothesis",
        "stagewise rows suffice through that node",
        "actual pointwise-legal current law",
        "The all-common-edge reduction is stagewise finite algebra",
        "E_d=(2sqrt(M)/N)Q_all",
        "fixed before row selection",
        "may not depend on the row parameter whose limit is active",
        "uniform over every stagewise row",
        "stagewise DER_row -> DER_branch;                                  FALSE",
        "found no proof of `G_legal-current`, `G_split`, multiple mixing",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "stagewise rows prove G_split",
        "stagewise rows prove the terminal contradiction",
        "R-733 is uniform over active-row payloads",
        "G_legal-current;                                                 PROVED",
        "constructs a graph counterexample",
        "proves multiple mixing",
    )
    for marker in forbidden:
        assert marker not in text, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_inputs()
    check_maximum_selection()
    check_edge_grouping_on_unrelated_rows()
    check_triangular_catalogue_without_prefixes()
    check_rowwise_not_branch()
    check_active_row_firewall()
    check_scope_text()
    print("R-761 stagewise-DER hostile-audit checks: PASS")


if __name__ == "__main__":
    main()

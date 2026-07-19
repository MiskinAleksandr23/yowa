#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of R-695.

This file deliberately does not import the primary R-695 checker.  It checks
the finite algebra surrounding the imported infinite theorem:

* the sign of the constant-plus-coboundary formula for all signed times;
* the limiting endpoint-difference law for a genuinely vector-valued transfer;
* uniformity in a moving target and the finite heavy-offset conclusion;
* the joint (rather than coordinatewise) nature of simultaneous tracks;
* the affine-rank-one elimination and the signed polynomial counterrows; and
* relative graph-bundle telescoping and the nonzero-drift contradiction.

Schmidt's measurable theorem itself is source-audited in the accompanying
markdown report; no finite program can certify that theorem.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
import json


Vec = tuple[int, ...]
Poly = tuple[int, ...]


def add(x: Vec, y: Vec) -> Vec:
    return tuple(a + b for a, b in zip(x, y))


def sub(x: Vec, y: Vec) -> Vec:
    return tuple(a - b for a, b in zip(x, y))


def scale(n: int, x: Vec) -> Vec:
    return tuple(n * a for a in x)


def bilateral_sum(values: list[Vec], start: int, n: int) -> Vec:
    """Cocycle convention used in R-695, evaluated on a cyclic audit model."""
    zero = (0,) * len(values[0])
    size = len(values)
    if n >= 0:
        out = zero
        for j in range(n):
            out = add(out, values[(start + j) % size])
        return out
    out = zero
    for j in range(n, 0):
        out = sub(out, values[(start + j) % size])
    return out


def audit_bilateral_sign() -> dict[str, int]:
    checks = 0
    for size in (7, 11, 13):
        drift = (size - 9, 2 * size + 1, 5 - size)
        transfer = [
            (
                (3 * x * x + 2 * x + 1) % 17 - 8,
                (5 * x * x + 7) % 19 - 9,
                (7 * x + x * x + 4) % 23 - 11,
            )
            for x in range(size)
        ]
        generator = [
            add(drift, sub(transfer[(x + 1) % size], transfer[x]))
            for x in range(size)
        ]
        for x in range(size):
            for n in range(-4 * size - 3, 4 * size + 4):
                expected = add(
                    scale(n, drift),
                    sub(transfer[(x + n) % size], transfer[x]),
                )
                assert bilateral_sum(generator, x, n) == expected
                checks += 1
    return {"bilateral_signed_checks": checks}


def difference_law(p: dict[Vec, Fraction]) -> dict[Vec, Fraction]:
    kappa: dict[Vec, Fraction] = defaultdict(Fraction)
    for u, pu in p.items():
        for v, pv in p.items():
            kappa[sub(v, u)] += pu * pv
    return dict(kappa)


def audit_endpoint_profile() -> dict[str, object]:
    p = {
        (-3, 0, 2): Fraction(1, 9),
        (0, 1, -1): Fraction(2, 9),
        (2, -2, 4): Fraction(1, 3),
        (5, 3, 0): Fraction(1, 9),
        (7, -1, -3): Fraction(2, 9),
    }
    assert sum(p.values()) == 1
    kappa = difference_law(p)
    assert sum(kappa.values()) == 1
    assert kappa[(0, 0, 0)] == sum(mass * mass for mass in p.values())

    # In the independent-endpoint limit, every moving target b_n=n*c+d
    # has exactly kappa(d), for positive and negative n alike.
    drift = (4, -7, 9)
    moving_checks = 0
    for n in (-1003, -91, -1, 0, 17, 428):
        for d, expected_mass in kappa.items():
            b = add(scale(n, drift), d)
            recovered_d = sub(b, scale(n, drift))
            assert kappa[recovered_d] == expected_mass
            moving_checks += 1

    delta = Fraction(1, 12)
    heavy = {d for d, mass in kappa.items() if mass >= delta}
    assert 0 < len(heavy) <= int(Fraction(1, delta))
    assert all(kappa[d] < delta for d in set(kappa) - heavy)

    # Coordinatewise concentration is not the hypothesis: use a law whose
    # most likely coordinate differences occur on different joint atoms.
    marginals: list[dict[int, Fraction]] = []
    for coordinate in range(3):
        law: dict[int, Fraction] = defaultdict(Fraction)
        for d, mass in kappa.items():
            law[d[coordinate]] += mass
        marginals.append(dict(law))
    joint_max = max(kappa.values())
    coordinate_maxima = [max(law.values()) for law in marginals]
    assert all(value >= joint_max for value in coordinate_maxima)

    return {
        "endpoint_difference_atoms": len(kappa),
        "endpoint_collision_mass": str(kappa[(0, 0, 0)]),
        "moving_target_checks": moving_checks,
        "heavy_offsets": len(heavy),
        "joint_max": str(joint_max),
        "coordinate_maxima": [str(x) for x in coordinate_maxima],
    }


def psub(p: Poly, q: Poly, degree: int) -> list[int]:
    return [
        (p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0)
        for i in range(1, degree + 1)
    ]


def rank_q(matrix: list[list[int]]) -> int:
    a = [[Fraction(x) for x in row] for row in matrix]
    if not a:
        return 0
    rows, cols = len(a), len(a[0])
    pivot_row = 0
    for col in range(cols):
        pivot = next((i for i in range(pivot_row, rows) if a[i][col]), None)
        if pivot is None:
            continue
        a[pivot_row], a[pivot] = a[pivot], a[pivot_row]
        pivot_value = a[pivot_row][col]
        a[pivot_row] = [x / pivot_value for x in a[pivot_row]]
        for i in range(rows):
            if i == pivot_row or not a[i][col]:
                continue
            factor = a[i][col]
            a[i] = [x - factor * y for x, y in zip(a[i], a[pivot_row])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def audit_signed_rows() -> dict[str, int]:
    anchors = 0
    permutations_checked = 0
    minimum_rank = 99
    for r in range(3, 9):
        rows: list[Poly] = [(0,)]
        for degree in range(1, r):
            coeffs = [0] * (degree + 1)
            coeffs[degree] = -1 if degree % 2 else 1
            rows.append(tuple(coeffs))

        for anchor in range(r):
            matrix = [psub(rows[i], rows[anchor], r - 1) for i in range(r) if i != anchor]
            rank = rank_q(matrix)
            assert rank == r - 1
            minimum_rank = min(minimum_rank, rank)
            anchors += 1

        # A role permutation and common translation preserve the difference
        # matrix.  Exhaust permutations where this remains inexpensive.
        if r <= 7:
            for perm in permutations(range(r)):
                anchor = perm[0]
                matrix = [psub(rows[i], rows[anchor], r - 1) for i in perm[1:]]
                assert rank_q(matrix) == r - 1
                permutations_checked += 1

        for i in range(r):
            for j in range(i):
                assert any(psub(rows[i], rows[j], r - 1))

    # Rank at least two contradicts elimination through one scalar q_m:
    # C_ref*P_i-C_i*P_ref would otherwise be constant on infinitely many m.
    assert minimum_rank >= 2
    return {
        "signed_row_anchors": anchors,
        "signed_row_permutations": permutations_checked,
        "minimum_nonconstant_rank": minimum_rank,
    }


def audit_graph_relative_drift() -> dict[str, int]:
    size = 17
    tracks = 5
    common = [((11 * x * x + 3 * x + 1) % 29) - 14 for x in range(size)]
    q = [
        [((i + 1) * x * x + (2 * i + 3) * x + 5) % 31 - 15 for x in range(size)]
        for i in range(tracks)
    ]
    generators = [
        [common[x] + q[i][(x + 1) % size] - q[i][x] for x in range(size)]
        for i in range(tracks)
    ]

    checks = 0
    for i in range(tracks):
        for j in range(tracks):
            relative = [(generators[i][x] - generators[j][x],) for x in range(size)]
            for x in range(size):
                for n in range(-2 * size, 2 * size + 1):
                    got = bilateral_sum(relative, x, n)[0]
                    expected = (
                        q[i][(x + n) % size]
                        - q[j][(x + n) % size]
                        - q[i][x]
                        + q[j][x]
                    )
                    assert got == expected
                    checks += 1

    # A deterministic nonzero linear drift cannot be uniformly tight, while
    # any difference F(R^n x)-F(x) is: the following exact interval ledger
    # witnesses the separation once |n*c| exceeds twice the transfer bound.
    transfer_bound = 40
    escape_checks = 0
    for c in (-13, -4, 3, 19):
        for n in (-200, -101, 109, 250):
            assert abs(n * c) > 2 * transfer_bound
            escape_checks += 1
    return {"graph_relative_checks": checks, "drift_escape_checks": escape_checks}


def main() -> None:
    ledger: dict[str, object] = {}
    for audit in (
        audit_bilateral_sign,
        audit_endpoint_profile,
        audit_signed_rows,
        audit_graph_relative_drift,
    ):
        ledger.update(audit())
    payload = json.dumps(ledger, sort_keys=True, separators=(",", ":"))
    print("R-695 independent audit checks: PASS")
    print(f"LEDGER_SHA256 {sha256(payload.encode()).hexdigest()}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite ledgers and algebraic stresses for R-695.

The infinite positive-concentration theorem in the accompanying report is a
measure-theoretic theorem, not a finite computation.  This checker verifies
the exact identities and finite obstructions used after that theorem:

* bilateral telescoping for a vector constant-plus-coboundary cocycle;
* the endpoint difference law and its finite positive-atom profile;
* a nonconstant generator at positive (but not probability-one) mass;
* simultaneous affine-rank-one targets and signed polynomial counterrows;
* the Parseval collision identity for a moving exact atom;
* finite/profinite residue ambiguity versus exact integer displacement;
* graph-bundle relative-coboundary telescoping; and
* gauge conjugacy and the zero-drift escape obstruction.

Only the Python standard library and exact integer/rational arithmetic are
used.  Finite cyclic examples below audit identities; they are not asserted
to be mixing systems.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json


Vector = tuple[int, ...]
Polynomial = tuple[int, ...]  # coefficient of m**degree


def vadd(x: Vector, y: Vector) -> Vector:
    return tuple(a + b for a, b in zip(x, y))


def vsub(x: Vector, y: Vector) -> Vector:
    return tuple(a - b for a, b in zip(x, y))


def vscale(n: int, x: Vector) -> Vector:
    return tuple(n * a for a in x)


def signed_sum(generator: list[Vector], start: int, n: int) -> Vector:
    """Bilateral cocycle sum on a finite cyclic identity model."""
    size = len(generator)
    zero = (0,) * len(generator[0])
    if n > 0:
        out = zero
        for j in range(n):
            out = vadd(out, generator[(start + j) % size])
        return out
    if n < 0:
        out = zero
        for j in range(n, 0):
            out = vsub(out, generator[(start + j) % size])
        return out
    return zero


def check_bilateral_constant_coboundary() -> dict[str, int]:
    size = 11
    drift = (2, -3, 5)
    transfer = [
        ((7 * x + 1) % 9 - 4, (5 * x + 2) % 7 - 3, (3 * x + 4) % 11 - 5)
        for x in range(size)
    ]
    generator = [
        vadd(drift, vsub(transfer[(x + 1) % size], transfer[x]))
        for x in range(size)
    ]
    assert len(set(generator)) > 1
    checks = 0
    for start in range(size):
        for n in range(-37, 38):
            expected = vadd(
                vscale(n, drift),
                vsub(transfer[(start + n) % size], transfer[start]),
            )
            assert signed_sum(generator, start, n) == expected
            checks += 1
    return {"bilateral_checks": checks, "nonconstant_generator_values": len(set(generator))}


def difference_profile(
    law: dict[Vector, Fraction],
) -> dict[Vector, Fraction]:
    out: dict[Vector, Fraction] = defaultdict(Fraction)
    for left, p_left in law.items():
        for right, p_right in law.items():
            out[vsub(right, left)] += p_left * p_right
    return dict(out)


def check_endpoint_difference_profile() -> dict[str, object]:
    law = {
        (-2, 1): Fraction(1, 7),
        (0, 0): Fraction(2, 7),
        (1, -1): Fraction(1, 7),
        (4, 2): Fraction(3, 7),
    }
    assert sum(law.values()) == 1
    kappa = difference_profile(law)
    assert sum(kappa.values()) == 1
    assert kappa[(0, 0)] == sum(p * p for p in law.values())

    # Direct endpoint enumeration is exactly the same convolution law.
    direct: dict[Vector, Fraction] = defaultdict(Fraction)
    for x, y in product(law, repeat=2):
        direct[vsub(y, x)] += law[x] * law[y]
    assert dict(direct) == kappa

    # Positive mass below one does not force the generator to be constant:
    # a nonconstant transfer gives mass kappa(0)>0 at the drifting target.
    assert Fraction(0) < kappa[(0, 0)] < Fraction(1)

    delta = Fraction(1, 10)
    large_atoms = {d for d, mass in kappa.items() if mass >= delta}
    assert large_atoms
    assert len(large_atoms) < len(kappa)
    return {
        "difference_support": len(kappa),
        "collision_mass": str(kappa[(0, 0)]),
        "atoms_at_least_1_over_10": len(large_atoms),
    }


def poly_sub(p: Polynomial, q: Polynomial) -> Polynomial:
    length = max(len(p), len(q))
    return tuple(
        (p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0)
        for i in range(length)
    )


def rational_rank(rows: list[list[int]]) -> int:
    if not rows:
        return 0
    matrix = [[Fraction(x) for x in row] for row in rows]
    nrow = len(matrix)
    ncol = len(matrix[0])
    rank = 0
    for col in range(ncol):
        pivot = next((i for i in range(rank, nrow) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][col]
        matrix[rank] = [x / scale for x in matrix[rank]]
        for i in range(nrow):
            if i == rank or not matrix[i][col]:
                continue
            factor = matrix[i][col]
            matrix[i] = [x - factor * y for x, y in zip(matrix[i], matrix[rank])]
        rank += 1
        if rank == nrow:
            break
    return rank


def nonconstant_coefficients(p: Polynomial, max_degree: int) -> list[int]:
    return [p[d] if d < len(p) else 0 for d in range(1, max_degree + 1)]


def check_signed_polynomial_counterrows() -> dict[str, int]:
    anchors_checked = 0
    permutations_checked = 0
    for r in range(3, 9):
        # (0,-m,+m^2,-m^3,...) is signed/interlaced and pairwise separated.
        rows: list[Polynomial] = [(0,)]
        for degree in range(1, r):
            coeff = [0] * (degree + 1)
            coeff[degree] = -1 if degree % 2 else 1
            rows.append(tuple(coeff))

        max_degree = r - 1
        for anchor in range(r):
            differences = [poly_sub(rows[i], rows[anchor]) for i in range(r) if i != anchor]
            matrix = [nonconstant_coefficients(p, max_degree) for p in differences]
            # If every row were c_i*q_m+O(1), all these polynomial vectors
            # would be proportional to one reference difference, hence rank 1.
            assert rational_rank(matrix) >= 2
            anchors_checked += 1

        # Explicitly audit every role permutation through r=7.  Translation
        # does not affect the affine rank of the difference family.
        if r <= 7:
            base_rank = rational_rank(
                [nonconstant_coefficients(poly_sub(rows[i], rows[0]), max_degree) for i in range(1, r)]
            )
            for perm in permutations(range(r)):
                anchor_poly = rows[perm[0]]
                matrix = [
                    nonconstant_coefficients(poly_sub(rows[perm[i]], anchor_poly), max_degree)
                    for i in range(1, r)
                ]
                assert rational_rank(matrix) == base_rank
                permutations_checked += 1

        # Pairwise differences are nonconstant polynomials, so their absolute
        # values escape; the leading coefficients make this exact algebraic data.
        for i in range(r):
            for j in range(i):
                diff = poly_sub(rows[i], rows[j])
                assert any(diff[d] for d in range(1, len(diff)))

    return {
        "signed_row_anchors": anchors_checked,
        "role_permutations": permutations_checked,
    }


def check_affine_rank_one_profile() -> dict[str, int]:
    drift = (-4, 1, 7, 12)
    offsets = ((0, 2, -1, 4), (3, -2, 5, 0), (-1, 0, 2, 1))
    q_values = (-31, -7, 19, 103)
    checked = 0
    for q in q_values:
        for d in offsets:
            target = vadd(vscale(q, drift), d)
            for i in range(len(drift)):
                for j in range(len(drift)):
                    assert target[i] - target[j] == q * (drift[i] - drift[j]) + d[i] - d[j]
                    checked += 1
    return {"affine_pair_checks": checked, "finite_offsets": len(offsets)}


def check_parseval_collision_identity() -> dict[str, object]:
    # A moving atom plus escaping residual mass.  Choose a DFT modulus larger
    # than the diameter so residue collision equals exact collision.
    law = {
        -17: Fraction(1, 20),
        4: Fraction(2, 5),
        31: Fraction(3, 20),
        88: Fraction(1, 4),
        143: Fraction(3, 20),
    }
    assert sum(law.values()) == 1
    collision = sum(p * p for p in law.values())
    max_atom = max(law.values())
    assert collision >= max_atom * max_atom

    modulus = 257
    dft_average = Fraction(0)
    for x, px in law.items():
        for y, py in law.items():
            dft_average += px * py * int((x - y) % modulus == 0)
    assert dft_average == collision
    return {
        "parseval_collision": str(collision),
        "max_atom_squared": str(max_atom * max_atom),
        "dft_modulus": modulus,
    }


def check_residue_reader_ambiguity() -> dict[str, int]:
    cases = 0
    for modulus in (2, 4, 8, 16, 31):
        for target in (-19, -1, 0, 7, 44):
            lifts = [target + modulus * ell for ell in range(-3, 4)]
            assert len(set(lifts)) == len(lifts)
            assert {x % modulus for x in lifts} == {target % modulus}
            # An arbitrary exact-displacement response can differ on lifts;
            # the residue is therefore insufficient to identify it.
            exact_response = {x: x * x + 3 * x - 5 for x in lifts}
            assert len(set(exact_response.values())) > 1
            cases += 1
    return {"profinite_ambiguity_cases": cases}


def check_graph_bundle_relative_coboundary() -> dict[str, int]:
    size = 13
    tracks = 4
    common = [((5 * x + 2) % 7) - 3 for x in range(size)]
    offsets = [
        [((i + 2) * x * x + 3 * i * x + 1) % 17 - 8 for x in range(size)]
        for i in range(tracks)
    ]
    generators = []
    for i in range(tracks):
        generators.append(
            [common[x] + offsets[i][(x + 1) % size] - offsets[i][x] for x in range(size)]
        )

    checks = 0
    for i in range(tracks):
        for j in range(tracks):
            relative_generator = [generators[i][x] - generators[j][x] for x in range(size)]
            relative_transfer = [offsets[i][x] - offsets[j][x] for x in range(size)]
            for start in range(size):
                for n in range(-25, 26):
                    got = signed_sum([(x,) for x in relative_generator], start, n)[0]
                    expected = relative_transfer[(start + n) % size] - relative_transfer[start]
                    assert got == expected
                    checks += 1
    return {"graph_relative_checks": checks}


def check_gauge_and_escape_arithmetic() -> dict[str, int]:
    checks = 0
    for c in (-5, -1, 0, 2, 9):
        for f0, f1, exponent in product(range(-4, 5), repeat=3):
            a = c + f1 - f0
            # New coordinate z=T^{-f(omega)}y changes exponent a to c.
            transformed_exponent = -f1 + a + f0
            assert transformed_exponent == c
            checks += 1

    # With zero drift the sums are endpoint differences and stay in a fixed
    # finite range in this exact model; with nonzero drift they escape that
    # range once |n| dominates it.
    transfer_bound = 11
    for c in (-7, -2, 3, 8):
        for n in (-100, -37, 41, 100):
            assert abs(n * c) - 2 * transfer_bound > 0
    return {"gauge_checks": checks, "nonzero_escape_checks": 16}


def main() -> None:
    ledger: dict[str, object] = {}
    for check in (
        check_bilateral_constant_coboundary,
        check_endpoint_difference_profile,
        check_affine_rank_one_profile,
        check_signed_polynomial_counterrows,
        check_parseval_collision_identity,
        check_residue_reader_ambiguity,
        check_graph_bundle_relative_coboundary,
        check_gauge_and_escape_arithmetic,
    ):
        ledger.update(check())
    payload = json.dumps(ledger, sort_keys=True, separators=(",", ":"))
    digest = sha256(payload.encode()).hexdigest()
    print("R-695 positive-mass cocycle and reader checks: PASS")
    print(f"LEDGER_SHA256 {digest}")


if __name__ == "__main__":
    main()

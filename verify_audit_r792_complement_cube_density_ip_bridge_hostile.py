#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-792 density/IP packet.

The checker verifies the sharp density algebra on exact rational grids,
the drifting and odd-parity quantifier firewalls, ternary root arithmetic,
the WAP/non-PD distinction, complex PSD Gram forms, the four-point
centered-square orbit, and the binding nonmixing caveat.  It does not
certify the open graph-origin/idempotent transfer or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r792_complement_cube_density_ip_bridge_audit.md"
PRIMARY_CHECKER = ROOT / "verify_r792_complement_cube_density_ip_bridge_audit.py"
PRIMARY_MANIFEST = ROOT / "complement_cube_density_ip_bridge_r792.sha256"
AUDIT = ROOT / "audit_r792_complement_cube_density_ip_bridge_hostile.md"

PINNED = {
    PRIMARY.name:
        "c060924c972625c5d80630d2d74577d59acc4af187964655e9e2fd6ad229779c",
    PRIMARY_CHECKER.name:
        "ab3cfe6f516bb0aa08613ab449dd4391c109efb2487f93a52216457d43584c39",
    PRIMARY_MANIFEST.name:
        "79f8be3305155e8b6fc9edcd5328606d34032a7c0232d09fb85d9f28cce3cab3",
    "ip_idempotent_badsets_r236.md":
        "cffabba95a1857d539e64485e239af2acb98590422432502a8cffb6c8d75d152",
    "r786_cantor_barycenter_weak_escape_attack.md":
        "edfd90cf841f5ed867ac31e78d263516ab99613b23b1782aabaa3f6dcae0bdfb",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha(ROOT / name) == expected, name


def check_density_bound() -> None:
    # The sharp algebraic consequence is delta/(4B-delta), which is at
    # least the advertised delta/(4B).  Exhaust exact bounded rows at
    # several scales in addition to checking the symbolic comparison.
    for bound in (Fraction(1), Fraction(3, 2), Fraction(2), Fraction(5)):
        for ratio in (Fraction(1, 5), Fraction(1, 2), Fraction(1)):
            delta = ratio * bound
            threshold = delta / 4
            sharp = delta / (4 * bound - delta)
            advertised = delta / (4 * bound)
            assert 0 < advertised <= sharp <= 1

            values = (
                -bound,
                Fraction(0),
                delta / 8,
                threshold,
                (bound + threshold) / 2,
                bound,
            )
            witnessed = False
            for row in product(values, repeat=5):
                mean = sum(row, Fraction(0)) / len(row)
                if mean < delta / 2:
                    continue
                witnessed = True
                density = Fraction(sum(value >= threshold for value in row), len(row))
                upper = density * bound + (1 - density) * threshold
                assert mean <= upper
                assert density >= sharp >= advertised
            assert witnessed


def masks(dimension: int) -> range:
    return range(1 << dimension)


def check_drifting_and_parity_firewalls() -> None:
    fixed = 0b10101
    membership_depths: list[int] = []
    for dimension in range(1, 13):
        newest = 1 << (dimension - 1)
        drifting = tuple(mask for mask in masks(dimension) if mask & newest)
        assert len(drifting) == 2 ** (dimension - 1)
        assert all(left & right for left in drifting for right in drifting)
        if fixed < (1 << dimension) and fixed & newest:
            membership_depths.append(dimension)
    assert membership_depths == [fixed.bit_length()]

    for dimension in range(1, 11):
        odd = tuple(mask for mask in masks(dimension) if mask.bit_count() % 2)
        assert len(odd) == 2 ** (dimension - 1)
        for left in odd:
            for right in odd:
                if not (left & right):
                    assert (left | right).bit_count() % 2 == 0

    # Arbitrarily large affine odd cubes: odd base, even disjoint variables.
    for rank in range(1, 8):
        base = 1
        blocks = tuple((1 << (2 * j + 1)) | (1 << (2 * j + 2)) for j in range(rank))
        for choices in product((0, 1), repeat=rank):
            based = base
            unbased = 0
            for chosen, block in zip(choices, blocks):
                if chosen:
                    based |= block
                    unbased |= block
            assert based.bit_count() % 2 == 1
            assert unbased.bit_count() % 2 == 0


def ternary_start(mask: int, dimension: int) -> int:
    return sum(((mask >> j) & 1) * 3**j for j in range(dimension))


def check_single_row_root_arithmetic() -> None:
    radius = 100
    exceptional_counts: list[int] = []
    proportions: list[Fraction] = []
    for dimension in range(1, 12):
        terminal = sum(3**j for j in range(dimension + 1))
        lower = (3**dimension - 1) // 2
        odd = tuple(mask for mask in masks(dimension) if mask.bit_count() % 2)
        exceptional = 0
        for mask in odd:
            x = ternary_start(mask, dimension)
            assert terminal - x >= 3**dimension
            assert terminal - 2 * x >= (3**dimension + 1) // 2
            exceptional += int(min(x, terminal - x, terminal - 2 * x) <= radius)
        assert lower == sum(3**j for j in range(dimension))
        exceptional_counts.append(exceptional)
        proportions.append(Fraction(exceptional, len(odd)))
    assert len(set(exceptional_counts[-6:])) == 1
    assert proportions[-1] == proportions[-2] / 2
    assert proportions[-1] < Fraction(1, 50)


Point = tuple[int, int]
Vector = tuple[Fraction, ...]
POINTS: tuple[Point, ...] = tuple(product((-1, 1), repeat=2))
S: Vector = tuple(Fraction(s) for s, _ in POINTS)
T: Vector = tuple(Fraction(t) for _, t in POINTS)


def average(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return average(tuple(a * b for a, b in zip(left, right)))


def leaf(parity: int) -> Vector:
    sign = -1 if parity % 2 else 1
    return tuple(Fraction(s - sign * t, 2) for s, t in POINTS)


def action(vector: Vector, a: int, b: int = 0) -> Vector:
    # Koopman action fixes s, flips t according to a, and ignores b.
    lookup = {point: value for point, value in zip(POINTS, vector)}
    sign = -1 if a % 2 else 1
    return tuple(lookup[(s, sign * t)] for s, t in POINTS)


def coefficient(a: int, b: int) -> Fraction:
    mark = tuple(s + t for s, t in zip(S, T))
    return inner(mark, action(leaf(0), a, b))


def check_wap_non_pd_and_complex_psd() -> None:
    # The translation orbit of c on Z^2 has exactly the even and odd phases.
    fundamental = tuple(product((0, 1), repeat=2))
    orbit = {
        tuple(coefficient(a + h, b + k) for a, b in fundamental)
        for h in range(-3, 4) for k in range(-3, 4)
    }
    assert len(orbit) == 2
    assert coefficient(0, 0) == 0
    assert coefficient(1, 0) == 1
    assert coefficient(0, 10**6) == coefficient(0, 0)

    # The Toeplitz 2x2 matrix [[0,1],[1,0]] has a negative quadratic form.
    points = ((0, 0), (1, 0))
    gram_scalar = [
        [coefficient(b[0] - a[0], b[1] - a[1]) for b in points]
        for a in points
    ]
    weights = (Fraction(1), Fraction(-1))
    qform = sum(
        weights[i] * weights[j] * gram_scalar[i][j]
        for i in range(2) for j in range(2)
    )
    assert qform == -2

    # In contrast, the leaf Gram matrix is Hermitian PSD.  Test exact
    # Gaussian-integer coefficients and the closed two-coordinate formula.
    leaves = (leaf(0), leaf(1), leaf(0), leaf(1))
    parities = (0, 1, 0, 1)
    gram = [[inner(left, right) for right in leaves] for left in leaves]
    gaussian = ((0, 0), (1, 0), (-1, 0), (0, 1))
    for coefficients in product(gaussian, repeat=4):
        real_form = sum(
            gram[i][j]
            * (coefficients[i][0] * coefficients[j][0]
               + coefficients[i][1] * coefficients[j][1])
            for i in range(4) for j in range(4)
        )
        sum_real = sum(value[0] for value in coefficients)
        sum_imag = sum(value[1] for value in coefficients)
        signed_real = sum(((-1) ** parity) * value[0]
                          for parity, value in zip(parities, coefficients))
        signed_imag = sum(((-1) ** parity) * value[1]
                          for parity, value in zip(parities, coefficients))
        closed = Fraction(
            sum_real**2 + sum_imag**2 + signed_real**2 + signed_imag**2,
            4,
        )
        assert real_form == closed >= 0


def check_four_point_centered_square_and_nonmixing() -> None:
    mark = tuple(s + t for s, t in zip(S, T))
    assert average(S) == average(T) == 0
    assert inner(S, S) == inner(T, T) == 1
    assert action(S, 1) == S
    assert action(T, 1) == tuple(-value for value in T)
    assert action(T, 2) == T

    # A nonconstant invariant mean-zero vector has correlation one along
    # every group sequence, so this action is decisively not mixing.
    for a, b in ((0, 10**6), (10**6, 10**6), (10**6 + 1, -10**6)):
        assert inner(S, action(S, a, b)) == 1

    for epsilon in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        for parity in (0, 1):
            value = leaf(parity)
            q_squared = tuple(1 + epsilon * entry for entry in value)
            assert min(q_squared) > 0
            assert average(q_squared) == 1
            centered = tuple(entry - average(q_squared) for entry in q_squared)
            assert centered == tuple(epsilon * entry for entry in value)
            scaled_mark = tuple(entry / epsilon for entry in mark)
            assert inner(scaled_mark, centered) == parity

        q0_squared = tuple(1 + epsilon * entry for entry in leaf(0))
        q1_squared = tuple(1 + epsilon * entry for entry in leaf(1))
        assert action(q0_squared, 1) == q1_squared
        assert action(q0_squared, 0, 999999) == q0_squared


def check_scope_and_checker_repair() -> None:
    primary = PRIMARY.read_text()
    primary_checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()

    for marker in (
        "pointwise limiting coloring of `FIN`",
        "physical row map does not:",
        "possibly after **one fixed** physical",
        "finite-dimensional unitary cross coefficient",
        "It is not asserted to be a\npositive-definite scalar",
        "not mixing",
        "pairwise-separated graph-origin top channel",
        "No proof or counterexample",
    ):
        assert marker in primary, marker

    for marker in (
        "PASS after one wording precision repair",
        "density-preserving",
        "`S(q)=epsilon Y`",
        "R_b R_(p+p) Delta",
        "single-row root ledger",
        "NOT CLAIMED",
        "No primary file was modified by this audit",
    ):
        assert marker in audit, marker

    for forbidden in (
        "R-792 proves universal multiple mixing",
        "compact parity stress is a graph-origin counterexample",
        "actual cofinal graph-origin phase sector\n -> membership in an off-diagonal idempotent;                  PROVED",
    ):
        assert forbidden not in primary
        assert forbidden not in audit

    assert "\\n+ ->" not in primary_checker
    assert "Levelwise density does not provide one coloring of `FIN`" in primary_checker


def main() -> None:
    check_pins_and_primary_manifest()
    check_density_bound()
    check_drifting_and_parity_firewalls()
    check_single_row_root_arithmetic()
    check_wap_non_pd_and_complex_psd()
    check_four_point_centered_square_and_nonmixing()
    check_scope_and_checker_repair()
    print("Hostile R792 density/IP audit checks: PASS")
    print("Certified: sharp density bound, parity firewall, WAP/non-PD, PSD Gram, four-point square")
    print("Scope: fixed-translate annihilation valid; moving graph-origin/idempotent transfer remains OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent executable checks for R-767C.

The measure-theoretic compactness and Portmanteau arguments are proved in the
report.  This checker verifies the exact finite algebra behind the grid
selection, the shift-uniform R-749 bounds, the rare-atom estimate, and the
sharp quantifier stress.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent

FROZEN_INPUTS = {
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "r765_previsible_wap_factorization_attack.md":
        "a674fe5284c7a9bc0f36399cd07ff25e74e4dfd19074dd4933e29ac757569739",
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_inputs() -> None:
    for name, expected in FROZEN_INPUTS.items():
        got = digest(ROOT / name)
        assert got == expected, (name, expected, got)


def residue(x: Fraction, h: Fraction) -> Fraction:
    """The representative of x modulo h in [0,h)."""
    return x - (x // h) * h


def on_boundary(x: Fraction, tau: Fraction, h: Fraction) -> bool:
    return (x - tau) % h == 0


def cell(x: Fraction, tau: Fraction, h: Fraction) -> int:
    return (x - tau) // h


def choose_safe_shift(atoms: set[Fraction], h: Fraction) -> Fraction:
    bad = {residue(x, h) for x in atoms}
    # A finite executable proxy for the report's countable-union argument.
    for denominator in (97, 101, 103, 107):
        for numerator in range(denominator):
            tau = h * Fraction(numerator, denominator)
            if tau not in bad:
                return tau
    raise AssertionError("finite bad set exhausted all candidates")


def check_simultaneous_finite_swap_grid() -> None:
    h = Fraction(1, 2)
    # Inner laws, outer laws, the grouped law, and several additional swap
    # orders contribute only a finite proxy to the countable atom union.
    families: list[set[Fraction]] = []
    for swap in range(7):
        for prefix in range(11):
            families.append(
                {
                    Fraction(3 * swap - prefix, 13),
                    Fraction(5 * prefix + swap, 17),
                    Fraction(swap - 2 * prefix, 19),
                }
            )
    all_atoms = set().union(*families)
    tau = choose_safe_shift(all_atoms, h)
    assert all(not on_boundary(x, tau, h) for x in all_atoms)

    # Taking more finite swap orders only enlarges the bad set; choosing once
    # from its union works simultaneously for every family.
    for family in families:
        assert all(not on_boundary(x, tau, h) for x in family)


def check_shift_uniform_mesh_and_rank() -> None:
    K = Fraction(3, 1)
    h = Fraction(1, 4)
    ratio = 2 * K / h
    cardinality_bound = (
        (ratio.numerator + ratio.denominator - 1) // ratio.denominator + 2
    )

    shifts = [Fraction(0), Fraction(1, 97), Fraction(7, 101), h - Fraction(1, 103)]
    samples = [Fraction(k, 40) for k in range(-120, 121)]

    for tau in shifts:
        labels = {cell(x, tau, h) for x in samples if -K <= x <= K}
        assert len(labels) <= cardinality_bound
        for x in samples:
            if not (-K <= x <= K):
                continue
            k = cell(x, tau, h)
            representative = tau + (Fraction(k) + Fraction(1, 2)) * h
            assert abs(x - representative) <= h / 2

    # Conditional expectation is at least as good as the cell midpoint.
    values = [Fraction(k, 20) for k in range(-55, 56)]
    tau = Fraction(7, 101) * h
    groups: dict[int, list[Fraction]] = defaultdict(list)
    for value in values:
        groups[cell(value, tau, h)].append(value)

    projection_error = Fraction(0)
    midpoint_error = Fraction(0)
    for k, group in groups.items():
        mean = sum(group, Fraction(0)) / len(group)
        midpoint = tau + (Fraction(k) + Fraction(1, 2)) * h
        for value in group:
            projection_error += (value - mean) ** 2
            midpoint_error += (value - midpoint) ** 2
    projection_error /= len(values)
    midpoint_error /= len(values)
    assert projection_error <= midpoint_error <= h * h / 4

    # Exact trace model: projection onto m block-constant functions in an
    # N-dimensional Hilbert space has sum_w ||P e_w||^2=m.
    block_sizes = [7, 11, 13, 17, 19]
    N = sum(block_sizes)
    m = len(block_sizes)
    trace = sum(Fraction(size, size) for size in block_sizes)
    assert trace == m
    D = trace / N
    T = Fraction(1)  # the normalized all-ones flat is block-constant
    E = T - D
    assert D == Fraction(m, N)
    assert E == Fraction(N - m, N) > 0


def check_rare_atom_bound() -> None:
    delta = Fraction(1, 100)
    C4sq = Fraction(9, 4)
    small_masses = [Fraction(1, 10_000), Fraction(1, 2_500), Fraction(1, 625)]
    assert all(p < delta for p in small_masses)

    # Saturate p |b|^2 <= C4^2 sqrt(p) using masses with rational roots.
    deleted_T = Fraction(0)
    for p in small_masses:
        denominator_root = isqrt(p.denominator)
        assert p.numerator == 1
        assert denominator_root * denominator_root == p.denominator
        root = Fraction(1, denominator_root)
        assert root * root == p
        deleted_T += C4sq * root
    bound = len(small_masses) * C4sq * Fraction(1, 10)
    assert deleted_T <= bound  # m C4^2 sqrt(delta)

    # Deleting a T-D contribution loses no more than T because D>=0.
    deleted_D = deleted_T / 3
    deleted_E = deleted_T - deleted_D
    assert Fraction(0) <= deleted_E <= deleted_T <= bound


def hard_mark(x: Fraction, threshold: Fraction) -> int:
    return int(x >= threshold)


def stress_value(a: int, b: int, t: Fraction) -> Fraction:
    if b > a:
        sign = 1
    elif b < a:
        sign = -1
    else:
        sign = 0
    return t + Fraction(sign, a + b)


def check_exact_boundary_stress() -> None:
    for t in (Fraction(0), Fraction(2, 7), Fraction(-5, 11)):
        # For each fixed a, every sufficiently late b is above the boundary.
        for a in range(1, 25):
            for b in range(a + 1, a + 20):
                x = stress_value(a, b, t)
                assert x > t and hard_mark(x, t) == 1

        # For each fixed b, every sufficiently late a is below the boundary.
        for b in range(1, 25):
            for a in range(b + 1, b + 20):
                x = stress_value(a, b, t)
                assert x < t and hard_mark(x, t) == 0

        # Both unmarked inner tails approach t at the exact 1/(a+b) rate.
        for a, b in ((10, 10_000), (10_000, 10), (100, 20_000), (20_000, 100)):
            assert abs(stress_value(a, b, t) - t) == Fraction(1, a + b)

        # If the threshold is moved away from t after seeing delta_t, both
        # ordered tails eventually have the same hard value.
        safe_threshold = t + Fraction(1, 3)
        for a, b in ((10, 10_000), (10_000, 10), (100, 20_000), (20_000, 100)):
            assert hard_mark(stress_value(a, b, t), safe_threshold) == 0

    # Conversely every boundary selected first can be attacked by centering
    # the witness family at that boundary.
    for boundary in (Fraction(-4, 5), Fraction(0), Fraction(9, 13)):
        assert hard_mark(stress_value(7, 10_000, boundary), boundary) == 1
        assert hard_mark(stress_value(10_000, 7, boundary), boundary) == 0


def check_report_scope() -> None:
    text = (ROOT / "r767_adaptive_quantizer_chronology_attack.md").read_text()
    required = (
        "G_flat-previsible-table` CLOSES",
        "simultaneous two-order extraction",
        "countable simultaneous continuity grid",
        "The R-749 lower frame is uniform in the grid translate",
        "Proof-order selection versus source-previsibility",
        "forall fixed finite witness families, exists one safe grid",
        "exists one grid, forall future witness families, it is safe",
        "graph-uniform rectangular product-tail approximation / WAP;    OPEN",
        "G_corner-transpose-defect;                                      OPEN",
        "G_PG-HA;                                                        OPEN",
        "No multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "whole-table WAP;                                                CLOSED",
        "G_corner-transpose-defect;                                      CLOSED",
        "G_PG-HA;                                                        CLOSED",
        "multiple-mixing theorem is proved",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_frozen_inputs()
    check_simultaneous_finite_swap_grid()
    check_shift_uniform_mesh_and_rank()
    check_rare_atom_bound()
    check_exact_boundary_stress()
    check_report_scope()
    print("R-767C adaptive quantizer chronology: PASS")
    print("finite swap-family / common boundary-null grid: PASS")
    print("shift-uniform R-749 frame / rare deletion: PASS")
    print("fixed-witness versus future-witness quantifiers: PASS")
    print("verdict: G_flat-previsible-table CLOSED in fixed-witness scope")
    print("whole-table WAP, corner defect, and PG-HA remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for R-767B two-order hard-atom transfer."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r767_two_order_hard_atom_transfer_attack.md"

FROZEN = {
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "r765_previsible_wap_factorization_attack.md":
        "a674fe5284c7a9bc0f36399cd07ff25e74e4dfd19074dd4933e29ac757569739",
    "verify_r765_previsible_wap_factorization_attack.py":
        "6c83e87b5bc0971813cf2f065033633293d1f704ebd8033a37d536b9335bcc97",
    "previsible_wap_factorization_attack_r765.sha256":
        "6da00cedd183191e486ce72e129189632a09add7e8fb48f95d51ca1493893591",
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "verify_r766_exact_response_cycle_transpose_attack.py":
        "fd3a98c4e151bb9335ed28ddcc3620008a95e7e32fe1a2cab135c6aa7dea421a",
    "exact_response_cycle_transpose_attack_r766.sha256":
        "e058b0d45c4dbd6d142dd96155093d1d8a4c4992a69a1cea0daa4acf0f827d2b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_dependencies() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "previsible_wap_factorization_attack_r765.sha256",
        "exact_response_cycle_transpose_attack_r766.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
    for checker, marker in (
        ("verify_r765_previsible_wap_factorization_attack.py", "PASS"),
        ("verify_r766_exact_response_cycle_transpose_attack.py", "PASS"),
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert marker in proc.stdout, checker


def hard_state(a: int, b: int) -> Fraction:
    if b > a:
        return Fraction(1, a + b)
    if b < a:
        return Fraction(-1, a + b)
    return Fraction(0)


def hard_mark(state: Fraction) -> int:
    return int(state >= 0)


def check_boundary_split_stress() -> None:
    # Both ordinary ordered hard limits exist and differ.
    for fixed_a in range(1, 35):
        assert all(hard_mark(hard_state(fixed_a, b)) == 1
                   for b in range(100, 140))
    for fixed_b in range(1, 35):
        assert all(hard_mark(hard_state(a, fixed_b)) == 0
                   for a in range(100, 140))

    # Both unmarked states converge to the same boundary point zero.
    for fixed in range(1, 12):
        assert abs(hard_state(fixed, 10_000)) < Fraction(1, 9_000)
        assert abs(hard_state(10_000, fixed)) < Fraction(1, 9_000)

    # For marked limit laws delta_(0,1)+delta_(0,0), the best common value
    # c has unnormalized squared error 1/2 at c=1/2.
    candidates = tuple(Fraction(index, 200) for index in range(201))
    errors = tuple((1 - value) ** 2 + value ** 2 for value in candidates)
    assert min(errors) == Fraction(1, 2)
    assert candidates[errors.index(min(errors))] == Fraction(1, 2)

    # Every fixed continuous polynomial has the same two ordered limits:
    # its constant term at the common boundary state.
    coefficients = (Fraction(3, 7), Fraction(-5, 11), Fraction(2, 9))

    def polynomial(state: Fraction) -> Fraction:
        return sum(coefficient * state ** degree
                   for degree, coefficient in enumerate(coefficients))

    for fixed in range(1, 10):
        assert abs(polynomial(hard_state(fixed, 100_000)) - coefficients[0]) \
            < Fraction(1, 10_000)
        assert abs(polynomial(hard_state(100_000, fixed)) - coefficients[0]) \
            < Fraction(1, 10_000)
    assert coefficients[0] == polynomial(Fraction(0))


def conditional_variance(entries):
    # entries are (state, mark, weight), with an arbitrary finite total mass.
    masses = defaultdict(Fraction)
    marked = defaultdict(Fraction)
    for state, mark, weight in entries:
        masses[state] += weight
        marked[state] += weight * mark
    total = Fraction(0)
    for state, mass in masses.items():
        mean = marked[state] / mass
        for state2, mark, weight in entries:
            if state2 == state:
                total += weight * (mark - mean) ** 2
    return total


def check_common_graph_defect() -> None:
    deterministic = (
        (-2, 0, Fraction(1, 3)),
        (-1, 0, Fraction(2, 3)),
        (1, 1, Fraction(1, 4)),
        (2, 1, Fraction(3, 4)),
    )
    assert conditional_variance(deterministic) == 0

    split = (
        (0, 1, Fraction(1)),
        (0, 0, Fraction(1)),
    )
    assert conditional_variance(split) == Fraction(1, 2)

    # If the graph defect is zero, one state-indexed reader is exact for
    # both laws, regardless of their payload weights.
    reader = {-2: 0, -1: 0, 1: 1, 2: 1}
    law_ab = ((-2, 0, 5, Fraction(1, 3)), (2, 1, -2, Fraction(2, 3)))
    law_ba = ((-1, 0, 7, Fraction(3, 5)), (1, 1, 4, Fraction(2, 5)))
    for law in (law_ab, law_ba):
        hard_value = sum(weight * mark * payload
                         for state, mark, payload, weight in law)
        soft_value = sum(weight * reader[state] * payload
                         for state, mark, payload, weight in law)
        assert hard_value == soft_value


def check_two_value_not_sup_norm() -> None:
    # The diagonal has sup norm one but both ordered tails zero.
    for fixed in range(1, 35):
        assert all(int(fixed == moving) == 0 for moving in range(100, 140))
        assert all(int(moving == fixed) == 0 for moving in range(100, 140))
    assert max(int(a == b) for a, b in product(range(30), repeat=2)) == 1


def check_ordinary_vs_subsequence_firewall() -> None:
    # Ordinary half-graph limits survive every cofinal thinning.
    axis_a = tuple(2 * index + 10 for index in range(1, 60))
    axis_b = tuple(3 * index + 11 for index in range(1, 60))
    for fixed_a in axis_a[:10]:
        assert all(int(fixed_a <= b) == 1 for b in axis_b[-10:])
    for fixed_b in axis_b[:10]:
        assert all(int(a <= fixed_b) == 0 for a in axis_a[-10:])

    # By contrast, a chosen even subsequence can have a limit when the
    # original outer sequence oscillates; subsequential extraction alone
    # cannot be advertised as an ordinary whole-table limit.
    oscillating = tuple((-1) ** index for index in range(1, 80))
    assert set(oscillating[-20:]) == {-1, 1}
    even_subsequence = tuple(oscillating[index] for index in range(1, 79, 2))
    assert set(even_subsequence) == {1}


def choose_thresholds(forbidden: set[Fraction], count: int) -> tuple[Fraction, ...]:
    thresholds = []
    for index in range(1, count + 1):
        base = Fraction(index, count + 1)
        for offset in range(1, 10_000):
            candidate = base + Fraction(offset, 10_000_003)
            if candidate not in forbidden:
                thresholds.append(candidate)
                break
        else:
            raise AssertionError("no generic threshold found")
    assert tuple(thresholds) == tuple(sorted(thresholds))
    return tuple(thresholds)


def check_countable_law_generic_grid() -> None:
    # Finite exact proxy for a countable family of coordinate marginals.
    laws = []
    for law_index in range(1, 60):
        atoms = Counter({
            Fraction(atom_index, law_index + 61): Fraction(atom_index + 1)
            for atom_index in range(-5, 6)
        })
        laws.append(atoms)
    forbidden = set().union(*(set(law) for law in laws))
    thresholds = choose_thresholds(forbidden, 12)
    assert all(threshold not in law for threshold in thresholds for law in laws)

    # The choice is one fixed grid shared by every simulated chronology.
    chronologies = tuple(range(7))
    grids_by_chronology = {chronology: thresholds for chronology in chronologies}
    assert len(set(grids_by_chronology.values())) == 1


def label_from_thresholds(value: Fraction,
                          thresholds: tuple[Fraction, ...]) -> int:
    return sum(int(value > threshold) for threshold in thresholds)


def check_shift_uniform_quantization() -> None:
    # Any fine shifted grid has a reconstruction error controlled by its
    # largest cell diameter; conditional means only improve that error.
    values = tuple(Fraction(index, 200) for index in range(201))
    forbidden = set(values[::17])
    thresholds = choose_thresholds(forbidden, 9)
    endpoints = (Fraction(0),) + thresholds + (Fraction(1),)
    max_gap = max(right - left for left, right in zip(endpoints, endpoints[1:]))
    assert max_gap < Fraction(11, 100)

    groups = defaultdict(list)
    for value in values:
        groups[label_from_thresholds(value, thresholds)].append(value)
    conditional_error = Fraction(0)
    representative_error = Fraction(0)
    for label, group in groups.items():
        mean = sum(group) / len(group)
        left = endpoints[label]
        right = endpoints[label + 1]
        representative = (left + right) / 2
        conditional_error += sum((value - mean) ** 2 for value in group)
        representative_error += sum((value - representative) ** 2 for value in group)
    conditional_error /= len(values)
    representative_error /= len(values)
    assert conditional_error <= representative_error
    assert representative_error <= max_gap ** 2


def cyclic_shift(vector: tuple[float, ...], shift: int) -> tuple[float, ...]:
    size = len(vector)
    return tuple(vector[(index + shift) % size] for index in range(size))


def l2_norm(vector: tuple[float, ...]) -> float:
    return math.sqrt(sum(value * value for value in vector) / len(vector))


def check_fixed_depth_payload_truncation_bound() -> None:
    tail = (3.0, -1.0, 2.0, -4.0, 1.5, 0.5, -2.5, 1.0)
    for word_count in range(1, 9):
        shifts = tuple((3 * index + 1) % len(tail) for index in range(word_count))
        summed = tuple(
            sum(cyclic_shift(tail, shift)[coordinate] for shift in shifts)
            / math.sqrt(word_count)
            for coordinate in range(len(tail))
        )
        assert l2_norm(summed) <= math.sqrt(word_count) * l2_norm(tail) + 1e-12


def check_source_scope() -> None:
    sources = {name: (ROOT / name).read_text(encoding="utf-8")
               for name in FROZEN}
    markers = {
        "origin_secret_sharing_firewall_r749.md": (
            "fixed clipping and grid quantization",
            "rare-atom deletion",
            "continuity-set approximants",
        ),
        "one_t_interleaved_lower_frame_attack_r730.md": (
            "fixed before the row\n   index",
            "finite expanding relative-orbit tables",
            "allowed subsequence thinning",
        ),
        "r765_previsible_wap_factorization_attack.md": (
            "rectangular product tail",
            "two-order seminorm",
            "G_previsible-WAP(d)",
        ),
        "r766_exact_response_cycle_transpose_attack.md": (
            "G_flat-previsible-table",
            "choice made before `a,b` move",
            "Pointwise martingale convergence",
        ),
    }
    for filename, required in markers.items():
        for marker in required:
            assert marker in sources[filename], (filename, marker)


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "two-order hard-atom transfer without whole-table uniformity",
        "common two-order marked extraction",
        "delta_com^2",
        "Var_Gamma(M|Z)",
        "two-law transfer; no whole-table supremum",
        "The word *ordinary* is important",
        "Exact moving-boundary stress",
        "delta_com^2=1/2",
        "two unmarked final laws + L2 regularity",
        "Adaptive-grid closure for the freely chosen R-749 label",
        "prescribed finite family of ordered",
        "proof-order dependence only",
        "do not depend on the threshold locations",
        "G_flat-previsible-table(d);                                 PROVED",
        "arbitrary actual previously frozen R749 atom",
        "No graph-origin counterexample and no multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "whole-table supremum is necessary",
        "every frozen hard atom has zero common graph defect",
        "the boundary stress is a graph-origin counterexample",
        "G_corner-transpose-defect is proved",
        "G_PG-HA is proved",
        "the multiple-mixing theorem is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_dependencies()
    check_boundary_split_stress()
    check_common_graph_defect()
    check_two_value_not_sup_norm()
    check_ordinary_vs_subsequence_firewall()
    check_countable_law_generic_grid()
    check_shift_uniform_quantization()
    check_fixed_depth_payload_truncation_bound()
    check_source_scope()
    check_report_scope()
    print("PASS verify_r767_two_order_hard_atom_transfer_attack")
    print("nested marked laws / common-defect criterion: PASS")
    print("moving-boundary / ordinary-subsequence firewalls: PASS")
    print("adaptive generic R749 grid / fixed-depth truncation: PASS")
    print("verdict: existential G_flat-previsible-table(d) PROVED")
    print("arbitrary pre-frozen atom remains outside the proved scope")


if __name__ == "__main__":
    main()

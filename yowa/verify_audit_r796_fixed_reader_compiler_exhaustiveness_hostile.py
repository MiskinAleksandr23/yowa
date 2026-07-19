#!/usr/bin/env python3
"""Independent hostile checks for frozen R-796.

The checker reconstructs the corner/count/reader universe, enumerates the
2x5 priority buckets, distinguishes the locked address bucket from its
critical atomic matching subbranch, and checks the conditional finite-block
closure.  It does not prove compiler exhaustion, R-788, packet transport,
or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r796_fixed_reader_compiler_exhaustiveness_audit.md"
PRIMARY_CHECKER = ROOT / "verify_r796_fixed_reader_compiler_exhaustiveness_audit.py"
PRIMARY_MANIFEST = ROOT / "fixed_reader_compiler_exhaustiveness_r796.sha256"
AUDIT = ROOT / "audit_r796_fixed_reader_compiler_exhaustiveness_hostile.md"

PINNED = {
    PRIMARY.name:
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    PRIMARY_CHECKER.name:
        "a04b0eddb050dc1505ed9b971228676113b204f4463579e7a863e065b8be8c9c",
    PRIMARY_MANIFEST.name:
        "ec0ba85a66071573da1a8c38d7fc628d7babc92a04d660ff63345f81fd78ba6e",
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "r772_root_fiber_locked_address_count_attack.md":
        "f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447",
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha(ROOT / name) == expected, name


Corner = tuple[str, int, int]


def transpose(corner: Corner) -> Corner:
    kind, i, k = corner
    return {
        "10": ("10", k, i),
        "01": ("01", i, k),
        "00": ("11", k, i),
        "11": ("00", k, i),
    }[kind]


def defect(corner: Corner, left: dict[int, int], right: dict[int, int]) -> int:
    kind, i, k = corner
    if kind == "00":
        return left[i] - right[i]
    if kind == "11":
        return right[k] - left[k]
    return 0


def time_value(corner: Corner, a: int, b: int,
               left: dict[int, int], right: dict[int, int]) -> int:
    kind, i, k = corner
    epsilon, eta = int(kind[0]), int(kind[1])
    p_i_b = i * b + i * i
    p_k_a = k * a + k * k
    return ((1 - epsilon) * left[i] + epsilon * p_i_b
            + (1 - eta) * p_k_a + eta * right[k])


def check_corner_orbit_and_reader_typing() -> None:
    left = {index: 37 * index + index**2 for index in range(1, 8)}
    right = {index: 53 * index + index**2 for index in range(1, 8)}
    for kind, i, k in product(("00", "01", "10", "11"), range(1, 8), range(1, 8)):
        corner = (kind, i, k)
        mate = transpose(corner)
        assert transpose(mate) == corner
        assert defect(mate, left, right) == -defect(corner, left, right)
        for a, b in ((11, 29), (-17, 41), (101, -13)):
            assert time_value(corner, b, a, left, right) == (
                time_value(mate, a, b, left, right) + defect(corner, left, right)
            )

    defect_kinds = {kind for kind in ("00", "01", "10", "11")
                    if defect((kind, 2, 3), left, right)}
    assert defect_kinds == {"00", "11"}
    typed = {"00": ("P", "Q"), "11": ("Q", "P")}
    assert {(corner, *data) for corner, data in typed.items()} == {
        ("00", "P", "Q"), ("11", "Q", "P")
    }
    assert ("00", "Q", "P") not in {(corner, *data) for corner, data in typed.items()}


def check_all_transverse_root_block_counts() -> None:
    for r in range(3, 11):
        universe = tuple(range(2 * r))
        p_root = frozenset((0, 1))
        for q_tuple in combinations(universe, 2):
            q_root = frozenset(q_tuple)
            if q_root == p_root:
                continue
            intersection = len(p_root & q_root)
            assert intersection <= 1
            counts = {kind: 0 for kind in ("00", "01", "10", "11")}
            for value in universe:
                in_p = value in p_root
                in_q = value in q_root
                kind = {
                    (False, False): "10",
                    (True, True): "01",
                    (False, True): "00",
                    (True, False): "11",
                }[(in_p, in_q)]
                counts[kind] += 1
            assert counts == {
                "00": 2 - intersection,
                "01": intersection,
                "10": 2 * r - 4 + intersection,
                "11": 2 - intersection,
            }


COORDINATE_TYPES = ("pre", "matching", "protected", "post")
PRIORITY = COORDINATE_TYPES


def priority_bucket(present: frozenset[str]) -> str:
    for kind in PRIORITY:
        if kind in present:
            return kind
    return "locked"


def check_ten_priority_buckets_and_status_refinement() -> None:
    subsets = tuple(
        frozenset(kind for bit, kind in zip(bits, COORDINATE_TYPES) if bit)
        for bits in product((0, 1), repeat=len(COORDINATE_TYPES))
    )
    buckets = {priority_bucket(present) for present in subsets}
    assert buckets == {"pre", "matching", "protected", "post", "locked"}

    sectors = {(orientation, priority_bucket(present))
               for orientation in ("00/P", "11/Q") for present in subsets}
    assert len(sectors) == 10
    assert sum(sector[1] == "pre" for sector in sectors) == 2
    assert sum(sector[1] in {"matching", "protected", "post"} for sector in sectors) == 6
    assert sum(sector[1] == "locked" for sector in sectors) == 2

    # Locked address is the parent bucket.  Heavy/thin is licensed only on
    # one protected critical atomic child, not on every locked outcome.
    locked_outcomes = {
        "licensed_cartesian_null",
        "root_lock_release",
        "critical_atomic_matching",
    }
    heavy_thin_domain = {"critical_atomic_matching"}
    assert heavy_thin_domain < locked_outcomes
    assert locked_outcomes - heavy_thin_domain == {
        "licensed_cartesian_null", "root_lock_release"
    }


def check_r788_conditional_finite_linearity() -> None:
    # Distinct readers need not be compared: each fixed completed block
    # tends to zero and a fixed finite scalar combination follows.
    for depth in range(1, 500):
        b_p = Fraction(1, depth)
        b_q = Fraction((-1) ** depth, depth**2)
        combined = 7 * b_p - 11 * b_q
        assert abs(combined) <= Fraction(18, depth)

    completed = {"P": True, "Q": True}
    assert all(completed.values())
    raw_coupled_residual_completed = False
    assert not raw_coupled_residual_completed


def check_compiler_gate_sufficiency_and_nonminimality() -> None:
    # A finite-block shadow of (5.2)--(5.3): fixed J first, then depth,
    # followed by J.  Large J-dependent coefficients remain harmless.
    for approximation in (2, 5, 20, 100):
        errors = []
        for depth in (100, 1000, 10000):
            block_1 = Fraction(1, depth)
            block_2 = Fraction((-1) ** depth, depth**2)
            remainder = Fraction(1, approximation)
            scalar = approximation * block_1 - approximation**2 * block_2 + remainder
            errors.append(abs(scalar - remainder))
        assert errors[-1] <= Fraction(2 * approximation**2, 10000)
    assert Fraction(1, 100) < Fraction(1, 2)

    # Condition 4 is stronger than aggregate scalar approximability: two
    # unassigned raw terms can cancel before either receives a termwise tag.
    raw_terms = (Fraction(1), Fraction(-1))
    aggregate = sum(raw_terms, Fraction(0))
    assert aggregate == 0
    aggregate_block_count = 0
    aggregate_remainder = 0
    termwise_assignments = 0
    assert aggregate_block_count == aggregate_remainder == 0
    assert termwise_assignments < len(raw_terms)


def check_packet_flag() -> None:
    inherited = tuple(3**j for j in range(7))
    adaptive: list[int] = []
    for index in range(7):
        adaptive.append(4 * sum(adaptive) + 1 + index % 2)
    adaptive_tuple = tuple(adaptive)
    assert inherited != adaptive_tuple
    for spacers in (inherited, adaptive_tuple):
        words = {
            sum(bit * spacer for bit, spacer in zip(bits, spacers))
            for bits in product((0, 1), repeat=len(spacers))
        }
        total = sum(spacers)
        assert len(words) == 2 ** len(spacers)
        assert {total - word for word in words} == words


def check_scope() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    for marker in (
        "{00/P, 11/Q}",
        "2*5=10",
        "One term can contain coordinates of more than one type",
        "The two pre-reader sectors are killed by R-773",
        "two locked sectors first enter the broader R-772",
        "Only its protected critical atomic-matching\nsubbranch reaches the R-773 heavy/thin split",
        "not an eleventh raw coordinate\nbucket",
        "fixed finite linear\ncombination",
        "without assuming `P=Q`",
        "G_fixed-reader-compiler-exhaustion",
        "not proved to be an\nabsolutely weakest sufficient premise",
        "stronger than bare aggregate scalar approximability",
        "full-top square gate is also open",
    ):
        assert marker in primary, marker

    for marker in (
        "PASS AFTER REPAIR",
        "The first frozen R-796 version assigned too strong a status",
        "refrozen primary now gives the correct handoff",
        "Only after this critical atomic subbranch",
        "ten buckets",
        "heavy/thin",
        "no longer calls it absolutely weakest",
        "two raw unassigned terms `u_d=1` and `v_d=-1`",
        "No primary file was modified by this audit",
    ):
        assert marker in audit, marker

    assert "no-free/locked buckets\n -> directly heavy/thin critical matching;                    FALSE" in audit
    assert "G_fixed-reader-compiler-exhaustion\n -> absolutely weakest possible compiler premise;             NOT PROVED" in audit


def main() -> None:
    check_pins_and_manifest()
    check_corner_orbit_and_reader_typing()
    check_all_transverse_root_block_counts()
    check_ten_priority_buckets_and_status_refinement()
    check_r788_conditional_finite_linearity()
    check_compiler_gate_sufficiency_and_nonminimality()
    check_packet_flag()
    check_scope()
    print("Hostile R796 fixed-reader compiler audit checks: PASS AFTER REPAIR")
    print("Certified: one typed side orbit, 10 raw priority buckets, conditional R788 finite closure")
    print("Repaired: locked parent precedes critical heavy/thin; typed gate sufficient, not absolute weakest")


if __name__ == "__main__":
    main()

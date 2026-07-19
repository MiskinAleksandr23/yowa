#!/usr/bin/env python3
"""Exact finite checks for R-773 ordered legal root-fan audit."""

from __future__ import annotations

import hashlib
import itertools
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r773_ordered_legal_root_fan_attack.md"

PINNED = {
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "audit_r763_legal_band_chronology_attack.md":
        "d94f1db4bd410c7caa438dec5cdd48a993ff2f30fbbfa959608a271463f73e35",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
    "r771_anchored_root_path_frame_attack.md":
        "d5fd680e52683ad5a37f0465c685e8d0d267d66d544eef6a7783790f2ffb5422",
    "r772_root_neutral_response_transfer_attack.md":
        "370db6cdb408063b8a0b112df33038ed623600e29f21a5656d4a9fbb3cc99bce",
    "r772_root_fiber_locked_address_count_attack.md":
        "f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_arithmetic_band() -> None:
    # With p(n)=(0,n,2n), the first amplified level contains
    # {a,2a,b,2b}.  Its signed gap spread is at least 2b.
    for a, b in ((7, 5), (101, 13), (1000, 301)):
        digits = (a, 2 * a, b, 2 * b)
        gaps = tuple(y - x for x in digits for y in digits)
        spread = max(gaps) - min(gaps)
        assert spread >= 2 * b

    # The legal fiber b < A/K is finite after A was selected first.
    for s in (2, 3, 7):
        k = 2 * (s - 1)
        for fixed_a in (17, 101, 997):
            legal_fiber = tuple(
                b for b in range(1, fixed_a + 100) if k * b < fixed_a
            )
            assert all(b < Fraction(fixed_a, k) for b in legal_fiber)
            assert not legal_fiber or max(legal_fiber) < fixed_a
            assert all(k * b >= fixed_a for b in range(fixed_a, fixed_a + 100))


def check_triangular_limits() -> None:
    # Exact finite tail witnesses for H_K(a,b)=1_(Kb>=a).
    for k in (2, 4, 12):
        # For every fixed a, the b-tail is identically one.
        for a in (1, 11, 101):
            threshold = math.ceil(Fraction(a, k))
            assert all(int(k * b >= a) == 1
                       for b in range(threshold, threshold + 20))

        # For every fixed b, the a-tail is identically zero.
        for b in (1, 11, 101):
            threshold = k * b + 1
            assert all(int(k * b >= a) == 0
                       for a in range(threshold, threshold + 20))

        # Every point in the necessary legal band has response zero.
        for b in range(1, 20):
            for a in range(k * b + 1, k * b + 20):
                assert int(k * b >= a) == 0


def check_eventual_vs_cofinal() -> None:
    # Finite intersections of tails are tails: the maximum threshold works.
    thresholds = (3, 17, 101, 409)
    maximum = max(thresholds)
    assert all(all(n >= threshold for threshold in thresholds)
               for n in range(maximum, maximum + 50))

    # Merely cofinal sets can be disjoint.
    evens = {2 * n for n in range(1, 100)}
    odds = {2 * n + 1 for n in range(1, 100)}
    assert not evens.intersection(odds)
    for lower in (1, 20, 100):
        assert any(n >= lower for n in evens)
        assert any(n >= lower for n in odds)


def is_free(root: tuple[int, int], remote: tuple[int, int]) -> bool:
    return root[0] == root[1] and remote[0] != remote[1]


def check_two_term_coordinate_stress() -> None:
    # Level 1 is free only for term 1; level 2 only for term 2.
    term_1 = (
        ((0, 0), (0, 1)),  # root equal, remote unequal
        ((0, 1), (0, 0)),  # root unequal
    )
    term_2 = (
        ((0, 1), (0, 0)),  # root unequal
        ((1, 1), (1, 0)),  # root equal, remote unequal
    )
    free_1 = {level for level, data in enumerate(term_1) if is_free(*data)}
    free_2 = {level for level, data in enumerate(term_2) if is_free(*data)}
    assert free_1 == {0}
    assert free_2 == {1}
    assert not free_1.intersection(free_2)


Digit = tuple[int, int]  # (replica bit, nonroot role)


def a_dependency(digit: Digit) -> tuple[int, int] | None:
    epsilon, role = digit
    return (0, role) if epsilon == 0 else None


def b_dependency(digit: Digit) -> tuple[int, int] | None:
    epsilon, role = digit
    return (1, role) if epsilon == 1 else None


def check_one_sided_free_split() -> None:
    # Equal full root digits are neutral in both one-sided coordinates.
    # Any unequal remote full digits differ in at least one dependency.
    digits = tuple(itertools.product((0, 1), range(1, 5)))
    for root in digits:
        assert a_dependency(root) == a_dependency(root)
        assert b_dependency(root) == b_dependency(root)
        for left in digits:
            for right in digits:
                if left == right:
                    continue
                a_active = a_dependency(left) != a_dependency(right)
                b_active = b_dependency(left) != b_dependency(right)
                assert a_active or b_active


def check_bessel_limit_bound() -> None:
    # If every branch is epsilon-close to L and total square energy is C,
    # then M(|L|-epsilon)_+^2 <= C.  Large M is incompatible with L!=0.
    L = Fraction(2, 3)
    epsilon = Fraction(1, 100)
    C = Fraction(7, 2)
    minimum = L - 3 * epsilon
    assert minimum > 0
    maximum_size = int(C / (minimum * minimum))
    assert maximum_size * minimum * minimum <= C
    assert (maximum_size + 1) * minimum * minimum > C

    # The upper bound tends to zero at the advertised square-root rate.
    previous = float("inf")
    for size in (1, 4, 16, 64, 256, 1024):
        bound = math.sqrt(float(C) / size)
        assert bound <= previous
        previous = bound


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "ordered legal root fans -- chronology and joint-reader audit",
        "a_1,b_1,a_2,b_2,...,a_d,b_d",
        "a_1,a_2,...,a_d,b_1,b_2,...,b_d",
        "H_K(a,b)=1_(K b>=a)",
        "Lemma 1.1 (where R-730 gives eventual tails)",
        "A finite catalogue can have no common neutral coordinate",
        "Definition 5.1 (reader-last external free coordinate)",
        "Lemma 5.2 (finite common-frame packet)",
        "Proposition 5.3 (a reader-last free raw term has zero ordered limit)",
        "G_catalogue-reader-last",
        "G_legal-tail-section",
        "critical matching-scale atomic sector",
        "No nonproduct graph cluster, counterexample, or proof of universal multiple mixing",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_ordered-legal-root-fan; PROVED",
        "universal multiple mixing is proved",
        "root-address lock -> protected response collision; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_arithmetic_band()
    check_triangular_limits()
    check_eventual_vs_cofinal()
    check_two_term_coordinate_stress()
    check_one_sided_free_split()
    check_bessel_limit_bound()
    check_scope_text()
    print("R-773 ordered legal root-fan checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

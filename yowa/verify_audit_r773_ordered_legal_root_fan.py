#!/usr/bin/env python3
"""Independent finite checks for the R-773 chronology hostile audit."""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import ceil
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r773_ordered_legal_root_fan.md"

PRIMARY_HASHES = {
    "r773_ordered_legal_root_fan_attack.md":
        "3eb155d597087cf94f2358e08c6f8e3e1b734afa02302351d2e3dcb619b174cf",
    "verify_r773_ordered_legal_root_fan_attack.py":
        "3bb803f6130189a37c12a4a478987e946863b0630bacaf45bb16115f71a3eca8",
    "ordered_legal_root_fan_attack_r773.sha256":
        "b47ebb454b90e4df9fe4a332adb8be78a54eeaa1f0f8d19be0c29d6ec2c18642",
}


def digest(name: str) -> str:
    return sha256((ROOT / name).read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in PRIMARY_HASHES.items():
        actual = digest(name)
        assert actual == expected, (name, actual, expected)


def signed_gap_diameter(digits: tuple[int, ...]) -> int:
    gaps = tuple(y - x for x in digits for y in digits)
    return max(gaps) - min(gaps)


def check_exact_r730_band() -> None:
    for s in range(2, 9):
        k = 2 * (s - 1)
        for a1, b1 in product((1, 7, 31), repeat=2):
            digits = tuple(i * a1 for i in range(1, s + 1)) + tuple(
                i * b1 for i in range(1, s + 1)
            )
            b_lower = signed_gap_diameter(digits)
            assert b_lower >= k * b1

            # The loop class and the adjacent left class at level two are
            # separated by exactly a2.  R-730 dominance therefore forces
            # a2 > B1 and hence a2 > K b1.
            for a2 in (1, k * b1, b_lower, b_lower + 1, b_lower + 19):
                dominance = a2 > b_lower
                if dominance:
                    assert a2 > k * b1

        for fixed_a2 in (17, 103, 997):
            fiber = tuple(b for b in range(1, fixed_a2 + 10)
                          if k * b < fixed_a2)
            assert len(fiber) == max(0, ceil(Fraction(fixed_a2, k)) - 1)
            assert all(k * b >= fixed_a2
                       for b in range(fixed_a2, fixed_a2 + 50))


def h(k: int, a: int, b: int) -> int:
    return int(k * b >= a)


def check_triangular_quantifiers() -> None:
    for k in (2, 4, 8, 14):
        for a in (1, 11, 101):
            threshold = ceil(Fraction(a, k))
            assert all(h(k, a, b) == 1
                       for b in range(threshold, threshold + 50))
        for b in (1, 11, 101):
            threshold = k * b + 1
            assert all(h(k, a, b) == 0
                       for a in range(threshold, threshold + 50))
        for lower in (1, 20, 100):
            b = lower
            a = max(lower, k * b + 1)
            assert a >= lower and b >= lower and h(k, a, b) == 0


Occurrence = tuple[str, int]


def a(index: int) -> Occurrence:
    return ("A", index)


def b(index: int) -> Occurrence:
    return ("B", index)


def unequal(labels: dict[Occurrence, int], pair: frozenset[Occurrence]) -> bool:
    left, right = tuple(pair)
    return labels[left] != labels[right]


def equal(labels: dict[Occurrence, int], pair: frozenset[Occurrence]) -> bool:
    return not unequal(labels, pair)


def free(
    labels: dict[Occurrence, int],
    root: frozenset[Occurrence],
    remote: frozenset[Occurrence],
) -> bool:
    return equal(labels, root) and unequal(labels, remote)


def check_canonical_cycle_two_term_ledger() -> None:
    # A_i=(P_i,Q_i), B_i=(P_i,Q_{i-1}).  Thus a P_i block is
    # {A_i,B_i}, while Q_i is {A_i,B_(i+1)}.
    for r in range(5, 12):
        occurrences = {a(i) for i in range(r)} | {b(i) for i in range(r)}
        p_blocks = {i: frozenset((a(i), b(i))) for i in range(r)}
        q_blocks = {
            i: frozenset((a(i), b((i + 1) % r))) for i in range(r)
        }
        assert all(len(pair) == 2 for pair in p_blocks.values())
        assert all(len(pair) == 2 for pair in q_blocks.values())

        root_00 = p_blocks[1]       # B_1 with its P-mate A_1.
        root_11 = q_blocks[r - 1]   # B_0 with its Q-mate A_(r-1).
        remote_00 = p_blocks[2]
        remote_11 = q_blocks[2]
        assert root_00.isdisjoint(root_11)

        level_1 = {occurrence: 0 for occurrence in occurrences}
        level_1[b(2)] = 1                  # remote P_2 unequal
        level_1[a(r - 1)] = 1              # root Q_(r-1) unequal
        assert free(level_1, root_00, remote_00)
        assert not free(level_1, root_11, remote_11)

        level_2 = {occurrence: 0 for occurrence in occurrences}
        level_2[a(1)] = 1                  # root P_1 unequal
        level_2[b(3)] = 1                  # remote Q_2 unequal
        assert not free(level_2, root_00, remote_00)
        assert free(level_2, root_11, remote_11)

        free_00 = {level for level, labels in enumerate((level_1, level_2))
                   if free(labels, root_00, remote_00)}
        free_11 = {level for level, labels in enumerate((level_1, level_2))
                   if free(labels, root_11, remote_11)}
        assert free_00 == {0}
        assert free_11 == {1}
        assert not free_00.intersection(free_11)


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def check_common_reader_bessel_and_moving_reader_stress() -> None:
    # Standard orthogonal packet.  A single common reader has a square-sum
    # bounded by its squared norm, independently of packet size.
    for size in (1, 2, 7, 31):
        packet = tuple(
            tuple(Fraction(int(i == j)) for i in range(size))
            for j in range(size)
        )
        reader = tuple(Fraction((7 * i + 3) % 11 - 5, 13)
                       for i in range(size))
        coefficients = tuple(inner(reader, vector) for vector in packet)
        assert sum((value * value for value in coefficients), Fraction(0)) \
            == inner(reader, reader)

        # If the reader is allowed to move with the branch, both families
        # are orthonormal but every diagonal coefficient equals one.
        moving = tuple(inner(packet[j], packet[j]) for j in range(size))
        assert moving == (Fraction(1),) * size
        assert sum((value * value for value in moving), Fraction(0)) == size


def check_terminal_limit_order() -> None:
    # For any hypothetical nonzero L and epsilon<|L|/3, choose M beyond
    # the uniform Bessel capacity.  Then the advertised inequality is
    # impossible, which is the exact M-then-epsilon argument.
    for l_value in (Fraction(1, 7), Fraction(2, 3), Fraction(9, 5)):
        epsilon = l_value / 7
        c = Fraction(23, 5)
        r_sq = Fraction(11, 3)
        margin = l_value - 3 * epsilon
        assert margin > 0
        size = int((c + epsilon) * r_sq / (margin * margin)) + 1
        assert size * margin * margin > (c + epsilon) * r_sq


def check_audit_scope_text() -> None:
    text = " ".join(AUDIT.read_text(encoding="utf-8").split())
    required = (
        "PASS WITH BINDING READER-TYPING, ORDER, AND SCOPE QUALIFICATIONS",
        "least unresolved order is `r>=5`",
        "full-top one-insertion R-767/R-771 coefficient",
        "The lemma is not a theorem for an arbitrary bounded raw array",
        "Empty and proper faces are removed separately",
        "common-reader Bessel inequality",
        "The phrase “legal set” in this stress must be read as this necessary legal band",
        "Literal two-insertion neutral-level stress",
        "first fix `epsilon`, let `M` tend to infinity",
        "Full R-730 word legality is unnecessary here",
        "does not yield a single tuple at which all terms are small",
        "G_catalogue-reader-last + G_legal-tail-section",
        "No claim in this audit closes",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "G_ordered-legal-root-fan; PASS",
        "arbitrary bounded raw array; PASS",
        "actual graph-origin legal section fails; PROVED",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_frozen_primary()
    check_exact_r730_band()
    check_triangular_quantifiers()
    check_canonical_cycle_two_term_ledger()
    check_common_reader_bessel_and_moving_reader_stress()
    check_terminal_limit_order()
    check_audit_scope_text()
    print("Independent R773 ordered-fan hostile-audit checks: PASS")
    print(f"audit_sha256={digest(AUDIT.name)}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for R-795.

The checker certifies the eight-group time ledger, the uniform finite
affine-collision count, both raw and post-factor pure-full-top Z/3Z
eta/product stresses, the noncommuting double-limit firewall, and same-row
transpose symmetry.  It does not certify a uniform graph-row Cesaro bound,
a crossed-partition identity, an eta/product identification, or multiple
mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r795_literal_graph_invariant_release_attack.md"

PINNED = {
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "direct_adaptive_physical_diagonal_attack_r794.sha256":
        "fa9b7478c9854eb3c1fa8a1ca9a8712e619cea8c829b79aef79334a0c49db999",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def subset_sums(spacers: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(sum(bit * value for bit, value in zip(bits, spacers)) for bits in product((0, 1), repeat=len(spacers))))


def check_eight_group_time_ledger() -> None:
    spacers = (1, 5, 25)
    starts = subset_sums(spacers)
    terminal = sum(spacers)
    x, y = starts[1], starts[2]
    assert x != y and x + y != terminal
    common_shift = 137
    row_bases = (10_000, 30_000, 50_000, 70_000)
    role_offsets = (1_000, 3_000)
    endpoint_offsets = (
        (x, terminal - x + common_shift),
        (x, terminal - x + common_shift),
        (y, terminal - y + common_shift),
        (y, terminal - y + common_shift),
    )
    physical = []
    groups = []
    for row, base in enumerate(row_bases):
        for endpoint in endpoint_offsets[row]:
            group = tuple(base + role + endpoint for role in role_offsets)
            groups.append(group)
            physical.extend(group)
    assert len(groups) == 8
    assert all(len(group) == 2 for group in groups)
    assert len(physical) == 16
    assert len(set(physical)) == len(physical)
    assert min(abs(a - b) for i, a in enumerate(physical) for b in physical[i + 1:]) > terminal


def check_uniform_affine_collision_count() -> None:
    # Exact duplicates are permanent groupings.  After grouping them, each
    # pair of distinct affine forms has at most one common-shift collision.
    raw_forms = ((0, 7), (0, 7), (0, 19), (1, 3), (1, 11), (-1, 101))
    forms = tuple(dict.fromkeys(raw_forms))
    pair_bound = len(forms) * (len(forms) - 1) // 2

    def collision_values(length: int) -> set[Fraction]:
        values: set[Fraction] = set()
        for i, (slope_1, intercept_1) in enumerate(forms):
            for slope_2, intercept_2 in forms[i + 1:]:
                if slope_1 == slope_2:
                    assert intercept_1 != intercept_2
                    continue
                value = Fraction(intercept_2 - intercept_1, slope_1 - slope_2)
                if 1 <= value <= length and value.denominator == 1:
                    values.add(value)
        return values

    for length in (10, 100, 10_000):
        exceptional = collision_values(length)
        assert len(exceptional) <= pair_bound
        assert Fraction(len(exceptional), length) <= Fraction(pair_bound, length)


ALPHABET = range(3)
H = (Fraction(2), Fraction(-1), Fraction(-1))


def table_value(a: int, b: int) -> Fraction:
    return H[(a + b) % 3]


def check_full_top_eta_product_stress() -> None:
    # (Z,A,B), Z=A+B, has every pair marginal uniform.
    za = {(z, a): 0 for z in ALPHABET for a in ALPHABET}
    zb = {(z, b): 0 for z in ALPHABET for b in ALPHABET}
    ab = {(a, b): 0 for a in ALPHABET for b in ALPHABET}
    for a, b in product(ALPHABET, repeat=2):
        z = (a + b) % 3
        za[(z, a)] += 1
        zb[(z, b)] += 1
        ab[(a, b)] += 1
    assert set(za.values()) == set(zb.values()) == set(ab.values()) == {1}

    # p(a,b)=h(a+b) is pure top: global, row and column means vanish.
    assert sum((table_value(a, b) for a, b in product(ALPHABET, repeat=2)), Fraction(0)) == 0
    assert all(sum((table_value(a, b) for b in ALPHABET), Fraction(0)) == 0 for a in ALPHABET)
    assert all(sum((table_value(a, b) for a in ALPHABET), Fraction(0)) == 0 for b in ALPHABET)

    fourth = sum((value**4 for value in H), Fraction(0)) / 3
    eighth = sum((value**8 for value in H), Fraction(0)) / 3
    second = sum((value**2 for value in H), Fraction(0)) / 3
    assert second == 2
    assert fourth == 6
    assert eighth == 86
    assert eighth - fourth**2 == 50

    # After granting the D|E Cesaro factorization, eta gives two fourth
    # moments.  Under m, each half crosses A|A' and gives two second moments.
    post_interchange_eta = fourth**2
    post_interchange_m = second**4
    assert post_interchange_eta == 36
    assert post_interchange_m == 16
    assert post_interchange_eta - post_interchange_m == 20

    # Conditional replicas all read h(Z), so arbitrary replica transposes
    # leave the common-anchor eighth moment unchanged.
    for permutation in ((0, 1, 2, 3), (3, 2, 1, 0), (1, 0, 3, 2)):
        assert sorted(permutation) == list(range(4))
        assert sum((H[z] ** (2 * len(permutation)) for z in ALPHABET), Fraction(0)) / 3 == eighth


def check_double_limit_firewall() -> None:
    def c(row: int, displacement: int) -> int:
        return int(displacement <= row)

    # For each fixed displacement the late-row limit is one.
    for displacement in range(1, 20):
        assert all(c(row, displacement) == 1 for row in range(displacement, displacement + 10))

    # For each fixed row, its M-Cesaro average is row/M and tends to zero.
    for row in range(1, 20):
        for length in (row, 2 * row, 10 * row):
            average = Fraction(sum(c(row, a) for a in range(1, length + 1)), length)
            assert average == Fraction(min(row, length), length)
        assert Fraction(sum(c(row, a) for a in range(1, 1000 * row + 1)), 1000 * row) == Fraction(1, 1000)

    # The opposite triangular choices expose the two iterated values.
    for length in range(1, 30):
        late_row = 2 * length
        assert Fraction(sum(c(late_row, a) for a in range(1, length + 1)), length) == 1


def check_same_row_transpose() -> None:
    size = 13
    left = tuple(Fraction((3 * x + 1) % 11 - 5) for x in range(size))
    right = tuple(Fraction((7 * x + 2) % 17 - 8) for x in range(size))
    for amount in range(-20, 21):
        direct = sum((left[x] * right[(x + amount) % size] for x in range(size)), Fraction(0)) / size
        transposed = sum((left[(x - amount) % size] * right[x] for x in range(size)), Fraction(0)) / size
        assert direct == transposed


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "four nested late rows",
        "disconnected product",
        "eight physical endpoint groups",
        "8(r-1)",
        "distinct row-role tracks",
        "at most the number of unordered form pairs",
        "c_(j,a)=1_(a<=j)",
        "same-row transpose is symmetry, not factorization",
        "w=t^az",
        "crossed `4+4` partitions",
        "q_4^2=36",
        "q_2^4=16",
        "36-16=20",
        "interchange plus cross-partition identity",
        "the first conjunct alone is explicitly ruled insufficient",
        "g_same-row-double-cesaro-invariant-release",
        "no pair product is assumed",
        "no universal multiple-mixing theorem",
        "no graph-origin counterexample is claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    assert "g_same-row-double-cesaro-invariant-release; proved" not in text
    assert "eta equals m; proved" not in text
    assert "uniform double-limit interchange -> eta d|e factorization equals m a|a' factorization; proved" not in text


def main() -> None:
    check_pins()
    check_eight_group_time_ledger()
    check_uniform_affine_collision_count()
    check_full_top_eta_product_stress()
    check_double_limit_firewall()
    check_same_row_transpose()
    check_report_scope()
    print("R795 literal graph invariant-release checks: PASS")
    print("Scope: spatialization/type ledger only; interchange AND cross-partition release remain OPEN")


if __name__ == "__main__":
    main()

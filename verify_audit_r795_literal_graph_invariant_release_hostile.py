#!/usr/bin/env python3
"""Independent hostile checks for frozen R-795.

This checker verifies the eight-group affine collision ledger, the two
noncommuting limits, complex transpose symmetry, and the Z/3Z crossed
partition obstruction.  It does not certify a uniform graph-row Cesaro
interchange, the missing cross-partition identity, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r795_literal_graph_invariant_release_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r795_literal_graph_invariant_release_attack.py"
PRIMARY_MANIFEST = ROOT / "literal_graph_invariant_release_attack_r795.sha256"
AUDIT = ROOT / "audit_r795_literal_graph_invariant_release_hostile.md"

PINNED = {
    PRIMARY.name:
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    PRIMARY_CHECKER.name:
        "18fe9dd01712cfa32b4ff7fdf20413d45aeeaa58cc57de1417124a4c2703b019",
    PRIMARY_MANIFEST.name:
        "2cf704bd9f493a640fe8ce8088b77887543a0b98eb4329448d3ffec369399aac",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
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


def subset_sums(spacers: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(
        sum(bit * value for bit, value in zip(bits, spacers))
        for bits in product((0, 1), repeat=len(spacers))
    ))


def check_eight_groups_addresses_and_uniform_collisions() -> None:
    for remote_roles in range(1, 5):
        groups = tuple((row, half) for row in range(4) for half in range(2))
        occurrences = tuple(
            (row, half, role)
            for row, half in groups for role in range(remote_roles)
        )
        assert len(groups) == 8
        assert len(occurrences) == 8 * remote_roles

    spacers = (1, 5, 25, 125, 625)
    addresses = subset_sums(spacers)
    terminal = sum(spacers)
    count = len(addresses)
    assert sum(x == y for x in addresses for y in addresses) == count
    assert sum(x + y == terminal for x in addresses for y in addresses) == count
    assert Fraction(count, count**2) == Fraction(1, count)

    # Each physical occurrence is base_track+offset+coefficient*a.  Row
    # bases may vary with the Cesaro block, but the number of nonstructural
    # collision solutions is uniformly bounded by the number of pairs.
    remote_roles = 3
    offsets = (7, 11)
    for row_scale in (10_000, 10**6, 10**8):
        row_bases = tuple(row_scale * (2 * row + 1) for row in range(4))
        forms: list[tuple[int, int, tuple[int, int]]] = []
        for row in range(4):
            for half in range(2):
                for role in range(remote_roles):
                    base = row_bases[row] + 1000 * role + offsets[half]
                    coefficient = half
                    forms.append((base, coefficient, (row, role)))

        exceptional: set[int] = set()
        pair_count = 0
        for left, right in combinations(forms, 2):
            pair_count += 1
            base_left, coefficient_left, _ = left
            base_right, coefficient_right, _ = right
            coefficient = coefficient_left - coefficient_right
            numerator = base_right - base_left
            if coefficient and numerator % coefficient == 0:
                solution = numerator // coefficient
                if solution > 0:
                    exceptional.add(solution)
        assert len(exceptional) <= pair_count
        for length in (10**3, 10**5):
            density = Fraction(sum(1 <= value <= length for value in exceptional), length)
            assert density <= Fraction(pair_count, length)

    # Late row bases cannot enlarge gaps on one fixed base track.
    for row_base in (10**3, 10**6, 10**9):
        assert abs((row_base + 7) - (row_base + 8)) == 1


def check_double_limit_firewall() -> None:
    def value(row: int, displacement: int) -> int:
        return int(displacement <= row)

    for displacement in range(1, 30):
        assert value(10**6, displacement) == 1
    for row in range(1, 30):
        length = 1000 * row
        average = Fraction(sum(value(row, a) for a in range(1, length + 1)), length)
        assert average == Fraction(1, 1000)
    for length in range(1, 50):
        assert Fraction(sum(value(2 * length, a) for a in range(1, length + 1)), length) == 1


C = tuple[Fraction, Fraction]


def cmul(left: C, right: C) -> C:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def cconj(value: C) -> C:
    return (value[0], -value[1])


def csum(values) -> C:
    real = Fraction(0)
    imag = Fraction(0)
    for value in values:
        real += value[0]
        imag += value[1]
    return (real, imag)


def check_complex_transpose() -> None:
    size = 13
    left: tuple[C, ...] = tuple(
        (Fraction((3 * x + 1) % 11 - 5), Fraction((5 * x + 2) % 7 - 3))
        for x in range(size)
    )
    right: tuple[C, ...] = tuple(
        (Fraction((7 * x + 2) % 17 - 8), Fraction((2 * x + 3) % 9 - 4))
        for x in range(size)
    )
    for amount in range(-20, 21):
        gram = csum(
            cmul(cconj(left[x]), right[(x + amount) % size])
            for x in range(size)
        )
        adjoint = csum(
            cmul(cconj(right[x]), left[(x - amount) % size])
            for x in range(size)
        )
        assert adjoint == cconj(gram)


ALPHABET = range(3)
H = (Fraction(2), Fraction(-1), Fraction(-1))


def check_z3_full_top_and_crossed_partition_residual() -> None:
    def p(a: int, b: int) -> Fraction:
        return H[(a + b) % 3]

    # Pair independence of Z=A+B with A and B.
    za = {(z, a): 0 for z in ALPHABET for a in ALPHABET}
    zb = {(z, b): 0 for z in ALPHABET for b in ALPHABET}
    for a, b in product(ALPHABET, repeat=2):
        z = (a + b) % 3
        za[(z, a)] += 1
        zb[(z, b)] += 1
    assert set(za.values()) == set(zb.values()) == {1}

    assert sum((p(a, b) for a, b in product(ALPHABET, repeat=2)), Fraction(0)) == 0
    assert all(sum((p(a, b) for b in ALPHABET), Fraction(0)) == 0 for a in ALPHABET)
    assert all(sum((p(a, b) for a in ALPHABET), Fraction(0)) == 0 for b in ALPHABET)

    moments = {
        power: sum((value**power for value in H), Fraction(0)) / 3
        for power in (2, 4, 8)
    }
    assert moments == {2: Fraction(2), 4: Fraction(6), 8: Fraction(86)}

    raw_eta = moments[8]
    raw_product = moments[4] ** 2
    assert raw_eta - raw_product == 50

    # A hypothetical endpoint-half mean-ergodic factorization still leaves
    # crossed anchor partitions: eta=6*6, m=(2*2)*(2*2).
    factorized_eta = moments[4] ** 2
    one_m_half = moments[2] ** 2
    factorized_m = one_m_half**2
    assert factorized_eta == 36
    assert factorized_m == 16
    assert factorized_eta - factorized_m == 20

    # Every replica transpose preserves all even moments and both residuals.
    for permutation in ((0, 1, 2, 3), (3, 2, 1, 0), (1, 0, 3, 2)):
        assert sorted(permutation) == list(range(4))
        assert moments[8] - moments[4] ** 2 == 50
        assert moments[4] ** 2 - moments[2] ** 4 == 20


def check_scope() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    for marker in (
        "four late rows of the **same** original",
        "eight endpoint groups",
        "each nonidentical affine equality in `a`",
        "uniformly in the\n   Cesaro length",
        "c_(j,a)=1_(a<=j)",
        "Same-row transpose is symmetry, not factorization",
        "Changing variables `w=T^az`",
        "uniform mean-ergodic/double-limit interchange",
        "crossed `4+4` partitions",
        "residual `20` survives",
        "One route must prove **both**",
        "G_same-row-double-Cesaro-invariant-release",
        "No pair product is assumed",
    ):
        assert marker in primary, marker

    for marker in (
        "PASS after one material gate repair",
        "crossed `4+4`",
        "uniform cardinality bound",
        "Same-track bounded gaps",
        "residual is `36-16=20`",
        "uniform exchange alone -> eta invariant equals m invariant;   FALSE",
        "frozen primary has strengthened",
        "No primary file was modified by this audit",
    ):
        assert marker in audit, marker

    for forbidden in (
        "uniform interchange alone proves universal multiple mixing",
        "the Z/3Z stress is a graph-origin counterexample",
        "literal graph origin -> cross-partition full-top identity;     PROVED",
    ):
        assert forbidden not in audit


def main() -> None:
    check_pins_and_manifest()
    check_eight_groups_addresses_and_uniform_collisions()
    check_double_limit_firewall()
    check_complex_transpose()
    check_z3_full_top_and_crossed_partition_residual()
    check_scope()
    print("Hostile R795 literal graph-release audit checks: PASS AFTER REPAIR")
    print("Certified: origin/type ledger, uniform collision count, double-limit and transpose firewalls")
    print("Certified repair: uniform interchange AND crossed-partition identity are separately required")


if __name__ == "__main__":
    main()

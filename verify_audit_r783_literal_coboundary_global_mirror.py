#!/usr/bin/env python3
"""Independent hostile checks for the corrected R-783 bundle."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r783_literal_coboundary_global_mirror_sum_attack.md"
AUDIT = ROOT / "audit_r783_literal_coboundary_global_mirror.md"

PRIMARY_PINS = {
    "r783_literal_coboundary_global_mirror_sum_attack.md":
        "50e2fbb148988e3b7703c525c93b9d39a723c18b33c65d53820038d552cc30e8",
    "verify_r783_literal_coboundary_global_mirror_sum_attack.py":
        "73d5d4a5311d897f9b617b109be0e5d8104ad24076c54f1195d95bc075bf1182",
    "literal_coboundary_global_mirror_sum_attack_r783.sha256":
        "69ee5956a35a3f5b444cb7b90bea5781611ae9375b635b9f4c743776c0ede0e1",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PRIMARY_PINS.items():
        assert sha(ROOT / name) == expected, name


# Walsh polynomials on independent fair signs.  Multiplication is symmetric
# difference of parity supports.
Support = frozenset[int]
Polynomial = dict[Support, Fraction]
ONE: Polynomial = {frozenset(): Fraction(1)}


def clean(poly: Polynomial) -> Polynomial:
    return {support: coefficient for support, coefficient in poly.items() if coefficient}


def add(left: Polynomial, right: Polynomial) -> Polynomial:
    result = dict(left)
    for support, coefficient in right.items():
        result[support] = result.get(support, Fraction(0)) + coefficient
    return clean(result)


def scale(value: Fraction | int, poly: Polynomial) -> Polynomial:
    value = Fraction(value)
    return clean({support: value * coefficient for support, coefficient in poly.items()})


def multiply(left: Polynomial, right: Polynomial) -> Polynomial:
    result: dict[Support, Fraction] = defaultdict(Fraction)
    for left_support, left_coefficient in left.items():
        for right_support, right_coefficient in right.items():
            result[left_support.symmetric_difference(right_support)] += (
                left_coefficient * right_coefficient
            )
    return clean(dict(result))


def shift(poly: Polynomial, amount: int) -> Polynomial:
    return {
        frozenset(coordinate + amount for coordinate in support): coefficient
        for support, coefficient in poly.items()
    }


def chi(coordinate: int) -> Polynomial:
    return {frozenset((coordinate,)): Fraction(1)}


def mean(poly: Polynomial) -> Fraction:
    return poly.get(frozenset(), Fraction(0))


ORDINARY = {
    "e0": 3,
    "e1": 3,
    "e2": 0,
    "e3": 0,
    "e4": 1,
    "o2": 1,
    "o3": 1,
    "o4": 2,
}

P_BLOCKS = (
    ("e0", "o0"),
    ("e1", "o1"),
    ("e2", "o2"),
    ("e3", "o3"),
    ("e4", "o4"),
)

Q_BLOCKS = (
    ("e0", "o1"),
    ("e1", "o2"),
    ("e2", "o3"),
    ("e3", "o4"),
    ("e4", "o0"),
)


def ordinary_product(gap: int, k_value: int) -> Polynomial:
    result = ONE
    for name, multiplier in ORDINARY.items():
        coordinate = multiplier * k_value
        if name.startswith("o"):
            coordinate += gap
        result = multiply(result, chi(coordinate))
    return result


def endpoint(kind: str, gap: int, k_value: int) -> Polynomial:
    remote = ordinary_product(gap, k_value)
    if kind == "natural":
        zero_branches = (gap, gap + k_value)
        one_coordinate = 2 * k_value - 4 * gap
    elif kind == "transported":
        zero_branches = (gap + k_value, gap + 2 * k_value)
        one_coordinate = -4 * gap
    else:
        raise AssertionError(kind)
    result: Polynomial = {}
    for zero_coordinate in zero_branches:
        result = add(
            result,
            multiply(remote, multiply(chi(zero_coordinate), chi(one_coordinate))),
        )
    return result


def occurrence_coordinates(
    kind: str,
    gap: int,
    k_value: int,
    zero_coordinate: int,
) -> dict[str, int]:
    coordinates = {
        name: multiplier * k_value + (gap if name.startswith("o") else 0)
        for name, multiplier in ORDINARY.items()
    }
    coordinates["o1"] = zero_coordinate
    coordinates["o0"] = (
        2 * k_value - 4 * gap if kind == "natural" else -4 * gap
    )
    return coordinates


def check_all_blocks(kind: str, gap: int, k_value: int) -> None:
    zero_branches = (
        (gap, gap + k_value)
        if kind == "natural"
        else (gap + k_value, gap + 2 * k_value)
    )
    for zero_coordinate in zero_branches:
        coordinates = occurrence_coordinates(kind, gap, k_value, zero_coordinate)
        for left, right in P_BLOCKS + Q_BLOCKS:
            assert coordinates[left] != coordinates[right], (
                kind,
                gap,
                k_value,
                zero_coordinate,
                left,
                right,
            )


def check_literal_identities_signs_paths_and_tail() -> None:
    for k_value in (1, 7, 43, 101):
        h = chi(0)
        a_value = add(chi(0), chi(k_value))
        d_value = add(chi(2 * k_value), scale(-1, chi(0)))
        assert add(shift(a_value, k_value), scale(-1, a_value)) == d_value
        assert add(shift(h, 2 * k_value), scale(-1, h)) == d_value

        n0 = a_value
        t0 = shift(a_value, k_value)
        n1 = shift(h, 2 * k_value)
        t1 = h
        assert add(n0, scale(-1, t0)) == scale(-1, d_value)
        assert add(n1, scale(-1, t1)) == d_value

        bare_difference = add(n0, scale(-1, t1))
        assert bare_difference == chi(k_value)
        assert mean(multiply(d_value, bare_difference)) == 0

        remote = ordinary_product(0, k_value)
        assert remote == multiply(chi(k_value), chi(2 * k_value))
        natural = multiply(remote, multiply(n0, n1))
        transported = multiply(remote, multiply(t0, t1))
        assert natural == endpoint("natural", 0, k_value)
        assert transported == endpoint("transported", 0, k_value)
        assert mean(natural) == 1
        assert mean(transported) == 0

        # 00 first: (-D)t1+n0D.
        first_left = scale(-1, multiply(remote, multiply(d_value, t1)))
        first_right = multiply(remote, multiply(n0, d_value))
        assert (mean(first_left), mean(first_right)) == (0, 1)
        first_path = add(first_left, first_right)

        # 11 first: t0D-Dn1.
        second_left = multiply(remote, multiply(t0, d_value))
        second_right = scale(-1, multiply(remote, multiply(d_value, n1)))
        assert (mean(second_left), mean(second_right)) == (1, 0)
        second_path = add(second_left, second_right)

        endpoint_difference = add(natural, scale(-1, transported))
        assert first_path == second_path == endpoint_difference
        assert mean(multiply(remote, multiply(d_value, bare_difference))) == 1
        check_all_blocks("natural", 0, k_value)
        check_all_blocks("transported", 0, k_value)


def rotate(vector: tuple[complex, ...], amount: int) -> tuple[complex, ...]:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def check_real_hermitian_and_complex_bilinear_dirichlet() -> None:
    vector = (1 + 2j, -2 + 1j, 4 - 3j, 5 + 0j, -1 - 4j, 3 + 2j, -3 + 5j)
    for amount in range(1, len(vector)):
        moved = rotate(vector, amount)
        defect = tuple(x - y for x, y in zip(moved, vector))

        bilinear_df = sum(x * y for x, y in zip(defect, vector))
        bilinear_dd = sum(x * x for x in defect)
        assert 2 * bilinear_df == -bilinear_dd

        hermitian_df = sum(x * y.conjugate() for x, y in zip(defect, vector))
        hermitian_dd = sum(x * x.conjugate() for x in defect)
        assert 2 * hermitian_df.real == -hermitian_dd.real

        # Adding a shift-invariant constant produces a second literal
        # representation of the same defect and checks both conclusions.
        other = tuple(x + (7 - 3j) for x in vector)
        other_defect = tuple(
            x - y for x, y in zip(rotate(other, amount), other)
        )
        assert other_defect == defect
        difference = tuple(x - y for x, y in zip(vector, other))
        assert sum(x * y for x, y in zip(defect, difference)) == 0
        assert sum(
            x * y.conjugate() for x, y in zip(defect, difference)
        ).real == 0


def complement_starts(depth: int) -> tuple[int, ...]:
    return tuple(
        sum(digit * 3**position for position, digit in enumerate(word))
        for word in itertools.product((0, 1), repeat=depth - 1)
    )


def complement_gaps(depth: int) -> tuple[int, ...]:
    c_depth = sum(3**position for position in range(depth))
    return tuple(c_depth - 2 * start for start in complement_starts(depth))


def check_reversal_top_typing_and_supports() -> None:
    for depth in range(3, 11):
        gaps = complement_gaps(depth)
        k_value = 6 * max(gaps) + 1
        assert k_value > 5 * max(gaps)
        for gap in gaps:
            natural = endpoint("natural", gap, k_value)
            transported = endpoint("transported", gap, k_value)
            assert mean(natural) == 0
            assert mean(transported) == 0
            check_all_blocks("natural", gap, k_value)
            check_all_blocks("transported", gap, k_value)

            predicted_natural = (
                frozenset((2 * k_value - 4 * gap, k_value, gap, 2 * k_value + gap)),
                frozenset((2 * k_value - 4 * gap, k_value, k_value + gap, 2 * k_value + gap)),
            )
            predicted_transported = (
                frozenset((-4 * gap, k_value, k_value + gap, 2 * k_value + gap)),
                frozenset((-4 * gap, k_value)),
            )
            assert set(natural) == set(predicted_natural)
            assert set(transported) == set(predicted_transported)
            assert all(support for support in natural)
            assert all(support for support in transported)


def check_marked_orbit_reindexing() -> None:
    involution = (1, 0, 3, 2, 5, 4, 7, 6)
    values = tuple(Fraction(index - 9, 7) for index in range(19))
    for seed in range(50):
        kappa = tuple(values[(seed + 3 * index) % len(values)] for index in range(8))
        scalar = tuple(values[(2 * seed + 5 * index + 1) % len(values)] for index in range(8))
        left = sum(
            kappa[index] * (scalar[index] - scalar[involution[index]])
            for index in range(8)
        )
        right = sum(
            (kappa[index] - kappa[involution[index]]) * scalar[index]
            for index in range(8)
        )
        assert left == right

    invariant = (Fraction(2), Fraction(2), Fraction(-3), Fraction(-3),
                 Fraction(5), Fraction(5), Fraction(7), Fraction(7))
    scalar = tuple(Fraction(index * index - 4) for index in range(8))
    assert sum(
        invariant[index] * (scalar[index] - scalar[involution[index]])
        for index in range(8)
    ) == 0


def check_boundary_and_matching_normalization() -> None:
    for depth in range(2, 14):
        starts = set(complement_starts(depth))
        shifted = {start + 1 for start in starts}
        assert len(starts) == 2 ** (depth - 1)
        assert len(starts.intersection(shifted)) == 2 ** (depth - 2)
        assert len(starts.symmetric_difference(shifted)) == len(starts)

    omega = Fraction(7, 13)
    for depth in range(1, 22):
        n_value = 2**depth
        edge_count = n_value // 2
        normalized_square = Fraction((edge_count * omega) ** 2, comb(n_value, 2))
        assert normalized_square == omega * omega * Fraction(
            n_value, 2 * (n_value - 1)
        )


def flat(path: Path) -> str:
    return " ".join(path.read_text(encoding="utf-8").split())


def check_scope_repairs() -> None:
    primary = flat(PRIMARY)
    audit = flat(AUDIT)
    primary_required = (
        "N=R A chi_(2K)",
        "B(D,f-g)=0",
        "There is also an exact complex-bilinear version",
        "same invariant bilinear or Hermitian pairing",
        "formal edge-labelled triangular array",
        "formal finite direct sum of edge-cycle monomials",
        "No legal selector killing those cross-edge evaluations",
        "not certified as one actual common-response scalar",
        "not a stress against an identity exploiting one shared finite catalogue",
        "one actual common finite response evaluated on every packet edge",
        "NOT SHOWN",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    primary_forbidden = (
        "N=R A chi_2,",
        "This construction is a finite polynomial catalogue",
        "(5.23) is one actual common-response scalar",
        "one previsible fixed-function cofinal graph compiler -> realizes the finite stress at all depths; PROVED",
        "G_literal-coboundary-global-mirror-transfer; PROVED",
    )
    for phrase in primary_forbidden:
        assert phrase not in primary, phrase

    audit_required = (
        "PASS AFTER TYPO AND MATERIAL SCOPE REPAIR",
        "complex-bilinear strengthening",
        "uncomputed cross-edge evaluations appear",
        "computes only the diagonal terms `e=e'`",
        "one fixed finite observable catalogue; NOT SHOWN",
        "previsibility before the cofinal graph chronology; NOT SHOWN",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_primary_pins()
    check_literal_identities_signs_paths_and_tail()
    check_real_hermitian_and_complex_bilinear_dirichlet()
    check_reversal_top_typing_and_supports()
    check_marked_orbit_reindexing()
    check_boundary_and_matching_normalization()
    check_scope_repairs()
    print("R783 hostile literal-coboundary/global-mirror audit: PASS")
    print(f"primary_report_sha256={sha(PRIMARY)}")
    print(f"audit_report_sha256={sha(AUDIT)}")


if __name__ == "__main__":
    main()


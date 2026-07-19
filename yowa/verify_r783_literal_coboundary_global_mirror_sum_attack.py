#!/usr/bin/env python3
"""Exact checks for R-783 literal-coboundary/global-mirror attack."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r783_literal_coboundary_global_mirror_sum_attack.md"

PINNED = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "audit_r779_midpoint_mirror_tail_transfer.md":
        "3f9742888202e914358dc1f47d68650e16831707371997559aab4e737aff3beb",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    # R-782 is a contemporaneous comparison input and may still receive its
    # own audit corrections; R-783 does not use it as a mathematical lemma.
    assert (ROOT / "r782_invariant_reroot_mirror_tail_attack.md").is_file()


def dot(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    assert len(left) == len(right)
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def add(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(a + b for a, b in zip(left, right))


def sub(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(a - b for a, b in zip(left, right))


def pointwise(
    left: tuple[Fraction, ...],
    right: tuple[Fraction, ...],
) -> tuple[Fraction, ...]:
    return tuple(a * b for a, b in zip(left, right))


def shift(vector: tuple[Fraction, ...], amount: int) -> tuple[Fraction, ...]:
    # (U^amount f)(x)=f(T^amount x), represented by a cyclic coordinate
    # shift.  Either convention is unitary and satisfies the tested laws.
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def check_tail_free_dirichlet_identity() -> None:
    vectors = (
        tuple(Fraction(value) for value in (1, -2, 4, 0, -3, 5, 2)),
        tuple(Fraction(value, 3) for value in (2, 1, -4, 7, 0, -5, 3)),
    )
    for vector in vectors:
        for amount in range(1, len(vector)):
            defect = sub(shift(vector, amount), vector)
            norm_square = dot(defect, defect)
            assert dot(defect, vector) == -norm_square / 2

    # The literal R-783 double representation.
    # Walsh checks below prove equality exactly as functions; this finite
    # vector test verifies the Hilbert identity for two transfer functions
    # whenever their defects agree.
    f = vectors[0]
    defect = sub(shift(f, 1), f)
    # Solve no inverse problem here: take a second transfer differing by a
    # shift-invariant constant, which leaves the same defect.
    g = tuple(value + 9 for value in f)
    assert sub(shift(g, 1), g) == defect
    assert dot(defect, sub(f, g)) == 0

    # Complex graph moments also carry the symmetric invariant bilinear
    # pairing B(x,y)=int xy.  Its Dirichlet identity is exact without a
    # real part or conjugation.  The Hermitian version needs a real part.
    complex_vector = (1 + 2j, -2 + 1j, 4 - 3j, 5 + 0j, -1 - 4j, 3 + 2j)
    for amount in range(1, len(complex_vector)):
        shifted = shift(complex_vector, amount)
        complex_defect = tuple(x - y for x, y in zip(shifted, complex_vector))
        bilinear_df = sum(
            x * y for x, y in zip(complex_defect, complex_vector)
        )
        bilinear_dd = sum(x * x for x in complex_defect)
        assert 2 * bilinear_df == -bilinear_dd
        hermitian_df = sum(
            x * y.conjugate() for x, y in zip(complex_defect, complex_vector)
        )
        hermitian_dd = sum(x * x.conjugate() for x in complex_defect)
        assert 2 * hermitian_df.real == -hermitian_dd.real


def check_marked_orbit_divergence() -> None:
    values = tuple(Fraction(value, 5) for value in range(-7, 8))
    involution = (1, 0, 3, 2, 5, 4)
    for seed in range(50):
        coefficients = tuple(values[(seed + 2 * index) % len(values)] for index in range(6))
        scalars = tuple(values[(3 * seed + index + 4) % len(values)] for index in range(6))
        left = sum(
            coefficients[index]
            * (scalars[index] - scalars[involution[index]])
            for index in range(6)
        )
        right = sum(
            (coefficients[index] - coefficients[involution[index]])
            * scalars[index]
            for index in range(6)
        )
        assert left == right

    invariant = (Fraction(2), Fraction(2), Fraction(-3), Fraction(-3), Fraction(5), Fraction(5))
    scalars = (Fraction(1), Fraction(7), Fraction(-2), Fraction(9), Fraction(4), Fraction(-8))
    assert sum(
        invariant[index] * (scalars[index] - scalars[involution[index]])
        for index in range(6)
    ) == 0


def complement_starts(depth: int) -> tuple[int, ...]:
    return tuple(
        sum(word[position] * 3**position for position in range(depth))
        for word in itertools.product((0, 1), repeat=depth)
        if word[-1] == 0
    )


def complement_gaps(depth: int) -> tuple[int, ...]:
    c_depth = sum(3**position for position in range(depth))
    return tuple(c_depth - 2 * start for start in complement_starts(depth))


def check_complement_boundary() -> None:
    for depth in range(2, 12):
        starts = set(complement_starts(depth))
        shifted = {start + 1 for start in starts}
        assert len(starts) == 2 ** (depth - 1)
        assert len(starts & shifted) == 2 ** (depth - 2)
        assert len(starts ^ shifted) == len(starts)

    for depth in range(3, 10):
        gaps = complement_gaps(depth)
        assert len(gaps) == 2 ** (depth - 1)
        assert len(set(gaps)) == len(gaps)
        assert min(gaps) >= 5


def check_summation_by_parts() -> None:
    size = 17
    f = tuple(Fraction((7 * index * index + 3 * index + 5) % 19 - 9) for index in range(size))
    tails = {
        start: tuple(
            Fraction((start + 2 * index * index + index) % 11 - 5, 3)
            for index in range(size)
        )
        for start in (0, 1, 3, 4, 9, 10)
    }
    starts = set(tails)
    delta = 2
    defect = sub(shift(f, delta), f)

    lhs = tuple(Fraction(0) for _ in range(size))
    for start in starts:
        lhs = add(lhs, pointwise(shift(defect, start), tails[start]))

    rhs = tuple(Fraction(0) for _ in range(size))
    for time in starts | {start + delta for start in starts}:
        bracket = tuple(Fraction(0) for _ in range(size))
        if time - delta in starts:
            bracket = add(bracket, tails[time - delta])
        if time in starts:
            bracket = sub(bracket, tails[time])
        rhs = add(rhs, pointwise(shift(f, time), bracket))
    assert lhs == rhs


# Walsh polynomials on independent signs.  A monomial is its parity support.
Monomial = frozenset[int]
Polynomial = dict[Monomial, Fraction]


ONE: Polynomial = {frozenset(): Fraction(1)}


def clean(poly: Polynomial) -> Polynomial:
    return {key: value for key, value in poly.items() if value}


def poly_add(left: Polynomial, right: Polynomial) -> Polynomial:
    result = dict(left)
    for key, value in right.items():
        result[key] = result.get(key, Fraction(0)) + value
    return clean(result)


def poly_scale(value: Fraction, poly: Polynomial) -> Polynomial:
    return clean({key: value * coefficient for key, coefficient in poly.items()})


def poly_multiply(left: Polynomial, right: Polynomial) -> Polynomial:
    result: Polynomial = defaultdict(Fraction)
    for left_key, left_value in left.items():
        for right_key, right_value in right.items():
            result[left_key.symmetric_difference(right_key)] += left_value * right_value
    return clean(dict(result))


def poly_shift(poly: Polynomial, amount: int) -> Polynomial:
    return {
        frozenset(index + amount for index in key): coefficient
        for key, coefficient in poly.items()
    }


def chi(index: int) -> Polynomial:
    return {frozenset({index}): Fraction(1)}


def expectation(poly: Polynomial) -> Fraction:
    return poly.get(frozenset(), Fraction(0))


ORDINARY_TARGETS = {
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


def ordinary_product(gap: int = 0, scale_value: int = 1) -> Polynomial:
    answer = ONE
    for name, target in ORDINARY_TARGETS.items():
        shifted = scale_value * target + (gap if name.startswith("o") else 0)
        answer = poly_multiply(answer, chi(shifted))
    return answer


def side_branches(
    kind: str,
    gap: int = 0,
    scale_value: int = 1,
) -> tuple[tuple[Polynomial, Polynomial], ...]:
    if kind == "natural":
        zero_zero = (chi(gap), chi(gap + scale_value))
        one_one = chi(2 * scale_value - 4 * gap)
    elif kind == "transported":
        zero_zero = (chi(gap + scale_value), chi(gap + 2 * scale_value))
        one_one = chi(-4 * gap)
    else:
        raise AssertionError(kind)
    return tuple((branch, one_one) for branch in zero_zero)


def endpoint(kind: str, gap: int = 0, scale_value: int = 1) -> Polynomial:
    remote = ordinary_product(gap, scale_value)
    result: Polynomial = {}
    for zero_zero, one_one in side_branches(kind, gap, scale_value):
        result = poly_add(result, poly_multiply(remote, poly_multiply(zero_zero, one_one)))
    return result


def occurrence_coordinates(
    kind: str,
    gap: int,
    scale_value: int,
    zero_zero_coordinate: int,
) -> dict[str, int]:
    coordinates = {
        name: scale_value * target + (gap if name.startswith("o") else 0)
        for name, target in ORDINARY_TARGETS.items()
    }
    coordinates["o1"] = zero_zero_coordinate
    coordinates["o0"] = (
        2 * scale_value - 4 * gap if kind == "natural" else -4 * gap
    )
    return coordinates


def check_literal_double_coboundary() -> None:
    for scale_value in (1, 7, 41):
        h_value = chi(0)
        a_value = poly_add(chi(0), chi(scale_value))
        d_value = poly_add(chi(2 * scale_value), poly_scale(-1, chi(0)))
        assert poly_add(
            poly_shift(a_value, scale_value), poly_scale(-1, a_value)
        ) == d_value
        assert poly_add(
            poly_shift(h_value, 2 * scale_value), poly_scale(-1, h_value)
        ) == d_value

        # The bare residual has zero mean.
        bare_tail = poly_add(a_value, poly_scale(-1, h_value))
        assert bare_tail == chi(scale_value)
        assert expectation(poly_multiply(d_value, bare_tail)) == 0

        # The full-top ordinary tail makes it nonzero.
        remote = ordinary_product(scale_value=scale_value)
        assert remote == poly_multiply(chi(scale_value), chi(2 * scale_value))
        assert expectation(poly_multiply(remote, poly_multiply(d_value, bare_tail))) == 1


def check_full_top_blocks(kind: str, gap: int, scale_value: int) -> None:
    branch_coordinates = (
        (gap, gap + scale_value)
        if kind == "natural"
        else (gap + scale_value, gap + 2 * scale_value)
    )
    for coordinate in branch_coordinates:
        values = occurrence_coordinates(kind, gap, scale_value, coordinate)
        for left, right in P_BLOCKS + Q_BLOCKS:
            assert values[left] != values[right], (kind, gap, coordinate, left, right)


def check_r5_endpoint_top_and_paths() -> None:
    for scale_value in (1, 7, 41):
        natural = endpoint("natural", scale_value=scale_value)
        transported = endpoint("transported", scale_value=scale_value)
        assert expectation(natural) == 1
        assert expectation(transported) == 0
        assert expectation(poly_add(natural, poly_scale(-1, transported))) == 1
        check_full_top_blocks("natural", 0, scale_value)
        check_full_top_blocks("transported", 0, scale_value)

        remote = ordinary_product(scale_value=scale_value)
        a_value = poly_add(chi(0), chi(scale_value))
        ua_value = poly_add(chi(scale_value), chi(2 * scale_value))
        h_value = chi(0)
        u2h_value = chi(2 * scale_value)
        d_value = poly_add(chi(2 * scale_value), poly_scale(-1, chi(0)))

        path_a_00 = poly_scale(
            -1, poly_multiply(remote, poly_multiply(d_value, h_value))
        )
        path_a_11 = poly_multiply(remote, poly_multiply(a_value, d_value))
        path_b_11 = poly_multiply(remote, poly_multiply(ua_value, d_value))
        path_b_00 = poly_scale(
            -1, poly_multiply(remote, poly_multiply(d_value, u2h_value))
        )
        assert expectation(path_a_00) == 0
        assert expectation(path_a_11) == 1
        assert expectation(path_b_11) == 1
        assert expectation(path_b_00) == 0
        path_a = poly_add(path_a_00, path_a_11)
        path_b = poly_add(path_b_11, path_b_00)
        endpoint_difference = poly_add(natural, poly_scale(-1, transported))
        assert path_a == path_b == endpoint_difference

    # Reversed active rows for every cofinal complement edge tested.
    for depth in range(3, 10):
        gaps = complement_gaps(depth)
        packet_scale = 6 * max(gaps) + 1
        assert packet_scale > 5 * max(gaps)
        for gap in gaps:
            natural_reverse = endpoint("natural", gap, packet_scale)
            transported_reverse = endpoint("transported", gap, packet_scale)
            assert expectation(natural_reverse) == 0
            assert expectation(transported_reverse) == 0
            check_full_top_blocks("natural", gap, packet_scale)
            check_full_top_blocks("transported", gap, packet_scale)


def check_equal_weight_complement_normalization() -> None:
    omega = Fraction(7, 11)
    for depth in range(1, 16):
        n_value = 2**depth
        matching_size = n_value // 2
        total = matching_size * omega
        normalized_square = total * total / comb(n_value, 2)
        assert normalized_square == (
            Fraction(n_value, 2 * (n_value - 1)) * omega * omega
        )


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "literal coboundaries and the global complement/mirror sum",
        "Re <D,f-g>=0",
        "B(D,f-g)=0",
        "sum_q (kappa_q-kappa_(hatsigma q))F_q(a,b)",
        "The complement packet is not a Folner averaging set",
        "(U^K-I)(chi_0+chi_K)",
        "(U^(2K)-I)chi_0=chi_(2K)-chi_0",
        "int N=1, int T=0",
        "Every complete sorting path gives the same endpoint `1`",
        "termwise top for both incidence partitions",
        "does not silently adjoin the missing fully transported term",
        "formal finite direct sum of edge-cycle monomials",
        "No legal selector killing those cross-edge evaluations",
        "not certified as one actual common-response scalar",
        "uses a growing finite catalogue of edge-dependent translates",
        "not a stress against an identity exploiting one shared finite catalogue",
        "not a fixed finite response catalogue across cofinal `d`",
        "There is also an exact complex-bilinear version",
        "B(D,f-g)=0",
        "same invariant bilinear or Hermitian pairing",
        "R782:",
        "R783:",
        "G_literal-coboundary-global-mirror-transfer",
        "This gate is sufficient and open.",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_literal-coboundary-global-mirror-transfer; PROVED",
        "the finite stress is an actual cofinal compiler",
        "(5.23) is one actual common-response scalar",
        "the complement packet is Folner",
        "universal multiple mixing is proved",
        "a graph counterexample is obtained",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins()
    check_tail_free_dirichlet_identity()
    check_marked_orbit_divergence()
    check_complement_boundary()
    check_summation_by_parts()
    check_literal_double_coboundary()
    check_r5_endpoint_top_and_paths()
    check_equal_weight_complement_normalization()
    check_scope_text()
    print("R783 literal coboundary/global mirror checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

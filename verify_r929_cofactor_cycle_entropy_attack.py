#!/usr/bin/env python3
"""Deterministic finite checks for R-929.

The checker verifies cofactor syndromes and their common (1+z) factor,
the s=2 primitive-support explosion, formal translated-cycle rank, the
strict constant-word Schur firewall, controlled lower faces, and the exact
entropy ranks of the periodic parity-code firewall.  It does not prove the
moving cofactor anti-screening lemma, any G_s, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from math import log2
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r929_cofactor_cycle_entropy_attack.md"

PINNED = {
    "audit_all_arity_interval_entropy_r916.sha256":
        "6e756cfb51825e00fd1236e4edac4ad48c0ec389581c2b90e109d9cce3266adc",
    "audit_all_arity_sign_cycles_r927.sha256":
        "7d01c3f71fed2c1d93a7c2eeb31dfa626891ce844f6d8f4310e429ae2936986d",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def xor_polys(*polys: set[int]) -> set[int]:
    out: set[int] = set()
    for poly in polys:
        out.symmetric_difference_update(poly)
    return out


def shift_poly(poly: set[int], shift: int) -> set[int]:
    return {exponent + shift for exponent in poly}


def multiply_polys(left: set[int], right: set[int]) -> set[int]:
    out: set[int] = set()
    for a in left:
        for b in right:
            exponent = a + b
            if exponent in out:
                out.remove(exponent)
            else:
                out.add(exponent)
    return out


def normalize_poly(poly: set[int]) -> set[int]:
    """Remove the Laurent monomial unit from a nonzero polynomial."""
    if not poly:
        return set()
    lo = min(poly)
    return {exponent - lo for exponent in poly}


def divmod_polys(dividend: set[int], divisor: set[int]) -> tuple[set[int], set[int]]:
    """Euclidean division in F_2[z] for normalized finite supports."""
    assert divisor and min(divisor) == 0
    remainder = set(dividend)
    quotient: set[int] = set()
    degree = max(divisor)
    while remainder and max(remainder) >= degree:
        shift = max(remainder) - degree
        quotient.symmetric_difference_update({shift})
        remainder.symmetric_difference_update(shift_poly(divisor, shift))
    return quotient, remainder


def gcd_polys(left: set[int], right: set[int]) -> set[int]:
    """Monic gcd in F_2[z], ignoring Laurent monomial units."""
    left = normalize_poly(left)
    right = normalize_poly(right)
    while right:
        _, remainder = divmod_polys(left, right)
        left, right = right, normalize_poly(remainder)
    return normalize_poly(left)


def determinant(exponents: list[list[int]]) -> set[int]:
    n = len(exponents)
    assert all(len(row) == n for row in exponents)
    out: set[int] = set()
    for perm in permutations(range(n)):
        exponent = sum(exponents[a][perm[a]] for a in range(n))
        if exponent in out:
            out.remove(exponent)
        else:
            out.add(exponent)
    return out


def cofactor_vector(exponents: list[list[int]]) -> list[set[int]]:
    s = len(exponents)
    assert all(len(row) == s + 1 for row in exponents)
    return [
        determinant([[row[k] for k in range(s + 1) if k != j]
                     for row in exponents])
        for j in range(s + 1)
    ]


def syndrome(exponents: list[list[int]], polys: list[set[int]]) -> list[set[int]]:
    return [
        xor_polys(*(shift_poly(polys[j], exponents[a][j])
                    for j in range(len(polys))))
        for a in range(len(exponents))
    ]


def divide_one_plus_z(poly: set[int]) -> set[int]:
    """Exact Laurent division by 1+z when poly(1)=0."""
    if not poly:
        return set()
    assert len(poly) % 2 == 0
    lo, hi = min(poly), max(poly)
    quotient: set[int] = set()
    previous = 0
    for exponent in range(lo, hi + 1):
        coefficient = int(exponent in poly) ^ previous
        if exponent < hi and coefficient:
            quotient.add(exponent)
        if exponent == hi:
            assert coefficient == 0
        previous = coefficient
    assert multiply_polys({0, 1}, quotient) == poly
    return quotient


def gf2_rank(rows: list[int]) -> int:
    basis: dict[int, int] = {}
    for value in rows:
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return len(basis)


def entropy(law: dict[object, F]) -> float:
    return -sum(float(prob) * log2(float(prob))
                for prob in law.values() if prob)


def marginal(law: dict[tuple[object, ...], F], indices: tuple[int, ...]) -> dict[tuple[object, ...], F]:
    out: dict[tuple[object, ...], F] = {}
    for state, mass in law.items():
        key = tuple(state[index] for index in indices)
        out[key] = out.get(key, F(0)) + mass
    return out


def check_pins_and_scope() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)
    text = REPORT.read_text()
    for token in (
        "O_s H(P_[0,N))", "J_N=N J_1-Delta_N", "1+z",
        "G_R929-moving-cofactor-anti-screening(s)",
        "PROVED", "OPEN", "FALSE", "G_s", "universal multiple mixing",
    ):
        assert token in text, token


def check_cofactor_factor_and_formal_rank() -> None:
    for s in range(2, 7):
        base = s + 3
        # Signed, full-rank examples with distinct permutation sums.
        exponents = [
            [((-1) ** (a + j)) * (j + 1) * base ** (a + 1)
             + 101 * j - 37 * a for j in range(s + 1)]
            for a in range(s)
        ]
        cofactors = cofactor_vector(exponents)
        assert any(cofactors)
        assert syndrome(exponents, cofactors) == [set() for _ in range(s)]
        quotients = []
        for poly in cofactors:
            assert len(poly) % 2 == 0  # A_j(1)=0.
            quotients.append(divide_one_plus_z(poly))
        assert syndrome(exponents, quotients) == [set() for _ in range(s)]

        # Arbitrary constant row signs make each raw cofactor output one.
        for constants in product((-1, 1), repeat=s + 1):
            outputs = [constants[j] ** len(cofactors[j])
                       for j in range(s + 1)]
            assert outputs == [1] * (s + 1)

        # Translates z^u A are independent in the free Laurent module.
        nonzero_component = next(poly for poly in cofactors if poly)
        for n in range(1, 7):
            for mask in range(1, 1 << n):
                scalar = {u for u in range(n) if (mask >> u) & 1}
                assert multiply_polys(scalar, nonzero_component)


def check_hexagon_primitive_support_explosion() -> None:
    for length in (7, 19, 53):
        gaps = (length, 3 * length, 5 * length + 1)
        anchors = (-100 * length, 11 * length, 300 * length)
        exponents = [list(anchors),
                     [anchors[j] + gaps[j] for j in range(3)]]
        cofactors = cofactor_vector(exponents)
        quotients = [divide_one_plus_z(poly) for poly in cofactors]
        assert syndrome(exponents, cofactors) == [set(), set()]
        assert syndrome(exponents, quotients) == [set(), set()]
        for deleted in range(3):
            other = [j for j in range(3) if j != deleted]
            distance = abs(gaps[other[1]] - gaps[other[0]])
            assert len(cofactors[deleted]) == 2
            assert len(quotients[deleted]) == distance
            support = sorted(quotients[deleted])
            assert support == list(range(support[0], support[0] + distance))

        # The common gcd is exactly 1+z, so these quotients form the fully
        # primitive kernel vector rather than only a once-divided vector.
        common = normalize_poly(cofactors[0])
        for poly in cofactors[1:]:
            common = gcd_polys(common, poly)
        assert common == {0, 1}
        primitive_common = normalize_poly(quotients[0])
        for poly in quotients[1:]:
            primitive_common = gcd_polys(primitive_common, poly)
        assert primitive_common == {0}


def controlled_face_law(s: int) -> tuple[dict[tuple[int, ...], F], int]:
    """Law of S followed by all row-role signs in the R-914 firewall."""
    m = s + 1
    rho = F(1, 2)
    p_plus = (1 + rho) / 2
    law: dict[tuple[int, ...], F] = {}
    mask_count = (s - 1) * m
    for root in (-1, 1):
        for biases in product((-1, 1), repeat=m):
            bias_mass = F(1, 2)
            for value in biases:
                bias_mass *= p_plus if value == 1 else 1 - p_plus
            for masks in product((-1, 1), repeat=mask_count):
                mass = bias_mass * F(1, 2 ** mask_count)
                roles = []
                for j in range(m):
                    row_masks = [masks[a * m + j] for a in range(s - 1)]
                    roles.extend(row_masks)
                    last = root * biases[j]
                    for value in row_masks:
                        last *= value
                    roles.append(last)
                state = (root, *roles)
                law[state] = law.get(state, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law, m


def check_controlled_faces_and_strict_schur() -> None:
    for s in (2, 3):
        law, m = controlled_face_law(s)
        variable_count = 1 + s * m
        for size in range(1, s + 1):
            expected = F(1, 2 ** size)
            for indices in combinations(range(variable_count), size):
                face = marginal(law, indices)
                assert len(face) == 2 ** size
                assert all(mass == expected for mass in face.values())

    rho = F(1, 2)
    theta = rho * rho
    m = 4
    packet_law: dict[tuple[int, ...], F] = {}
    p_plus = (1 + rho) / 2
    for root in (-1, 1):
        for biases in product((-1, 1), repeat=m):
            mass = F(1, 2)
            for value in biases:
                mass *= p_plus if value == 1 else 1 - p_plus
            packets = tuple(root * value for value in biases)
            packet_law[packets] = packet_law.get(packets, F(0)) + mass

    for i, j in combinations(range(m), 2):
        mean_i = sum(F(state[i]) * mass for state, mass in packet_law.items())
        gram = sum(F(state[i] * state[j]) * mass
                   for state, mass in packet_law.items())
        assert mean_i == 0
        assert gram == theta

    xy: dict[tuple[object, ...], F] = {}
    for state, mass in packet_law.items():
        x = state[0]
        y = F(state[2]) - theta * state[1]
        xy[(x, y)] = xy.get((x, y), F(0)) + mass
    xlaw = marginal(xy, (0,))
    ylaw = marginal(xy, (1,))
    covariance = sum(F(key[0]) * F(key[1]) * mass
                     for key, mass in xy.items())
    assert covariance == theta * (1 - theta)
    gamma = entropy(xlaw) + entropy(ylaw) - entropy(xy)
    assert gamma > 0
    for n in (2, 5, 17):
        # Repeating the same pair does not alter its sigma-field or MI.
        repeated = {(tuple([key[0]] * n), tuple([key[1]] * n)): mass
                    for key, mass in xy.items()}
        rx = marginal(repeated, (0,))
        ry = marginal(repeated, (1,))
        block_mi = entropy(rx) + entropy(ry) - entropy(repeated)
        assert abs(block_mi - gamma) < 1e-12
        omega = n * gamma - block_mi
        assert abs(omega - (n - 1) * gamma) < 1e-12


def periodic_form(row: int, time: int, m: int, period: int) -> int:
    """Bit-vector linear form for Q_row(time)."""
    residue = time % period
    if row < m - 1:
        return 1 << (row * period + residue)
    value = 0
    for base_row in range(m - 1):
        value ^= 1 << (base_row * period + residue)
    return value


def observed_rank(rows: tuple[int, ...], anchors: tuple[int, ...],
                  m: int, period: int) -> int:
    forms = [periodic_form(row, time, m, period)
             for row in rows for time in anchors]
    return gf2_rank(forms)


def check_periodic_parity_entropy_and_thinning() -> None:
    for m in range(3, 7):
        for period in (1, 2, 4):
            for n in (1, period, period + 1, 3 * period + 2):
                anchors = tuple(range(n))
                d_n = min(n, period)
                for size in range(1, m):
                    for rows in combinations(range(m), size):
                        assert observed_rank(rows, anchors, m, period) == size * d_n
                all_rank = observed_rank(tuple(range(m)), anchors, m, period)
                assert all_rank == (m - 1) * d_n
                individual_sum = sum(
                    observed_rank((row,), anchors, m, period)
                    for row in range(m)
                )
                j_n = individual_sum - all_rank
                assert j_n == d_n
                delta_n = n - j_n  # J_1=1 bit.
                assert delta_n == n - d_n

            # Any thinning in a long dense interval still sees at most L
            # bits per proper row and at most (m-1)L jointly.
            anchors = tuple(sorted(set(range(0, 11 * period + 1, 2))
                                   | {1, 3 * period + 1}))
            assert observed_rank(tuple(range(m)), anchors, m, period) <= (m - 1) * period
            for row in range(m):
                assert observed_rank((row,), anchors, m, period) <= period


def check_spacing_packing() -> None:
    for c in (1, 2, 5):
        for n in (17, 53, 101):
            for spacing in (2, 7, 19):
                anchors = list(range(0, c * n + 1, spacing))
                assert len(anchors) <= 1 + (c * n) // spacing
                assert all(b - a >= spacing for a, b in zip(anchors, anchors[1:]))


def main() -> None:
    check_pins_and_scope()
    check_cofactor_factor_and_formal_rank()
    check_hexagon_primitive_support_explosion()
    check_controlled_faces_and_strict_schur()
    check_periodic_parity_entropy_and_thinning()
    check_spacing_packing()
    print("R-929 cofactor-cycle entropy checks: PASS")
    print("Bounded cofactor entropy, parity/TC firewalls and primitive cost: PROVED")
    print("Moving cofactor anti-screening, every G_s, multiple mixing: OPEN")


if __name__ == "__main__":
    main()

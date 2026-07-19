#!/usr/bin/env python3
"""Exact finite checks for cyclic_tower_fourier_r651.md.

The core checks use only integer arithmetic over F_2 and Fraction arithmetic.
The displayed quadratic sums are evaluated numerically after their exact
Gauss-sum hypotheses have been checked.
"""

from __future__ import annotations

import argparse
import cmath
import itertools
import math
from fractions import Fraction


def xor_all(values):
    out = 0
    for value in values:
        out ^= value
    return out


def circuit_labels(r: int, D: int, Q: int):
    """Return the integer masks v_j from (5.2)--(5.4)."""
    assert r >= 3 and D >= 1 and Q >= 2
    H = r * D * Q
    labels = [0] * H
    cells = {}
    bit = 0
    for q in range(Q):
        for t in range(D):
            basis = [1 << (bit + u) for u in range(r - 1)]
            bit += r - 1
            cell = basis + [xor_all(basis)]
            cells[(q, t)] = tuple(cell)
            for s, mask in enumerate(cell):
                j = q * r * D + s * D + t
                labels[j] = mask
    return labels, cells, bit


def check_circuit(r: int, D: int, Q: int):
    labels, cells, dimension = circuit_labels(r, D, Q)
    H = len(labels)

    # Each cell is one binary r-circuit: its full xor is zero and every
    # nonempty proper xor is nonzero.
    cell_supports = []
    for cell in cells.values():
        assert xor_all(cell) == 0
        for size in range(1, r):
            for subset in itertools.combinations(cell, size):
                assert xor_all(subset) != 0
        cell_supports.append(xor_all(cell[:-1]))

    # Coordinate supports of different cells are disjoint.  Together with
    # the preceding check, this is the exact direct-sum proof of Lemma 5.1.
    raw_supports = []
    for cell in cells.values():
        support = 0
        for basis_mask in cell[:-1]:
            support |= basis_mask
        raw_supports.append(support)
    for i, left in enumerate(raw_supports):
        for right in raw_supports[i + 1 :]:
            assert left & right == 0

    assert all(mask != 0 for mask in labels)
    assert len(set(labels)) == H

    # For the small default instance, also enumerate every possible proper
    # level selection rather than relying only on the direct-sum proof.
    total_subsets = sum(math.comb(H, size) for size in range(1, r))
    exhaustive_cap = 2_000_000
    enumerated_subsets = 0
    enumeration_skipped = total_subsets > exhaustive_cap
    if not enumeration_skipped:
        for size in range(1, r):
            for indices in itertools.combinations(range(H), size):
                assert xor_all(labels[j] for j in indices) != 0
                enumerated_subsets += 1
    assert enumerated_subsets == (0 if enumeration_skipped else total_subsets)

    # The full shifted pattern vanishes in the dual exactly at segment-zero
    # starts, hence has character expectation 1/r.
    zero_starts = []
    for j in range(H):
        mask = xor_all(labels[(j + i * D) % H] for i in range(r))
        if mask == 0:
            zero_starts.append(j)
    expected_starts = [
        q * r * D + t
        for q in range(Q)
        for t in range(D)
    ]
    assert zero_starts == expected_starts
    top = Fraction(len(zero_starts), H)
    assert top == Fraction(1, r)

    # Complete cyclic pair ledger: C(0)=1 and C(d)=0 at every nonzero d.
    correlations = []
    for d in range(H):
        equal = sum(labels[j] == labels[(j + d) % H] for j in range(H))
        correlations.append(Fraction(equal, H))
    assert correlations[0] == 1
    assert all(value == 0 for value in correlations[1:])

    # Equations (6.5)--(6.6), stored as the exact fourth power and cut norm.
    u2_fourth = sum(value * value for value in correlations) / H
    cut_norm = Fraction(1, H)
    assert u2_fourth == Fraction(1, H)

    return {
        "r": r,
        "D": D,
        "Q": Q,
        "H": H,
        "dimension": dimension,
        "proper_subsets_checked": enumerated_subsets,
        "proper_subset_enumeration_skipped": enumeration_skipped,
        "proper_subset_skip_reason": (
            f"{total_subsets} subsets exceed cap {exhaustive_cap}"
            if enumeration_skipped
            else "none"
        ),
        "top": str(top),
        "gap": D,
        "span": (r - 1) * D,
        "L_over_H": str(Fraction(r - 1, r * Q)),
        "cut_norm": str(cut_norm),
        "U2_fourth": str(u2_fourth),
    }


def check_tower_coefficient():
    """Check the exact coefficient identity in (2.8)."""
    H = 101
    L = 23
    delta = Fraction(7, 101)
    beta = (1 - delta) / H
    physical_bad_mass = delta + L * beta
    coefficient = (
        (Fraction(1, H) - beta) * (H - L)
        + physical_bad_mass
        + Fraction(L, H)
    )
    assert coefficient == 2 * physical_bad_mass
    assert physical_bad_mass == 1 - (H - L) * beta
    return {
        "H": H,
        "L": L,
        "delta": str(delta),
        "beta": str(beta),
        "bad_mass": str(physical_bad_mass),
        "comparison_coefficient": str(coefficient),
    }


def role_specific_masks(r: int, H: int, offsets):
    assert r >= 3 and H >= 2 and len(offsets) == r
    assert len({offset % H for offset in offsets}) == r

    def source_mask(a, j):
        return 1 << (a * H + (j % H))

    words = [[0] * H for _ in range(r)]
    for a in range(r - 1):
        for j in range(H):
            words[a][j] = source_mask(a, j)
    for j in range(H):
        words[r - 1][j] = xor_all(
            source_mask(a, j - offsets[r - 1] + offsets[a])
            for a in range(r - 1)
        )
    return words


def check_role_specific():
    r = 5
    H = 31
    offsets = [0, 3, 8, 14, 23]
    words = role_specific_masks(r, H, offsets)

    # Every named character is nonzero and every two distinct names have
    # distinct masks, which is pair independence over F_2.
    named = [words[a][j] for a in range(r) for j in range(H)]
    assert all(named)
    assert len(set(named)) == r * H

    # The full prescribed role row is parity one; every nonempty proper
    # role subproduct has a nonzero character mask.
    for k in range(H):
        row = [words[a][(k + offsets[a]) % H] for a in range(r)]
        assert xor_all(row) == 0
        for size in range(1, r):
            for subset in itertools.combinations(row, size):
                assert xor_all(subset) != 0

    return {
        "r": r,
        "H": H,
        "offsets": offsets,
        "distinct_named_characters": len(set(named)),
        "top": "1",
    }


def check_quadratic_phase():
    P = 1009
    D = 7
    offsets = [0, D, 3 * D]
    coeffs = [(-2 * D) % P, (3 * D) % P, (-D) % P]

    assert P > 5 and is_prime_trial(P)
    assert D % P != 0 and 3 * D < P
    assert sum(coeffs) % P == 0
    assert sum(c * p for c, p in zip(coeffs, offsets)) % P == 0
    top_exponent = sum(c * p * p for c, p in zip(coeffs, offsets)) % P
    assert top_exponent == (-6 * D**3) % P

    # Exact hypotheses for every bilinear and sesquilinear Gauss sum.
    for i, j in itertools.combinations(range(3), 2):
        assert (coeffs[i] + coeffs[j]) % P != 0
        assert (coeffs[i] - coeffs[j]) % P != 0
    for coefficient in coeffs:
        assert (2 * coefficient) % P != 0

    # One numerical display check of |Gauss|=sqrt(P) and of the top phase.
    roots = [cmath.exp(2j * math.pi * n / P) for n in range(P)]
    gauss = sum(roots[(coeffs[0] * k * k) % P] for k in range(P)) / P
    assert abs(abs(gauss) - P ** -0.5) < 2e-12
    top = sum(
        roots[
            sum(
                coeffs[i] * ((k + offsets[i]) % P) ** 2
                for i in range(3)
            )
            % P
        ]
        for k in range(P)
    ) / P
    expected = roots[top_exponent]
    assert abs(top - expected) < 2e-12

    centered_error_bound = 3 / P + 2 / (P ** 1.5)
    values = [
        [roots[(coefficient * k * k) % P] for k in range(P)]
        for coefficient in coeffs
    ]
    means = [sum(word) / P for word in values]
    assert all(abs(abs(mean) - P ** -0.5) < 2e-12 for mean in means)
    centered_top = sum(
        math.prod(
            values[i][(k + offsets[i]) % P] - means[i]
            for i in range(3)
        )
        for k in range(P)
    ) / P
    centered_error = abs(centered_top - expected)
    assert centered_error <= centered_error_bound + 2e-12
    return {
        "P": P,
        "D": D,
        "offsets": offsets,
        "coefficients_mod_P": coeffs,
        "pair_Gauss_magnitude": P ** -0.5,
        "top_modulus": abs(top),
        "centered_error_bound": centered_error_bound,
        "centered_top_error": centered_error,
    }


def poly_degree(value: int) -> int:
    return value.bit_length() - 1


def poly_mod(value: int, modulus: int) -> int:
    dm = poly_degree(modulus)
    while poly_degree(value) >= dm:
        value ^= modulus << (poly_degree(value) - dm)
    return value


def poly_mul_mod(left: int, right: int, modulus: int) -> int:
    out = 0
    while right:
        if right & 1:
            out ^= left
        right >>= 1
        left <<= 1
    return poly_mod(out, modulus)


def poly_pow_mod(base: int, exponent: int, modulus: int) -> int:
    out = 1
    while exponent:
        if exponent & 1:
            out = poly_mul_mod(out, base, modulus)
        base = poly_mul_mod(base, base, modulus)
        exponent >>= 1
    return out


def poly_gcd(left: int, right: int) -> int:
    while right:
        left, right = right, poly_mod(left, right)
    return left


def is_prime_trial(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    divisor = 3
    while divisor * divisor <= n:
        if n % divisor == 0:
            return False
        divisor += 2
    return True


def check_lfsr():
    degree = 31
    polynomial = (1 << 31) | (1 << 3) | 1
    x = 0b10
    N = (1 << degree) - 1

    assert is_prime_trial(N)
    assert poly_degree(polynomial) == degree
    assert polynomial & 1 == 1
    assert polynomial.bit_count() % 2 == 1  # q(1)=1 in F_2
    frobenius_residue = poly_pow_mod(x, 1 << degree, polynomial)
    proper_subfield_gcd = poly_gcd(polynomial, (1 << 2) | x)
    order_residue = poly_pow_mod(x, N, polynomial)
    assert frobenius_residue == x
    assert proper_subfield_gcd == 1
    assert order_residue == 1
    assert x != 1

    s = 10
    frobenius = 1 << s
    relation = (
        1
        ^ poly_pow_mod(x, 3 * frobenius, polynomial)
        ^ poly_pow_mod(x, 31 * frobenius, polynomial)
    )
    assert relation == 0

    offsets = [0, 3 * frobenius, 31 * frobenius]
    assert len(set(offsets)) == 3
    assert offsets[-1] < N
    return {
        "polynomial_bits": hex(polynomial),
        "degree": degree,
        "period": N,
        "period_is_prime": True,
        "x_2power31_mod_q": hex(frobenius_residue),
        "gcd_q_x2_plus_x": hex(proper_subfield_gcd),
        "x_period_mod_q": hex(order_residue),
        "frobenius_power": frobenius,
        "offsets": offsets,
        "minimum_gap": min(
            offsets[j] - offsets[i]
            for i in range(3)
            for j in range(i + 1, 3)
        ),
        "span": offsets[-1],
        "period_over_span": N / offsets[-1],
        "scalar_nonzero_lag_correlation": str(Fraction(-1, N)),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--r", type=int, default=4)
    parser.add_argument("--D", type=int, default=3)
    parser.add_argument("--Q", type=int, default=2)
    args = parser.parse_args()

    reports = [
        ("tower", check_tower_coefficient()),
        ("circuit", check_circuit(args.r, args.D, args.Q)),
        ("role_specific", check_role_specific()),
        ("quadratic", check_quadratic_phase()),
        ("lfsr", check_lfsr()),
    ]
    for name, report in reports:
        print(f"{name}:")
        for key, value in report.items():
            print(f"  {key}: {value}")
    print("all R-651 checks passed")


if __name__ == "__main__":
    main()

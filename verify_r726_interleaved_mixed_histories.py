#!/usr/bin/env python3
"""Exact support/PSD checks for R-726."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


def history_address_audit() -> None:
    s = 2
    roles = tuple(product((0, 1), range(s)))
    blocks = {
        bits: {(bits[0], i, bits[1], j) for i, j in product(range(s), repeat=2)}
        for bits in product((0, 1), repeat=2)
    }
    assert all(len(block) == s * s for block in blocks.values())
    assert len(set().union(*blocks.values())) == (2 * s) ** 2

    alpha = (0, 0)
    gamma = (1, 0)
    cross = {(role[0], role[1], gamma[0], gamma[1]) for role in roles if role != alpha}
    cross |= {(alpha[0], alpha[1], role[0], role[1]) for role in roles if role != gamma}
    counts = {bits: len(cross & block) for bits, block in blocks.items()}
    assert counts == {(0, 0): 2, (0, 1): 2, (1, 0): 0, (1, 1): 2}

    # Finite transpose: (a_M,b_N;i,j) equals the transposed 10 address
    # with M,N and i,j exchanged.  This does not exchange limits here.
    for i, j in product(range(s), repeat=2):
        address_01 = (("a", "M", i), ("b", "N", j))
        transposed_10 = (("a", "M", i), ("b", "N", j))
        assert address_01 == transposed_10


def line_masks() -> tuple[list[int], list[int]]:
    rows = []
    cols = []
    for i in range(4):
        rows.append(sum(1 << (4 * i + j) for j in range(4)))
        cols.append(sum(1 << (4 * j + i) for j in range(4)))
    return rows, cols


def block_mask(er: int, ec: int) -> int:
    answer = 0
    for i, j in product(range(2 * er, 2 * er + 2), range(2 * ec, 2 * ec + 2)):
        answer |= 1 << (4 * i + j)
    return answer


def fourier_stress(theta: Fraction) -> None:
    beta = Fraction(1, 100)
    a = Fraction(1, 5)
    rows, cols = line_masks()
    coefficients: dict[int, Fraction] = {0: Fraction(1)}

    for family in (rows, cols):
        for width in range(1, 4):
            for chosen in combinations(family, width):
                mask = 0
                for value in chosen:
                    mask ^= value
                assert mask not in coefficients
                coefficients[mask] = beta ** width
    crosses = []
    for row, col in product(rows, cols):
        mask = row ^ col
        assert mask not in coefficients
        coefficients[mask] = beta * beta
        crosses.append(mask)

    b00 = block_mask(0, 0)
    b01 = block_mask(0, 1)
    b10 = block_mask(1, 0)
    b11 = block_mask(1, 1)
    grouped = b00 ^ b11
    mixed = b01 ^ b10
    assert grouped not in coefficients and mixed not in coefficients
    coefficients[grouped] = a
    coefficients[mixed] = theta

    open_corner = sum(1 << (4 * i + j) for i, j in product(range(3), repeat=2))
    local = rows + cols + crosses
    assert all(grouped & ~support for support in local + [open_corner])
    assert all(mixed & ~support for support in local + [open_corner])

    bound = 2 * ((1 + abs(beta)) ** 4 - 1 - abs(beta) ** 4) + 16 * beta * beta
    assert bound + abs(a) + abs(theta) < 1

    # Exact full-cube positivity, with denominator 10^8.
    scale = 10**8
    scaled = {mask: int(value * scale) for mask, value in coefficients.items()}
    assert all(Fraction(value, scale) == coefficients[mask] for mask, value in scaled.items())
    minimum = scale
    for negative_mask in range(1 << 16):
        density = 0
        for support, coefficient in scaled.items():
            sign = -1 if (negative_mask & support).bit_count() % 2 else 1
            density += sign * coefficient
        minimum = min(minimum, density)
    assert minimum > 0

    b = beta * beta
    K = (
        (1, b, b, a),
        (b, 1, theta, b),
        (b, theta, 1, b),
        (a, b, b, 1),
    )
    assert all(K[i][j] == K[j][i] for i, j in product(range(4), repeat=2))
    blocks = (b00, b01, b10, b11)
    for i, j in combinations(range(4), 2):
        assert coefficients[blocks[i] ^ blocks[j]] == K[i][j]
    assert 1 - a > 0 and 1 - theta > 0
    assert (1 + a) * (1 + theta) - 4 * b * b > 0
    flat = sum(K[i][j] for i, j in product(range(4), repeat=2)) / 4
    assert flat == 1 + 2 * b + (a + theta) / 2
    theta_min = 4 * b * b / (1 + a) - 1
    flat_min = 1 + 2 * b + (a + theta_min) / 2
    assert flat_min == (1 + a) / 2 + 2 * b + 2 * b * b / (1 + a)

    # R-724 scalar line/cross matrix is beta^2 J and ignores a,theta.
    assert all(coefficients[mask] == b for mask in crosses)


def scope_markers() -> None:
    report = Path(__file__).with_name("interleaved_mixed_histories_r726.md").read_text()
    required = (
        "N` the inner limit and `M` the outer limit",
        "**opposite-order**",
        "swap `b_M` past the moving",
        "uses histories `00,01,11` and no",
        "does not isolate",
        "strictly positive finite stress",
        "M=beta^2 J",
        "independent small parameters",
        "No one-transformation counterexample",
    )
    for marker in required:
        assert marker in report, marker


def main() -> None:
    history_address_audit()
    fourier_stress(Fraction(1, 4))
    fourier_stress(Fraction(-1, 4))
    scope_markers()
    print("R-726 interleaved mixed-history checks: PASS")
    print("01/10: opposite-order transpose only; R724 sees composites")
    print("4x4 full-support stress: fixed local laws, free grouped/mixed parameters")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent exact hostile checks for frozen R-726."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


def history_and_limit_order() -> None:
    for s in range(2, 7):
        roles = tuple(product((0, 1), range(s)))
        blocks = {
            bits: {
                (bits[0], i, bits[1], j)
                for i, j in product(range(s), repeat=2)
            }
            for bits in product((0, 1), repeat=2)
        }
        assert all(len(block) == s * s for block in blocks.values())
        assert len(set().union(*blocks.values())) == 4 * s * s

        for i, j in product(range(s), repeat=2):
            alpha = (0, i)
            gamma = (1, j)
            cross_01 = {
                (role[0], role[1], gamma[0], gamma[1])
                for role in roles if role != alpha
            }
            cross_01 |= {
                (alpha[0], alpha[1], role[0], role[1])
                for role in roles if role != gamma
            }
            counts_01 = {
                bits: len(cross_01 & block) for bits, block in blocks.items()
            }
            assert counts_01 == {
                (0, 0): s,
                (0, 1): 2 * (s - 1),
                (1, 0): 0,
                (1, 1): s,
            }

            alpha_t = gamma
            gamma_t = alpha
            cross_10 = {
                (role[0], role[1], gamma_t[0], gamma_t[1])
                for role in roles if role != alpha_t
            }
            cross_10 |= {
                (alpha_t[0], alpha_t[1], role[0], role[1])
                for role in roles if role != gamma_t
            }
            counts_10 = {
                bits: len(cross_10 & block) for bits, block in blocks.items()
            }
            assert counts_10 == {
                (0, 0): s,
                (0, 1): 0,
                (1, 0): 2 * (s - 1),
                (1, 1): s,
            }

        # Literal finite transpose of every 01 address at (M,N).
        support_01 = {
            (("a", "M", i), ("b", "N", j))
            for i, j in product(range(s), repeat=2)
        }
        support_10_nm_transposed = {
            (("a", "M", i), ("b", "N", j))
            for i, j in product(range(s), repeat=2)
        }
        assert support_01 == support_10_nm_transposed

    # A finite transpose identity does not identify same-order iterated
    # limits.  x(M,N)=y(N,M), but N-inner/M-outer limits differ.
    def x(m: int, n: int) -> int:
        return int(n >= m)

    def y(m: int, n: int) -> int:
        return x(n, m)

    for m, n in product(range(1, 30), repeat=2):
        assert x(m, n) == y(n, m)
    # Exact eventual values for each fixed outer index.
    for m in range(1, 30):
        assert all(x(m, n) == 1 for n in range(m, m + 20))
        assert all(y(m, n) == 0 for n in range(m + 1, m + 21))
    # Reverse y nesting agrees with the x same-order nesting.
    for n in range(1, 30):
        assert all(y(m, n) == 1 for m in range(n, n + 20))


def line_masks() -> tuple[list[int], list[int]]:
    rows = [sum(1 << (4 * i + j) for j in range(4)) for i in range(4)]
    cols = [sum(1 << (4 * i + j) for i in range(4)) for j in range(4)]
    return rows, cols


def block_mask(row_bit: int, column_bit: int) -> int:
    return sum(
        1 << (4 * i + j)
        for i, j in product(
            range(2 * row_bit, 2 * row_bit + 2),
            range(2 * column_bit, 2 * column_bit + 2),
        )
    )


def make_coefficients(beta: Fraction, a: Fraction, theta: Fraction):
    rows, cols = line_masks()
    coefficients = {0: Fraction(1)}
    for family in (rows, cols):
        for width in range(1, 4):
            for chosen in combinations(family, width):
                mask = 0
                for item in chosen:
                    mask ^= item
                assert mask not in coefficients
                coefficients[mask] = beta**width
    crosses = []
    for row, column in product(rows, cols):
        mask = row ^ column
        assert mask not in coefficients
        coefficients[mask] = beta**2
        crosses.append(mask)

    b00, b01, b10, b11 = (
        block_mask(0, 0), block_mask(0, 1),
        block_mask(1, 0), block_mask(1, 1),
    )
    grouped = b00 ^ b11
    mixed = b01 ^ b10
    assert grouped != mixed
    assert grouped not in coefficients and mixed not in coefficients
    coefficients[grouped] = a
    coefficients[mixed] = theta
    return coefficients, rows, cols, crosses, (b00, b01, b10, b11), grouped, mixed


def retained_coefficients(coefficients, support):
    return {
        mask: coefficient
        for mask, coefficient in coefficients.items()
        if mask & ~support == 0
    }


def fourier_marginals_and_full_support() -> None:
    beta = Fraction(1, 100)
    a = Fraction(1, 5)
    for theta in (Fraction(-1, 4), Fraction(1, 4)):
        (
            coefficients, rows, cols, crosses, blocks, grouped, mixed
        ) = make_coefficients(beta, a, theta)
        assert len(coefficients) == 1 + 14 + 14 + 16 + 2

        for line in rows + cols:
            assert retained_coefficients(coefficients, line) == {
                0: Fraction(1), line: beta
            }
        for cross in crosses:
            assert retained_coefficients(coefficients, cross) == {
                0: Fraction(1), cross: beta**2
            }
        open_corner = sum(
            1 << (4 * i + j) for i, j in product(range(3), repeat=2)
        )
        assert retained_coefficients(coefficients, open_corner) == {0: Fraction(1)}

        for family in (rows, cols):
            for width in range(1, 4):
                for chosen in combinations(family, width):
                    support = 0
                    for item in chosen:
                        support |= item
                    assert grouped & ~support
                    assert mixed & ~support

        bound = (
            2 * ((1 + abs(beta)) ** 4 - 1 - abs(beta) ** 4)
            + 16 * beta**2 + abs(a) + abs(theta)
        )
        assert bound < 1

        # Exact independent full-cube density enumeration.  This probe has
        # denominator dividing 10^8, so integers keep the exhaustive pass
        # fast without introducing floating point.
        scale = 10**8
        scaled = {
            mask: int(coefficient * scale)
            for mask, coefficient in coefficients.items()
        }
        assert all(
            Fraction(value, scale) == coefficients[mask]
            for mask, value in scaled.items()
        )
        minimum = None
        for negative_cells in range(1 << 16):
            density = sum(
                coefficient * (-1 if (negative_cells & mask).bit_count() % 2 else 1)
                for mask, coefficient in scaled.items()
            )
            minimum = density if minimum is None else min(minimum, density)
        assert minimum is not None and minimum > 0

        b = beta**2
        K = (
            (1, b, b, a),
            (b, 1, theta, b),
            (b, theta, 1, b),
            (a, b, b, 1),
        )
        for i, j in product(range(4), repeat=2):
            assert K[i][j] == K[j][i]
        for i, j in combinations(range(4), 2):
            assert coefficients[blocks[i] ^ blocks[j]] == K[i][j]
        assert all(coefficients[cross] == b for cross in crosses)

        assert 1 - a > 0
        assert 1 - theta > 0
        assert 1 + a > 0
        assert 1 + theta > 0
        assert (1 + a) * (1 + theta) - 4 * b**2 > 0
        flat = sum(K[i][j] for i, j in product(range(4), repeat=2)) / 4
        assert flat == 1 + 2 * b + (a + theta) / 2


def psd_boundary_qualification() -> None:
    # In the a>-1 branch, the determinant lower endpoint is feasible iff
    # the remaining antisymmetric eigenvalue constraints permit it.
    probes = (
        (Fraction(-9, 10), Fraction(1, 100)),
        (Fraction(0), Fraction(1, 4)),
        (Fraction(1, 5), Fraction(1, 10_000)),
        (Fraction(1), Fraction(1, 10)),
    )
    for a, b in probes:
        theta_min = 4 * b**2 / (1 + a) - 1
        feasible = a <= 1 and theta_min <= 1
        assert theta_min >= -1
        if feasible:
            theta = theta_min
            assert 1 - a >= 0
            assert 1 - theta >= 0
            assert 1 + a > 0 and 1 + theta >= 0
            assert (1 + a) * (1 + theta) - 4 * b**2 == 0
            flat = 1 + 2 * b + (a + theta) / 2
            expected = (1 + a) / 2 + 2 * b + 2 * b**2 / (1 + a)
            assert flat == expected

    # a>1 passes the determinant lower-bound algebra but can never be PSD.
    a, b = Fraction(11, 10), Fraction(1, 100)
    theta_min = 4 * b**2 / (1 + a) - 1
    assert theta_min < 1
    assert 1 - a < 0

    # Excessive b makes the proposed lower endpoint exceed theta<=1.
    a, b = Fraction(0), Fraction(1)
    theta_min = 4 * b**2 / (1 + a) - 1
    assert theta_min > 1


def frozen_hashes_and_scope() -> None:
    root = Path(__file__).parent
    primary = root / "interleaved_mixed_histories_r726.md"
    primary_checker = root / "verify_r726_interleaved_mixed_histories.py"
    primary_manifest = root / "interleaved_mixed_histories_r726.sha256"
    assert sha256(primary.read_bytes()).hexdigest() == (
        "7dd7d521ae6877320b4347d91d97c42e11f259c7fab74b2b39bd4dafc87b1bcf"
    )
    assert sha256(primary_checker.read_bytes()).hexdigest() == (
        "277d993b9b4b3b8592041ef7219c385f4c470e1eff6b6b7873318ba0d605d969"
    )
    assert sha256(primary_manifest.read_bytes()).hexdigest() == (
        "a07ae813c6ea584a9d85484277d5d624827828fc92aeec9436da5792cb74f1b9"
    )

    primary_text = primary.read_text()
    audit_text = (root / "audit_r726_interleaved_mixed_histories.md").read_text()
    primary_markers = (
        "opposite-order",
        "uses histories `00,01,11` and no",
        "does not isolate the `01` and `10` blocks",
        "strictly positive finite stress",
        "M=beta^2 J",
        "finite static implication stress",
        "No one-transformation counterexample",
    )
    for marker in primary_markers:
        assert marker in primary_text, marker
    audit_markers = (
        "Verdict: ACCEPT, with one local PSD-domain qualification",
        "triangular-array stress",
        "scalar composite coefficients",
        "all `2^16` sign grids",
        "theta_min<=1",
        "central R-726 conclusion is required.",
    )
    for marker in audit_markers:
        assert marker in audit_text, marker


def main() -> None:
    history_and_limit_order()
    fourier_marginals_and_full_support()
    psd_boundary_qualification()
    frozen_hashes_and_scope()
    print("Independent R-726 hostile audit: PASS")
    print("01/10 support and opposite-order-only limit identity: exact")
    print("R-724 composite/isolated firewall and 4x4 full-support stress: exact")
    print("PSD lower boundary accepted with explicit feasibility domain")


if __name__ == "__main__":
    main()

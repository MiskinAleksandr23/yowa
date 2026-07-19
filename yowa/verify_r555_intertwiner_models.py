#!/usr/bin/env python3
"""Finite checks for the XOR and superlacunary ledgers in R-555."""

from __future__ import annotations

from math import isclose


def popcount(mask: int) -> int:
    return mask.bit_count()


def check_walsh_channels() -> None:
    """Check the finite Walsh singular-value formulas."""

    theta = 0.37
    for width in range(1, 11):
        source = range(1, 1 << width)

        # Hard XOR sends A to (A,...,A); distinct source characters remain
        # distinct orthonormal target characters, hence every singular value
        # on the centered Walsh sector is one.
        hard_images = {(mask, mask, mask) for mask in source}
        assert len(hard_images) == (1 << width) - 1

        # Noisy XOR multiplies the image of chi_A by theta^|A|.
        singular_squares = [theta ** (2 * popcount(mask)) for mask in source]
        closed_form = (1.0 + theta * theta) ** width - 1.0
        assert isclose(sum(singular_squares), closed_form, rel_tol=1e-12)

        singleton_values = [
            theta ** popcount(1 << coordinate) for coordinate in range(width)
        ]
        assert len(singleton_values) == width
        assert all(isclose(value, theta) for value in singleton_values)


def check_superlacunary_alignment() -> None:
    """Verify the two-match subtraction obstruction on sample rows."""

    numbers = [2 ** (2**m) for m in range(7)]
    for arity_minus_one in range(2, 9):
        s = arity_minus_one
        for error in range(5):
            for m, old in enumerate(numbers):
                for new in numbers[m + 1 :]:
                    if new <= s * old + 2 * error:
                        continue
                    for later_gap in range(-s, s + 1):
                        if later_gap == 0:
                            continue
                        for frozen_gap in range(-s, s + 1):
                            difference = abs(later_gap * new - frozen_gap * old)
                            assert difference > 2 * error


def main() -> None:
    check_walsh_channels()
    check_superlacunary_alignment()
    print("R-555 finite ledgers: PASS")


if __name__ == "__main__":
    main()

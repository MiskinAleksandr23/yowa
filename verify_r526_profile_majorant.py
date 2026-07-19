"""Exact arithmetic audit for the active-profile majorant in R-526."""

from fractions import Fraction
from math import comb, factorial


def counts(r: int) -> dict[str, int]:
    n = 2 * r + 2
    f = factorial
    return {
        "A": r * f(n) // (f(4) * 2 ** (r - 1)),
        "B": comb(r, 2) * f(n) // (f(3) ** 2 * 2 ** (r - 2)),
        "H_r+3": r * f(n) // f(r + 3),
        "H_r+2,2": r * (r - 1) * f(n) // (2 * f(r + 2)),
        "H_r+1,3": r * (r - 1) * f(n) // (6 * f(r + 1)),
        "H_r+1,2,2": r * comb(r - 1, 2) * f(n) // (4 * f(r + 1)),
        "H_r,4": r * (r - 1) * f(n) // (24 * f(r)),
        "H_r,3,2": r * (r - 1) * (r - 2) * f(n) // (12 * f(r)),
        "H_r,2,2,2": r * comb(r - 1, 3) * f(n) // (8 * f(r)),
        "P_r+2,r": r * (r - 1) * f(n) // (f(r + 2) * f(r)),
        "P_r+1,r+1": comb(r, 2) * f(n) // (f(r + 1) ** 2),
        "constant": r,
    }


def normalized(r: int, value: int) -> Fraction:
    return Fraction(value, r ** (2 * r))


def main() -> None:
    c7 = counts(7)
    assert c7["A"] == 95_351_256_000
    assert c7["B"] == 381_405_024_000
    assert sum(v for k, v in c7.items() if k.startswith("H_")) == 171_067_216_320
    assert c7["P_r+2,r"] + c7["P_r+1,r+1"] == 750_750
    assert sum(c7.values()) == 647_824_247_077 < 7**14

    previous = {k: normalized(7, v) for k, v in c7.items()}
    for r in range(8, 101):
        current_counts = counts(r)
        current = {k: normalized(r, v) for k, v in current_counts.items()}
        assert all(current[k] < previous[k] for k in current)
        assert sum(current_counts.values()) < r ** (2 * r)
        previous = current

    print("R-526 exact profile majorant audit passed for r=7,...,100")


if __name__ == "__main__":
    main()

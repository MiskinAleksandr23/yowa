#!/usr/bin/env python3
"""Exact arithmetic checks for R-539's higher-excess induction.

The finite loop certifies the complete raw-alphabet comparison in the
small arities.  The last assertions are rational certificates for the
analytic tail proof in the report; they are not a numerical substitute
for that proof.
"""

from collections import Counter
from fractions import Fraction
from math import comb, factorial


def onto(k: int, m: int) -> int:
    """Number of surjections from an m-set onto a labelled k-set."""
    return sum((-1) ** j * comb(k, j) * (k - j) ** m for j in range(k + 1))


def no_singleton_surjections(r: int, n: int) -> int:
    """Maps [n]->[r] for which every fibre has size at least two."""
    answer = 0
    for j in range(r + 1):
        chosen_bad_boxes = 0
        for t in range(j + 1):
            chosen_bad_boxes += (
                comb(j, t)
                * factorial(n)
                // factorial(n - t)
                * (r - j) ** (n - t)
            )
        answer += (-1) ** j * comb(r, j) * chosen_bad_boxes
    return answer


def raw_counts(r: int, e: int) -> dict[str, int]:
    """The four disjoint active categories at n=2r+e."""
    n = 2 * r + e
    all_small = no_singleton_surjections(r, n)
    unique_heavy = r * sum(
        comb(n, h) * onto(r - 1, n - h)
        for h in range(r, n - r + 2)
    )
    proper_two_image = comb(r, 2) * sum(
        comb(n, h) for h in range(r, n - r + 1)
    )
    return {
        "A": all_small,
        "H": unique_heavy,
        "P": proper_two_image,
        "C": r,
    }


def raw_total(r: int, e: int) -> int:
    return sum(raw_counts(r, e).values())


def integer_partitions(n: int, maximum: int | None = None):
    """Yield decreasing integer partitions of n."""
    if n == 0:
        yield ()
        return
    if maximum is None or maximum > n:
        maximum = n
    for first in range(maximum, 0, -1):
        for tail in integer_partitions(n - first, first):
            yield (first,) + tail


def profile_map_count(r: int, profile: tuple[int, ...]) -> int:
    """Maps with one specified unordered positive-fibre profile."""
    labels = factorial(r) // factorial(r - len(profile))
    for multiplicity in Counter(profile).values():
        labels //= factorial(multiplicity)
    assignments = factorial(sum(profile))
    for part in profile:
        assignments //= factorial(part)
    return labels * assignments


def counts_by_partition_classification(r: int, e: int) -> dict[str, int]:
    """Independent enumeration of the four profile classes."""
    n = 2 * r + e
    answer = {key: 0 for key in ("A", "H", "P", "C")}
    for profile in integer_partitions(n):
        if len(profile) == r and min(profile) >= 2:
            key = "A"
        elif len(profile) == r and max(profile) >= r:
            key = "H"
        elif len(profile) == 2 and min(profile) >= r:
            key = "P"
        elif len(profile) == 1:
            key = "C"
        else:
            continue
        answer[key] += profile_map_count(r, profile)
    return answer


def exp_two_rational_upper() -> Fraction:
    """A rigorous Taylor/geometric-tail upper bound for exp(2)."""
    cutoff = 20
    partial = sum(Fraction(2**k, factorial(k)) for k in range(cutoff + 1))
    first_omitted = Fraction(2 ** (cutoff + 1), factorial(cutoff + 1))
    # Every later consecutive ratio is at most 2/(cutoff+2).
    tail = first_omitted / (1 - Fraction(2, cutoff + 2))
    return partial + tail


def finite_exception_audit() -> None:
    # Independent partition enumeration checks the classification and all
    # three closed formulas in a nontrivial finite range.
    for r in range(4, 11):
        for e in range(0, r - 2):  # includes the optional e=r-3 endpoint
            assert counts_by_partition_classification(r, e) == raw_counts(r, e)

    requested_failures = {
        (4, 0),
        (5, 0),
        (5, 1),
        (6, 1),
        (6, 2),
    } | {
        (r, r - 4) for r in range(7, 14)
    }
    observed = set()
    for r in range(4, 30):
        for e in range(0, r - 3):  # 0 <= e <= r-4
            n = 2 * r + e
            if raw_total(r, e) >= r ** (n - 2):
                observed.add((r, e))
    assert observed == requested_failures

    # The optional first endpoint e=r-3 becomes subcritical at r=16.
    endpoint_pass = {
        r
        for r in range(4, 30)
        if raw_total(r, r - 3) < r ** (3 * r - 5)
    }
    assert endpoint_pass == set(range(16, 30))

    # Cross-check the R-526 excess-two integer.
    assert raw_total(7, 2) == 647_824_247_077
    assert raw_total(7, 2) < 7**14


def analytic_tail_certificates() -> None:
    # g(2)=exp(2)-3 < 22/5.
    assert exp_two_rational_upper() < Fraction(37, 5)
    g_upper = Fraction(22, 5)

    # For the worst optional endpoint n=3r-3, the exponential-generating-
    # function coefficient bound at x=2 is below 4/5 at r=30.
    r = 30
    n = 3 * r - 3
    saddle_bound = (
        Fraction(factorial(n) * r**2, 2**n * r**n) * g_upper**r
    )
    assert saddle_bound < Fraction(4, 5)

    # Its consecutive-ratio majorant is already strictly below one and the
    # report proves that (r/(r+1))^(3r-2) decreases.
    ratio_majorant = Fraction(27, 1) * g_upper / 8 * Fraction(30, 31) ** 88
    assert ratio_majorant < 1

    # Uniform crude bounds for the other three categories at every r>=30.
    heavy_bound = Fraction(r**3 * 9**r, r**r)
    proper_bound = Fraction(r**4, 2) * Fraction(2, r) ** (2 * r)
    constant_bound = Fraction(1, r ** (2 * r - 3))
    assert heavy_bound < Fraction(1, 100)
    assert proper_bound < Fraction(1, 100)
    assert constant_bound < Fraction(1, 100)


def main() -> None:
    finite_exception_audit()
    analytic_tail_certificates()

    print("requested-strip raw failures:")
    print("  (4,0), (5,0), (5,1), (6,1), (6,2),")
    print("  and (r,r-4) for 7<=r<=13")
    print("optional e=r-3 endpoint: raw gap holds exactly for r>=16")
    print("R-539 exact and rational-tail checks passed")


if __name__ == "__main__":
    main()

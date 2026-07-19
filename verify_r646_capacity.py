#!/usr/bin/env python3
"""Finite sanity checks for R-646; not a proof of the asymptotic claims.

Checks:
  * finite Toeplitz covariance matrices for rho(n);
  * exact odd-cut zeros after incrementing every even adjacent gap;
  * bounded-cosine cumulants at r=3,4 and their R^(-alpha*r) scale;
  * the exact shell-edge ledger for the planar logarithmic tent;
  * finite line-Sidon slices and the sparse compiler's exact Walsh support.
"""

from __future__ import annotations

import itertools
import math

import numpy as np


def rho(n: int, alpha: float) -> float:
    return (1.0 + abs(n)) ** (-alpha) * math.cos(math.pi * n / 2.0)


def set_partitions(items: tuple[int, ...]):
    if not items:
        yield ()
        return
    first, rest = items[0], items[1:]
    for partition in set_partitions(rest):
        yield ((first,),) + partition
        for j in range(len(partition)):
            block = partition[j] + (first,)
            yield partition[:j] + (block,) + partition[j + 1 :]


def cos_moment(times: tuple[int, ...], alpha: float, t: float) -> float:
    total = 0.0
    for signs in itertools.product((-1.0, 1.0), repeat=len(times)):
        quadratic = float(len(times))
        for i in range(len(times)):
            for j in range(i + 1, len(times)):
                quadratic += 2.0 * signs[i] * signs[j] * rho(
                    times[i] - times[j], alpha
                )
        total += math.exp(-0.5 * t * t * quadratic)
    return total / (2 ** len(times))


def cos_cumulant(times: tuple[int, ...], alpha: float, t: float) -> float:
    # For orders >=2, cumulants are unchanged by centering each argument.
    answer = 0.0
    for partition in set_partitions(tuple(range(len(times)))):
        k = len(partition)
        term = math.factorial(k - 1) * ((-1.0) ** (k - 1))
        for block in partition:
            term *= cos_moment(tuple(times[i] for i in block), alpha, t)
        answer += term
    return answer


def cumulative_times(gaps: tuple[int, ...]) -> tuple[int, ...]:
    out = [0]
    for gap in gaps:
        out.append(out[-1] + gap)
    return tuple(out)


def check_covariance_psd(alpha: float) -> None:
    for size in (8, 16, 32, 64):
        matrix = np.array(
            [[rho(i - j, alpha) for j in range(size)] for i in range(size)]
        )
        least = float(np.linalg.eigvalsh(matrix)[0])
        assert least > -1.0e-10, (size, least)
        print(f"PSD size={size:2d}: least eigenvalue {least:.6e}")


def check_odd_cut_and_scaling(r: int, alpha: float, t: float) -> None:
    d = r - 1
    assert alpha <= 1.0 / r
    test_exponents = (1.0, (1.0 + d) / 2.0, d - 1.0e-3)
    for p in test_exponents:
        exponent = d - alpha * r * p
        assert 1.0 <= p < d and exponent > 0.0
        print(f"r={r}, p={p:.3f}: block exponent d-alpha*r*p={exponent:.6f}")
    for radius in (16, 64, 256):
        gaps = tuple(radius for _ in range(d))
        times = cumulative_times(gaps)
        value = cos_cumulant(times, alpha, t)

        cut_values = []
        for cut in range(d):
            shifted = list(gaps)
            shifted[cut] += 1
            shifted_times = cumulative_times(tuple(shifted))
            prefix = range(cut + 1)
            suffix = range(cut + 1, r)
            largest_cross_covariance = max(
                abs(rho(shifted_times[i] - shifted_times[j], alpha))
                for i in prefix
                for j in suffix
            )
            cut_value = cos_cumulant(shifted_times, alpha, t)
            assert largest_cross_covariance < 1.0e-12
            assert abs(cut_value) < 1.0e-9
            cut_values.append(abs(cut_value))

        scaled = abs(value) * (radius ** (alpha * r))
        print(
            f"r={r}, R={radius:3d}: |K|={abs(value):.6e}, "
            f"R^(alpha*r)|K|={scaled:.6e}, "
            f"max-odd-cut={max(cut_values):.3e}"
        )


def check_shell_edge_count() -> None:
    for shell in range(1, 20):
        count = 0
        extent = shell + 1
        for x in range(-extent, extent + 1):
            for y in range(-extent, extent + 1):
                level = max(abs(x), abs(y))
                for dx, dy in ((1, 0), (0, 1)):
                    next_level = max(abs(x + dx), abs(y + dy))
                    if {level, next_level} == {shell, shell + 1}:
                        count += 1
        assert count == 8 * shell + 4, (shell, count)


def check_log_tent() -> None:
    for radius in (16, 64, 256, 1024):
        log_radius = math.log(radius)
        energy = sum(
            (8 * shell + 4)
            * (math.log1p(1.0 / shell) / log_radius) ** 2
            for shell in range(1, radius)
        )
        bound = 24.0 / log_radius
        assert energy <= bound + 1.0e-12
        print(
            f"tent R={radius:4d}: energy={energy:.6e}, "
            f"24/log(R)={bound:.6e}"
        )


def symmetric_difference_all(
    supports: tuple[frozenset[tuple[str, int]], ...], mask: int
) -> frozenset[tuple[str, int]]:
    result: frozenset[tuple[str, int]] = frozenset()
    for index, support in enumerate(supports):
        if mask & (1 << index):
            result = result.symmetric_difference(support)
    return result


def check_sparse_compiler_support() -> None:
    lengths = (10, 100, 1000, 10000)
    candidate_totals = (7, 30, 57, 300, 777, 3000, 30000)
    recovered = set()
    for total_time in candidate_totals:
        shifted_eta_supports = tuple(
            frozenset(
                {
                    ("A", total_time - 3 * length),
                    ("B", total_time - 2 * length),
                }
            )
            for length in lengths
        )
        for mask in range(1, 1 << len(lengths)):
            support = symmetric_difference_all(shifted_eta_supports, mask)
            if len(support) != 2 or ("A", 0) not in support:
                continue
            b_sites = [site for lane, site in support if lane == "B"]
            if len(b_sites) == 1 and 0 < b_sites[0] < total_time:
                recovered.add((b_sites[0], total_time - b_sites[0]))

    expected = {(length, 2 * length) for length in lengths}
    assert recovered == expected


def check_line_sidon_slices() -> None:
    points = tuple(
        (10 ** (2**m), 2 * 10 ** (2**m), 3 * 10 ** (2**m))
        for m in range(1, 6)
    )
    for axis in range(3):
        slices: dict[tuple[int, ...], int] = {}
        for point in points:
            fixed = point[:axis] + point[axis + 1 :]
            slices[fixed] = slices.get(fixed, 0) + 1
        assert max(slices.values()) == 1


def main() -> None:
    alpha = 0.2
    t = 0.7
    check_covariance_psd(alpha)
    check_odd_cut_and_scaling(3, alpha, t)
    check_odd_cut_and_scaling(4, alpha, t)
    check_shell_edge_count()
    check_log_tent()
    check_sparse_compiler_support()
    check_line_sidon_slices()
    print("finite R-646 checks passed (these do not prove the asymptotic theorem)")


if __name__ == "__main__":
    main()

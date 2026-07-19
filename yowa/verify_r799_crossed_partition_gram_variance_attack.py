#!/usr/bin/env python3
"""Exact finite checks for R-799.

This checker certifies the complete Gram/tensor normalization, both full-sum
Z/3Z stresses, the swap-sector decomposition, the distinct-difference count,
and a finite bilateral-shift shadow of the diffuse packet estimate.  It does
not certify the centered graph-row interchange, marked-scalar persistence,
or multiple mixing.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r799_crossed_partition_gram_variance_attack.md"

PINNED = {
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "literal_graph_invariant_release_attack_r795.sha256":
        "2cf704bd9f493a640fe8ce8088b77887543a0b98eb4329448d3ffec369399aac",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "direct_adaptive_physical_diagonal_attack_r794.sha256":
        "fa9b7478c9854eb3c1fa8a1ca9a8712e619cea8c829b79aef79334a0c49db999",
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "adaptive_superincreasing_riesz_diagonal_attack_r790.sha256":
        "070eb0cfff951b5c49e23359573ce244033daa745e6a6e20b21376344dbde25b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


Vector = tuple[Fraction, ...]
Tensor = tuple[tuple[Fraction, ...], ...]


def mean(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def tensor(left: Vector, right: Vector) -> Tensor:
    return tuple(tuple(a * b for b in right) for a in left)


def tensor_add(*items: Tensor) -> Tensor:
    rows = len(items[0])
    cols = len(items[0][0])
    return tuple(
        tuple(sum((item[row][col] for item in items), Fraction(0)) for col in range(cols))
        for row in range(rows)
    )


def tensor_scale(scale: Fraction, item: Tensor) -> Tensor:
    return tuple(tuple(scale * value for value in row) for row in item)


def tensor_mean(item: Tensor) -> Fraction:
    return sum((value for row in item for value in row), Fraction(0)) / (len(item) * len(item[0]))


def tensor_norm_squared(item: Tensor) -> Fraction:
    return sum((value * value for row in item for value in row), Fraction(0)) / (len(item) * len(item[0]))


def gram_factor(k_list: tuple[Vector, ...], h_list: tuple[Vector, ...]) -> tuple[Fraction, Fraction, Tensor]:
    count = len(k_list)
    scale = Fraction(1, count)
    eta = scale**2 * sum(
        (
            inner(k_list[i], k_list[j]) * inner(h_list[i], h_list[j])
            for i in range(count)
            for j in range(count)
        ),
        Fraction(0),
    )
    product_factor = scale**2 * sum(
        (
            mean(k_list[i]) * mean(k_list[j]) * mean(h_list[i]) * mean(h_list[j])
            for i in range(count)
            for j in range(count)
        ),
        Fraction(0),
    )
    source_tensor = tensor_scale(
        scale,
        tensor_add(*(tensor(k_list[i], h_list[i]) for i in range(count))),
    )
    assert eta == tensor_norm_squared(source_tensor)
    assert product_factor == tensor_mean(source_tensor) ** 2
    return eta, product_factor, source_tensor


def check_complete_gram_stresses() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    a = tuple(value**2 for value in h)
    b = (Fraction(1), Fraction(4), Fraction(1))

    eta, product_factor, source_tensor = gram_factor((a, a), (a, a))
    assert eta == 36
    assert product_factor == 16
    assert eta - product_factor == 20
    assert tensor_norm_squared(
        tuple(tuple(value - tensor_mean(source_tensor) for value in row) for row in source_tensor)
    ) == 20

    eta, product_factor, source_tensor = gram_factor((a, b), (b, a))
    assert inner(a, a) == inner(b, b) == 6
    assert inner(a, b) == inner(b, a) == 3
    assert eta == Fraction(45, 2)
    assert product_factor == 16
    assert eta - product_factor == Fraction(13, 2)

    # The nondegenerate eta Gram matrix is PSD and the swap sends it to the
    # H Gram matrix without forcing a zero determinant or zero all-entry sum.
    determinant = inner(a, a) * inner(b, b) - inner(a, b) * inner(b, a)
    assert determinant == 27 > 0
    assert source_tensor == tuple(tuple(source_tensor[col][row] for col in range(3)) for row in range(3))


def check_swap_sector_decomposition() -> None:
    h = (Fraction(2), Fraction(-1), Fraction(-1))
    a = tuple(Fraction(2) + value for value in h)
    source_tensor = tensor(a, a)
    constant = tensor_scale(Fraction(4), tensor((Fraction(1),) * 3, (Fraction(1),) * 3))
    centered = tuple(
        tuple(source_tensor[row][col] - constant[row][col] for col in range(3))
        for row in range(3)
    )
    left_leg = tensor_scale(Fraction(2), tensor(h, (Fraction(1),) * 3))
    right_leg = tensor_scale(Fraction(2), tensor((Fraction(1),) * 3, h))
    double_centered = tensor(h, h)
    assert centered == tensor_add(left_leg, right_leg, double_centered)
    assert tensor_norm_squared(left_leg) == 8
    assert tensor_norm_squared(right_leg) == 8
    assert tensor_norm_squared(double_centered) == 4
    assert tensor_norm_squared(centered) == 20


def subset_sums(digits: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(sum(bit * digit for bit, digit in zip(bits, digits)) for bits in product((0, 1), repeat=len(digits))))


def check_distinct_difference_bound() -> None:
    catalogues = []
    for depth in range(1, 9):
        catalogues.append(subset_sums(tuple(3**j for j in range(depth))))
        catalogues.append(subset_sums(tuple(5**j for j in range(depth))))
    catalogues.extend(((0, 2, 9, 31, 80), (-50, -3, 4, 18, 101, 400)))

    for values in catalogues:
        assert len(values) == len(set(values))
        count = len(values)
        differences = Counter(left - right for left in values for right in values)
        assert max(differences.values()) <= count
        for radius in (0, 1, 3, 10):
            near = sum(multiplicity for difference, multiplicity in differences.items() if abs(difference) <= radius)
            assert near <= (2 * radius + 1) * count


def shift_vector(vector: dict[int, Fraction], amount: int) -> dict[int, Fraction]:
    return {index + amount: value for index, value in vector.items()}


def dict_inner(left: dict[int, Fraction], right: dict[int, Fraction]) -> Fraction:
    return sum((value * right.get(index, Fraction(0)) for index, value in left.items()), Fraction(0))


def check_bilateral_shift_shadow() -> None:
    # The bilateral shift is a mixing unitary.  This finitely supported
    # vector has correlations supported on {-1,0,1}.
    vector = {0: Fraction(1), 1: Fraction(-1)}
    norm_squared = dict_inner(vector, vector)
    assert norm_squared == 2
    correlations = {n: dict_inner(shift_vector(vector, n), vector) for n in range(-5, 6)}
    assert correlations[0] == 2
    assert correlations[-1] == correlations[1] == -1
    assert all(correlations[n] == 0 for n in range(-5, 6) if abs(n) > 1)

    previous_bound = None
    for depth in range(1, 9):
        values = subset_sums(tuple(3**j for j in range(depth)))
        count = len(values)
        average: dict[int, Fraction] = defaultdict(Fraction)
        for amount in values:
            for index, value in shift_vector(vector, amount).items():
                average[index] += value / count
        direct = dict_inner(dict(average), dict(average))
        correlation_formula = sum(
            (dict_inner(shift_vector(vector, left - right), vector) for left in values for right in values),
            Fraction(0),
        ) / (count * count)
        assert direct == correlation_formula
        bound = Fraction(3 * norm_squared, count)  # omega(1)=0
        assert direct <= bound
        if previous_bound is not None:
            assert bound < previous_bound
        previous_bound = bound
    assert previous_bound == Fraction(3, 128)


def check_vanishing_residual_selection() -> None:
    # A Cesaro limit E need not be zero to yield arbitrarily late terms below
    # E+epsilon.  This exact model approaches E from above.
    energy = Fraction(7, 100)
    for lower_bound in (1, 10, 1_000):
        epsilon = Fraction(1, 10_000)
        candidate = max(lower_bound, 10_000) + 1
        value = energy + Fraction(1, candidate + 1)
        assert candidate > lower_bound
        assert value <= energy + epsilon

    # On every finite block at least one constituent is no larger than the
    # block average, the finite selection step behind Proposition 6.1.
    for block in (
        (Fraction(1), Fraction(2), Fraction(3)),
        (Fraction(7, 10), Fraction(1, 10), Fraction(4, 10)),
    ):
        average = sum(block, Fraction(0)) / len(block)
        assert min(block) <= average


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "complete crossed residual is a source-tensor variance",
        "r_d^fac=||s_d-e s_d||",
        "actual r-794 normalization",
        "hadamard product",
        "r_d^fac=2||u_d||_2^2+||t_d||_2^2",
        "36-16=20",
        "45/2-16=13/2",
        "symmetrized source-tensor orbit formula",
        "at most `n` representations",
        "(2l+1)/n",
        "uniformly over all distinct `n`-point sets",
        "literal ternary packet",
        "proposition 6.1 (vanishing-residual adaptive closure)",
        "e_d^inv=r_d^fac+o(1)",
        "does not say that their prescribed next digit is a good physical constituent",
        "centered same-row interchange",
        "marked-scalar persistence/adaptive-continuation",
        "no universal multiple-mixing theorem",
        "no graph-origin counterexample is claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "centered same-row interchange -> e_d^inv=r_d^fac+o(1); proved",
        "adaptive good-spacer choice -> retains the upstream marked scalar; proved",
        "complete crossed-partition identity at every finite depth -> required for the adaptive asymptotic route; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_complete_gram_stresses()
    check_swap_sector_decomposition()
    check_distinct_difference_bound()
    check_bilateral_shift_shadow()
    check_vanishing_residual_selection()
    check_report_scope()
    print("R799 crossed-partition Gram-variance checks: PASS")
    print("Scope: crossed residual decays post-interchange; interchange/persistence remain OPEN")


if __name__ == "__main__":
    main()

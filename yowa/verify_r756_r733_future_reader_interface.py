#!/usr/bin/env python3
"""Exact stress checks and scope guards for the R-733/R-756 interface."""

from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
MEMO = HERE / "r756_r733_future_reader_interface.md"


def majority(x: tuple[int, ...]) -> int:
    assert len(x) % 2 == 1
    return 1 if sum(x) > 0 else -1


def expected_abs_sum(n: int) -> Fraction:
    return sum(
        Fraction(comb(n, k) * abs(2 * k - n), 2**n)
        for k in range(n + 1)
    )


def walsh_coefficient(n: int, degree: int) -> Fraction:
    """Coefficient of one fixed degree-`degree` Walsh character."""

    total = 0
    for x in product((-1, 1), repeat=n):
        character = 1
        for value in x[:degree]:
            character *= value
        total += majority(x) * character
    return Fraction(total, 2**n)


def check_binary_rank_outer_bounds_and_majority_kernel() -> None:
    """Audit all finite-label quantities and the deleted majority scalar."""

    for n in (3, 5, 7, 9):
        states = list(product((-1, 1), repeat=n))
        plus = sum(majority(x) == 1 for x in states)
        minus = len(states) - plus
        assert plus == minus == 2 ** (n - 1)

        # The binary sigma-field has the two-dimensional range span{1,L}.
        operator_rank = 2
        atom_mass = Fraction(1, 2)
        atom_weight = 1 / atom_mass
        normalized_indicator_sup_squared = 1 / atom_mass
        assert operator_rank == 2
        assert atom_weight == 2
        assert normalized_indicator_sup_squared == 2

        eabs = expected_abs_sum(n)
        beta = eabs / n
        c2 = eabs * eabs / n
        gamma = c2 * Fraction(n - 1, n)

        # N(N-1) ordered off-word terms, with the overall 1/N factor.
        offword = Fraction(n * (n - 1), n) * beta * beta
        assert offword == gamma
        assert gamma > 0


def check_global_cell_complexity() -> None:
    """Binary operator rank does not bound Walsh support or coefficient l1."""

    previous_degree_one_l1 = Fraction(0)
    for n in (3, 5, 7, 9, 11):
        singleton = walsh_coefficient(n, 1)
        expected_singleton = Fraction(comb(n - 1, (n - 1) // 2), 2 ** (n - 1))
        assert singleton == expected_singleton

        degree_one_l1 = n * abs(singleton)
        assert degree_one_l1 > previous_degree_one_l1
        previous_degree_one_l1 = degree_one_l1

        top = walsh_coefficient(n, n)
        expected_top = ((-1) ** ((n - 1) // 2)) * expected_singleton
        assert top == expected_top
        assert top != 0

        # Odd degrees are all nonzero in the tested exact majority models;
        # even degrees vanish by sign symmetry.
        for degree in range(n + 1):
            coefficient = walsh_coefficient(n, degree)
            if degree % 2 == 0:
                assert coefficient == 0
            else:
                assert coefficient != 0


def check_fixed_reader_vs_moving_reader_quantifiers() -> None:
    """The delta kernel has pointwise tails zero but a positive moving sup."""

    gamma = Fraction(7, 13)
    size = 25

    def e(label_index: int, payload_index: int) -> Fraction:
        return gamma if label_index == payload_index else Fraction(0)

    # For each fixed reader j, every sufficiently remote payload has zero
    # response.  The diagonal reader chosen with the payload stays positive.
    for j in range(size):
        assert all(e(j, k) == 0 for k in range(j + 1, size))
    assert all(e(k, k) == gamma for k in range(size))

    diagonal_average = sum((e(j, j) for j in range(size)), Fraction(0)) / size
    rectangular_average = sum(
        (e(j, k) for j in range(size) for k in range(size)), Fraction(0)
    ) / (size * size)
    assert diagonal_average == gamma
    assert rectangular_average == gamma / size

    # Abstract reader Gram: distinct Bernoulli block labels are orthogonal.
    # If ||y_j||^2=gamma, then ||y_j-y_k||^2=2 gamma.
    assert 2 * gamma > 0


def check_summable_error_bookkeeping() -> None:
    """Audit only the numerical ledger of the conditional sufficient route."""

    errors = [Fraction(1, 2 ** (k + 4)) for k in range(1, 40)]
    assert sum(errors, Fraction(0)) < Fraction(1, 16)
    for k in range(len(errors)):
        tail = sum(errors[k:], Fraction(0))
        assert tail >= errors[k]
        if k + 1 < len(errors):
            assert tail > sum(errors[k + 1 :], Fraction(0))


def check_scope_guards() -> None:
    text = MEMO.read_text(encoding="utf-8")
    required = (
        "does **not** imply the\nfuture-reader modulus",
        "bounded two-cell projective rank K",
        "bounded global rank(P_d)<=m",
        "coefficient `ell1` mass",
        "Factor `L-infinity`",
        "Address weights and normalization",
        "Chronology and prefix/suffix order",
        "canonical flat physical sum",
        "active ordinary row parameter",
        "rank(P_d)<=m",
        "p_(d,gamma)^(-1)<=delta^(-1)",
        "binary finite-label stress",
        "pairwise\northogonal",
        "not relatively compact in `L2`",
        "sqrt(2N/pi)",
        "not a summable projective defect",
        "convenient sufficient additional input",
        "No necessity of either route is claimed",
        "two-arm summable future-reader modulus",
        "alternative sufficient hypothesis",
        "proved equivalent of (5.2)--(5.3)",
        "A_(k+1)^sharp-A_k^sharp",
        "prescribing their total below the retained\nR-749 lower frame",
        "finite\nsimultaneous positive response",
        "uniform natural-prefix\ntightness",
        "determining control + simultaneous response + tightness",
        "genuine same-`T` endpoint provenance",
        "uniform positive endpoint means + summable TV prefix extension",
        "SUFFICIENT, OPEN INPUT",
        "No same-`T` endpoint is reidentified",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "R-733 completed-depth local-payload uniformity\n  -> R-756 future-reader modulus;                    PROVED",
        "Endpoint fusion / CEPM / DER; PROVED",
        "The minimal additional input",
        "The minimal local WOT",
        "Equivalently, one may ask directly",
        "twofold mixing implies mixing of all orders",
        "Rokhlin theorem is proved",
        "counterexample to multiple mixing is constructed",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_binary_rank_outer_bounds_and_majority_kernel()
    check_global_cell_complexity()
    check_fixed_reader_vs_moving_reader_quantifiers()
    check_summable_error_bookkeeping()
    check_scope_guards()
    print("R-756 R-733/future-reader interface audit: PASS")


if __name__ == "__main__":
    main()

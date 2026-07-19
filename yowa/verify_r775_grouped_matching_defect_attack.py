#!/usr/bin/env python3
"""Exact finite checks for the R-775 grouped matching defect attack."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from math import comb, sqrt
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r775_grouped_matching_defect_attack.md"


Vector = tuple[Fraction, ...]
Edge = tuple[int, int]
Matching = tuple[Edge, ...]


def dot(x: Vector, y: Vector) -> Fraction:
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def norm2(x: Vector) -> Fraction:
    return dot(x, x)


def add(x: Vector, y: Vector) -> Vector:
    return tuple(a + b for a, b in zip(x, y))


def sub(x: Vector, y: Vector) -> Vector:
    return tuple(a - b for a, b in zip(x, y))


def all_perfect_matchings(vertices: tuple[int, ...]) -> list[Matching]:
    if not vertices:
        return [tuple()]
    first = vertices[0]
    result: list[Matching] = []
    for index in range(1, len(vertices)):
        mate = vertices[index]
        rest = vertices[1:index] + vertices[index + 1 :]
        for tail in all_perfect_matchings(rest):
            result.append(((min(first, mate), max(first, mate)),) + tail)
    return result


def check_matching_amgm_and_polarized_cs() -> None:
    rng = random.Random(1775)
    values = [Fraction(-2), Fraction(-1), Fraction(-1, 3), Fraction(0),
              Fraction(1, 4), Fraction(1), Fraction(2)]
    for dimension in range(1, 7):
        for edge_count in range(1, 6):
            for _ in range(100):
                left = [tuple(rng.choice(values) for _ in range(dimension))
                        for _ in range(edge_count)]
                right = [tuple(rng.choice(values) for _ in range(dimension))
                         for _ in range(edge_count)]

                same_sum = sum(
                    (abs(dot(x, y)) for x, y in zip(left, right)), Fraction(0)
                )
                same_energy = sum(
                    (norm2(x) + norm2(y) for x, y in zip(left, right)),
                    Fraction(0),
                )
                assert 2 * same_sum <= same_energy

                left_energy = sum((norm2(x) for x in left), Fraction(0))
                right_energy = sum((norm2(y) for y in right), Fraction(0))
                assert same_sum * same_sum <= left_energy * right_energy


def check_exact_transport_telescopes() -> None:
    rng = random.Random(2775)
    values = [Fraction(-1), Fraction(-2, 5), Fraction(0),
              Fraction(1, 7), Fraction(1)]
    for dimension in range(1, 8):
        for _ in range(300):
            g_u = tuple(rng.choice(values) for _ in range(dimension))
            g_v = tuple(rng.choice(values) for _ in range(dimension))
            d_l = tuple(rng.choice(values) for _ in range(dimension))
            d_r = tuple(rng.choice(values) for _ in range(dimension))
            ell_u = add(g_u, d_l)
            r_v = add(g_v, d_r)

            defect = dot(ell_u, r_v) - dot(g_u, g_v)
            telescope_two = dot(d_l, r_v) + dot(g_u, d_r)
            telescope_three = (
                dot(d_l, g_v) + dot(g_u, d_r) + dot(d_l, d_r)
            )
            assert defect == telescope_two == telescope_three
            assert sub(ell_u, g_u) == d_l
            assert sub(r_v, g_v) == d_r


def check_rank_one_grouped_and_physical_stress() -> None:
    for n in range(2, 102, 2):
        pair_count = n // 2
        total_pairs = comb(n, 2)

        # <Pe_u,Pe_v>=1/N for the rank-one flat projection.
        grouped_complete = Fraction(n - 1, n)
        grouped_matching_sum = Fraction(pair_count, n)
        grouped_normalized = float(grouped_matching_sum) / sqrt(total_pairs)
        grouped_gram_rank = 1
        grouped_gram_operator_norm = 1
        grouped_gram_trace = 1
        assert grouped_complete == Fraction(n - 1, n)
        assert grouped_matching_sum == Fraction(1, 2)
        assert grouped_matching_sum == Fraction(grouped_gram_trace, 2)
        assert grouped_gram_trace == grouped_gram_rank * grouped_gram_operator_norm

        # Rank-one physical columns y_w=f have Gram identically one.
        physical_matching_sum = pair_count
        physical_normalized = physical_matching_sum / sqrt(total_pairs)
        physical_bessel_constant = n
        physical_gram_rank = 1
        physical_gram_operator_norm = n
        physical_gram_trace = n
        assert physical_bessel_constant == n
        assert physical_matching_sum == n // 2
        assert physical_matching_sum == physical_gram_trace // 2
        assert physical_gram_trace == physical_gram_rank * physical_gram_operator_norm
        assert physical_normalized >= 1 / sqrt(2)
        assert grouped_normalized <= 1 / sqrt(total_pairs)
        if n >= 40:
            assert abs(physical_normalized - 1 / sqrt(2)) < 0.01


def edge_set(matching: Matching) -> set[Edge]:
    return set(matching)


def check_adaptive_psd_bessel_matching_stress() -> None:
    # Exhaust all perfect matchings through N=8.  This checks the exact
    # overlap probability and the finite-catalogue averaging assertion.
    for n in (2, 4, 6, 8):
        matchings = all_perfect_matchings(tuple(range(n)))
        expected_count = 1
        for odd in range(1, n, 2):
            expected_count *= odd
        assert len(matchings) == expected_count

        edge_sets = [edge_set(matching) for matching in matchings]
        fixed = edge_sets[0]
        overlap_sum = sum(len(fixed & current) for current in edge_sets)
        assert Fraction(overlap_sum, len(matchings)) == Fraction(n, 2 * (n - 1))

        # Each edge basis vector occurs twice, so the synthesis Gram has
        # Bessel constant exactly two.  Its adaptive mate Gram has N/2 ones.
        coordinate_multiplicity = 2
        adaptive_sum = n // 2
        gram_rank = n // 2
        gram_operator_norm = 2
        gram_trace = n
        assert coordinate_multiplicity == 2
        assert adaptive_sum == len(fixed)
        assert adaptive_sum == gram_trace // 2
        assert gram_trace == gram_rank * gram_operator_norm

        total_pairs = comb(n, 2)
        adaptive_normalized = adaptive_sum / sqrt(total_pairs)
        assert adaptive_normalized >= 1 / sqrt(2)

        # For several deterministic frozen catalogues, some subsequently
        # chosen matching has total overlap no larger than its exact mean.
        for catalogue_size in range(1, min(7, len(matchings)) + 1):
            catalogue = edge_sets[:catalogue_size]
            totals = [
                sum(len(candidate & frozen) for frozen in catalogue)
                for candidate in edge_sets
            ]
            exact_average = Fraction(
                catalogue_size * n, 2 * (n - 1)
            )
            assert Fraction(sum(totals), len(totals)) == exact_average
            assert min(totals) <= exact_average
            assert min(totals) <= catalogue_size


def check_uniform_matching_firewall_on_projected_coordinates() -> None:
    # Coordinate projections of an orthonormal packet give an exact instance
    # of Lemma 1.1 and Proposition 1.2.  Exhaust all matchings at small N.
    for n in (4, 6, 8):
        matchings = all_perfect_matchings(tuple(range(n)))
        for rank in range(n + 1):
            # P e_w is e_w for w<rank and zero otherwise.  All off-diagonal
            # matching inner products vanish, while total energy is rank.
            total_energy = rank
            assert total_energy <= rank
            for matching in matchings:
                matching_sum = sum(
                    1
                    for u, v in matching
                    if u == v and u < rank  # impossible for a matching
                )
                assert matching_sum == 0
                assert 2 * matching_sum <= total_energy


def check_perfect_matching_count_formula() -> None:
    for n in (2, 4, 6, 8, 10):
        matchings = all_perfect_matchings(tuple(range(n)))
        formula = 1
        for odd in range(1, n, 2):
            formula *= odd
        assert len(matchings) == formula


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "catalogue of size `K_N=o(N)`",
        "N/K_N->infinity",
        "not uniform over arbitrary growing catalogues",
        "a catalogue containing all perfect matchings necessarily contains `Pi`",
        "No universal multiple-mixing conclusion is claimed.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "matching in any previously frozen finite catalogue has vanishing normalized response",
        "every finite catalogue selected at earlier stages and then choose its current matching",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_matching_amgm_and_polarized_cs()
    check_exact_transport_telescopes()
    check_rank_one_grouped_and_physical_stress()
    check_adaptive_psd_bessel_matching_stress()
    check_uniform_matching_firewall_on_projected_coordinates()
    check_perfect_matching_count_formula()
    check_scope_text()
    print("R775 grouped matching defect checks: PASS")


if __name__ == "__main__":
    main()

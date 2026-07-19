#!/usr/bin/env python3
"""Finite checks for R-760G sliding-window endpoint fusion.

The checker audits canonical-face attenuation, a finite majority decoder,
the actual flat-flag Gram/tail identities, blocking, reversal, finite-state
versus natural-prefix tightness, the level-sorting loophole, and the logical
gap between a nodewise best suffix and simultaneous old-response fusion.  It
edits no files.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations, product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r760_sliding_window_fusion_firewall.md"


def check_canonical_face_transport() -> None:
    # The depth-k canonical face contains r^k of r^n orthogonal word
    # directions.  The projection energy and every later/current ratio are
    # therefore exact rational powers of r.
    for r in range(2, 9):
        q_squared = Fraction(7, 5)
        for n in range(1, 11):
            for k in range(n + 1):
                support_ratio = Fraction(r**k, r**n)
                energy = support_ratio * q_squared
                assert energy == q_squared / r ** (n - k)

        for current in range(1, 9):
            for k in range(current + 1):
                base = Fraction(11, 13)
                current_energy = base / r ** (current - k)
                for later in range(current, 11):
                    old_energy = base / r ** (later - k)
                    assert old_energy == current_energy / r ** (later - current)

                # On an unbounded later-depth sequence the infimum is zero,
                # so the supremal one-sided loss equals the current energy.
                finite_losses = [
                    current_energy - base / r ** (later - k)
                    for later in range(current, current + 20)
                ]
                assert all(loss >= 0 for loss in finite_losses)
                assert finite_losses[-1] < current_energy
                assert current_energy - finite_losses[-1] < Fraction(1, r**18)

    # A fixed positive threshold forces a bounded depth deficit.
    r = 5
    threshold = Fraction(1, 125)
    allowed = [gap for gap in range(15) if Fraction(1, r**gap) >= threshold]
    assert allowed == [0, 1, 2, 3]


def expected_abs_rademacher_sum(number: int) -> Fraction:
    return sum(
        (Fraction(comb(number, plus), 2**number) * abs(2 * plus - number)
         for plus in range(number + 1)),
        Fraction(0),
    )


def check_binary_majority_window() -> None:
    # On N=r^k independent signs, L=sgn(S_N) is binary for odd r.  Its base
    # conditional energy is (E|S_N|)^2/N >=1/3, while every added hierarchy
    # level multiplies that energy by exactly 1/r.
    for r in (3, 5):
        for k in range(1, 5):
            number = r**k
            assert number % 2 == 1
            e_abs = expected_abs_rademacher_sum(number)
            base_energy = e_abs * e_abs / number
            assert base_energy >= Fraction(1, 3)
            for lag in range(5):
                current = base_energy / r**lag
                for future in range(6):
                    later = current / r**future
                    assert later == base_energy / r ** (lag + future)


def gram(rho: Fraction, left: int, right: int) -> Fraction:
    return rho ** abs(left - right)


def check_flat_flag_gram_rank_and_tail() -> None:
    # Choose r=4 so rho=r^{-1/2}=1/2 and every Gram calculation is exact.
    rho = Fraction(1, 2)
    row_bound = (1 + rho) / (1 - rho)
    assert row_bound == 3

    for depth in range(1, 30):
        for row in range(depth):
            row_sum = sum((gram(rho, row, col) for col in range(depth)), Fraction(0))
            assert row_sum <= row_bound

    # Innovations f_n-rho f_(n-1) are mutually orthogonal and have squared
    # norm 1-rho^2.  This directly audits the Toeplitz flag structure.
    for n in range(1, 12):
        norm = (
            gram(rho, n, n)
            - 2 * rho * gram(rho, n, n - 1)
            + rho * rho * gram(rho, n - 1, n - 1)
        )
        assert norm == 1 - rho * rho
        for m in range(1, n):
            inner = (
                gram(rho, n, m)
                - rho * gram(rho, n - 1, m)
                - rho * gram(rho, n, m - 1)
                + rho * rho * gram(rho, n - 1, m - 1)
            )
            assert inner == 0

    # Projection of old f_j onto span{f_N,f_(N+1),...} is rho^(N-j) f_N.
    for old in range(0, 8):
        for start in range(old + 1, 12):
            coefficient = rho ** (start - old)
            for future in range(start, 16):
                residual_inner = (
                    gram(rho, old, future)
                    - coefficient * gram(rho, start, future)
                )
                assert residual_inner == 0
            projection_squared = coefficient * coefficient
            assert projection_squared == Fraction(1, 4 ** (start - old))

    # Coordinate-subspace instances of the finite-rank trace bound in the
    # explicit common leaf basis.  A rank-M coordinate projection sees
    # |C cap S_k|/r^k of f_k.
    r = 4
    final_depth = 5
    leaves = tuple(product(range(r), repeat=final_depth))
    test_coordinate_sets = (
        set(leaves[:1]),
        set(leaves[:3]),
        set(leaves[::37]),
    )
    for coordinates in test_coordinate_sets:
        total = Fraction(0)
        for k in range(1, final_depth + 1):
            support = {
                leaf for leaf in leaves
                if all(digit == 0 for digit in leaf[k:])
            }
            total += Fraction(len(coordinates & support), r**k)
        assert total <= len(coordinates) * row_bound


def check_block_attenuation() -> None:
    for r in range(2, 8):
        for block in range(1, 6):
            super_arity = r**block
            for future_blocks in range(7):
                energy_ratio = Fraction(1, super_arity**future_blocks)
                assert energy_ratio == Fraction(1, r ** (block * future_blocks))

        # Variable blocks depend only on the total intervening physical depth.
        block_sizes = (1, 3, 2, 4)
        product_ratio = Fraction(1)
        for size in block_sizes:
            product_ratio /= r**size
        assert product_ratio == Fraction(1, r ** sum(block_sizes))


def check_reversal_prefix_noncommutation() -> None:
    def prefix(values):
        return values[:-1]

    def reverse(values):
        return values[::-1]

    for depth in range(2, 7):
        witness = tuple(range(depth + 1))
        left = reverse(prefix(witness))
        right = prefix(reverse(witness))
        assert left != right
        assert left == tuple(range(depth - 1, -1, -1))
        assert right == tuple(range(depth, 0, -1))


def check_finite_state_does_not_tighten_natural_indices() -> None:
    # The finite state is compact automatically while the physical point
    # masses escape in every state fibre.
    number_states = 3
    for cutoff in range(1, 100):
        finite_physical_set = set(range(cutoff))
        for state in range(number_states):
            late_points = [n for n in range(cutoff + 10, cutoff + 100) if n % number_states == state]
            assert late_points
            assert all(point not in finite_physical_set for point in late_points)

    # If finite fibre sets capture all but epsilon uniformly, their union is
    # a finite physical tightness set; verify the exact finite-union identity.
    fibres = {state: {state, state + number_states} for state in range(number_states)}
    union = set().union(*fibres.values())
    for point in range(20):
        in_union = point in union
        in_its_fibre_set = point in fibres[point % number_states]
        assert in_union == in_its_fibre_set


def flat_time_multiset(levels: tuple[int, ...], r: int, base: int) -> tuple[int, ...]:
    return tuple(sorted(
        sum(digit * base**level for digit, level in zip(word, levels))
        for word in product(range(r), repeat=len(levels))
    ))


def check_level_permutation_and_sorting_loophole() -> None:
    # The current finite flat is exactly invariant under simultaneous level
    # permutation because its word-time multiset is unchanged.
    r = 3
    base = 11
    for levels in ((0, 2, 5), (1, 4, 6, 8)):
        target = flat_time_multiset(levels, r, base)
        for permuted in permutations(levels):
            assert flat_time_multiset(permuted, r, base) == target

    # Sorting and natural prefix do not commute in general.
    values = (5, 1, 4)
    left = tuple(sorted(values))[:-1]
    right = tuple(sorted(values[:-1]))
    assert left == (1, 4)
    assert right == (1, 5)
    assert left != right

    # Exhaustively: with distinct values, append-then-sort commutes with the
    # old prefix exactly when the appended value is the largest.
    for depth in range(1, 7):
        for values in permutations(range(depth + 1)):
            left = tuple(sorted(values))[:-1]
            right = tuple(sorted(values[:-1]))
            commutes = left == right
            assert commutes == (values[-1] == max(values))

    # Symmetry within a chosen old subset does not allow replacement by the
    # smallest current subset.
    current = (9, 2, 7, 4)
    designated_old_pair = current[:2]
    sorted_old_pair = tuple(sorted(current))[:2]

    def symmetric_old_response(pair):
        return pair[0] + pair[1]

    assert symmetric_old_response(designated_old_pair) == 11
    assert symmetric_old_response(sorted_old_pair) == 6

    # Sorting a cofinally rebuilt block leaves its minimum cofinal.
    for stage in range(1, 30):
        block = tuple(range(100 * stage, 100 * stage + 10))
        assert min(sorted(block)) >= 100 * stage


def check_r749_chronology_arithmetic() -> None:
    # Positive response forces k>=d-C, whereas previsibility at b1<->a2
    # forces k<=1.  They are incompatible for every d>C+1.
    for constant in range(0, 8):
        for depth in range(constant + 2, constant + 20):
            minimum_prefix = depth - constant
            assert minimum_prefix >= 2
            assert not (minimum_prefix <= 1)


def check_best_suffix_is_only_a_diagnostic() -> None:
    # Countably branching tree firewall from (6.4).  At level d the current
    # response H_d is one only at the vertex whose first child is d.  Thus
    # every level has a perfect suffix maximizer, while no fixed branch is
    # positive at more than one level and every fresh maximizer erases all
    # previously frozen response coordinates.
    def response(depth: int, first_child: int) -> int:
        return int(first_child == depth)

    for depth in range(1, 40):
        current_candidates = range(1, depth + 10)
        assert max(response(depth, child) for child in current_candidates) == 1

        positive_child = depth
        assert response(depth, positive_child) == 1
        for old_depth in range(1, depth):
            assert response(old_depth, positive_child) == 0
            assert response(old_depth, old_depth) == 1
            one_sided_loss = (
                response(old_depth, old_depth)
                - response(old_depth, positive_child)
            )
            assert one_sided_loss == 1

    # A branch chooses its first child once.  Its response sequence has
    # exactly one positive term and is eventually zero.
    for fixed_child in range(1, 30):
        values = [response(depth, fixed_child) for depth in range(1, 60)]
        assert sum(values) == 1
        assert not any(values[fixed_child:])

    # The positive point masses have first coordinates 1,2,... and so escape
    # every fixed finite natural-prefix set.
    for cutoff in range(1, 30):
        later_positive_children = range(cutoff + 1, cutoff + 20)
        assert all(child > cutoff for child in later_positive_children)


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "Proposition 1.1 (old-window transport)",
        "a_(n,j)=r^(-(d_n-d_j))a_(j,j)",
        "ell_j^win",
        "=a_(j,j)",
        "actual flat-flag Gram matrix",
        "finite-rank flag bound",
        "finite-state fibre criterion",
        "Finite reversal is not a natural-prefix automorphism",
        "The linear tail is zero",
        "Fixed or variable blocks do not stop attenuation",
        "sorting does preserve the **current** scalar",
        "does not replace that set by a different",
        "precisely when the appended pair is no earlier",
        "fixed old natural prefix",
        "NECESSARY DIAGNOSTIC ONLY",
        "Condition (6.3) is necessary, but it is not sufficient",
        "H_d(x_(d,m))=1_(m=d)",
        "the one-sided loss is one",
        "preservation of the entire old-response vector",
        "k_d>=d-C",
        "k_d<=1",
        "R-760E simultaneous endpoint rectangles",
        "uniform natural-prefix tightness without response loss; CLOSED NO",
        "actual one-T endpoint laws",
        "OPEN",
        "No multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "uniform natural-prefix tightness without response loss; PROVED",
        "actual one-T endpoint laws\n+ -> one tight positive fixed-prefix conditional extension;  PROVED",
        "sorting independently rebuilt rectangles makes them tight",
        "R-760G proves mixing of all orders",
        "R-760G constructs a graph counterexample",
        "R-760E response triangularity is false",
        "Together with R-760E, (6.3) gives direct DER",
        "bare positive best-suffix limsup after a fixed prefix;  PROVED",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_canonical_face_transport()
    check_binary_majority_window()
    check_flat_flag_gram_rank_and_tail()
    check_block_attenuation()
    check_reversal_prefix_noncommutation()
    check_finite_state_does_not_tighten_natural_indices()
    check_level_permutation_and_sorting_loophole()
    check_r749_chronology_arithmetic()
    check_best_suffix_is_only_a_diagnostic()
    check_report_scope()
    print("R-760G sliding-window fusion checks: PASS")
    print("old-window attenuation and actual flat-flag tail: PASS")
    print("sorting preserves current K_d but not natural old prefixes: PASS")
    print("nodewise best suffix is only a necessary diagnostic: PASS")
    print("verdict: window compactification CLOSED NO softly; joint tight response-vector gate OPEN")


if __name__ == "__main__":
    main()

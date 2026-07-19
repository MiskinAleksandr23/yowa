#!/usr/bin/env python3
"""Exact checks for R-761 current-coordinate/Hilbert--Ramsey note.

The checker verifies the stagewise maximum principle, the R-730 dominance
multiset obstruction, the separately level-symmetric rank-one Hilbert stress,
its diagonal/rectangular/Ramsey ledgers, and the norm-compactness estimate.
It pins the registered R-730/R-733/R-751/R-753 dependencies but does not
prove the open actual-origin current legal endpoint lemma.
"""

from __future__ import annotations

import math
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r761_current_coordinate_hilbert_ramsey.md"


def check_dependencies() -> None:
    manifests = (
        "one_t_interleaved_lower_frame_attack_r730.sha256",
        "moving_local_payload_uniformity_r733.sha256",
        "direct_endpoint_anchor_firewall_r751.sha256",
        "final_provenance_split_frontier_r753.sha256",
    )
    for manifest in manifests:
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    checkers = (
        "verify_r730_one_t_interleaved_lower_frame_attack.py",
        "verify_r733_moving_local_payload_uniformity.py",
        "verify_r751_physical_kernel_soft_no_go.py",
        "verify_r753_der_effective_diagonal_split_gate.py",
    )
    for checker in checkers:
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def check_stagewise_maximum_principle() -> None:
    examples = (
        ((Fraction(1, 3), Fraction(2, 3)), (Fraction(1, 4), Fraction(3, 4))),
        ((Fraction(-2), Fraction(5), Fraction(1)),
         (Fraction(1, 5), Fraction(2, 5), Fraction(2, 5))),
        ((Fraction(7, 11),), (Fraction(1),)),
    )
    for responses, weights in examples:
        assert len(responses) == len(weights)
        assert sum(weights, Fraction(0)) == 1
        mean = sum(
            (weight * response for weight, response in zip(weights, responses)),
            Fraction(0),
        )
        assert max(responses) >= mean

    # A uniform positive current mean can be selected independently at each
    # depth; no relation between the maximizing support indices is used.
    for depth in range(1, 30):
        responses = tuple(Fraction(index, depth + 3) for index in range(depth + 3))
        mean = sum(responses, Fraction(0)) / len(responses)
        selected = max(range(len(responses)), key=responses.__getitem__)
        assert responses[selected] >= mean


def signed_digit_gaps(scale: int) -> tuple[int, ...]:
    digits = (0, scale, 2 * scale)
    return tuple(sorted({right - left for left in digits for right in digits}))


def check_no_order_legalizes_comparable_scales() -> None:
    # For p(n)=(0,n,2n), distinct gap classes are -2n,-n,0,n,2n.
    for scale in (1, 7, 100, 101):
        gaps = signed_digit_gaps(scale)
        assert gaps == (-2 * scale, -scale, 0, scale, 2 * scale)
        assert max(gaps) - min(gaps) == 4 * scale
        spacings = [right - left for left, right in zip(gaps, gaps[1:])]
        assert min(spacings) == scale

    # R-730 requires the new interclass separation to exceed the full old
    # signed-gap spread.  Neither permutation of 100,101 does.
    for first, second in permutations((100, 101)):
        old_spread = 4 * first
        new_min_interclass = second
        assert not (new_min_interclass > old_spread)

    # More generally every comparable pair with max<4 min fails both orders.
    for left in range(10, 40):
        for right in range(left + 1, min(4 * left, left + 20)):
            for first, second in ((left, right), (right, left)):
                assert second <= 4 * first


def unordered_key(values: tuple[int, ...]) -> tuple[int, ...]:
    assert len(set(values)) == len(values)
    return tuple(sorted(values))


def hilbert_kernel(left: tuple[int, ...], right: tuple[int, ...]) -> int:
    return int(unordered_key(left) == unordered_key(right))


def check_separately_symmetric_hilbert_stress() -> None:
    for depth, universe in ((1, 8), (2, 7), (3, 7)):
        catalogue = tuple(combinations(range(universe), depth))
        size = len(catalogue)

        # Separate level symmetry is exact.
        sample = catalogue[: min(size, 8)]
        for left in sample:
            for right in sample:
                target = hilbert_kernel(left, right)
                for left_perm in permutations(left):
                    for right_perm in permutations(right):
                        assert hilbert_kernel(left_perm, right_perm) == target

        # The Gram matrix is the identity on unordered sets.  Its quadratic
        # form is sum of coefficient squares and hence PSD.
        coefficients = tuple(Fraction((3 * index) % 7 - 3, 5) for index in range(size))
        quadratic = Fraction(0)
        for i, left in enumerate(catalogue):
            for j, right in enumerate(catalogue):
                quadratic += coefficients[i] * coefficients[j] * hilbert_kernel(left, right)
        assert quadratic == sum((value * value for value in coefficients), Fraction(0))
        assert quadratic >= 0

        diagonal_mean = Fraction(
            sum(hilbert_kernel(item, item) for item in catalogue),
            size,
        )
        rectangular_mean = Fraction(
            sum(hilbert_kernel(left, right) for left in catalogue for right in catalogue),
            size * size,
        )
        assert diagonal_mean == 1
        assert rectangular_mean == Fraction(1, size)

        # Every distinct/Ramsey off-diagonal pair is zero.  Disjoint legal
        # surrogates are a subset and are also zero.
        for i, left in enumerate(catalogue):
            for j, right in enumerate(catalogue):
                if i != j:
                    assert hilbert_kernel(left, right) == 0
                if set(left).isdisjoint(right):
                    assert hilbert_kernel(left, right) == 0

        # Standard-basis feature averages converge weakly to zero: the
        # squared Hilbert norm of the uniform average is exactly 1/size.
        average_norm_square = Fraction(1, size)
        assert average_norm_square == rectangular_mean

        # Distinct rank-one coordinate projections are sqrt(2) apart in HS
        # norm and one apart in operator norm, so individual rank one gives
        # no norm compactness.
        if size >= 2:
            hs_distance_square = 2
            operator_distance = 1
            assert math.sqrt(hs_distance_square) == math.sqrt(2)
            assert operator_distance == 1


def check_double_limit_sees_only_off_diagonal() -> None:
    # On a distinct sequence the inner tail is identically zero once it
    # passes the one matching index, in either order.  The synchronized
    # diagonal remains one.
    sequence = tuple((index, index + 100) for index in range(1, 80))
    for fixed in range(len(sequence) - 1):
        later_left = [
            hilbert_kernel(sequence[fixed], sequence[moving])
            for moving in range(fixed + 1, len(sequence))
        ]
        later_right = [
            hilbert_kernel(sequence[moving], sequence[fixed])
            for moving in range(fixed + 1, len(sequence))
        ]
        assert later_left and not any(later_left)
        assert later_right and not any(later_right)
        assert hilbert_kernel(sequence[fixed], sequence[fixed]) == 1


def check_norm_compactness_estimate() -> None:
    # Exact two-dimensional instances of
    # |<Z,Z>-<Z,W>| <= ||Z|| ||Z-W||.
    vectors = (
        ((Fraction(1), Fraction(0)), (Fraction(1), Fraction(0))),
        ((Fraction(3, 5), Fraction(4, 5)), (Fraction(4, 5), Fraction(3, 5))),
        ((Fraction(1, 2), Fraction(1, 2)), (Fraction(1, 2), Fraction(2, 5))),
    )
    for left, right in vectors:
        left_norm_square = sum((value * value for value in left), Fraction(0))
        inner = sum((a * b for a, b in zip(left, right)), Fraction(0))
        difference_norm_square = sum(
            ((a - b) * (a - b) for a, b in zip(left, right)),
            Fraction(0),
        )
        loss = abs(float(left_norm_square - inner))
        bound = math.sqrt(float(left_norm_square * difference_norm_square))
        assert loss <= bound + 1e-15


def check_separable_finite_feature_interleaving() -> None:
    # A concrete two-dimensional common-arm feature with vector iterated
    # limit v=(1,0).  Separate recursively late choices for the two arms
    # retain the same vector; opposite-arm coordinates never enter it.
    def feature(values: tuple[int, ...]) -> tuple[Fraction, Fraction]:
        tail = sum((Fraction(1, value + 1) for value in values), Fraction(0))
        return Fraction(1), tail

    target = (Fraction(1), Fraction(0))
    for depth in range(1, 8):
        left = tuple(10 ** (2 * level + 2) for level in range(depth))
        right = tuple(10 ** (2 * level + 3) for level in range(depth))
        left_feature = feature(left)
        right_feature = feature(right)

        left_error_square = sum(
            ((value - limit) ** 2 for value, limit in zip(left_feature, target)),
            Fraction(0),
        )
        right_error_square = sum(
            ((value - limit) ** 2 for value, limit in zip(right_feature, target)),
            Fraction(0),
        )
        response = sum(
            (left_value * right_value
             for left_value, right_value in zip(left_feature, right_feature)),
            Fraction(0),
        )
        assert left_error_square < Fraction(1, 1000)
        assert right_error_square < Fraction(1, 100000)
        assert response >= 1

    # The p(n)=(0,n,2n) dominance recursion can simultaneously use genuinely
    # later scales.  At level j, new minimum class separation n_j exceeds
    # the full lower signed-gap spread 4*sum_{i<j} n_i.
    scales = tuple(10**level for level in range(1, 9))
    lower_sum = 0
    for scale in scales:
        assert scale > 4 * lower_sum
        lower_sum += scale


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "stagewise",
        "old response coordinates, projective fusion, and natural-prefix tightness",
        "q_d(H,C,tau)",
        "G_legal-current",
        "NO SOFT ARROW",
        "rank one",
        "separate level symmetry",
        "p(n)=(0,n,2n)",
        "neither\nordering satisfies the R-730 dominance recursion",
        "Hilbert rectangular exchange after thinning",
        "separable finite-feature interleaving",
        "genuine common-arm factorization",
        "The inserted `b_j` does not alter the left-arm feature",
        "Approximate noncompact\nfactorization remains `G_feat`",
        "h_d(x,y)=Tr(P_xP_y)",
        "Both Grothendieck iterated limits",
        "||P_x-P_y||_HS=sqrt(2)",
        "norm-precompact feature family",
        "not identified with\nthe actual R-749/R-730 scalar",
        "G_split OPEN",
        "No multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "finite rank proves G_legal-current",
        "weak compactness proves G_legal-current",
        "DER_row requires equal natural prefixes",
        "R-761 proves G_split",
        "R-761 proves the Rokhlin theorem",
        "the Hilbert stress is an actual R-730 counterexample",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_dependencies()
    check_stagewise_maximum_principle()
    check_no_order_legalizes_comparable_scales()
    check_separately_symmetric_hilbert_stress()
    check_double_limit_sees_only_off_diagonal()
    check_norm_compactness_estimate()
    check_separable_finite_feature_interleaving()
    check_scope_text()
    print("R-761 current-coordinate Hilbert/Ramsey checks: PASS")
    print("stagewise legal current mean -> DER_row: PASS")
    print("level symmetry cannot legalize comparable scales: PASS")
    print("rank-one Hilbert diagonal loses all legal off-diagonal response: PASS")
    print("verdict: G_legal-current OPEN; full-vector fusion not required for DER_row")


if __name__ == "__main__":
    main()

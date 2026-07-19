#!/usr/bin/env python3
"""Exact checks for R-764 address-template spraying attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r764_address_template_spraying_attack.md"

PINNED = {
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "r754_same_row_rematching_coherence.md":
        "0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71",
    "r758_diagonal_spread.md":
        "49d890aa8395cab9ce210559df1d2ce36c9eb005081513cf8722591ed58980ab",
    "r763_graph_release_spraying_attack.md":
        "1f49bd1dd3a2b5585690d81b0f916dfb742ea92e61ba966d75f1dee0d92f9aae",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    manifests = (
        "moving_local_payload_uniformity_r733.sha256",
        "one_t_interleaved_lower_frame_attack_r730.sha256",
        "same_row_rematching_coherence_r754.sha256",
        "diagonal_spread_r758.sha256",
        "graph_release_spraying_attack_r763.sha256",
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
        "verify_r733_moving_local_payload_uniformity.py",
        "verify_r730_one_t_interleaved_lower_frame_attack.py",
        "verify_r754_same_row_rematching_coherence.py",
        "verify_r758_diagonal_spread.py",
        "verify_r763_graph_release_spraying_attack.py",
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


def positive_gaps(times: tuple[int, ...]) -> set[int]:
    return {
        abs(right - left)
        for index, left in enumerate(times)
        for right in times[index + 1:]
    }


def gap_multiplicities(times: tuple[int, ...]) -> Counter[int]:
    return Counter(
        abs(right - left)
        for index, left in enumerate(times)
        for right in times[index + 1:]
    )


def check_universal_gap_lower_bound() -> None:
    families = (
        tuple(range(8)),
        (0, 1, 4, 10, 30, 100),
        (-20, -3, 0, 8, 9, 41, 100),
        (3, 11, 12, 50, 200),
    )
    for times in families:
        assert len(set(times)) == len(times)
        assert len(positive_gaps(times)) >= len(times) - 1

    # Arithmetic progressions attain the universal N-1 minimum.
    for N in range(2, 40):
        times = tuple(7 + 5 * index for index in range(N))
        assert len(positive_gaps(times)) == N - 1


def legal_base_times(r: int, depth: int, scale: int = 1) -> tuple[int, ...]:
    B = 2 * r + 1
    return tuple(
        scale * sum(word[j] * B**j for j in range(depth))
        for word in product(range(r), repeat=depth)
    )


def check_exact_legal_base_table() -> None:
    for r in (3, 4, 5):
        B = 2 * r + 1
        for depth in range(1, 5):
            times = legal_base_times(r, depth, scale=11)
            N = r**depth
            assert len(times) == N
            assert len(set(times)) == N

            gaps = positive_gaps(times)
            assert len(gaps) == ((2 * r - 1) ** depth - 1) // 2

            multiplicities = gap_multiplicities(times)
            assert max(multiplicities.values()) <= N

            # R-730 dominance at every new level.
            for level in range(1, depth):
                current_class_separation = 11 * B**level
                lower_diameter = (
                    2 * 11 * (r - 1) * sum(B**j for j in range(level))
                )
                assert current_class_separation > lower_diameter

            # Difference-vector multiplicity formula.
            for delta in product(range(-(r - 1), r), repeat=depth):
                expected = 1
                gap = 0
                for level, value in enumerate(delta):
                    expected *= r - abs(value)
                    gap += value * 11 * B**level
                if gap > 0:
                    assert multiplicities[gap] == expected
                elif gap < 0:
                    assert multiplicities[-gap] == expected


def check_r730_flat_capacity() -> None:
    for r, depth in ((3, 3), (4, 3), (5, 2)):
        times = legal_base_times(r, depth)
        N = len(times)
        M = N * (N - 1) // 2
        counts = gap_multiplicities(times)
        assert all(count <= N for count in counts.values())

        ordered_gaps = tuple(sorted(counts, key=lambda gap: counts[gap], reverse=True))
        for Q in range(1, min(20, len(ordered_gaps)) + 1):
            captured = sum(counts[gap] for gap in ordered_gaps[:Q])
            squared_mass = Fraction(captured, M)
            assert squared_mass <= Fraction(2 * Q, N - 1)

            # If alpha^2 exceeds the universal Q-orbit capacity, the exact
            # lower formula alpha^2(N-1)/2 exceeds Q.
            alpha_square = Fraction(2 * Q, N - 1) + Fraction(1, M)
            required = alpha_square * Fraction(N - 1, 2)
            assert required > Q


def canonical_two_point_shape(edge: tuple[int, int]) -> tuple[int, int]:
    left, right = sorted(edge)
    return (0, right - left)


def translate_support(edge: frozenset[int], shift: int) -> frozenset[int]:
    return frozenset(value + shift for value in edge)


def check_bernoulli_orbit_classifier() -> None:
    for r, depth in ((3, 3), (4, 2), (5, 2)):
        times = legal_base_times(r, depth)
        edges = tuple(
            frozenset((left, right))
            for index, left in enumerate(times)
            for right in times[index + 1:]
        )
        shapes = {canonical_two_point_shape(tuple(edge)) for edge in edges}
        assert len(shapes) == len(positive_gaps(times))

        sample = edges[: min(80, len(edges))]
        for left in sample:
            for right in sample:
                same_shape = canonical_two_point_shape(tuple(left)) == canonical_two_point_shape(tuple(right))
                left_root = min(left)
                right_root = min(right)
                is_translate = translate_support(right, left_root - right_root) == left
                assert is_translate == same_shape

        # Distinct Walsh supports label distinct orthogonal characters.
        assert len(set(edges)) == len(edges)


def check_fixed_depth_active_scale_motion() -> None:
    # Freeze r, depth and one nonzero digit gap, but leave the legal scale L
    # cofinal.  After root translation the Walsh supports {0,Lh} are
    # pairwise distinct, hence orthogonal and not norm precompact.
    r = 3
    depth = 3
    base = 2 * r + 1
    left_word = (0, 0, 0)
    right_word = (1, 2, 1)
    unscaled_left = sum(left_word[j] * base**j for j in range(depth))
    unscaled_right = sum(right_word[j] * base**j for j in range(depth))
    h = unscaled_right - unscaled_left
    assert h > 0

    scales = tuple(range(101, 141))
    normalized_supports = tuple(frozenset((0, scale * h)) for scale in scales)
    assert len(set(normalized_supports)) == len(scales)

    # Distinct Walsh characters have Kronecker inner product zero.
    for left_index, left in enumerate(normalized_supports):
        for right_index, right in enumerate(normalized_supports):
            inner_product = int(left == right)
            assert inner_product == int(left_index == right_index)

    # Every scale preserves the same strict balanced-base dominance ratios.
    for scale in scales:
        for level in range(1, depth):
            current = scale * base**level
            lower = 2 * scale * (r - 1) * sum(
                base**j for j in range(level)
            )
            assert current > lower


def normalize_labeled_shape(
    supports: tuple[tuple[int, frozenset[int]], ...]
) -> tuple[tuple[int, tuple[int, ...]], ...]:
    root = min(value for _, support in supports for value in support)
    return tuple(
        (colour, tuple(sorted(value - root for value in support)))
        for colour, support in supports
    )


def check_tail_placement_motion() -> None:
    times = legal_base_times(4, 2)
    # One varying edge on colour zero and one fixed tail edge on colour one.
    tail = frozenset((times[-2], times[-1]))
    shapes_by_internal_gap: dict[int, set[tuple[tuple[int, tuple[int, ...]], ...]]] = {}
    for left_index in range(8):
        for right_index in range(left_index + 1, 12):
            edge = frozenset((times[left_index], times[right_index]))
            gap = abs(times[right_index] - times[left_index])
            shape = normalize_labeled_shape(((0, edge), (1, tail)))
            shapes_by_internal_gap.setdefault(gap, set()).add(shape)

    # Different internal gaps always give different full relative shapes.
    representatives = {
        gap: next(iter(shapes)) for gap, shapes in shapes_by_internal_gap.items()
    }
    assert len(set(representatives.values())) == len(representatives)

    # Even at one repeated internal gap, moving the edge relative to the
    # fixed tail can produce more than one whole-source template.
    assert any(len(shapes) > 1 for shapes in shapes_by_internal_gap.values())


def check_spraying_normalization() -> None:
    for N in (9, 27, 64, 125):
        M = N * (N - 1) // 2
        # Unit edge-flat coefficient is 1/sqrt(M); compare exact squares to
        # avoid irrational arithmetic.  Its ell1 mass squared is M.
        coefficient_square = Fraction(1, M)
        ell1_mass_square = M * M * coefficient_square
        assert ell1_mass_square == M

        for t in (2, 3, 4):
            number_tuples = M**t
            tuple_coefficient_square = Fraction(1, M**t)
            tuple_ell1_mass_square = (
                number_tuples * number_tuples * tuple_coefficient_square
            )
            assert tuple_ell1_mass_square == M**t

    # Group identity in squared/rational bookkeeping: outer masses m_g/M
    # sum to one after convex normalization, while physical unit-flat outer
    # coefficients have total sqrt(M).
    times = legal_base_times(3, 3)
    counts = gap_multiplicities(times)
    M = sum(counts.values())
    assert sum(Fraction(count, M) for count in counts.values()) == 1
    assert sum(counts.values()) == M


def check_fixed_catalogue_bounded_mass_bh() -> None:
    # Verify the near/far estimate for a fixed finite catalogue using the
    # positive-definite mixing kernel rho^|s-t|.
    rho = Fraction(1, 2)
    Q = 3
    for size in (8, 16, 32, 64):
        total_norm_square = Fraction(0)
        for q in range(Q):
            mass = Fraction(q + 1, Q)
            weights = {index: mass / size for index in range(size)}
            delta = max(weights.values())
            K = 3
            near = sum(
                left_weight * right_weight
                for left, left_weight in weights.items()
                for right, right_weight in weights.items()
                if abs(left - right) <= K
            )
            assert near <= (2 * K + 1) * delta * mass
            exact = sum(
                left_weight * right_weight * rho ** abs(left - right)
                for left, left_weight in weights.items()
                for right, right_weight in weights.items()
            )
            assert exact <= near + rho ** (K + 1) * mass * mass
            total_norm_square += exact
        if size >= 32:
            assert total_norm_square < Fraction(1, 2)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "address-template spraying",
        "K_e xi_d=U^(a_e)F_(d,g_e)",
        "D_d:=#{|tau_v-tau_u|:u!=v}>=N-1",
        "ceil[alpha^2(N-1)/2]",
        "D_d=((2r-1)^d-1)/2",
        "f_(d,alpha,e)=F_(d,g_e) U^(-a_e)H_alpha",
        "coefficient `ell1` mass `sqrt(M)`",
        "depth-uniform `O(1)` catalogue",
        "NO SOFT\n                                                                  ARROW",
        "failure of qualitative per-depth row selection;              FALSE",
        "actual active cofinal R-519 response table",
        "whole active cofinal table",
        "Lemma 1.1 (edge orbit normal form)",
        "Lemma 2.1 (universal shape lower bound)",
        "Proposition 3.1 (relative gap is the exact orbit invariant)",
        "The whole active table can move at one fixed depth",
        "F_(d,Lh)=x_0 x_(Lh)",
        "N-2t+1",
        "completed-depth motion",
        "completed-row shape motion",
        "active-table motion",
        "The scalar spraying normalization firewall",
        "sum_g m_g/sqrt(M)=sqrt(M)",
        "G_address-spray",
        "G_active-table",
        "may depend arbitrarily on the frozen depth",
        "Comparison with the rank-one tower column template",
        "arxiv.org/abs/2607.11852",
        "mathnet.ru/eng/sm1042",
        "G_row-release",
        "No result here proves or disproves multiple mixing",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "R-730 proves spraying",
        "R-733 proves feature compactness",
        "R-758 proves template collapse",
        "R-519 is a convex combination of powers",
        "the Bernoulli stress is a bad graph hierarchy",
        "growth of D_d disproves per-depth selection",
        "a depth-uniform catalogue is necessary for stagewise selection",
        "G_active-table is proved",
        "G_active-table is false",
        "G_row-release is proved",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker


def main() -> None:
    check_dependencies()
    check_universal_gap_lower_bound()
    check_exact_legal_base_table()
    check_r730_flat_capacity()
    check_bernoulli_orbit_classifier()
    check_fixed_depth_active_scale_motion()
    check_tail_placement_motion()
    check_spraying_normalization()
    check_fixed_catalogue_bounded_mass_bh()
    check_scope_text()
    print("R-764 address-template spraying checks: PASS")
    print("relative-gap shapes grow at least N-1: PASS")
    print("fixed projective payload != depth-uniform O(1) catalogue: PASS")
    print("per-stage G_active-table / G_address-spray / G_row-release remain OPEN")


if __name__ == "__main__":
    main()

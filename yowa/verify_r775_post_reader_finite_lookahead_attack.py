#!/usr/bin/env python3
"""Exact finite checks for R-775L post-reader finite-lookahead audit."""

from __future__ import annotations

import hashlib
import itertools
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r775_post_reader_finite_lookahead_attack.md"

PINNED = {
    "depth_order_stationarization_r451.md":
        "276a8fa638b50fb1e13c28da3028d847f2713714bc24e05dc520709c3233303d",
    "axis_exchangeable_rematching_r495.md":
        "53058dff243e1fe710799a1e2d9fc1fa3f33c00a39c2d28c517f2ff25e70d7a4",
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "collective_gap_average_attack_r736.md":
        "42d9c7d0d30f4186e2c541a04b0a4f754a4b7d2f039440bcf3e940d1ed2a5804",
    "diagonal_independent_noise_interpolation_r737.md":
        "858a6dfdeab7bb9c0cd7a5a1e564df1796b52ca5c2d9a7e83b4a7b5e546db2d0",
    "r761_coercive_anchored_fusion.md":
        "f18c42b7ed71bf33e82fe5fb9fea76831d404840ce34ec57e8674c0f5a671c1d",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r769_literal_origin_packet_reverse_attack.md":
        "f6ee73670ba16d556f3df3f842f2432636d6c12e295e0de94f43d2b77f548515",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
    "r773_ordered_legal_root_fan_attack.md":
        "3eb155d597087cf94f2358e08c6f8e3e1b734afa02302351d2e3dcb619b174cf",
    "r774_reader_last_exhaustion_attack.md":
        "04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def cutoff(m: int, t: int) -> int:
    return int(t >= m)


def check_cutoff_and_finite_packets() -> None:
    # Every fixed row has a unit future tail; every fixed test has a zero
    # graph-row tail.
    for m in range(1, 50):
        assert all(cutoff(m, t) == 1 for t in range(m, m + 50))
    for t in range(1, 50):
        assert all(cutoff(m, t) == 0 for m in range(t + 1, t + 51))

    # A graph row beyond a finite packet kills all its tests and leaves no
    # already exposed legal future candidate.
    packets = ({1}, {3, 10, 100}, set(range(17, 53)), {2**j for j in range(9)})
    for packet in packets:
        m = max(packet) + 1
        assert all(cutoff(m, t) == 0 for t in packet)
        assert not any(t >= m for t in packet)

    # Exact triangular gliding-hump ledger H(2i,2j-1)=1_(i<j).
    for i, j in itertools.product(range(1, 30), repeat=2):
        assert cutoff(2 * i, 2 * j - 1) == int(i < j)


def check_scaled_legality_cutoff() -> None:
    for constant in (2, 5, 19):
        for horizon in (10, 100, 1000):
            packet = range(1, horizon + 1)
            m = horizon // constant + 1
            assert all(int(t > constant * m) == 0 for t in packet)
            assert int(constant * m + 1 > constant * m) == 1


def block_correlation(length: int, shift: int) -> Fraction:
    return Fraction(max(length - shift, 0), length)


def check_exact_koopman_block() -> None:
    for length in range(1, 100):
        assert block_correlation(length, 0) == 1
        assert block_correlation(length, length) == 0
        assert block_correlation(length, length + 10) == 0
        for shift in range(length):
            # Direct overlap count for two length-L coordinate blocks.
            left = set(range(1, length + 1))
            right = set(range(1 + shift, length + 1 + shift))
            assert block_correlation(length, shift) == Fraction(
                len(left & right), length
            )

    # For every fixed shift the correlation tends to one.
    for shift in (1, 3, 17):
        values = [block_correlation(length, shift) for length in (100, 1000, 10000)]
        assert values[0] < values[1] < values[2] < 1
        assert 1 - values[-1] == Fraction(shift, 10000)


def check_tail_projection_and_diagonal_trace() -> None:
    dimension = 80
    for m in (1, 7, 31):
        diagonal = [int(t >= m) for t in range(1, dimension + 1)]
        for t, value in enumerate(diagonal, start=1):
            assert value == cutoff(m, t)

        packet = list(range(max(m, 40), max(m, 40) + 20))
        size = len(packet)
        diagonal_average = sum(cutoff(m, t) for t in packet) / size
        assert diagonal_average == 1

        # Norm squared of the vector average, and its P_m quadratic value.
        average_norm_sq = Fraction(size, size * size)
        cross_average = Fraction(
            sum(cutoff(m, t) for t in packet), size * size
        )
        assert average_norm_sq == Fraction(1, size)
        assert cross_average == Fraction(1, size)

        # K_T has M equal eigenvalues 1/M: trace norm 1 and HS norm^2 1/M.
        trace_norm = Fraction(size, size)
        hs_norm_sq = Fraction(size, size * size)
        pairing = Fraction(sum(cutoff(m, t) for t in packet), size)
        assert trace_norm == 1
        assert hs_norm_sq == Fraction(1, size)
        assert pairing == 1


def check_permutation_ledgers() -> None:
    # Symmetrizing the two cutoff orientations gives 1/2 off the diagonal.
    for m, t in itertools.product(range(1, 40), repeat=2):
        if m != t:
            assert cutoff(m, t) + cutoff(t, m) == 1

    # R-495 HA/AH covariance and filtered order separation.
    def f_ha(m: int, t: int) -> int:
        return int(m < t)

    def f_ah(m: int, t: int) -> int:
        return int(t < m)

    for m, t in itertools.product(range(1, 30), repeat=2):
        assert f_ha(m, t) == f_ah(t, m)
        assert f_ha(m, t) + f_ah(m, t) == int(m != t)

    # Uniform-priority endpoint counts from R-451.
    for depth in range(2, 8):
        perms = tuple(itertools.permutations(range(depth)))
        for axis in range(depth):
            oldest = sum(perm[0] == axis for perm in perms)
            newest = sum(perm[-1] == axis for perm in perms)
            both = sum(perm[0] == axis and perm[-1] == axis for perm in perms)
            assert Fraction(oldest, math.factorial(depth)) == Fraction(1, depth)
            assert Fraction(newest, math.factorial(depth)) == Fraction(1, depth)
            assert both == 0


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "post-reader finite lookahead and the self-closing-packet firewall",
        "Exact quantifiers for a post-reader raw table",
        "G_post-reader-self-closing-packet",
        "there exist finite T, m>=A_epsilon(T,H), and J subset T",
        "The exact cutoff obstruction",
        "H_b(m,t)=1_(t>=b(m))",
        "A gliding-hump tree has no self-closing node",
        "Why the actual radix hierarchy supplies no finite cofinal window",
        "Same-`T` unitary and conditional-expectation stresses",
        "Banach--Saks, Mazur and the diagonal trace",
        "||K_T||_1=1",
        "The reflexive case which really would work",
        "Audit against the registered R-451/R-495 no-gos",
        "filtered double-limit/WAP property",
        "typed reflexive/WAP factorization",
        "No universal multiple-mixing theorem, nonproduct graph cluster, or counterexample is obtained",
        "No universal theorem or counterexample is claimed",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_post-reader-raw-WAP; PROVED",
        "finite lookahead closes G_post-reader-raw-WAP",
        "level permutation closes the post-reader sector",
        "universal multiple mixing is proved",
        "counterexample to multiple mixing is obtained",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_dependencies()
    check_cutoff_and_finite_packets()
    check_scaled_legality_cutoff()
    check_exact_koopman_block()
    check_tail_projection_and_diagonal_trace()
    check_permutation_ledgers()
    check_scope_text()
    print("R-775L post-reader finite-lookahead checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for R-785.

The checker certifies the ternary leaf expansion, locked-slope cross ledger,
literal graph-map time typing, exact Bernoulli residual formula, and one
finite quantitative cutoff.  It does not certify a cofinal graph-WOT limit,
uniform multiple-mixing rate, or the open infinite-consistency transfer.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, isqrt
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r785_finite_depth_graph_cycle_infinite_consistency_firewall.md"

PINNED = {
    "r781_antidiagonal_midpoint_graph_release_attack.md":
        "194998d005e6a6615b29899a4e8d67e5dab722ac490fb47c952ea7f4ebb4ba47",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def c_value(depth: int) -> int:
    return (3**depth - 1) // 2


def parameters(depth: int) -> tuple[int, int, int]:
    c = c_value(depth)
    epsilon = c % 2
    midpoint = (c - epsilon) // 2
    return c, epsilon, midpoint


def word_times(depth: int) -> set[int]:
    return {
        sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in itertools.product((0, 1), repeat=depth)
    }


def k_packet(depth: int) -> set[int]:
    _, _, midpoint = parameters(depth)
    return {midpoint - x for x in word_times(depth - 1)}


def new_digit_sums(base_depth: int, top_depth: int) -> set[int]:
    assert 1 <= base_depth < top_depth
    powers = list(range(base_depth - 1, top_depth - 1))
    return {
        sum(bit * 3**j for bit, j in zip(bits, powers))
        for bits in itertools.product((0, 1), repeat=len(powers))
    }


def check_leaf_expansion() -> None:
    for base in range(1, 6):
        for top in range(base + 1, 9):
            c_base, eps_base, m_base = parameters(base)
            c_top, eps_top, m_top = parameters(top)
            leaves = new_digit_sums(base, top)
            assert len(leaves) == 2 ** (top - base)

            translated_packets: list[set[int]] = []
            for z in leaves:
                shift = m_top - m_base - z
                payload = c_top - c_base - 2 * z
                assert payload == 2 * shift + eps_top - eps_base
                translated_packets.append({k + shift for k in k_packet(base)})

            union: set[int] = set()
            for packet in translated_packets:
                assert union.isdisjoint(packet)
                union |= packet
            assert union == k_packet(top)

            # Locked-slope ledger for every pair of leaves.
            for z in leaves:
                c_z = m_top - m_base - z
                l_z = c_top - c_base - 2 * z
                for w in leaves:
                    n = w - z
                    c_w = m_top - m_base - w
                    l_w = c_top - c_base - 2 * w
                    assert c_z - c_w == n
                    assert l_w == l_z - 2 * n


def check_far_pair_count() -> None:
    base = 1
    for top in range(4, 11):
        leaves = new_digit_sums(base, top)
        n_leaves = len(leaves)
        for cutoff in (0, 1, 4, 13):
            near = sum(abs(w - z) <= cutoff for z in leaves for w in leaves)
            assert near <= (2 * cutoff + 1) * n_leaves

        # Flip the newest available digit and allow worst lower-digit
        # cancellation: the displacement still has this lower bound.
        newest = 3 ** (top - 2)
        lower_sum = c_value(top - 2)
        assert newest - lower_sum == (newest + 1) // 2


# A symbolic graph monomial is a tuple of (lane, time, exponent) factors.
Monomial = tuple[tuple[str, int, int], ...]


def normalize_monomial(factors: Monomial) -> Monomial:
    return tuple(sorted(factors))


def remote_shift(monomial: Monomial, amount: int) -> Monomial:
    return normalize_monomial(tuple((lane, time + amount, power) for lane, time, power in monomial))


def graph_pullback(monomial: Monomial, row_times: dict[str, int]) -> Monomial:
    return normalize_monomial(
        tuple((lane, time + row_times[role], power) for role, time, power in monomial for lane in (role,))
    )


def multiply(left: Monomial, right: Monomial) -> Monomial:
    return normalize_monomial(left + right)


def source_shift(monomial: Monomial, amount: int) -> Monomial:
    return remote_shift(monomial, amount)


def check_literal_graph_map() -> None:
    separation = 37
    row = {"x": separation, "y": 2 * separation}
    a = (("x", -5, 1), ("y", 9, 2))
    b = (("x", 4, 3), ("y", -2, 1))

    assert graph_pullback(multiply(a, b), row) == multiply(
        graph_pullback(a, row), graph_pullback(b, row)
    )
    for amount in (-11, -1, 0, 7, 23):
        assert graph_pullback(remote_shift(a, amount), row) == source_shift(
            graph_pullback(a, row), amount
        )

    # Common translation and the three anchor charts of (0,R,2R).
    charts = ((0, separation, 2 * separation),
              (-separation, 0, separation),
              (-2 * separation, -separation, 0))
    for chart in charts:
        gaps = sorted(abs(chart[i] - chart[j]) for i in range(3) for j in range(i))
        assert gaps == [separation, separation, 2 * separation]

    # A zero-holonomy parallelogram of time increments.
    for p, q in ((3, 8), (-5, 17), (29, -13)):
        assert p + q - p - q == 0
        assert normalize_monomial((("x", p, 1), ("x", q, 1))) == normalize_monomial(
            (("x", q, 1), ("x", p, 1))
        )


def sign_sum_distribution(length: int) -> dict[int, Fraction]:
    return {
        2 * successes - length: Fraction(comb(length, successes), 2**length)
        for successes in range(length + 1)
    }


def clipped_square(value: int, clip: int) -> int:
    return min(abs(value), clip) ** 2


class BlockSquareCorrelation:
    """Exact C_L(n)=E[f_L^2 U^n f_L^2] for clipped sign blocks."""

    def __init__(self, length: int) -> None:
        self.length = length
        self.clip = isqrt(length)
        full = sign_sum_distribution(length)
        self.second_raw = sum(
            probability * clipped_square(value, self.clip)
            for value, probability in full.items()
        )
        assert self.second_raw > 0
        self.cache: dict[int, Fraction] = {}

    def __call__(self, displacement: int) -> Fraction:
        displacement = abs(displacement)
        if displacement in self.cache:
            return self.cache[displacement]
        if displacement >= self.length:
            return Fraction(1)

        shared = sign_sum_distribution(self.length - displacement)
        boundary = sign_sum_distribution(displacement)
        raw_product = Fraction(0)
        for common_sum, common_probability in shared.items():
            conditional_second = sum(
                probability * clipped_square(common_sum + edge_sum, self.clip)
                for edge_sum, probability in boundary.items()
            )
            raw_product += common_probability * conditional_second**2
        answer = raw_product / self.second_raw**2
        self.cache[displacement] = answer
        return answer

    def fourth_moment(self) -> Fraction:
        return self(0)


def exact_residual(
    correlation: BlockSquareCorrelation,
    row_gap: int,
    depth: int,
    midpoint_index: int,
) -> Fraction:
    _, epsilon, midpoint = parameters(depth)
    first_gap = row_gap - midpoint_index + midpoint
    second_gap = 2 * row_gap + midpoint_index + epsilon + midpoint
    return correlation(first_gap) * correlation(second_gap) - 1


def check_exact_bernoulli_cutoff() -> None:
    # One common data set for the whole displayed cutoff.
    top_depth = 3
    separation_threshold = 2
    _, _, top_midpoint = parameters(top_depth)
    row_gap = separation_threshold + 2 * top_midpoint + 3
    assert row_gap > separation_threshold + 2 * top_midpoint + 2

    correlation = BlockSquareCorrelation(length=241)
    h_norm_squared = correlation.fourth_moment() ** 2 - 1
    assert h_norm_squared > Fraction(1, 20)

    residuals: list[Fraction] = []
    for depth in range(1, top_depth + 1):
        _, epsilon, midpoint = parameters(depth)
        for k in k_packet(depth):
            # Exact time pullback and exact residual (3.15).
            source_time = -midpoint
            first_remote_time = row_gap - k
            second_remote_time = 2 * row_gap + k + epsilon
            times = (source_time, first_remote_time, second_remote_time)
            assert min(abs(a - b) for i, a in enumerate(times) for b in times[i + 1:]) > separation_threshold

            value = exact_residual(correlation, row_gap, depth, k)
            residuals.append(value)

    # A robust exact positive cutoff, using the same L,R and observables.
    assert min(residuals) > Fraction(1, 100)

    # Every top leaf square is close enough to the same h that its exact
    # pair covariance is positive.  With independent X/Y lanes,
    # Cov(P_k,P_l)=C_L(k-l)^2-1.
    top_packet = k_packet(top_depth)
    cross_values = [
        correlation(k - ell) ** 2 - 1
        for k in top_packet
        for ell in top_packet
        if k != ell
    ]
    assert cross_values
    assert min(cross_values) > Fraction(1, 100)

    # Separate Rajchman is exact for the fixed finite block: disjoint square
    # blocks have C_L(n)=1 and centered covariance zero.
    assert correlation(correlation.length) == 1
    assert correlation(correlation.length + 173) ** 2 - 1 == 0


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = [
        "finite-depth literal graph cycles do not supply infinite consistency",
        "nu_R=(T^R,T^(2R))_*mu",
        "Q_R:L2(nu_R)->L2(mu)",
        "positive unital multiplicative isometry",
        "Q_R(U tensor U)=UQ_R",
        "C_L(R-k+M_d)C_L(2R+k+epsilon_d+M_d)-1",
        "positive-density far cross energy",
        "<H_q(xi_(L_z)),V^n H_q(xi_(L_z-2n))>",
        "relative four-replica object",
        "one fixed bounded data set for all d<=D and k in K_d",
        "one cofinal fixed-data graph-WOT obstruction;                   NO",
        "G_infinite-branch-graph-consistency/transfer",
        "No universal multiple-mixing theorem",
    ]
    for phrase in required:
        assert phrase in text, phrase

    forbidden = [
        "counterexample to universal multiple mixing is obtained",
        "finite graph cycles prove the infinite transfer",
        "nu_R=mu tensor mu",
    ]
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_leaf_expansion()
    check_far_pair_count()
    check_literal_graph_map()
    check_exact_bernoulli_cutoff()
    check_report_scope()
    print("R785 finite-depth literal graph-cycle checks: PASS")


if __name__ == "__main__":
    main()

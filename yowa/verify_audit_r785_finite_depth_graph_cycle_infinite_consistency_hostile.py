#!/usr/bin/env python3
"""Independent exact checks for the hostile R-785 audit.

This checker independently verifies the leaf arithmetic, a finite model of
the correctly typed graph pullback, a long-block cutoff, and the repaired
fixed-data packet-density estimate.  It does not certify a cofinal graph
compiler, a uniform mixing modulus, or either resolution of Rokhlin's
multiple-mixing problem.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, isqrt
from pathlib import Path
import hashlib
import itertools


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r785_finite_depth_graph_cycle_infinite_consistency_hostile.md"

PINNED = {
    "r785_finite_depth_graph_cycle_infinite_consistency_firewall.md":
        "dfde7efda3074cd0269ccb675e524f0f46b44c5c91bddccda9edbc99b7105687",
    "verify_r785_finite_depth_graph_cycle_infinite_consistency_firewall.py":
        "1fbf37ccb473a46837e05c04ed6a1ed5767a2b40e709a9d5a3076ffdb0310c52",
    "finite_depth_graph_cycle_infinite_consistency_r785.sha256":
        "4800936b39fd827470997dc577c4b5456450b4f4a2b51d0fbbfd154187c0111a",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def params(depth: int) -> tuple[int, int, int]:
    c = (3**depth - 1) // 2
    eps = c % 2
    return c, eps, (c - eps) // 2


def words(depth: int) -> set[int]:
    return {
        sum(bit * 3**j for j, bit in enumerate(bits))
        for bits in itertools.product((0, 1), repeat=depth)
    }


def packet(depth: int) -> set[int]:
    _, _, midpoint = params(depth)
    return {midpoint - x for x in words(depth - 1)}


def check_leaf_ledger() -> None:
    for base in range(1, 6):
        for top in range(base + 1, 9):
            c0, e0, m0 = params(base)
            c1, e1, m1 = params(top)
            fresh = {
                sum(bit * 3**j for bit, j in zip(bits, range(base - 1, top - 1)))
                for bits in itertools.product((0, 1), repeat=top - base)
            }
            pieces: list[set[int]] = []
            for z in fresh:
                shift = m1 - m0 - z
                payload = c1 - c0 - 2 * z
                assert payload == 2 * shift + e1 - e0
                pieces.append({k + shift for k in packet(base)})
            assert sum(len(piece) for piece in pieces) == len(set().union(*pieces))
            assert set().union(*pieces) == packet(top)

            for z in fresh:
                for w in fresh:
                    n = w - z
                    assert (m1 - m0 - z) - (m1 - m0 - w) == n
                    assert (c1 - c0 - 2 * w) == (c1 - c0 - 2 * z) - 2 * n

            n_leaves = len(fresh)
            for radius in (0, 2, 9):
                near = sum(abs(w - z) <= radius for z in fresh for w in fresh)
                assert near <= (2 * radius + 1) * n_leaves


def shift_vector(vector: tuple[Fraction, ...], amount: int) -> tuple[Fraction, ...]:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def check_graph_domain() -> None:
    # Finite cyclic permutation model of (id,T^R,T^(2R)).
    size = 17
    row = 5
    remote = tuple(
        tuple(Fraction(((3 * y + 7 * z + 2) % 13) - 6, 5) for z in range(size))
        for y in range(size)
    )
    other = tuple(
        tuple(Fraction(((11 * y + 2 * z + 1) % 17) - 8, 7) for z in range(size))
        for y in range(size)
    )

    def pullback(table: tuple[tuple[Fraction, ...], ...]) -> tuple[Fraction, ...]:
        return tuple(table[(x + row) % size][(x + 2 * row) % size] for x in range(size))

    def mean_square(vector: tuple[Fraction, ...]) -> Fraction:
        return sum(value * value for value in vector) / size

    # L2(nu_R) is by definition the graph pushforward norm.
    graph_norm = sum(
        remote[(x + row) % size][(x + 2 * row) % size] ** 2 for x in range(size)
    ) / size
    assert mean_square(pullback(remote)) == graph_norm

    product = tuple(
        tuple(remote[y][z] * other[y][z] for z in range(size)) for y in range(size)
    )
    assert pullback(product) == tuple(a * b for a, b in zip(pullback(remote), pullback(other)))

    common_shift = tuple(
        tuple(remote[(y + 1) % size][(z + 1) % size] for z in range(size))
        for y in range(size)
    )
    assert pullback(common_shift) == shift_vector(pullback(remote), 1)

    positive = tuple(tuple(abs(value) for value in row_values) for row_values in remote)
    assert all(value >= 0 for value in pullback(positive))
    one = tuple(tuple(Fraction(1) for _ in range(size)) for _ in range(size))
    assert pullback(one) == tuple(Fraction(1) for _ in range(size))


def sign_distribution(length: int) -> dict[int, Fraction]:
    return {
        2 * successes - length: Fraction(comb(length, successes), 2**length)
        for successes in range(length + 1)
    }


class Correlation:
    def __init__(self, length: int) -> None:
        self.length = length
        self.clip = isqrt(length)
        law = sign_distribution(length)
        self.norm_raw = sum(
            probability * min(abs(total), self.clip) ** 2
            for total, probability in law.items()
        )
        self.cache: dict[int, Fraction] = {}

    def __call__(self, lag: int) -> Fraction:
        lag = abs(lag)
        if lag >= self.length:
            return Fraction(1)
        if lag in self.cache:
            return self.cache[lag]
        shared = sign_distribution(self.length - lag)
        edge = sign_distribution(lag)
        raw = Fraction(0)
        for common, p_common in shared.items():
            conditional = sum(
                p_edge * min(abs(common + boundary), self.clip) ** 2
                for boundary, p_edge in edge.items()
            )
            raw += p_common * conditional * conditional
        answer = raw / (self.norm_raw * self.norm_raw)
        self.cache[lag] = answer
        return answer


def residual(corr: Correlation, row: int, depth: int, k: int) -> Fraction:
    _, eps, midpoint = params(depth)
    return corr(row - k + midpoint) * corr(2 * row + k + eps + midpoint) - 1


def check_cutoff_and_scope() -> None:
    cutoff = 3
    separation = 2
    _, _, top_midpoint = params(cutoff)
    row = separation + 2 * top_midpoint + 3
    corr = Correlation(241)

    values: list[Fraction] = []
    for depth in range(1, cutoff + 1):
        _, eps, midpoint = params(depth)
        for k in packet(depth):
            physical = (-midpoint, row - k, 2 * row + k + eps)
            assert min(
                abs(left - right)
                for i, left in enumerate(physical)
                for right in physical[i + 1:]
            ) > separation
            values.append(residual(corr, row, depth, k))
    assert min(values) > Fraction(1, 100)

    # Freeze a different finite row/block and send depth to infinity.  The
    # exact exceptional-address count is bounded independently of depth.
    fixed_row = 7
    fixed_corr = Correlation(81)
    previous_bound: Fraction | None = None
    for depth in range(6, 12):
        c, eps, midpoint = params(depth)
        starts = words(depth - 1)
        assert 2 * fixed_row + 3 ** (depth - 1) >= fixed_corr.length
        nonzero = 0
        absolute_total = Fraction(0)
        for x in starts:
            k = midpoint - x
            value = residual(fixed_corr, fixed_row, depth, k)
            # Rewritten fixed-data formula (3.24).
            rewritten = fixed_corr(fixed_row + x) * fixed_corr(2 * fixed_row + c - x) - 1
            assert value == rewritten
            if value:
                nonzero += 1
                absolute_total += abs(value)
                assert x < fixed_corr.length - fixed_row
        assert nonzero <= max(fixed_corr.length - fixed_row, 0)
        normalized = absolute_total / len(starts)
        if previous_bound is not None:
            # Once all low addresses are already present, adding a newest
            # digit only doubles the denominator.
            assert normalized <= previous_bound
        previous_bound = normalized
    assert previous_bound is not None
    assert previous_bound < Fraction(1, 100)


def check_audit_scope() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS after one material scope repair",
        "normalized packet tends to zero",
        "at most O_(R,L)(1) exceptional leaves",
        "Q_R:L2(nu_R)->L2(mu)",
        "one fixed payload + one cofinal separated graph compiler",
        "NOT SHOWN",
        "No universal multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_leaf_ledger()
    check_graph_domain()
    check_cutoff_and_scope()
    check_audit_scope()
    print("Hostile audit R-785 exact checks: PASS")
    print("Certified: recursion, graph typing, cutoff residual, repaired fixed-data packet decay")
    print("Not certified: cofinal graph transfer, uniform mixing rate, theorem, or counterexample")


if __name__ == "__main__":
    main()

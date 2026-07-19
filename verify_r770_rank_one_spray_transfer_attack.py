#!/usr/bin/env python3
"""Exact checks for R-770 rank-one spray transfer/no-go."""

from __future__ import annotations

import hashlib
import itertools
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r770_rank_one_spray_transfer_attack.md"
PINNED = {
    "r763_graph_release_spraying_attack.md":
        "1f49bd1dd3a2b5585690d81b0f916dfb742ea92e61ba966d75f1dee0d92f9aae",
    "verify_r763_graph_release_spraying_attack.py":
        "c3fe63c7625e93131f7dda436c0721b18e28c4321d396a89480f646707f1dc13",
    "graph_release_spraying_attack_r763.sha256":
        "b40420eeb2824072df94f267c39f602509ae85701a937c30ed0c9eb82d6010d4",
    "r768_averaged_outer_scale_dirichlet_attack.md":
        "b2b4ea74e26e1d7711cc002894a29ca98cdcb0958a4ba0f718b88807cb9f7bbc",
    "verify_r768_averaged_outer_scale_dirichlet_attack.py":
        "6c47ffc2fdcdfb5ead90bfb9c2fe69a092ed72813cb4b165ef8b63486960e8c1",
    "averaged_outer_scale_dirichlet_attack_r768.sha256":
        "8aa1146980a565fefda42799cdb3a17c234fcd9391816a51b8a440a78bd77eb8",
    "r769_literal_origin_packet_reverse_attack.md":
        "f6ee73670ba16d556f3df3f842f2432636d6c12e295e0de94f43d2b77f548515",
    "verify_r769_literal_origin_packet_reverse_attack.py":
        "395377211d64780591b135c64c809e9342bfed073e93fdf4089918b1b9424fe4",
    "literal_origin_packet_reverse_attack_r769.sha256":
        "2061e6c4a7dfbb19adee43db80a8b49315d920e6326febb059e9edebd928fc61",
    "r769_literal_graph_reverse_reduction_attack.md":
        "b53fb6f3644fcedcca3f168e4e729444e64ccf9fef3f6ac5261b65d1b5ca1deb",
    "verify_r769_literal_graph_reverse_reduction_attack.py":
        "53a4a02b203b88126ece712cd7a276192a1a2e97c0ff3b022f78560b999581ed",
    "literal_graph_reverse_reduction_attack_r769.sha256":
        "3040a35a037b94eb6be77be553b5a1ac4edfc9ab01f2d1dffc698f338f2c386f",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "graph_release_spraying_attack_r763.sha256",
        "averaged_outer_scale_dirichlet_attack_r768.sha256",
        "literal_origin_packet_reverse_attack_r769.sha256",
        "literal_graph_reverse_reduction_attack_r769.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in (
        "verify_r763_graph_release_spraying_attack.py",
        "verify_r768_averaged_outer_scale_dirichlet_attack.py",
        "verify_r769_literal_origin_packet_reverse_attack.py",
        "verify_r769_literal_graph_reverse_reduction_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Support = frozenset[int]
WalshVector = dict[Support, Fraction]


def translate(support: Support, amount: int) -> Support:
    return frozenset(value + amount for value in support)


def add_scaled(target: WalshVector, source: WalshVector,
               scale: Fraction) -> None:
    for support, coefficient in source.items():
        target[support] = target.get(support, Fraction(0)) + scale * coefficient
        if target[support] == 0:
            del target[support]


def shifted(vector: WalshVector, amount: int) -> WalshVector:
    return {translate(support, amount): coefficient
            for support, coefficient in vector.items()}


def inner(left: WalshVector, right: WalshVector) -> Fraction:
    return sum(
        (coefficient * right.get(support, Fraction(0))
         for support, coefficient in left.items()),
        Fraction(0),
    )


def norm_square(vector: WalshVector) -> Fraction:
    return inner(vector, vector)


def average(vectors: tuple[WalshVector, ...],
            weights: tuple[Fraction, ...]) -> WalshVector:
    result: WalshVector = {}
    for vector, weight in zip(vectors, weights):
        add_scaled(result, vector, weight)
    return result


def check_fixed_feature_blum_hanson() -> None:
    f: WalshVector = {frozenset((0,)): Fraction(1)}
    previous = None
    for size in (2, 5, 17, 61):
        shifts = tuple(1000 * (index + 1) for index in range(size))
        weights = (Fraction(1, size),) * size
        orbit = tuple(shifted(f, amount) for amount in shifts)
        sprayed = average(orbit, weights)
        assert max(weights) == Fraction(1, size)
        assert norm_square(sprayed) == Fraction(1, size)
        assert all(inner(orbit[i], orbit[j]) == int(i == j)
                   for i in range(size) for j in range(size))

        # The worst unit reader is the normalized spray itself, so even a
        # reader moving with the row sees only 1/sqrt(M).
        squared_max_response = norm_square(sprayed)
        assert squared_max_response == Fraction(1, size)
        if previous is not None:
            assert squared_max_response < previous
        previous = squared_max_response


def check_adaptive_one_t_firewall() -> None:
    f: WalshVector = {frozenset((0,)): Fraction(1)}
    for size in (2, 7, 23, 67):
        shifts = tuple(1000 * (index + 1) for index in range(size))
        weights = (Fraction(1, size),) * size
        branch_features = tuple(shifted(f, -amount) for amount in shifts)
        assert all(inner(branch_features[i], branch_features[j]) == int(i == j)
                   for i in range(size) for j in range(size))

        aligned = tuple(shifted(feature, amount)
                        for feature, amount in zip(branch_features, shifts))
        assert all(vector == f for vector in aligned)
        adaptive_spray = average(aligned, weights)
        assert adaptive_spray == f
        assert norm_square(adaptive_spray) == 1
        assert inner(f, adaptive_spray) == 1
        assert max(weights) == Fraction(1, size)

        # In the common feature frame every effective displacement is zero.
        effective_shifts = tuple(
            next(iter(next(iter(vector)))) + amount
            for vector, amount in zip(branch_features, shifts)
        )
        assert effective_shifts == (0,) * size


def check_moving_small_returns() -> None:
    # E_j fixes j+1 independent Bernoulli coordinates.  Translating by z_j
    # shifts the chain one step and the intersection adds exactly one bit.
    for length in (2, 3, 8, 31, 101):
        gap = 10_000 + length
        support = frozenset(index * gap for index in range(length))
        translated = translate(support, gap)
        intersection_support = support | translated
        mu_e = Fraction(1, 2 ** len(support))
        mu_intersection = Fraction(1, 2 ** len(intersection_support))
        assert len(intersection_support) == len(support) + 1
        assert mu_intersection / mu_e == Fraction(1, 2)
        assert mu_e <= Fraction(1, 2 ** length)


def check_cotranslation_gauge() -> None:
    leaf: WalshVector = {
        frozenset((0,)): Fraction(1),
        frozenset((11,)): Fraction(-1),
    }
    tail: WalshVector = {frozenset((0,)): Fraction(1)}
    target = inner(leaf, tail)
    assert target == 1
    for amount in (-10_000, -17, 0, 29, 50_000):
        assert inner(shifted(leaf, amount), shifted(tail, amount)) == target


def xor_all(supports: tuple[Support, ...]) -> Support:
    result: Support = frozenset()
    for support in supports:
        result ^= support
    return result


def base_supports(arity: int) -> tuple[Support, ...]:
    if arity % 2 == 0:
        return tuple(frozenset((0,)) for _ in range(arity))
    return (
        frozenset((0,)),
        frozenset((1,)),
        frozenset((0, 1)),
    ) + tuple(frozenset((2,)) for _ in range(arity - 3))


def check_fully_separated_literal_graph_packet() -> None:
    for arity in range(5, 11):
        supports = base_supports(arity)
        assert all(supports)
        assert xor_all(supports) == frozenset()
        n = 137
        for branch in (0, 10_000, 70_000):
            tracking = tuple(
                translate(supports[axis], branch - axis * n + axis * n)
                for axis in range(arity)
            )
            assert xor_all(tracking) == frozenset()

            far_m = n + 1_000_000
            far = tuple(
                translate(supports[axis],
                          branch - axis * n + axis * far_m)
                for axis in range(arity)
            )
            assert all(far[left].isdisjoint(far[right])
                       for left, right in itertools.combinations(
                           range(arity), 2))
            assert xor_all(far)

        for packet_size in (2, 7, 31):
            weights = (Fraction(1, packet_size),) * packet_size
            moments = (Fraction(1),) * packet_size
            assert max(weights) == Fraction(1, packet_size)
            assert sum((weight * moment
                        for weight, moment in zip(weights, moments)),
                       Fraction(0)) == 1


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "rank-one spraying versus a literal one-`T` root packet",
        "G_PG-fixed-feature-spray",
        "moving-reader fixed-feature spraying",
        "Corollary 2.2 (root-tail spray certificate)",
        "the readers may move arbitrarily",
        "rank-one bases",
        "Heavy blocks are sprayed into light blocks",
        "arXiv:2607.11852v2",
        "adaptive one-`T` spray firewall",
        "sum_j a_jU^[s_j]g_j=f",
        "A fully separated literal graph packet",
        "weighted average of the literal graph moments",
        "mu(T^[z_j]E_j | E_j)=1/2",
        "G_literal-to-fixed-feature-spray",
        "literal graph origin + typed root-cycle incidence -> G_PG-fixed-feature-spray; OPEN",
        "No nonproduct graph cluster, counterexample to multiple mixing, or proof",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "literal graph origin proves g_pg-fixed-feature-spray",
        "mixing implies uniform small returns",
        "the rank-one hypothesis is unnecessary",
        "the universal rokhlin implication is proved",
        "constructs a counterexample to multiple mixing",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_fixed_feature_blum_hanson()
    check_adaptive_one_t_firewall()
    check_moving_small_returns()
    check_cotranslation_gauge()
    check_fully_separated_literal_graph_packet()
    check_scope_text()
    print("R-770 rank-one spray transfer attack: PASS")
    print("fixed-feature diffuse spray -> synchronized-root decay: PROVED")
    print("adaptive transported feature + diffuse weights -> decay: FALSE")
    print("literal one-T graph origin -> fixed-feature spray: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for R-769D literal-graph reverse-reduction attack."""

from __future__ import annotations

import hashlib
import itertools
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r769_literal_graph_reverse_reduction_attack.md"
PINNED = {
    "r768_synchronized_root_equivariant_frame_attack.md":
        "f169f8b0babc28365d104d4912bc0d0e4373d0c81546d969577040963d6c4f95",
    "verify_r768_synchronized_root_equivariant_frame_attack.py":
        "7205a2ff32da996802e4d2b4b88b4f5b9affcb4fed04cb4107ac65919d8a6d1f",
    "audit_r768_synchronized_root_equivariant_frame_attack.md":
        "6bf4b9380736eedfc7206b3341b2ef2581fe7de78606fc2e0b70aa7be4fbe005",
    "verify_audit_r768_synchronized_root_equivariant_frame_attack.py":
        "29910c46b76242b4c0ca06ed00630796f63d99a478f4a9778e2426a5c5ff47c7",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "synchronized_root_equivariant_frame_attack_r768.sha256",
        "audit_synchronized_root_equivariant_frame_attack_r768.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in (
        "verify_r768_synchronized_root_equivariant_frame_attack.py",
        "verify_audit_r768_synchronized_root_equivariant_frame_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Support = frozenset[int]


def translate(support: Support, amount: int) -> Support:
    return frozenset(value + amount for value in support)


def walsh_product(left: Support, right: Support) -> Support:
    return left.symmetric_difference(right)


def walsh_inner(left: Support, right: Support) -> int:
    return int(left == right)


def check_unrestricted_vs_orbit_root() -> None:
    # Parity V maps matched remote Walsh tensors to the root character.
    L, R = 3, 17
    d_terms = (frozenset((L,)), frozenset((R,)))
    base_v = frozenset((0, 2))
    base_y = frozenset((5,))
    unrestricted_outputs: list[tuple[Support, Support]] = []

    for k in (101, 211, 307, 401, 503):
        moved_v = translate(base_v, k)
        output_left = walsh_product(d_terms[0], moved_v)
        output_right = walsh_product(d_terms[1], moved_v)
        assert output_left != output_right
        # K_d R^k h is the signed pair of orthogonal characters: norm^2=2.
        norm_square = (
            walsh_inner(output_left, output_left)
            + walsh_inner(output_right, output_right)
            - 2 * walsh_inner(output_left, output_right)
        )
        assert norm_square == 2
        unrestricted_outputs.append((output_left, output_right))

        # A co-moving single fixed-color orbit has no matching Walsh support.
        moved_y = translate(base_y, k)
        coefficient = (
            walsh_inner(moved_y, output_left)
            - walsh_inner(moved_y, output_right)
        )
        assert coefficient == 0

    assert len(set(unrestricted_outputs)) == len(unrestricted_outputs)


def parity_output(supports: tuple[Support, ...]) -> Support | None:
    return supports[0] if all(support == supports[0] for support in supports) else None


def check_typed_parity_incidence_annihilation() -> None:
    # The parity channel retains a remote Walsh tensor exactly when every
    # remote support is identical.
    common = (frozenset((2, 7)),) * 4
    assert parity_output(common) == frozenset((2, 7))
    assert parity_output(common[:-1] + (frozenset((2, 9)),)) is None

    # Connected transverse all-two cycles.  Widely separated Q windows turn
    # distinct endpoint pairs into literally distinct Walsh supports.
    for arity in range(5, 10):
        endpoint_pairs = tuple(
            frozenset((index, (index - 1) % arity))
            for index in range(arity)
        )
        remote_pairs = endpoint_pairs[1:]
        assert len(set(remote_pairs)) > 1
        common_endpoints = set(remote_pairs[0])
        for pair in remote_pairs[1:]:
            common_endpoints.intersection_update(pair)
        assert not common_endpoints
        q = tuple(1000 * index for index in range(arity))
        supports = tuple(
            frozenset((q[min(pair)], q[max(pair)] + 1))
            for pair in remote_pairs
        )
        assert parity_output(supports) is None


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    return tuple(vector[(index + amount) % len(vector)]
                 for index in range(len(vector)))


def multiply(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def graph_pullback(functions: tuple[Vector, ...], shifts: tuple[int, ...]) -> Vector:
    result = tuple(Fraction(1) for _ in functions[0])
    for function, amount in zip(functions, shifts):
        result = multiply(result, shift(function, amount))
    return result


def check_finite_graph_multiplicativity() -> None:
    functions = (
        tuple(Fraction(x) for x in (1, -2, 3, 0, -1, 4, -3)),
        tuple(Fraction(x) for x in (-1, 5, 0, 2, -4, 3, 1)),
        tuple(Fraction(x) for x in (2, 1, -3, 4, 0, -2, 5)),
    )
    others = (
        tuple(Fraction(x) for x in (3, 0, -1, 2, 5, -4, 1)),
        tuple(Fraction(x) for x in (1, -3, 4, 0, 2, 5, -2)),
        tuple(Fraction(x) for x in (-2, 4, 1, 3, -1, 0, 5)),
    )
    for shifts in ((1, 3, 5), (-4, 2, 9), (8, -7, 0)):
        product_tensor = tuple(multiply(f, g) for f, g in zip(functions, others))
        lhs = graph_pullback(product_tensor, shifts)
        rhs = multiply(
            graph_pullback(functions, shifts),
            graph_pullback(others, shifts),
        )
        assert lhs == rhs


def check_wot_multiplication_and_rotating_spikes() -> None:
    # Walsh typewriter: each fixed character is eventually orthogonal, but
    # the square of every moving character is the constant character.
    moving = [frozenset((value,)) for value in (101, 211, 307, 401)]
    assert len(set(moving)) == len(moving)
    assert all(walsh_product(character, character) == frozenset()
               for character in moving)

    # A uniform square-sum bound does not select one fixed small-limsup row.
    branches = 7
    for n in range(10 * branches):
        values = tuple(int(n % branches == branch) for branch in range(branches))
        assert sum(value * value for value in values) == 1
        assert min(values) == 0
    for branch in range(branches):
        assert any(n % branches == branch for n in range(10 * branches))

    # A fixed finite desynchronized packet is the compact positive case:
    # every sufficiently remote Walsh character is orthogonal to it.
    finite_packet = tuple(frozenset((value,)) for value in range(-3, 4))
    for moving_time in (101, 211, 307):
        character = frozenset((moving_time,))
        assert all(walsh_inner(character, fixed) == 0 for fixed in finite_packet)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "**not currently proved equivalent**",
        "G_reverse-incidence-norming",
        "canonical noncompactness witness",
        "co-moving single-orbit root coefficient",
        "typed parity annihilation",
        "not a stress against the exact transverse/singleton incidence dictionary",
        "domain norm is the actual moving remote graph marginal",
        "multiplication is not WOT-continuous",
        "common-source sum-grid time",
        "norm precompact",
        "common or uniformly low-rank outer-history tail packet",
        "rotating spikes",
        "simultaneous extraction must be licensed",
        "nonproduct literal graph cluster -> failure of G_PG-synchronized-root for that same kappa; NOT PROVED",
        "No nonproduct literal graph cluster, graph counterexample, or proof of multiple mixing",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "g_reverse-incidence-norming is proved",
        "every nonproduct cluster has a permitted coefficient",
        "finite-row multiplicativity gives a common tail",
        "g_pg-synchronized-root is equivalent to productness at physical syntax",
        "multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_unrestricted_vs_orbit_root()
    check_typed_parity_incidence_annihilation()
    check_finite_graph_multiplicativity()
    check_wot_multiplication_and_rotating_spikes()
    check_scope_text()
    print("R-769D literal-graph reverse-reduction attack: PASS")
    print("unrestricted weak-weak converse: EQUIVALENT TO NONPRODUCTNESS")
    print("canonical co-moving orbit witness: DECAYS")
    print("finite graph multiplicativity -> common branch packet: NO ARROW")
    print("same-cluster reverse incidence norming: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Hostile checks for the frozen R-768C/R-769 packet and transpose route."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r769_outer_packet_quantifier_transpose.md"
PINNED = {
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
        "averaged_outer_scale_dirichlet_attack_r768.sha256",
        "literal_origin_packet_reverse_attack_r769.sha256",
        "literal_graph_reverse_reduction_attack_r769.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in (
        "verify_r768_averaged_outer_scale_dirichlet_attack.py",
        "verify_r769_literal_origin_packet_reverse_attack.py",
        "verify_r769_literal_graph_reverse_reduction_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def check_rotating_spike_and_response_firewall() -> None:
    for packet_size in (2, 3, 7, 19, 43):
        rows = tuple(
            tuple(Fraction(int(branch == n % packet_size))
                  for branch in range(packet_size))
            for n in range(5 * packet_size)
        )
        assert all(sum(value * value for value in row) == 1 for row in rows)
        assert all(min(row) == 0 for row in rows)
        for branch in range(packet_size):
            column = tuple(row[branch] for row in rows)
            assert max(column) == 1
            assert min(column) == 0

        # One residue-class restriction is one common thinning for every
        # finite scalar column.  It does not alter the already-defined rows.
        residue = packet_size // 2
        indices = tuple(range(residue, 5 * packet_size, packet_size))
        thinned = tuple(rows[index] for index in indices)
        assert all(row == thinned[0] for row in thinned)

        # If response rides on the active spike, no branch on that thinning
        # has both response one and defect zero.
        defect_limit = thinned[0]
        response_limit = thinned[0]
        assert not any(
            defect_limit[branch] == 0 and response_limit[branch] == 1
            for branch in range(packet_size)
        )
        assert sum(response_limit) == 1


def check_positive_density_limit_selection() -> None:
    # Exact finite proxy for the proof after simultaneous convergence.
    packet_size = 24
    good = frozenset(range(8))
    rho = Fraction(1, 3)
    response_rows = []
    defect_rows = []
    for n in range(1, 101):
        response_rows.append(tuple(
            Fraction(1) + Fraction(1, n + 10) if branch in good
            else Fraction(1, 2) - Fraction(1, n + 20)
            for branch in range(packet_size)
        ))
        defect_rows.append(tuple(
            Fraction(branch + 1, packet_size * (n + 1))
            for branch in range(packet_size)
        ))
    assert all(sum(value >= 1 for value in row) >= rho * packet_size
               for row in response_rows)
    response_limits = tuple(
        Fraction(1) if branch in good else Fraction(1, 2)
        for branch in range(packet_size)
    )
    limiting_good = tuple(index for index, value in enumerate(response_limits)
                          if value >= 1)
    assert len(limiting_good) >= rho * packet_size

    # Any square-sum bound passes to the finite coordinatewise limit and
    # permits minimization on the limiting good set.
    final_defects = defect_rows[-1]
    square_sum = sum(value * value for value in final_defects)
    chosen = min(limiting_good, key=lambda index: abs(final_defects[index]))
    assert final_defects[chosen] ** 2 <= square_sum / len(limiting_good)


def phi(n: int) -> int:
    # Strictly beyond the sample dominance threshold H(n)=n^2.
    return n * n + n + 100


def sparse_graph_value(m: int, n: int) -> int:
    return int(m == phi(n)) + int(n == phi(m))


def check_far_out_symmetric_wap_stress() -> None:
    sources = tuple(range(2, 160))
    assert all(phi(n) > n * n for n in sources)
    assert len({phi(n) for n in sources}) == len(sources)

    # Symmetry and the unit legal graph diagonal.
    for n in sources:
        assert sparse_graph_value(phi(n), n) == 1
        assert sparse_graph_value(phi(n), n) == sparse_graph_value(n, phi(n))

    # Edges {n,phi(n)} form a graph of degree at most two: one outgoing and,
    # by injectivity, at most one incoming edge.  Its adjacency operator on
    # ell2 therefore has norm at most two and yields a Hilbert/WAP table.
    degrees: dict[int, set[int]] = {}
    for n in range(2, 1000):
        m = phi(n)
        degrees.setdefault(n, set()).add(m)
        degrees.setdefault(m, set()).add(n)
    assert max(map(len, degrees.values())) <= 2

    # Every fixed row/column has finite support, hence both ordered pointwise
    # limits vanish even though the moving far-out graph equals one.
    for n in (2, 3, 7, 19, 41, 101):
        possible = {phi(n)}
        # There is at most one incoming source; locate it in a safe range.
        possible.update(k for k in range(2, n + 1) if phi(k) == n)
        cutoff = max(possible, default=n) + 1
        assert all(sparse_graph_value(m, n) == 0
                   for m in range(cutoff, cutoff + 100))


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    return tuple(vector[(index + amount) % len(vector)]
                 for index in range(len(vector)))


def multiply(vectors: tuple[Vector, ...]) -> Vector:
    result = tuple(Fraction(1) for _ in vectors[0])
    for vector in vectors:
        result = tuple(left * right for left, right in zip(result, vector))
    return result


def mean(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def check_exact_sum_grid_transpose() -> None:
    colors = (
        tuple(map(Fraction, (1, -2, 3, 0, 4, -1, 2, -3, 5, -4, 6))),
        tuple(map(Fraction, (-1, 4, 0, 2, -3, 5, 1, -2, 6, -5, 3))),
        tuple(map(Fraction, (2, 0, -4, 1, 5, -3, 6, -1, 3, -2, 4))),
        tuple(map(Fraction, (3, -1, 2, -5, 4, 0, 1, 6, -2, 5, -3))),
        tuple(map(Fraction, (-2, 5, 1, -3, 0, 4, -1, 3, 6, -4, 2))),
        tuple(map(Fraction, (4, 1, -2, 3, -5, 6, 0, -1, 5, -3, 2))),
    )
    A = (0, 0, 1, 1, 2, 2)
    theta = (0, 1, 1, 2, 2, 0)
    offsets = (0, 2, -1, 4, -3, 1)

    def p(axis: int, m: int) -> int:
        return (axis + 1) * m + axis * axis

    def q(axis: int, n: int) -> int:
        return (2 * axis + 1) * n - axis

    def moment(m: int, n: int, left, right, first, second) -> Fraction:
        shifted = tuple(
            shift(colors[x], first(left[x], m) + second(right[x], n)
                  + offsets[x])
            for x in range(len(colors))
        )
        return mean(multiply(shifted))

    for m in (-13, -2, 0, 5, 17):
        for n in (-11, 1, 4, 19):
            original = moment(m, n, A, theta, p, q)
            transposed = moment(n, m, theta, A, q, p)
            assert original == transposed


def check_wot_multiplication_no_arrow() -> None:
    # Walsh supports encode U^n chi_0 weakly escaping; squaring is symmetric
    # difference and is the constant (empty-support) character.
    supports = tuple(frozenset((n,)) for n in (101, 211, 307, 401, 503))
    assert len(set(supports)) == len(supports)
    assert all(support.symmetric_difference(support) == frozenset()
               for support in supports)
    fixed = tuple(frozenset((n,)) for n in range(-5, 6))
    assert all(support != test for support in supports for test in fixed)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "**ACCEPTED at their stated conditional/no-arrow scope**",
        "does not rewrite any outer history",
        "does **not** preserve a response lower bound",
        "uniform pointwise positive-density lower frame",
        "rotating-response stress",
        "density `1/M`, not a uniform positive density",
        "finite simultaneous graph spatialization",
        "does not identify the different conditional vectors",
        "diagonal gauge copy",
        "typed-parity correction",
        "beyond any prescribed finite dominance thresholds",
        "Hilbert/WAP structure",
        "S(phi(n),n)=1",
        "implication stress, not a one-`T` graph cluster",
        "multiplication is not WOT-continuous",
        "G_anchored-origin-frame-retention",
        "No nonproduct graph cluster, counterexample to multiple mixing, or proof of multiple mixing",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "the common-tail packet is proved",
        "simultaneous thinning automatically preserves response",
        "finite-row transpose controls the graph diagonal",
        "wap implies diagonal decay",
        "typed parity proves every literal cluster is product",
        "multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_rotating_spike_and_response_firewall()
    check_positive_density_limit_selection()
    check_far_out_symmetric_wap_stress()
    check_exact_sum_grid_transpose()
    check_wot_multiplication_no_arrow()
    check_scope_text()
    print("R-769 outer-packet quantifier/transpose hostile audit: PASS")
    print("simultaneous finite thinning: LICENSED ONLY AFTER PACKET FREEZE")
    print("response retention from thinning alone: FALSE")
    print("finite-row transpose + Hilbert/WAP -> legal graph decay: FALSE")
    print("anchored origin frame retention: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Finite exact checks for R-888.

The checker verifies the packet-pair additive decomposition at several
arities, the repeated/zero-coordinate degeneracy of its two directions, the
explicit s=2 formula, and sparse-surface counting shadows.

It does not prove Ramsey packet admissibilization, any strict gate G_s, or
Rokhlin's multiple-mixing implication.
"""

from __future__ import annotations

from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r888_ramsey_almost_mixing_packet_attack.md"

PINNED = {
    "audit_repaired_scalar_return_decoherence_direct_r877.sha256":
        "3de2a8f8651d6804ba46adb97cfd7d479b0084a3c6327e939bab5c3d19daeb5f",
    "audit_arbitrary_arity_strict_gate_direct_r878.sha256":
        "bc6ed48ff235f3159781007a4ef46f4d570be30ea16786f9a95200a8e3fbff67",
    "current_direct_scalar_route_dependency_audit_r881.sha256":
        "695f97382b0e41bbde52efa3d265a50297d7c5c3c803efbbd30bb3880480687e",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def row(s: int, j: int, base: int = 11) -> tuple[int, ...]:
    # All physical times and within/across-row differences escape rapidly.
    return tuple(base ** (s * j + a + 1) for a in range(s))


def rooted_gram_vector(left, right):
    root = left[0]
    return tuple(value - root for value in left[1:]) + tuple(
        value - root for value in right
    )


def directions(left, right):
    s = len(left)
    p = tuple(value - left[0] for value in left[1:]) + (-left[0],) * s
    q = (0,) * (s - 1) + tuple(right)
    return p, q


def check_general_decomposition_and_degeneracy() -> None:
    for s in (2, 3, 4, 5):
        dimension = 2 * s - 1
        assert dimension > 2
        for i in range(1, 4):
            for k in range(i + 1, 6):
                left = row(s, i)
                right = row(s, k)
                g = rooted_gram_vector(left, right)
                p, q = directions(left, right)
                assert len(g) == len(p) == len(q) == dimension
                assert g == tuple(x + y for x, y in zip(p, q))

                # p has s identical final coordinates; q has s-1 zeros.
                assert len(set(p[-s:])) == 1
                assert p[-1] - p[-2] == 0
                assert q[:s - 1] == (0,) * (s - 1)

        # Across the vector sequences, these defects persist identically.
        p_sequence = [directions(row(s, j), row(s, j + 1))[0]
                      for j in range(1, 6)]
        q_sequence = [directions(row(s, j), row(s, j + 1))[1]
                      for j in range(1, 6)]
        assert all(p[-1] - p[-2] == 0 for p in p_sequence)
        assert all(q[0] == 0 for q in q_sequence)


def check_s2_formula() -> None:
    for i in range(1, 4):
        for k in range(i + 1, 6):
            a_i, b_i = row(2, i)
            a_k, b_k = row(2, k)
            d_i = b_i - a_i
            g = (d_i, a_k - a_i, b_k - a_i)
            p = (d_i, -a_i, -a_i)
            q = (0, a_k, b_k)
            assert g == tuple(x + y for x, y in zip(p, q))
            assert p[1] == p[2]
            assert q[0] == 0


def check_sparse_counting_shadow() -> None:
    # A J-row pair catalogue has only O(J^2) points, while an ambient box in
    # dimension 2s-1 has polynomial volume of much higher dimension.
    for s in (2, 3, 4):
        dimension = 2 * s - 1
        for j_count in (5, 8, 12):
            pair_count = j_count * (j_count - 1) // 2
            box_radius = 10 * j_count
            box_size = (2 * box_radius + 1) ** dimension
            assert pair_count * 10_000 < box_size


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "NO STRICT-GATE RELEASE",
        "G_Ramsey-packet-admissibilization(s)",
        "g(i,k)=p_i+q_k",
        "s-1 zeros",
        "degenerate two-index sum",
        "Tail-uniform badness over a superlacunary row selector",
        "contains tilde-Sigma_(2s-1);                           OPEN",
        "VALID CONDITIONAL",
        "G_2\n ->all G_s;                                               NOT DERIVED",
        "It gives no proof or counterexample to the universal theorem.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "almost mixing proves multiple mixing",
        "density one intersects every sparse sequence",
        "G_2 implies all G_s",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_general_decomposition_and_degeneracy()
    check_s2_formula()
    check_sparse_counting_shadow()
    check_scope()
    print("R-888 Ramsey/almost-mixing packet finite checks: PASS")
    print("Packet admissibilization gates G_s: OPEN")


if __name__ == "__main__":
    main()

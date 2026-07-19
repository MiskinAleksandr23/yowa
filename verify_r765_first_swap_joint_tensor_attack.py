#!/usr/bin/env python3
"""Exact checks for R-765 first-swap mixed-history tensor attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r765_first_swap_joint_tensor_attack.md"
PINNED = {
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    "r764_first_swap_hs_pairing_attack.md":
        "21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "first_swap_hs_pairing_attack_r764.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_first_swap_hs_pairing_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


Vector = tuple[Fraction, ...]


def shift(vector: Vector, power: int) -> Vector:
    size = len(vector)
    return tuple(vector[(index + power) % size] for index in range(size))


def add_vectors(vectors: tuple[Vector, ...]) -> Vector:
    if not vectors:
        return ()
    return tuple(sum((vector[index] for vector in vectors), Fraction(0))
                 for index in range(len(vectors[0])))


def row_polynomial(vector: Vector, times: tuple[int, ...]) -> Vector:
    return add_vectors(tuple(shift(vector, time) for time in times))


def apply_levels(vector: Vector,
                 levels: tuple[tuple[int, ...], ...]) -> Vector:
    answer = vector
    for times in levels:
        answer = row_polynomial(answer, times)
    return answer


def direct_word_sum(vector: Vector,
                    levels: tuple[tuple[int, ...], ...]) -> Vector:
    shifts = tuple(sum(choice) for choice in product(*levels))
    return add_vectors(tuple(shift(vector, time) for time in shifts))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def check_word_polynomial_factorization() -> None:
    q = tuple(Fraction(value) for value in (1, -2, 3, 0, 4, -1, 2, 5, -3, 6, 1))
    size = len(q)
    for depth in range(1, 6):
        levels = tuple(
            tuple(((level + 2) * role * role + 3 * role + level) % size
                  for role in range(1, 5))
            for level in range(depth)
        )
        assert apply_levels(q, levels) == direct_word_sum(q, levels)


def check_four_corner_decomposition() -> None:
    q = tuple(Fraction(value) for value in (2, -1, 4, 0, 3, -2, 5, 1, -3, 6, 2, 7, -4))
    for a, b in ((3, 5), (7, 11), (13, 17)):
        A_j = (1, 4, 8)
        B_j = tuple((b * role + role * role) % len(q) for role in range(1, 4))
        A_next = tuple((a * role + 2 * role * role) % len(q) for role in range(1, 4))
        B_next = (2, 6, 9)
        C_levels = ((0, 3), (1, 7, 10))

        direct = apply_levels(q, (A_j + B_j, A_next + B_next) + C_levels)
        corners = (
            apply_levels(q, (A_j, A_next) + C_levels),
            apply_levels(q, (A_j, B_next) + C_levels),
            apply_levels(q, (B_j, A_next) + C_levels),
            apply_levels(q, (B_j, B_next) + C_levels),
        )
        assert direct == add_vectors(corners)


def adjoint_row_polynomial(vector: Vector, times: tuple[int, ...]) -> Vector:
    return add_vectors(tuple(shift(vector, -time) for time in times))


def check_mixed_linear_reader_is_separated() -> None:
    q = tuple(Fraction(value) for value in (1, 3, -2, 5, 0, 4, -1, 2, 6, -3, 7))
    F = tuple(Fraction(value) for value in (-2, 1, 4, -1, 3, 0, 5, 2, -3, 6, 1))
    C_times = (0, 2, 7)
    Cq_reader = adjoint_row_polynomial(F, C_times)
    for a, b in product((3, 5, 9), (4, 8, 10)):
        A = tuple((a * role + role) % len(q) for role in range(1, 4))
        B = tuple((b * role + 2 * role) % len(q) for role in range(1, 4))
        mixed = row_polynomial(row_polynomial(row_polynomial(q, A), B), C_times)
        left = inner(F, mixed)
        phi_b = adjoint_row_polynomial(Cq_reader, B)
        psi_a = row_polynomial(q, A)
        right = inner(phi_b, psi_a)
        assert left == right


def check_dependency_cube() -> None:
    for depth in range(2, 8):
        for swap in range(depth - 1):
            counts = {"a": 0, "fixed": 0, "joint": 0, "b": 0}
            for bits in product((0, 1), repeat=depth):
                pair = (bits[swap], bits[swap + 1])
                kind = {
                    (0, 0): "a",
                    (0, 1): "fixed",
                    (1, 0): "joint",
                    (1, 1): "b",
                }[pair]
                counts[kind] += 1
            assert set(counts.values()) == {2 ** (depth - 2)}


def check_binary_quantizer_order_property() -> None:
    for a, b in product(range(1, 80), repeat=2):
        joint_additive = b - a
        label = int(joint_additive >= 0)
        assert label == int(a <= b)
    for cutoff in (20, 40, 60):
        assert all(int(2 <= b) == 1 for b in range(cutoff, 80))
        assert all(int(a <= 2) == 0 for a in range(cutoff, 80))


def check_transverse_all_two_cycle() -> None:
    for arity in range(3, 10):
        occurrences = tuple(product(range(arity), (0, 1)))
        A = {(i, epsilon): i for i, epsilon in occurrences}
        theta = {
            (i, 0): i
            for i in range(arity)
        } | {
            (i, 1): (i + 1) % arity
            for i in range(arity)
        }
        p_edges = {
            frozenset(x for x in occurrences if A[x] == value)
            for value in range(arity)
        }
        q_edges = {
            frozenset(x for x in occurrences if theta[x] == value)
            for value in range(arity)
        }
        assert all(len(edge) == 2 for edge in p_edges | q_edges)
        assert p_edges.isdisjoint(q_edges)
        assert len({(A[x], theta[x]) for x in occurrences}) == 2 * arity


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "first-swap mixed-history tensor and the nonlinear atom gate",
        "product_(k=1)^d(A_k+B_k)q",
        "B_j(b)A_(j+1)(a)",
        "not by itself the WAP obstruction",
        "<B_j(b)^* C^*F,A_(j+1)(a)q>",
        "give a concrete\nnonlinear joint-dependence tensor",
        "chi_(gamma,a,b)",
        "M_(gamma,a,b)",
        "p_gamma^g",
        "S_(a,b)",
        "not an orthogonal conditional-expectation projection",
        "fixed-weight frame",
        "Every adjacent swap has the same four corners",
        "The mixed linear block is a matrix coefficient",
        "binary quantizer `1_(r(a,b)>=0)`",
        "continuity-set approximation",
        "The independent all-two cycle gate",
        "P=ker A",
        "Q=ker theta",
        "R-467 proves symmetry",
        "R-499 obtains",
        "`G_cycle-WAP`",
        "`G_atom-cut(full)`",
        "An atom-only\nversion of (6.1) would not by itself settle `G_cycle-WAP`",
        "G_first-stage-WAP",
        "No multiple-mixing theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "the mixed linear block is non-wap",
        "finite labels imply g_atom-cut",
        "r-733 proves the nonlinear atom separation",
        "g_atom-cut is proved",
        "the binary quantizer is an r-749 counterexample",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_word_polynomial_factorization()
    check_four_corner_decomposition()
    check_mixed_linear_reader_is_separated()
    check_dependency_cube()
    check_binary_quantizer_order_property()
    check_transverse_all_two_cycle()
    check_scope_text()
    print("R-765 first-swap joint tensor attack: PASS")
    print("depth-d four-corner operator polynomial: PASS")
    print("mixed linear block is Hilbert-separated: PASS")
    print("nonlinear atom and transverse marked-cycle gates remain OPEN")
    print("full-response G_atom-cut(full) handoff: PASS conditionally")


if __name__ == "__main__":
    main()

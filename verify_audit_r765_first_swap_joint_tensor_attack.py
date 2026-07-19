#!/usr/bin/env python3
"""Independent hostile checks for the R-765 joint-tensor audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r765_first_swap_joint_tensor_attack.md"
FROZEN = {
    "r765_first_swap_joint_tensor_attack.md":
        "55e10ad739a3a5bfc12ef72f0a70de6181baa6539559703ff5537a2af44dcaf8",
    "verify_r765_first_swap_joint_tensor_attack.py":
        "e9566ef837f590ada9a9b65b560af5f1ba7ff4997467b554650ce6bba1edfb6b",
    "cycle_factor_transfer_r467.md":
        "3d1878513b0361ef325b78774e7caa2d39f1d7036e27412a553cb1bed3c068d0",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "polarized_pair_face_intertwining_r494.md":
        "1954f68c1b4a184a2dc0c72707e81b6513c4b10a8c54d6ce84878e8c3c78e124",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
    "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "first_swap_joint_tensor_attack_r765.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r765_first_swap_joint_tensor_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


Monomial = tuple[tuple[str, int, int], ...]
Polynomial = Counter[Monomial]


def multiply(left: Polynomial, right: Polynomial) -> Polynomial:
    answer: Polynomial = Counter()
    for monomial_left, coefficient_left in left.items():
        for monomial_right, coefficient_right in right.items():
            monomial = tuple(sorted(monomial_left + monomial_right))
            answer[monomial] += coefficient_left * coefficient_right
    return answer


def level_polynomial(level: int, roles: int) -> Polynomial:
    return Counter({((side, level, role),): 1
                    for side in ("a", "b")
                    for role in range(roles)})


def check_exact_formal_word_factorization() -> None:
    for roles in range(1, 5):
        for depth in range(1, 6):
            factored: Polynomial = Counter({(): 1})
            for level in range(depth):
                factored = multiply(factored, level_polynomial(level, roles))

            direct: Polynomial = Counter()
            choices = tuple((side, role)
                            for side in ("a", "b")
                            for role in range(roles))
            for word in product(choices, repeat=depth):
                monomial = tuple(sorted(
                    (side, level, role)
                    for level, (side, role) in enumerate(word)
                ))
                direct[monomial] += 1

            assert factored == direct
            assert sum(factored.values()) == (2 * roles) ** depth
            assert set(factored.values()) == {1}


def dependency_kind(monomial: Monomial, left: int, right: int) -> str:
    moves_a = any(side == "a" and level == right
                  for side, level, _ in monomial)
    moves_b = any(side == "b" and level == left
                  for side, level, _ in monomial)
    return {
        (True, False): "a-only",
        (False, False): "frozen",
        (True, True): "joint",
        (False, True): "b-only",
    }[(moves_a, moves_b)]


def check_four_corner_ledger() -> None:
    for roles in range(1, 5):
        for depth in range(2, 7):
            polynomial: Polynomial = Counter({(): 1})
            for level in range(depth):
                polynomial = multiply(polynomial, level_polynomial(level, roles))
            for left in range(depth - 1):
                right = left + 1
                counts = Counter()
                for monomial, coefficient in polynomial.items():
                    counts[dependency_kind(monomial, left, right)] += coefficient
                expected = (2 * roles) ** depth // 4
                assert counts == Counter({
                    "a-only": expected,
                    "frozen": expected,
                    "joint": expected,
                    "b-only": expected,
                })


Vector = tuple[Fraction, ...]


def shift(vector: Vector, power: int) -> Vector:
    return tuple(vector[(index + power) % len(vector)]
                 for index in range(len(vector)))


def add(vectors: tuple[Vector, ...]) -> Vector:
    return tuple(sum((vector[index] for vector in vectors), Fraction(0))
                 for index in range(len(vectors[0])))


def row(vector: Vector, times: tuple[int, ...]) -> Vector:
    return add(tuple(shift(vector, time) for time in times))


def adjoint_row(vector: Vector, times: tuple[int, ...]) -> Vector:
    return add(tuple(shift(vector, -time) for time in times))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def check_fixed_linear_reader_pairing() -> None:
    q = tuple(Fraction(value) for value in
              (1, -2, 4, 0, 3, -1, 5, 2, -3, 6, 1, 7, -4))
    reader = tuple(Fraction(value) for value in
                   (-2, 3, 0, 5, -1, 4, 2, -3, 6, 1, 7, -4, 2))
    c_times = (0, 2, 5, 9)
    c_adjoint_reader = adjoint_row(reader, c_times)
    for a, b in product((3, 7, 11), (4, 8, 12)):
        a_times = tuple((a * role + role * role) % len(q)
                        for role in range(1, 4))
        b_times = tuple((b * role + 2 * role * role) % len(q)
                        for role in range(1, 4))
        mixed = row(row(row(q, a_times), b_times), c_times)
        phi_b = adjoint_row(c_adjoint_reader, b_times)
        psi_a = row(q, a_times)
        assert inner(reader, mixed) == inner(phi_b, psi_a)


def check_frozen_weight_frame() -> None:
    grouped = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    active = (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4))
    eigenvalues = tuple(q / p for p, q in zip(grouped, active))
    assert eigenvalues == (Fraction(1, 2), Fraction(3, 2), Fraction(3, 2))
    assert any(value * value != value for value in eigenvalues)
    delta = min(grouped)
    hs_square = sum((value * value for value in eigenvalues), Fraction(0))
    assert hs_square <= Fraction(len(grouped), 1) / (delta * delta)
    actively_renormalized = tuple(q / q for q in active)
    assert actively_renormalized == (1, 1, 1)
    assert actively_renormalized != eigenvalues


Occurrence = tuple[int, int]


def connected_components(adjacency: dict[tuple[str, int], set[tuple[str, int]]]) -> list[set[tuple[str, int]]]:
    unseen = set(adjacency)
    components: list[set[tuple[str, int]]] = []
    while unseen:
        start = next(iter(unseen))
        queue = deque([start])
        component: set[tuple[str, int]] = set()
        while queue:
            vertex = queue.popleft()
            if vertex in component:
                continue
            component.add(vertex)
            unseen.discard(vertex)
            queue.extend(adjacency[vertex] - component)
        components.append(component)
    return components


def check_transverse_all_two_cycle() -> None:
    for arity in range(3, 10):
        occurrences = tuple(product(range(arity), (0, 1)))
        A = {occurrence: occurrence[0] for occurrence in occurrences}
        theta_aligned = {occurrence: occurrence[0] for occurrence in occurrences}
        theta_cycle = {
            (role, epsilon): role if epsilon == 0 else (role + 1) % arity
            for role, epsilon in occurrences
        }

        aligned_fibers: dict[int, set[Occurrence]] = defaultdict(set)
        cycle_fibers: dict[int, set[Occurrence]] = defaultdict(set)
        p_fibers: dict[int, set[Occurrence]] = defaultdict(set)
        for occurrence in occurrences:
            p_fibers[A[occurrence]].add(occurrence)
            aligned_fibers[theta_aligned[occurrence]].add(occurrence)
            cycle_fibers[theta_cycle[occurrence]].add(occurrence)

        assert all(len(fiber) == 2 for fiber in aligned_fibers.values())
        assert all(len(fiber) == 2 for fiber in cycle_fibers.values())
        assert set(map(frozenset, p_fibers.values())) == set(
            map(frozenset, aligned_fibers.values()))
        assert set(map(frozenset, p_fibers.values())) != set(
            map(frozenset, cycle_fibers.values()))
        assert all(len(p_fibers[A[x]] & cycle_fibers[theta_cycle[x]]) == 1
                   for x in occurrences)

        combined_lines = {(A[x], theta_cycle[x]) for x in occurrences}
        assert len(combined_lines) == 2 * arity

        adjacency: dict[tuple[str, int], set[tuple[str, int]]] = defaultdict(set)
        for occurrence in occurrences:
            left = ("P", A[occurrence])
            right = ("Q", theta_cycle[occurrence])
            adjacency[left].add(right)
            adjacency[right].add(left)
        assert all(len(neighbors) == 2 for neighbors in adjacency.values())
        components = connected_components(adjacency)
        assert len(components) == 1
        assert len(components[0]) == 2 * arity


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT AFTER REVISION.  THE PRIMARY NOW DISTINGUISHES THE FULL-RESPONSE",
        "G_atom-cut(full)",
        "G_atom-cut(atom-only)",
        "q_(gamma,a,b)/p_gamma^g",
        "generally infinite rank",
        "The missing transverse all-two cycle",
        "theta(i,1)=i+1 mod r",
        "P!=Q",
        "complete common-h cycle-type conjugacy-class aggregate",
        "PROVED R467",
        "G_cycle-WAP(marked) OPEN",
        "G_PG-HA OPEN",
        "Strong full-response reading: yes",
        "Atom-only reading: no registered implication",
        "REMOVED IN REVISION",
        "no constant uniform in depth",
        "No graph counterexample and no multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "all-two theta implies aligned p=q; proved",
        "atom-only separation -> fixed-depth first swap; proved",
        "g_cycle-wap proved",
        "g_pg-ha proved",
        "the multiple-mixing theorem follows",
        "a graph counterexample is constructed",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_exact_formal_word_factorization()
    check_four_corner_ledger()
    check_fixed_linear_reader_pairing()
    check_frozen_weight_frame()
    check_transverse_all_two_cycle()
    check_scope_text()
    print("Independent R-765 joint-tensor audit: ACCEPT AFTER REVISION / PASS")
    print("flat, four-corner, fixed-reader, frozen-frame ledgers: PASS")
    print("R467 common-h full class aggregate symmetry: PASS")
    print("material scope finding: marked individual cycle-WAP remains OPEN")
    print("G_atom-cut closes the swap only under the full-response reading")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite checks for R-767A corner-defect/root-cycle reduction."""

from __future__ import annotations

import hashlib
import itertools
import math
import subprocess
import sys
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r767_corner_defect_root_cycle_attack.md"
PINNED = {
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "verify_r766_exact_response_cycle_transpose_attack.py":
        "fd3a98c4e151bb9335ed28ddcc3620008a95e7e32fe1a2cab135c6aa7dea421a",
    "audit_r766_exact_response_cycle_transpose_attack.md":
        "bd2f90d8855969665ba8e1ae0a30fae3cc60a54cd3774d8cc5af9b1898bbb1e5",
    "verify_audit_r766_exact_response_cycle_transpose_attack.py":
        "46f47ec7cb12c4f70fff4dabefa2e4659484637a8434dd30f82e6b0a98b21241",
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "verify_r766_graph_origin_reverse_ha_attack.py":
        "8464e6e7499241b9ebc38e29637b41698284a31f9c104d7047abfb49ad95d8e5",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "exact_response_cycle_transpose_attack_r766.sha256",
        "audit_exact_response_cycle_transpose_attack_r766.sha256",
        "graph_origin_reverse_ha_attack_r766.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in (
        "verify_r766_exact_response_cycle_transpose_attack.py",
        "verify_audit_r766_exact_response_cycle_transpose_attack.py",
        "verify_r766_graph_origin_reverse_ha_attack.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Vector = tuple[Fraction, ...]


def add(left: Vector, right: Vector) -> Vector:
    return tuple(x + y for x, y in zip(left, right))


def sub(left: Vector, right: Vector) -> Vector:
    return tuple(x - y for x, y in zip(left, right))


def scale(value: Fraction, vector: Vector) -> Vector:
    return tuple(value * x for x in vector)


def shift(vector: Vector, power: int) -> Vector:
    return tuple(vector[(index + power) % len(vector)]
                 for index in range(len(vector)))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0)) / len(left)


def p(role: int, value: int) -> int:
    return (role + 1) * value * value + (2 * role + 1) * value


def apply_P(vector: Vector, value: int, roles: int = 2) -> Vector:
    result = tuple(Fraction(0) for _ in vector)
    for role in range(1, roles + 1):
        result = add(result, shift(vector, p(role, value)))
    return result


def direct_flat(q: Vector, L: int, R: int, a: int, b: int,
                roles: int = 2) -> tuple[Vector, tuple[Vector, ...]]:
    words: list[Vector] = []
    for epsilon, role_i, eta, role_k in itertools.product(
            (0, 1), range(1, roles + 1), (0, 1), range(1, roles + 1)):
        time = ((p(role_i, b) if epsilon else p(role_i, L))
                + (p(role_k, R) if eta else p(role_k, a)))
        words.append(shift(q, time))
    normalization = Fraction(1, 2 * roles)
    total = tuple(Fraction(0) for _ in q)
    for word in words:
        total = add(total, word)
    return scale(normalization, total), tuple(words)


def operator_flat(q: Vector, L: int, R: int, a: int, b: int,
                  roles: int = 2) -> Vector:
    left = add(apply_P(q, L, roles), apply_P(q, b, roles))
    # Applying the second polynomial to each term in the first is clearer
    # than attempting pointwise multiplication of Koopman sums.
    result = add(apply_P(left, a, roles), apply_P(left, R, roles))
    return scale(Fraction(1, 2 * roles), result)


def check_flat_factorization_and_coboundary() -> None:
    q = tuple(Fraction(value) for value in (3, -2, 5, -7, 1, 4, -4, 0, 2, -3, 1))
    q = tuple(value - sum(q, Fraction(0)) / len(q) for value in q)
    roles = 2
    normalization = Fraction(1, 2 * roles)
    for L, R, a, b in ((1, 4, 2, 5), (3, 7, 6, 8), (2, 9, 4, 11)):
        v_ab, _ = direct_flat(q, L, R, a, b, roles)
        v_ba, _ = direct_flat(q, L, R, b, a, roles)
        assert v_ab == operator_flat(q, L, R, a, b, roles)
        assert v_ba == operator_flat(q, L, R, b, a, roles)
        fixed_difference = sub(apply_P(q, L, roles), apply_P(q, R, roles))
        rhs = scale(normalization, sub(
            apply_P(fixed_difference, a, roles),
            apply_P(fixed_difference, b, roles),
        ))
        assert sub(v_ab, v_ba) == rhs


def check_product_telescoping_and_signs() -> None:
    natural = (Fraction(2, 3), Fraction(-5, 7), Fraction(11, 13), Fraction(3, 5))
    transported = (Fraction(-1, 2), Fraction(4, 9), Fraction(7, 8), Fraction(-2, 11))
    lhs = math.prod(natural) - math.prod(transported)
    rhs = Fraction(0)
    for index in range(len(natural)):
        rhs += (math.prod(natural[:index])
                * (natural[index] - transported[index])
                * math.prod(transported[index + 1:]))
    assert lhs == rhs

    # Natural minus exact mark: source 00 has R-L, source 11 has L-R.
    vector = tuple(Fraction(x) for x in (1, -2, 4, 0, -3, 2, -2))
    L, R, role = 1, 4, 1
    d = sub(shift(vector, p(role, L)), shift(vector, p(role, R)))
    source_00 = sub(shift(vector, p(role, R)), shift(vector, p(role, L)))
    source_11 = sub(shift(vector, p(role, L)), shift(vector, p(role, R)))
    assert source_00 == scale(Fraction(-1), d)
    assert source_11 == d
    assert sum(d, Fraction(0)) == 0


def fibers(mapping: tuple[int, ...]) -> tuple[frozenset[int], ...]:
    return tuple(
        frozenset(index for index, label in enumerate(mapping) if label == value)
        for value in sorted(set(mapping))
    )


def cycle_size(A: tuple[int, ...], theta: tuple[int, ...]) -> int:
    adjacency: dict[tuple[str, int], set[tuple[str, int]]] = defaultdict(set)
    for left_label, right_label in zip(A, theta):
        left, right = ("P", left_label), ("Q", right_label)
        adjacency[left].add(right)
        adjacency[right].add(left)
    start = next(iter(adjacency))
    seen: set[tuple[str, int]] = set()
    queue = deque([start])
    while queue:
        vertex = queue.popleft()
        if vertex in seen:
            continue
        seen.add(vertex)
        queue.extend(adjacency[vertex] - seen)
    return len(seen)


def check_root_cycle_cut_is_not_a_leaf_chart() -> None:
    for arity in range(3, 9):
        edges = tuple(
            edge for i in range(arity)
            for edge in ((i, i), (i, (i - 1) % arity))
        )
        A = tuple(edge[0] for edge in edges)
        theta = tuple(edge[1] for edge in edges)
        assert all(len(block) == 2 for block in fibers(A))
        assert all(len(block) == 2 for block in fibers(theta))
        assert set(fibers(A)).isdisjoint(fibers(theta))
        assert cycle_size(A, theta) == 2 * arity

        bits = tuple(
            (0 if theta_label == 0 else 1,
             1 if A_label == 0 else 0)
            for A_label, theta_label in edges
        )
        counts = defaultdict(int)
        for bit_pair in bits:
            counts[bit_pair] += 1
        assert counts[(0, 1)] == 1  # 01
        assert counts[(0, 0)] == 1  # 00
        assert counts[(1, 1)] == 1  # 11

        # Deleting one P vertex creates visual degree-one Q endpoints, but
        # the original theta fibers remain degree two: recoloring an edge
        # performs no such deletion.
        retained = [edge for edge in edges if edge[0] != 0]
        retained_q_degrees = defaultdict(int)
        for _, q_label in retained:
            retained_q_degrees[q_label] += 1
        assert sum(degree == 1 for degree in retained_q_degrees.values()) == 2
        assert all(len(block) == 2 for block in fibers(theta))


def response_value(q: Vector, L: int, R: int, a: int, b: int) -> tuple[Fraction, Vector]:
    v, words = direct_flat(q, L, R, a, b, roles=2)
    coefficients = tuple(inner(v, word) for word in words)
    offword = (sum(coefficients, Fraction(0)) ** 2
               - sum((value * value for value in coefficients), Fraction(0)))
    base_response = offword / len(words)
    # Two soft atoms m_+- and p_+-=1/2 give exactly (1/5)^2 times base.
    return base_response / 25, v


def check_positive_soft_response_counterstress() -> None:
    q = tuple(Fraction(value, 17) for value in (
        43, 26, -59, -59, 26, -8, -42, 26, -8,
        -25, 43, -42, 43, -25, 9, 43, 9,
    ))
    assert sum(q, Fraction(0)) == 0
    forward, v_forward = response_value(q, 1, 4, 2, 5)
    backward, v_backward = response_value(q, 1, 4, 5, 2)
    assert max(abs(value) for value in v_forward + v_backward) == Fraction(263, 68)
    assert max(abs(value) for value in v_forward + v_backward) < 5
    assert forward == Fraction(46570471, 133633600)
    assert backward == Fraction(133064269, 267267200)
    assert forward - backward == Fraction(-138143, 924800)
    assert forward != backward

    # Positivity, partition of unity, and exact masses of the soft atoms.
    for v in (v_forward, v_backward):
        m_plus = tuple((1 + value / 5) / 2 for value in v)
        m_minus = tuple((1 - value / 5) / 2 for value in v)
        assert all(value > 0 for value in m_plus + m_minus)
        assert all(x + y == 1 for x, y in zip(m_plus, m_minus))
        assert sum(m_plus, Fraction(0)) / len(m_plus) == Fraction(1, 2)
        assert sum(m_minus, Fraction(0)) / len(m_minus) == Fraction(1, 2)


def check_finite_conditional_operator_identity() -> None:
    # A positive proper-marginal parity joining: z_4=product_(i<4)z_i.
    samples = tuple(
        signs + (math.prod(signs),)
        for signs in itertools.product((-1, 1), repeat=4)
    )
    weight = Fraction(1, len(samples))
    # Split coordinate 0 from the remote four coordinates.
    x = lambda z: Fraction(2 * z + 1)
    d = lambda z: Fraction(z)
    remote = lambda rest: Fraction(rest[0] - 2 * rest[1] + rest[2] * rest[3])
    direct = sum((weight * x(sample[0]) * d(sample[0]) * remote(sample[1:])
                  for sample in samples), Fraction(0))
    conditional: dict[int, Fraction] = {}
    for root in (-1, 1):
        fiber = [sample for sample in samples if sample[0] == root]
        conditional[root] = sum((remote(sample[1:]) for sample in fiber), Fraction(0)) / len(fiber)
    pairing = sum((Fraction(1, 2) * x(root) * d(root) * conditional[root]
                   for root in (-1, 1)), Fraction(0))
    assert direct == pairing


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "corner-defect telescoping and the root-cycle weak--weak barrier",
        "[P(L)-P(R)][P(a)-P(b)]q",
        "d_(i,f)=(U^[p_i(L)]-U^[p_i(R)])f",
        "source 00: g_t-h_t=-",
        "source 11: g_t-h_t=+",
        "G_corner-transpose-defect",
        "does **not** produce a legal R-507 singleton fiber",
        "K_(kappa,d)=P_0 M_d V_kappa P_top",
        "product_(a<r) int g_(a,n)dmu+D_n(kappa)",
        "Both vectors in",
        "`G_PG-HA` does not logically imply the corner result",
        "`G_PG-synchronized-root`",
        "same synchronized weak--weak obstruction as R-766B",
        "compact  iff  kappa=mu^[r]",
        "Exact finite positive counterstress",
        "-138143/924800 !=0",
        "G_flat-previsible-table",
        "No graph-origin counterexample and no multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "the root-cycle defect is proved to vanish",
        "r-507 applies after visually cutting the root",
        "g_pg-ha is already proved",
        "compactness follows from graph origin",
        "the finite cyclic stress is a graph counterexample",
        "mixing of all orders is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_flat_factorization_and_coboundary()
    check_product_telescoping_and_signs()
    check_root_cycle_cut_is_not_a_leaf_chart()
    check_positive_soft_response_counterstress()
    check_finite_conditional_operator_identity()
    check_scope_text()
    print("R-767A corner-defect root-cycle attack: PASS")
    print("flat and response defects: EXACTLY TELESCOPED")
    print("root-cycle tail: SYNCHRONIZED WEAK-WEAK / SAME SHAPE AS PG-HA")
    print("literal reduction to registered singleton PG-HA: NOT PROVED")


if __name__ == "__main__":
    main()

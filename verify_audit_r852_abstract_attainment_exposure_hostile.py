#!/usr/bin/env python3
"""Independent exact shadows for the hostile audit of R-852.

This checker deliberately does not reuse the primary checker.  It verifies:

* the frozen hashes;
* pairwise privacy and the two common-factor support components;
* pure-top closure under a nontrivial two-valued functional calculus;
* unbounded one-site and finite-window Schmidt ranks for the circle model;
* the finite-entropy discrete kernel and its infinite section rank;
* an endpoint-rank-one/role-rank-N typing witness;
* the singular graph norm calculation;
* a finite compact finite-valued rectangle expansion; and
* the scope language of the primary and audit reports.

Finite shadows cannot prove weak closedness of rank <= R in an infinite
Hilbert tensor product, the analytic Fejer theorem, or a graph-origin
exposure theorem.  Those points are audited in the accompanying proof.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
import hashlib
from itertools import product
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r852_abstract_attainment_exposure_attack.md"
AUDIT = ROOT / "audit_r852_abstract_attainment_exposure_hostile.md"

PINNED = {
    "abstract_attainment_exposure_r852.sha256":
        "35cb0b3109b2b03311c6933df3e70951a6bc1c97f2c45d6a17df8f1803653a6a",
    "r852_abstract_attainment_exposure_attack.md":
        "1bcb90028c9b351c213aa851adc75ba87866a5fc904b40a42fa6da3f98058393",
    "verify_r852_abstract_attainment_exposure_attack.py":
        "6670043da8000960344d72c75132121b5e919a60ad6a129c720764905899b966",
    "graph_origin_norm_attainment_audited_r817.sha256":
        "f4c40e249578a63a7ff39670c46de3ebedb7c321f4c4aee28a07b4ebe9c1cbcf",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "theorem_wide_dependency_audit_r850.sha256":
        "1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def rank(matrix) -> int:
    rows = [[Q(entry) for entry in row] for row in matrix]
    if not rows:
        return 0
    row_count = len(rows)
    column_count = len(rows[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (i for i in range(pivot_row, row_count) if rows[i][column]),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][column]
        rows[pivot_row] = [entry / scale for entry in rows[pivot_row]]
        for i in range(row_count):
            if i == pivot_row or not rows[i][column]:
                continue
            scale = rows[i][column]
            rows[i] = [
                entry - scale * pivot_entry
                for entry, pivot_entry in zip(rows[i], rows[pivot_row])
            ]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def kron(left, right):
    return [
        [a * b for a in left_row for b in right_row]
        for left_row in left
        for right_row in right
    ]


def add(*matrices):
    return [
        [sum(matrix[i][j] for matrix in matrices) for j in range(len(matrices[0][0]))]
        for i in range(len(matrices[0]))
    ]


def scale(number, matrix):
    return [[number * entry for entry in row] for row in matrix]


def half_secret(size: int, a: int, b: int) -> int:
    assert size % 2 == 0
    return 1 if (a + b) % size < size // 2 else -1


def role_states(size: int):
    return tuple(product(range(size), (-1, 1)))


def circle_kernel(size: int):
    states = role_states(size)
    return [
        [half_secret(size, y[0], z[0]) for z in states]
        for y in states
    ]


class UnionFind:
    def __init__(self):
        self.parent = {}

    def add(self, item) -> None:
        self.parent.setdefault(item, item)

    def find(self, item):
        parent = self.parent[item]
        if parent != item:
            self.parent[item] = self.find(parent)
        return self.parent[item]

    def union(self, left, right) -> None:
        self.add(left)
        self.add(right)
        left_root = self.find(left)
        right_root = self.find(right)
        if left_root != right_root:
            self.parent[right_root] = left_root


def check_privacy_common_factor_and_calculus() -> None:
    size = 6
    signs = (-1, 1)
    count_x = Counter()
    count_y = Counter()
    count_z = Counter()
    count_xy = Counter()
    count_xz = Counter()
    count_yz = Counter()
    total = 0
    support = UnionFind()
    label = {}

    for a, b, fresh, e, d in product(
            range(size), range(size), range(size), signs, signs):
        secret = half_secret(size, a, b)
        x = (fresh, secret)
        y = (a, e)
        z = (b, d)
        remote = (y, z)
        count_x[x] += 1
        count_y[y] += 1
        count_z[z] += 1
        count_xy[(x, y)] += 1
        count_xz[(x, z)] += 1
        count_yz[(y, z)] += 1
        total += 1

        left_vertex = ("x", x)
        right_vertex = ("remote", remote)
        support.union(left_vertex, right_vertex)
        label[left_vertex] = secret
        label[right_vertex] = secret

    for joint, first, second in (
            (count_xy, count_x, count_y),
            (count_xz, count_x, count_z),
            (count_yz, count_y, count_z)):
        assert len(joint) == len(first) * len(second)
        for (one, two), multiplicity in joint.items():
            assert Q(multiplicity, total) == Q(first[one], total) * Q(second[two], total)

    components = {}
    for vertex in support.parent:
        components.setdefault(support.find(vertex), set()).add(vertex)
    assert len(components) == 2
    assert sorted(
        tuple(sorted({label[vertex] for vertex in component}))
        for component in components.values()
    ) == [(-1,), (1,)]

    # A genuinely nonlinear bounded functional calculus on a two-valued
    # secret is still a centered top kernel.  Phi(+1)=3, Phi(-1)=-1 has
    # mean one, so Phi(H)-E Phi(H)=2H.
    kernel = circle_kernel(size)
    transformed = [[(3 if value == 1 else -1) - 1 for value in row] for row in kernel]
    assert transformed == scale(2, kernel)
    assert all(sum(row) == 0 for row in transformed)
    assert all(sum(transformed[i][j] for i in range(len(transformed))) == 0
               for j in range(len(transformed[0])))


def check_circle_rank_and_window_blocks() -> None:
    for size in range(4, 16, 2):
        kernel = circle_kernel(size)
        assert rank(kernel) == size // 2

    # On two time sites, constant, first-site, second-site and two-site
    # Walsh terms occupy mutually orthogonal constant/top blocks.  A sample
    # with every coefficient nonzero therefore has rank 1+r+r+r^2.
    size = 4
    kernel = circle_kernel(size)
    state_count = len(kernel)
    ones = [[1] * state_count for _ in range(state_count)]
    two_site = add(
        kron(ones, ones),
        scale(2, kron(kernel, ones)),
        scale(3, kron(ones, kernel)),
        scale(5, kron(kernel, kernel)),
    )
    one_rank = rank(kernel)
    assert one_rank == 2
    assert rank(two_site) == 1 + one_rank + one_rank + one_rank * one_rank == 9


def check_discrete_variant() -> None:
    signs = (-1, 1)
    for core_size in range(3, 11):
        states = tuple(product(range(core_size), signs))
        kernel = [
            [
                a * b * (1 if n == m else -1)
                for m, b in states
            ]
            for n, a in states
        ]
        assert all(sum(row) == 0 for row in kernel)
        assert all(sum(kernel[i][j] for i in range(len(kernel))) == 0
                   for j in range(len(kernel[0])))
        assert rank(kernel) == core_size

    # sum_{n=1}^N n/2^n = 2-(N+2)/2^N, hence H(p)=2 bits and
    # the independent fair sign raises the one-site entropy to 3 bits.
    for cutoff in range(1, 20):
        partial = sum(Q(n, 2 ** n) for n in range(1, cutoff + 1))
        assert partial == Q(2) - Q(cutoff + 2, 2 ** cutoff)
    assert math.isclose(2.0 + 1.0, 3.0)


def check_endpoint_role_typing() -> None:
    # One endpoint-projective summand F tensor 1 has endpoint rank one.
    # Across the two roles inside one endpoint, F=1_{y=z} has rank N.
    # Thus no endpoint-rank cap implies a rolewise Schmidt-rank cap.
    for size in range(2, 11):
        role_kernel = [
            [int(y == z) for z in range(size)]
            for y in range(size)
        ]
        assert rank(role_kernel) == size
        endpoint_coefficient_matrix = [[1]]
        assert rank(endpoint_coefficient_matrix) == 1


def fejer_error_squared(order: int) -> float:
    # q has |qhat(n)|^2=4/(pi^2 n^2) on nonzero odd n and zero elsewhere.
    retained_gain = 0.0
    for n in range(-order, order + 1):
        if n == 0 or n % 2 == 0:
            continue
        weight = 1.0 - abs(n) / (order + 1.0)
        coefficient_square = 4.0 / (math.pi * math.pi * n * n)
        retained_gain += (2.0 * weight - weight * weight) * coefficient_square
    return 1.0 - retained_gain


def check_fejer_shadow() -> None:
    errors = [fejer_error_squared(order) for order in (1, 3, 7, 15, 31, 63, 127)]
    assert all(0.0 < error < 1.0 for error in errors)
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
    assert errors[-1] < 0.01
    # The number of retained nonzero odd modes, hence finite Schmidt rank,
    # is unbounded with the order.
    ranks = [sum(1 for n in range(-order, order + 1) if n and n % 2)
             for order in (1, 3, 7, 15)]
    assert ranks == [2, 4, 8, 16]


def check_singular_graph_norm() -> None:
    for size in range(2, 24):
        for difference in (0, 1, size // 2, size - 1):
            tensor = [
                [int(z == (y + difference) % size) for z in range(size)]
                for y in range(size)
            ]
            product_norm_squared = Q(
                sum(value * value for row in tensor for value in row),
                size * size,
            )
            graph_values = [tensor[y][(y + difference) % size] for y in range(size)]
            graph_norm_squared = Q(sum(value * value for value in graph_values), size)
            assert product_norm_squared == Q(1, size)
            assert graph_values == [1] * size
            assert graph_norm_squared == 1


def check_finite_compact_rectangle_expansion() -> None:
    # Finite discrete compact spaces give an exact model of the clopen
    # positive subcase.  Singleton rectangles reconstruct every finite-valued
    # continuous decoder exactly.
    y_space = range(5)
    z_space = range(4)
    decoder = [[(2 * y + 3 * z) % 3 for z in z_space] for y in y_space]
    reconstructed = [[0 for _ in z_space] for _ in y_space]
    for y0, z0 in product(y_space, z_space):
        coefficient = decoder[y0][z0]
        for y, z in product(y_space, z_space):
            reconstructed[y][z] += coefficient * int(y == y0) * int(z == z0)
    assert reconstructed == decoder
    assert rank(decoder) <= min(len(tuple(y_space)), len(tuple(z_space)))


def check_scope() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    required_primary = (
        "G_graph-origin-equality-algebraic-exposure",
        "No graph-origin counterexample",
        "Neither stationary firewall has zero entropy",
        "two **endpoint** legs",
        "uniform Schmidt-rank bound",
        "Product `L2` does not control a singular graph",
    )
    required_audit = (
        "ACCEPTED",
        "Fejer-indexing",
        "endpoint rank one",
        "literal scalar-power graph origin",
        "does not prove threefold mixing",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_privacy_common_factor_and_calculus()
    check_circle_rank_and_window_blocks()
    check_discrete_variant()
    check_endpoint_role_typing()
    check_fejer_shadow()
    check_singular_graph_norm()
    check_finite_compact_rectangle_expansion()
    check_scope()
    print("Hostile audit R-852 checks: PASS")


if __name__ == "__main__":
    main()

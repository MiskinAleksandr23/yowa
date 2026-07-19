#!/usr/bin/env python3
"""Exact finite shadows for R-852.

The checker verifies balanced half-circle circulant secrets, pairwise product
laws with equal role marginals, the two-component common-factor graph,
unbounded finite-shadow Schmidt rank, tensor-product/Walsh rank growth, a
finite-entropy discrete infinite-rank shadow, and the singular graph
restriction discontinuity.

It does not turn the stationary firewall into an off-diagonal graph cluster,
prove a zero-entropy exposure theorem, close C4, or prove multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r852_abstract_attainment_exposure_attack.md"

PINNED = {
    "graph_origin_norm_attainment_audited_r817.sha256":
        "f4c40e249578a63a7ff39670c46de3ebedb7c321f4c4aee28a07b4ebe9c1cbcf",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "theorem_wide_dependency_audit_r850.sha256":
        "1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba",
    "r850_theorem_wide_dependency_audit.md":
        "171c3373c9ffde7962d5b5de85cd0979b08bc8afa335f086062427bb4fd34a52",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def matrix_rank(matrix) -> int:
    """Gaussian rank over Q, suitable for the exact sign matrices below."""
    rows = [list(map(F, row)) for row in matrix]
    if not rows:
        return 0
    row_count = len(rows)
    column_count = len(rows[0])
    pivot_row = 0
    for column in range(column_count):
        pivot = next(
            (row for row in range(pivot_row, row_count) if rows[row][column]),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        scale = rows[pivot_row][column]
        rows[pivot_row] = [entry / scale for entry in rows[pivot_row]]
        for row in range(row_count):
            if row == pivot_row or not rows[row][column]:
                continue
            scale = rows[row][column]
            rows[row] = [
                entry - scale * pivot_entry
                for entry, pivot_entry in zip(rows[row], rows[pivot_row])
            ]
        pivot_row += 1
        if pivot_row == row_count:
            break
    return pivot_row


def kronecker(left, right):
    return [
        [left_entry * right_entry for left_entry in left_row for right_entry in right_row]
        for left_row in left
        for right_row in right
    ]


def half_circle_secret(size: int, left: int, right: int) -> int:
    assert size % 2 == 0
    return 1 if (left + right) % size < size // 2 else -1


def half_circle_matrix(size: int):
    return [
        [half_circle_secret(size, left, right) for right in range(size)]
        for left in range(size)
    ]


def augmented_matrix(size: int):
    """Add the unused fair sign to each role, as in Omega=T x {+-1}."""
    states = tuple(product(range(size), (-1, 1)))
    return [
        [half_circle_secret(size, left[0], right[0]) for right in states]
        for left in states
    ]


def check_balanced_circulant_rank_growth() -> None:
    for size in range(4, 18, 2):
        matrix = half_circle_matrix(size)
        assert all(sum(row) == 0 for row in matrix)
        assert all(sum(matrix[row][column] for row in range(size)) == 0
                   for column in range(size))
        # The discrete half-circle Fourier support consists of the odd modes.
        assert matrix_rank(matrix) == size // 2

        augmented = augmented_matrix(size)
        assert matrix_rank(augmented) == size // 2


def check_pairwise_product_law() -> None:
    size = 6
    signs = (-1, 1)
    count_x = Counter()
    count_y = Counter()
    count_z = Counter()
    count_xy = Counter()
    count_xz = Counter()
    count_yz = Counter()
    total = 0
    for left, right, fresh, left_sign, right_sign in product(
            range(size), range(size), range(size), signs, signs):
        secret = half_circle_secret(size, left, right)
        x = (fresh, secret)
        y = (left, left_sign)
        z = (right, right_sign)
        count_x[x] += 1
        count_y[y] += 1
        count_z[z] += 1
        count_xy[(x, y)] += 1
        count_xz[(x, z)] += 1
        count_yz[(y, z)] += 1
        total += 1

    assert len(count_x) == len(count_y) == len(count_z) == 2 * size
    assert set(count_x.values()) == set(count_y.values()) == set(count_z.values())
    for joint, first, second in (
            (count_xy, count_x, count_y),
            (count_xz, count_x, count_z),
            (count_yz, count_y, count_z)):
        assert len(joint) == len(first) * len(second)
        for (one, two), multiplicity in joint.items():
            assert F(multiplicity, total) == F(first[one], total) * F(second[two], total)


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


def check_common_factor_components() -> None:
    """The support bipartite graph has exactly the two secret components."""
    size = 6
    signs = (-1, 1)
    union_find = UnionFind()
    vertex_secret = {}
    for left, right, left_sign, right_sign in product(
            range(size), range(size), signs, signs):
        secret = half_circle_secret(size, left, right)
        remote = ("remote", left, left_sign, right, right_sign)
        vertex_secret[remote] = secret
        for fresh in range(size):
            root = ("root", fresh, secret)
            vertex_secret[root] = secret
            union_find.union(root, remote)

    components = {}
    for vertex in union_find.parent:
        components.setdefault(union_find.find(vertex), set()).add(vertex)
    assert len(components) == 2
    labels = sorted(
        tuple(sorted({vertex_secret[vertex] for vertex in component}))
        for component in components.values()
    )
    assert labels == [(-1,), (1,)]


def check_walsh_tensor_rank_growth() -> None:
    # A one-site nonconstant secret has rank size/2.  A Walsh monomial on
    # two sites is its tensor square, so the ranks multiply.  Adding the
    # constant Walsh block adds one orthogonal rank-one mode.
    size = 4
    one_site = augmented_matrix(size)
    rank = matrix_rank(one_site)
    assert rank == 2
    two_sites = kronecker(one_site, one_site)
    assert matrix_rank(two_sites) == rank * rank == 4

    constant_plus_secret = [
        [1 + entry for entry in row]
        for row in one_site
    ]
    assert matrix_rank(constant_plus_secret) == rank + 1


def check_discrete_finite_entropy_shadow() -> None:
    # q((n,a),(m,b))=a*b*(+1 on the diagonal, -1 off it).
    # The fair signs make every row and column balanced for arbitrary core
    # weights; the core section rank grows without bound.
    for core_size in range(3, 11):
        states = tuple(product(range(core_size), (-1, 1)))
        kernel = [
            [
                left_sign * right_sign * (1 if left == right else -1)
                for right, right_sign in states
            ]
            for left, left_sign in states
        ]
        assert all(sum(row) == 0 for row in kernel)
        assert all(sum(kernel[row][column] for row in range(len(states))) == 0
                   for column in range(len(states)))
        assert matrix_rank(kernel) == core_size


def check_singular_graph_restriction() -> None:
    # Finite-cycle version of w_(N,d)=sum_i 1_i tensor 1_(i+d).
    for size in range(2, 21):
        for difference in (0, 1, size // 2, size - 1):
            tensor = [
                [int(right == (left + difference) % size)
                 for right in range(size)]
                for left in range(size)
            ]
            product_norm_squared = F(
                sum(entry * entry for row in tensor for entry in row),
                size * size,
            )
            graph_values = [
                tensor[left][(left + difference) % size]
                for left in range(size)
            ]
            graph_norm_squared = F(sum(value * value for value in graph_values), size)
            assert product_norm_squared == F(1, size)
            assert graph_values == [1] * size
            assert graph_norm_squared == 1


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "G_graph-origin-equality-algebraic-exposure",
        "the R-817 weak limit remains bounded",
        "every nonconstant member of that common space has infinite Schmidt rank",
        "Product `L2` does not control a singular graph",
        "No graph-origin counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_balanced_circulant_rank_growth()
    check_pairwise_product_law()
    check_common_factor_components()
    check_walsh_tensor_rank_growth()
    check_discrete_finite_entropy_shadow()
    check_singular_graph_restriction()
    check_report_scope()
    print("R-852 abstract attainment exposure checks: PASS")


if __name__ == "__main__":
    main()

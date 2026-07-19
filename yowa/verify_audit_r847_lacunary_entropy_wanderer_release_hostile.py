#!/usr/bin/env python3
"""Independent deterministic checks for the hostile R-847 audit.

These finite exact shadows verify the binary OA ranks and entropies, a
sparse entropy schedule, the six-time/fifteen-difference selector, a
noncommuting moving-range projection identity, the compressed unitary
cocycle identity, and the moving-modulus packet carrier.  They do not prove
the still-open graph-origin release or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib
import math


ROOT = Path(__file__).resolve().parent
PRIMARY_MANIFEST = ROOT / "lacunary_entropy_wanderer_release_r847.sha256"
PRIMARY_MANIFEST_SHA = (
    "fd10213cfb1f29283384f79d4a722b76dc2729ec3a4614b1b769a69e1c170c87"
)
PRIMARY = {
    "r847_lacunary_entropy_release_attack.md":
        "8e30468df6f36416b71d73f49770eea251899123132f691555ee3f7114c03abd",
    "verify_r847_lacunary_entropy_release_attack.py":
        "b5ce01d338e66be4093e4232eb4fc92550bd753186e0b15e578fcd56f708e072",
}


Matrix = tuple[tuple[F, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    assert sha(PRIMARY_MANIFEST) == PRIMARY_MANIFEST_SHA
    manifest_text = PRIMARY_MANIFEST.read_text()
    for name, expected in PRIMARY.items():
        assert sha(ROOT / name) == expected
        assert f"{expected}  {name}" in manifest_text


def transpose(a: Matrix) -> Matrix:
    return tuple(tuple(a[j][i] for j in range(len(a)))
                 for i in range(len(a[0])))


def matmul(a: Matrix, b: Matrix) -> Matrix:
    bt = transpose(b)
    return tuple(tuple(sum((x * y for x, y in zip(row, col)), F(0))
                       for col in bt) for row in a)


def add(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x + y for x, y in zip(ar, br))
                 for ar, br in zip(a, b))


def sub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x - y for x, y in zip(ar, br))
                 for ar, br in zip(a, b))


def scale(c: F, a: Matrix) -> Matrix:
    return tuple(tuple(c * x for x in row) for row in a)


def identity(n: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(n)) for i in range(n))


def diagonal(values: tuple[F, ...]) -> Matrix:
    n = len(values)
    return tuple(tuple(values[i] if i == j else F(0) for j in range(n))
                 for i in range(n))


def inverse(a: Matrix) -> Matrix:
    n = len(a)
    rows = [list(a[i]) + list(identity(n)[i]) for i in range(n)]
    for column in range(n):
        pivot = next(row for row in range(column, n)
                     if rows[row][column] != 0)
        rows[column], rows[pivot] = rows[pivot], rows[column]
        divisor = rows[column][column]
        rows[column] = [entry / divisor for entry in rows[column]]
        for row in range(n):
            if row == column:
                continue
            factor = rows[row][column]
            rows[row] = [x - factor * y
                         for x, y in zip(rows[row], rows[column])]
    return tuple(tuple(row[n:]) for row in rows)


def gf2_rank(vectors: tuple[int, ...]) -> int:
    basis: dict[int, int] = {}
    for value in vectors:
        x = value
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)


def check_binary_oa_by_rank() -> None:
    exhaustive_sizes = {2, 3, 4, 7, 8, 15, 16, 31, 32, 63, 64, 127}
    for n in range(1, 513):
        m = math.ceil(math.log2(n + 1))
        forms = tuple(range(1, n + 1))
        assert gf2_rank(forms) == m

        # Put S in coefficient position m.  Rank is entropy in fair bits.
        y_forms = forms
        z_forms = tuple((1 << m) | form for form in forms)
        catalogue = tuple(value for pair in zip(y_forms, z_forms)
                          for value in pair)
        assert len(set(catalogue)) == 2 * n
        assert gf2_rank(catalogue) == m + 1
        # In F_2, distinct nonzero vectors automatically have rank two.
        assert all(value !=0 for value in catalogue)

        if n in exhaustive_sizes:
            assert all(gf2_rank((left, right)) == 2
                       for left, right in combinations(catalogue, 2))
            for left, right in combinations(range(n), 2):
                rows = (y_forms[left], z_forms[left],
                        y_forms[right], z_forms[right])
                assert gf2_rank(rows) == 3


def binary_entropy(p: float) -> float:
    if p == 0.0 or p == 1.0:
        return 0.0
    return -p * math.log2(p) - (1.0 - p) * math.log2(1.0 - p)


def check_quantized_information_shadow() -> None:
    # alpha is fair and alpha_j=alpha xor E_j with independent error p_j.
    # The joint row mismatch tends to zero and I(alpha_j;alpha_k)->1.
    previous = -1.0
    for exponent in range(2, 18):
        p = 2.0 ** (-exponent)
        mismatch = 2.0 * p * (1.0 - p)
        mutual_information = 1.0 - binary_entropy(mismatch)
        assert mismatch <=2.0 * p
        assert mutual_information > previous
        previous = mutual_information
    assert previous >0.999


def check_sparse_entropy_shadow() -> None:
    # Stationary binary Markov chain with correlation rho=1/2.  Across a
    # gap g, the flip probability is (1-rho**g)/2.  Increasing gaps can
    # make each conditional entropy deficit smaller than any stage error.
    rho = 0.5
    total_entropy = 1.0
    last_gap = 0
    for stage in range(2, 18):
        epsilon = 2.0 ** (-stage)
        gap = max(stage, last_gap + 1)
        while 1.0 - binary_entropy((1.0 - rho ** gap) / 2.0) >= epsilon:
            gap += 1
        assert gap > last_gap
        assert gap >=stage
        total_entropy += binary_entropy((1.0 - rho ** gap) / 2.0)
        assert total_entropy >=stage - sum(2.0 ** (-i)
                                            for i in range(2, stage + 1))
        last_gap = gap


def packet_times(index: int) -> tuple[int, int]:
    # a_n=M, b_n=2M, d_n=M, so packet times are -2M and -M.
    magnitude = 10 ** (3 * index)
    return -2 * magnitude, -magnitude


def check_legal_three_row_selector() -> None:
    # A synthetic triangular crossed-Gram ledger with the same exact
    # quantifier structure: L_i exists and tends to Theta.
    theta = diagonal((F(9, 25), F(16, 25)))

    def crossed(i: int, k: int) -> Matrix:
        assert i != k
        error = F(1, i + 1) + F(1, k + 1)
        return add(theta, diagonal((error, -error)))

    previous_error = None
    for level in range(1, 9):
        i, j, k = 6 * level, 6 * level + 2, 6 * level + 5
        assert i < j < k
        times = packet_times(i) + packet_times(j) + packet_times(k)
        differences = tuple(abs(x - y) for x, y in combinations(times, 2))
        assert len(differences) == 15
        assert len(set(times)) == 6
        assert min(differences) >level

        errors = []
        for left, right in ((i, j), (j, k), (i, k)):
            matrix = crossed(left, right)
            errors.append(max(abs(matrix[r][c] - theta[r][c])
                              for r in range(2) for c in range(2)))
        current_error = max(errors)
        if previous_error is not None:
            assert current_error <previous_error
        previous_error = current_error


def embed(blocks: tuple[Matrix, ...]) -> Matrix:
    # Vertically concatenate matrices with the same number of columns.
    return tuple(row for block in blocks for row in block)


def zero(rows: int, columns: int) -> Matrix:
    return tuple(tuple(F(0) for _ in range(columns)) for _ in range(rows))


def check_moving_range_projection() -> None:
    theta = diagonal((F(9, 25), F(16, 25)))
    common = diagonal((F(3, 5), F(4, 5)))
    defect = diagonal((F(4, 5), F(3, 5)))
    z = zero(2, 2)
    base = (
        embed((common, defect, z, z)),
        embed((common, z, defect, z)),
        embed((common, z, z, defect)),
    )
    assert all(matmul(transpose(j), j) ==identity(2) for j in base)
    assert all(matmul(transpose(base[left]), base[right]) ==theta
               for left, right in combinations(range(3), 2))

    # Noncommuting invertible deformations ensure the test is not reduced
    # to the diagonal special case used by the primary checker.
    s_i = ((F(1), F(1, 3)), (F(1, 4), F(5, 4)))
    s_j = ((F(6, 5), F(-1, 5)), (F(2, 7), F(9, 8)))
    s_k = ((F(7, 6), F(1, 2)), (F(-1, 3), F(4, 3)))
    k_i, k_j, k_k = (matmul(base[0], s_i), matmul(base[1], s_j),
                     matmul(base[2], s_k))

    g_j = matmul(transpose(k_j), k_j)
    projection = matmul(matmul(k_j, inverse(g_j)), transpose(k_j))
    bridge = matmul(matmul(transpose(k_i),
                           sub(identity(8), projection)), k_k)
    expected = matmul(matmul(transpose(s_i),
                             sub(theta, matmul(theta, theta))), s_k)
    assert bridge ==expected
    assert matmul(projection, projection) ==projection
    assert transpose(projection) ==projection


def rational_rotation(c: F, s: F) -> Matrix:
    # Rotate the first P coordinate into the first Q coordinate, and the
    # second P coordinate into the second Q coordinate.
    return ((c, F(0), -s, F(0)),
            (F(0), c, F(0), -s),
            (s, F(0), c, F(0)),
            (F(0), s, F(0), c))


def check_compressed_unitary_cocycle() -> None:
    # Three exact rational orthogonal matrices; P is the first two axes.
    v_i = identity(4)
    v_j = rational_rotation(F(3, 5), F(4, 5))
    v_k = rational_rotation(F(5, 13), F(12, 13))
    p = diagonal((F(1), F(1), F(0), F(0)))
    q = sub(identity(4), p)

    def relative(left: Matrix, right: Matrix) -> Matrix:
        return matmul(transpose(left), right)

    r_ij = relative(v_i, v_j)
    r_jk = relative(v_j, v_k)
    r_ik = relative(v_i, v_k)
    assert matmul(r_ij, r_jk) ==r_ik
    lhs = matmul(matmul(p, r_ik), p)
    through_p = matmul(matmul(matmul(matmul(p, r_ij), p), r_jk), p)
    through_q = matmul(matmul(matmul(matmul(p, r_ij), q), r_jk), p)
    assert lhs ==add(through_p, through_q)


def shift_matrix(size: int, amount: int) -> Matrix:
    return tuple(tuple(F(int(column ==(row + amount) % size))
                       for column in range(size)) for row in range(size))


def shift_vector(vector: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(vector)
    return tuple(vector[(row + amount) % size] for row in range(size))


def packet(size: int, f: tuple[F, ...], a: int, b: int) -> Matrix:
    d = b - a
    multiplier = diagonal(shift_vector(f, -b))
    return matmul(multiplier, shift_matrix(size, -d))


def check_moving_modulus_carrier() -> None:
    size = 13
    f = tuple(F(((5 * x * x + 7 * x + 3) % 17) - 8, 7)
              for x in range(size))
    rows = ((1, 6), (4, 15), (8, 25))
    z_i, z_j, z_k = tuple(packet(size, f, a, b) for a, b in rows)
    carrier = diagonal(shift_vector(tuple(value * value for value in f),
                                    -rows[1][1]))
    left = matmul(matmul(matmul(transpose(z_i), z_j), transpose(z_j)), z_k)
    right = matmul(matmul(transpose(z_i), carrier), z_k)
    assert left ==right
    assert carrier !=scale(sum((value * value for value in f), F(0))
                              / size, identity(size))


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(ROOT / "r847_lacunary_entropy_release_attack.md")
    audit = normalized(ROOT / "audit_r847_lacunary_entropy_wanderer_release_hostile.md")
    primary_required = (
        "g_graph-origin-lacunary-wanderer-release",
        "r-847 proves neither release",
        "multiple mixing theorem; open",
        "same-one-t graph-origin counterexample; none",
    )
    audit_required = (
        "pass / accepted unchanged",
        "all-fifteen-differences selector",
        "theta-theta^2",
        "twofold mixing -> mixing of all finite orders; open",
        "same-one-t graph-origin counterexample; none",
    )
    assert all(phrase in primary for phrase in primary_required)
    assert all(phrase in audit for phrase in audit_required)


def main() -> None:
    check_frozen_primary()
    check_binary_oa_by_rank()
    check_quantized_information_shadow()
    check_sparse_entropy_shadow()
    check_legal_three_row_selector()
    check_moving_range_projection()
    check_compressed_unitary_cocycle()
    check_moving_modulus_carrier()
    check_scope()
    print("R-853 hostile audit of R-847: PASS")
    print("R-847 primary bundle: ACCEPTED UNCHANGED")
    print("graph-origin lacunary-wanderer release: OPEN")


if __name__ == "__main__":
    main()

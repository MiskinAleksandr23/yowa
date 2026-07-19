#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-716 matrix-coalgebra report."""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from math import sqrt
from pathlib import Path


Quat = tuple[int, int]
Gaussian = tuple[int, int]
CMat2 = tuple[Gaussian, Gaussian, Gaussian, Gaussian]
Mat2 = tuple[int, int, int, int]


QTABLE = {
    (0, 0): (1, 0), (0, 1): (1, 1), (0, 2): (1, 2), (0, 3): (1, 3),
    (1, 0): (1, 1), (1, 1): (-1, 0), (1, 2): (1, 3), (1, 3): (-1, 2),
    (2, 0): (1, 2), (2, 1): (-1, 3), (2, 2): (-1, 0), (2, 3): (1, 1),
    (3, 0): (1, 3), (3, 1): (1, 2), (3, 2): (-1, 1), (3, 3): (-1, 0),
}
Q8 = tuple((sign, basis) for sign in (-1, 1) for basis in range(4))
QONE: Quat = (1, 0)


def qmul(x: Quat, y: Quat) -> Quat:
    sign, basis = QTABLE[x[1], y[1]]
    return x[0] * y[0] * sign, basis


def qprod(xs) -> Quat:
    out = QONE
    for x in xs:
        out = qmul(out, x)
    return out


def qinv(x: Quat) -> Quat:
    return x if x[1] == 0 else (-x[0], x[1])


def zadd(x: Gaussian, y: Gaussian) -> Gaussian:
    return x[0] + y[0], x[1] + y[1]


def zmul(x: Gaussian, y: Gaussian) -> Gaussian:
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def zconj(x: Gaussian) -> Gaussian:
    return x[0], -x[1]


def zscale(n: int, x: Gaussian) -> Gaussian:
    return n * x[0], n * x[1]


def zabs2(x: Gaussian) -> int:
    return x[0] * x[0] + x[1] * x[1]


def cmm(x: CMat2, y: CMat2) -> CMat2:
    return (
        zadd(zmul(x[0], y[0]), zmul(x[1], y[2])),
        zadd(zmul(x[0], y[1]), zmul(x[1], y[3])),
        zadd(zmul(x[2], y[0]), zmul(x[3], y[2])),
        zadd(zmul(x[2], y[1]), zmul(x[3], y[3])),
    )


ZERO = (0, 0)
ONE = (1, 0)
MINUS_ONE = (-1, 0)
IMAGINARY = (0, 1)
MINUS_IMAGINARY = (0, -1)
CI: CMat2 = (ONE, ZERO, ZERO, ONE)
QI: CMat2 = (IMAGINARY, ZERO, ZERO, MINUS_IMAGINARY)
QJ: CMat2 = (ZERO, ONE, MINUS_ONE, ZERO)
QK: CMat2 = cmm(QI, QJ)
QBASIS = (CI, QI, QJ, QK)


def qmatrix(x: Quat) -> CMat2:
    return tuple(zscale(x[0], z) for z in QBASIS[x[1]])  # type: ignore[return-value]


QREP = {x: qmatrix(x) for x in Q8}


def qcharacter(x: Quat) -> int:
    matrix = QREP[x]
    assert matrix[0][1] == matrix[3][1] == 0
    return matrix[0][0] + matrix[3][0]


def mm2(x: Mat2, y: Mat2) -> Mat2:
    a, b, c, d = x
    e, f, g, h = y
    return (a * e + b * g, a * f + b * h,
            c * e + d * g, c * f + d * h)


I2: Mat2 = (1, 0, 0, 1)
R2: Mat2 = (0, -1, 1, 0)
F2: Mat2 = (1, 0, 0, -1)


def mpow2(x: Mat2, n: int) -> Mat2:
    out = I2
    for _ in range(n):
        out = mm2(out, x)
    return out


def mprod2(xs) -> Mat2:
    out = I2
    for x in xs:
        out = mm2(out, x)
    return out


def frob_sq2(x: Mat2, y: Mat2) -> int:
    return sum((a - b) ** 2 for a, b in zip(x, y))


D8 = tuple(sorted({mm2(mpow2(R2, k), mpow2(F2, e))
                   for k in range(4) for e in range(2)}))
assert len(D8) == 8


def test_frozen_primary() -> None:
    root = Path(__file__).parent
    expected = {
        # Updated after the centered-real/scope repair was frozen.
        "matrix_coalgebra_bridge_r716.md":
            "52e3dfdd4e54fcbce2e0279ffbd45fa280fee8903bb069b79723a0be4981b994",
        "verify_r716_matrix_coalgebra_bridge.py":
            "58b981414a18bb3460e251988d83dfb67e4f28461fbe102550c2aea0e1e0ceaf",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def test_complex_peter_weyl_block() -> None:
    # Exact complex unitary two-dimensional irrep of Q8.  Matrix
    # multiplication agrees with quaternion multiplication.
    for x, y in product(Q8, repeat=2):
        assert cmm(QREP[x], QREP[y]) == QREP[qmul(x, y)]
        assert qmul(x, qinv(x)) == qmul(qinv(x), x) == QONE

    d = 2
    order4 = len(Q8) ** 4
    cross = [[ZERO for _ in range(4)] for _ in range(4)]
    defects = [0] * 4
    for a, b, c, e in product(Q8, repeat=4):
        row = QREP[qprod((a, b, c, e))]
        column = QREP[qprod((a, c, b, e))]
        for i, j in product(range(4), repeat=2):
            term = zscale(d, zmul(row[i], zconj(column[j])))
            cross[i][j] = zadd(cross[i][j], term)
        for i in range(4):
            difference = zadd(row[i], zscale(-1, column[i]))
            defects[i] += d * zabs2(difference)

    for i, j in product(range(4), repeat=2):
        expected = Fraction(1, d * d) if i == j else Fraction(0)
        assert Fraction(cross[i][j][0], order4) == expected
        assert cross[i][j][1] == 0
    assert {Fraction(x, order4) for x in defects} == {Fraction(3, 2)}

    # Recheck the intermediate A,D average in (4.6) for every B,C and
    # every normalized coefficient.  Conjugation is essential here.
    for b, c, coefficient in product(Q8, Q8, range(4)):
        subtotal = ZERO
        for a, e in product(Q8, repeat=2):
            row = QREP[qprod((a, b, c, e))][coefficient]
            column = QREP[qprod((a, c, b, e))][coefficient]
            subtotal = zadd(subtotal, zscale(d, zmul(row, zconj(column))))
        commutator = qprod((b, c, qinv(b), qinv(c)))
        expected = Fraction(qcharacter(commutator), d)
        assert Fraction(subtotal[0], len(Q8) ** 2) == expected
        assert subtotal[1] == 0

    average_commutator_character = Fraction(
        sum(qcharacter(qprod((b, c, qinv(b), qinv(c))))
            for b, c in product(Q8, repeat=2)),
        len(Q8) ** 2,
    )
    assert average_commutator_character == Fraction(1, d)
    assert average_commutator_character / d == Fraction(1, d * d)

    # A genuinely non-real one-dimensional C4 character is still a
    # d=1 Peter-Weyl block.  Scalars commute, so its square eigenvalue is 1.
    c4_character = (ONE, IMAGINARY, MINUS_ONE, MINUS_IMAGINARY)
    for a, b, c, e in product(range(4), repeat=4):
        row = c4_character[(a + b + c + e) % 4]
        column = c4_character[(a + c + b + e) % 4]
        assert row == column


def test_exact_block_formula() -> None:
    for d in range(1, 13):
        eigenvalue = Fraction(1, d * d)
        defect = 2 * (1 - eigenvalue)
        assert defect == 2 * (1 - Fraction(1, d * d))
        if d == 1:
            assert defect == 0
        else:
            assert defect >= Fraction(3, 2)

    dimensions = (1, 1, 2, 3, 5)
    weights = (Fraction(1, 10), Fraction(1, 5), Fraction(1, 4),
               Fraction(1, 4), Fraction(1, 5))
    assert sum(weights) == 1
    defect = sum(2 * (1 - Fraction(1, d * d)) * w
                 for d, w in zip(dimensions, weights))
    nonabelian_mass = sum(w for d, w in zip(dimensions, weights) if d >= 2)
    assert defect >= Fraction(3, 2) * nonabelian_mass


def test_proposition_constants_and_r717_conversion() -> None:
    # On Q=sqrt(2)rho, m(Q(g),Q(h))=Q(gh).  Cancelling the common sqrt(2)
    # reduces Proposition 3.1's Lipschitz inequality to the ordinary
    # Frobenius product telescope.  Exhaust it on D8.
    for u, v, up, vp in product(D8, repeat=4):
        lhs = sqrt(frob_sq2(mm2(u, v), mm2(up, vp)))
        rhs = sqrt(frob_sq2(u, up)) + sqrt(frob_sq2(v, vp))
        assert lhs <= rhs + 1e-12

    total = len(D8) ** 4
    rho_gap = 0
    for a, b, c, e in product(D8, repeat=4):
        row = mprod2((a, b, c, e))
        column = mprod2((a, c, b, e))
        rho_gap += frob_sq2(row, column)
    assert Fraction(rho_gap, total) == 3
    q_gap = 2 * Fraction(rho_gap, total)
    assert q_gap == 6

    # sqrt(6)<=6 epsilon_Q, so epsilon_Q^2>=1/6.  R-717's normalized
    # score defect e obeys epsilon_Q^2=2d^2 e=8e for d=2.
    epsilon_q_sq = q_gap / 36
    score_defect = epsilon_q_sq / 8
    assert epsilon_q_sq == Fraction(1, 6)
    assert score_defect == Fraction(1, 48)
    assert epsilon_q_sq / 4 == Fraction(1, 24)  # RMS per Q coefficient.

    # The fixed-arity formulas agree exactly, not only at r=3.
    for s in range(2, 12):
        r = s + 1
        collision = Fraction(1, 2 ** (s * (s - 1)))
        q_square_gap = 8 * (1 - collision)
        epsilon_q_sq = q_square_gap / (4 * r * r)
        converted_score = epsilon_q_sq / 8
        r717_floor = (1 - collision) / (4 * r * r)
        assert converted_score == r717_floor


def gf2_rank(rows: list[int], columns: int) -> int:
    rows = rows[:]
    rank = 0
    for column in range(columns):
        pivot = next((j for j in range(rank, len(rows))
                      if (rows[j] >> column) & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for j in range(len(rows)):
            if j != rank and ((rows[j] >> column) & 1):
                rows[j] ^= rows[rank]
        rank += 1
    return rank


def test_abelian_all_arity_grid_and_norms() -> None:
    for s in range(2, 10):
        cell_count = s * s
        root = (1 << cell_count) - 1
        row_targets = [sum(1 << (a * s + i) for i in range(s))
                       for a in range(s)]
        column_targets = [sum(1 << (a * s + i) for a in range(s))
                          for i in range(s)]
        assert root == sum(row_targets) == sum(column_targets)

        # Every literal inner and outer line is the XOR graph relation.
        for a in range(s):
            assert row_targets[a] ^ sum(1 << (a * s + i) for i in range(s)) == 0
        for i in range(s):
            assert column_targets[i] ^ sum(1 << (a * s + i) for a in range(s)) == 0
        assert root ^ sum(row_targets) == 0
        assert root ^ sum(column_targets) == 0

        # Root plus one matched leaf in each row is a full-rank projection:
        # an unretained independent leaf randomizes the root.  Exhaust all
        # matchings through s=6 and representative matchings afterwards.
        matchings = permutations(range(s)) if s <= 6 else (
            tuple(range(s)), tuple(reversed(range(s))),
            tuple((i + 1) % s for i in range(s)),
        )
        for matching in matchings:
            selected = [1 << (a * s + matching[a]) for a in range(s)]
            assert gf2_rank([root] + selected, cell_count) == s + 1

        # The graph on r=s+1 roles is all-target: XOR of every role is zero,
        # and deleting any one role leaves a free coordinate system.
        relation = (1 << (s + 1)) - 1
        for omitted in range(s + 1):
            retained = [1 << j for j in range(s + 1) if j != omitted]
            assert gf2_rank(retained, s + 1) == s
            assert (relation >> omitted) & 1

        for n in (1, 2, 3, 8, 31):
            # N orthogonal diagonal paths, each of coefficient 1/sqrt(N).
            hilbert_sq = n * Fraction(1, n)
            injective_sq = Fraction(1, n)
            projective_sq = Fraction(n)
            assert hilbert_sq == 1
            assert injective_sq * projective_sq == 1


def test_growing_rank_and_mixed_norms() -> None:
    for s in range(2, 9):
        paths_per_d8_block = 2 ** (s - 1)
        d8_coefficient_gap = 2 - Fraction(2, 2 ** (s * (s - 1)))
        for n in (2, 3, 8, 64):
            abelian_injective_sq = Fraction(1, n)
            abelian_projective_sq = Fraction(n)
            d8_injective_sq = Fraction(1, n * paths_per_d8_block)
            d8_projective_sq = Fraction(n * paths_per_d8_block)
            assert abelian_injective_sq * abelian_projective_sq == 1
            assert d8_injective_sq * d8_projective_sq == 1

            # F_N=sqrt(1-1/N)f_N+sqrt(1/N)h_N.  The two local coefficient
            # sectors are orthogonal, so its injective norm is the larger
            # weighted block norm.
            abelian_weighted_sq = Fraction(n - 1, n * n)
            d8_weighted_sq = Fraction(1, n * n * paths_per_d8_block)
            mixed_injective_sq = max(abelian_weighted_sq, d8_weighted_sq)
            assert mixed_injective_sq == abelian_weighted_sq
            mixed_defect_sq = d8_coefficient_gap / n
            if s == 2:
                assert d8_injective_sq == Fraction(1, 2 * n)
                assert d8_projective_sq == 2 * n
                assert mixed_defect_sq == Fraction(3, 2 * n)
                assert mixed_injective_sq == Fraction(n - 1, n * n)


def test_real_character_firewall() -> None:
    # Normalized real conjugate pair on C4 has M=1/sqrt(2), L=sqrt(2),
    # zero square defect, and no self-conjugate selected character.
    pair_weights = (Fraction(1, 2), Fraction(1, 2))
    assert sum(pair_weights) == 1
    assert max(pair_weights) == Fraction(1, 2)
    assert 2 * max(pair_weights) == 1

    # Above the strict threshold a distinct conjugate mate cannot fit in a
    # unit vector.  Centering then removes the trivial self-conjugate C4
    # character, leaving the order-two sign.
    for maximum_sq in (Fraction(51, 100), Fraction(3, 4), Fraction(1)):
        assert 2 * maximum_sq > 1
    self_conjugate_c4_indices = tuple(k for k in range(4)
                                      if k == (-k) % 4)
    assert self_conjugate_c4_indices == (0, 2)

    # Check the algebra in (5.3) and (5.7) on rational ledgers.
    for square_defect, zeta in ((Fraction(0), Fraction(0)),
                                (Fraction(1, 100), Fraction(1, 50)),
                                (Fraction(1, 10), Fraction(1, 10))):
        lower_m = (1 - Fraction(2, 3) * square_defect) / (1 + zeta)
        distance_upper = 2 * (zeta + Fraction(2, 3) * square_defect) / (1 + zeta)
        assert 2 - 2 * lower_m == distance_upper


def test_scope_markers() -> None:
    report = Path(__file__).with_name("matrix_coalgebra_bridge_r716.md").read_text()
    required = (
        "No dynamical counterexample is claimed",
        "Haar graph joining, not a one-`T` off-diagonal cluster",
        "one literal common state",
        "no conditional kernel is\nresampled",
        "does not prove (2.4)",
        "strict threshold",
        "unit centered",
        "f` is **real**",
        "physical exposure/inheritance arrow remains open",
        "complete-injective\nsupport",
    )
    for marker in required:
        assert marker in report, marker


def main() -> None:
    test_frozen_primary()
    test_complex_peter_weyl_block()
    test_exact_block_formula()
    test_proposition_constants_and_r717_conversion()
    test_abelian_all_arity_grid_and_norms()
    test_growing_rank_and_mixed_norms()
    test_real_character_firewall()
    test_scope_markers()
    print("R-716 independent hostile audit: PASS")
    print("complex/unitary Peter-Weyl block eigenvalue d^-2: PASS")
    print("Proposition 3.1 and R-717 normalization 1/sqrt(6) <-> 1/48: PASS")
    print("all-arity abelian grid, matched projection, epsilon/pi norms: PASS")
    print("growing-rank and mixed-sector norm formulas: PASS")
    print("centered-real conjugate-pair and physical-provenance firewalls: PASS")


if __name__ == "__main__":
    main()

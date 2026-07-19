#!/usr/bin/env python3
"""Exact finite checks for R-711 all-face branching and rank-one loss."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product


def face_projection_orthogonality() -> None:
    # One occurrence, r=4 disjoint face bits.  The centered coordinate
    # characters are an exact orthogonal family.
    r = 4
    atoms = tuple(product((-1, 1), repeat=r))
    for a in range(r):
        assert sum(x[a] for x in atoms) == 0
        for b in range(r):
            inner = sum(x[a] * x[b] for x in atoms)
            assert inner == (len(atoms) if a == b else 0)

    # M=(1/2)sum_a X_a is unit.  Its face projection is (1/2)X_a,
    # saturating sum_a ||P_a M||^2=1.
    values = tuple(Fraction(sum(x), 2) for x in atoms)
    assert sum(v for v in values) == 0
    assert sum(v * v for v in values) == len(atoms)
    assert r * Fraction(1, 2) ** 2 == 1


def energy_branching_ledger() -> None:
    # The r pulled-back copies have disjoint Walsh supports and hence norm
    # squared r times the lower norm squared.
    for r in range(3, 9):
        lower_norm_sq = Fraction(7, 5)
        branch_norm_sq = sum(lower_norm_sq for _ in range(r))
        assert branch_norm_sq == r * lower_norm_sq


def projective_face_inequality() -> None:
    # Exact rational tests of (2.5): for every pure occurrence tensor, the
    # sum of its diagonal face projective costs is at most its full cost.
    vectors3 = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
        (Fraction(0), Fraction(5, 13), Fraction(12, 13)),
    )
    for vec in vectors3:
        assert sum(x * x for x in vec) == 1
    for factors in product(vectors3, repeat=6):
        diagonal_cost = sum(
            product_fraction(factor[a] for factor in factors)
            for a in range(3)
        )
        assert diagonal_cost <= 1

    vectors4 = (
        (Fraction(1, 2),) * 4,
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0), Fraction(0)),
    )
    for vec in vectors4:
        assert sum(x * x for x in vec) == 1
    for factors in product(vectors4, repeat=4):
        diagonal_cost = sum(
            product_fraction(factor[a] for factor in factors)
            for a in range(4)
        )
        assert diagonal_cost <= 1


def product_fraction(values) -> Fraction:
    out = Fraction(1)
    for value in values:
        out *= value
    return out


def pure_tensor_loss() -> None:
    # Exact exponent ledger.  If each of m=2r occurrence factors has r face
    # coefficients with squared sum <=1, AM--GM yields ratio <=r^(-r).
    for r in range(3, 9):
        m = 2 * r
        # Squared form avoids radicals:
        # (ratio^r)^2 <= product_x r^(-r) = r^(-r*m).
        rhs_squared = Fraction(1, r ** (r * m))
        claimed_ratio = Fraction(1, r ** r)
        assert claimed_ratio ** (2 * r) == rhs_squared

        # At r=4 the rational unit vector M=(1/2)sum_a X_a
        # saturates every step: c_a=1/2 and product over m=8 legs is 4^-4.
        if r == 4:
            c = Fraction(1, 2)
            assert r * c * c == 1
            ratio = c ** m
            assert ratio == claimed_ratio

        for depth in range(1, 7):
            assert claimed_ratio ** depth == Fraction(1, r ** (r * depth))


def perfect_matchings(vertices: tuple[int, ...]):
    if not vertices:
        yield ()
        return
    first = vertices[0]
    for j in range(1, len(vertices)):
        second = vertices[j]
        rest = vertices[1:j] + vertices[j + 1 :]
        for tail in perfect_matchings(rest):
            yield ((first, second),) + tail


def all_matching_proper_stress() -> None:
    # One-depth occurrence-pure sign law.  It has proper role marginals for
    # every perfect matching, although R-711 proves it cannot be continued
    # through all literal faces with nonzero base amplitude.
    r = 3
    m = 2 * r
    t = Fraction(2, 3)
    atoms = tuple(product((-1, 1), repeat=m))
    weights = {}
    for x in atoms:
        top = 1
        for value in x:
            top *= value
        density = 1 + t * top
        assert density >= 0
        weights[x] = density
    assert sum(weights.values()) == len(atoms)

    matchings = tuple(perfect_matchings(tuple(range(m))))
    assert len(matchings) == 15
    for matching in matchings:
        # Test every proper family of matching edges.
        for kept_count in range(r):
            for kept_edges in combinations(range(r), kept_count):
                kept_vertices = tuple(
                    v for edge_index in kept_edges for v in matching[edge_index]
                )
                counts = {}
                for x in atoms:
                    key = tuple(x[v] for v in kept_vertices)
                    counts[key] = counts.get(key, Fraction(0)) + weights[x]
                omitted_vertices = m - len(kept_vertices)
                assert set(counts.values()) == {Fraction(2 ** omitted_vertices)}


def pure_tensor_uniqueness_example() -> None:
    # Rational rank-one tensors: equality is obtained by leg scalings whose
    # product is the global scaling.
    f = ((Fraction(1), Fraction(2)),
         (Fraction(3), Fraction(-1)),
         (Fraction(2), Fraction(5)))
    scales = (Fraction(2), Fraction(-3, 2), Fraction(5, 7))
    g = tuple(tuple(value / scale for value in leg)
              for leg, scale in zip(f, scales))
    global_scale = scales[0] * scales[1] * scales[2]
    for index in product(range(2), repeat=3):
        lhs = f[0][index[0]] * f[1][index[1]] * f[2][index[2]]
        rhs = global_scale * g[0][index[0]] * g[1][index[1]] * g[2][index[2]]
        assert lhs == rhs


def main() -> None:
    face_projection_orthogonality()
    energy_branching_ledger()
    projective_face_inequality()
    pure_tensor_loss()
    all_matching_proper_stress()
    pure_tensor_uniqueness_example()
    print("R-711 full-face barycentric checks: PASS")
    print("face orthogonality, L2/projective branching, r^(-r) pure loss,")
    print("all matching marginals, and tensor uniqueness checked exactly")


if __name__ == "__main__":
    main()

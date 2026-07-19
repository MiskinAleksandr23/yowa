#!/usr/bin/env python3
"""Finite exact checks for R-840.

The checker verifies the multiplicity obstruction to a scalar spectral lift,
the local pairwise-independent response, its noncontractive support
projection, tensor-block amplification from one fixed payload recipe, and
the literal two-term endpoint formula.

It does not prove source-graph Wiener tightness, realize the Bernoulli
joining as a separated graph cluster, solve the zero-entropy case, or prove
multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r840_cyclic_spectral_one_t_payload_attack.md"

PINNED = {
    "r826_response_minimal_masked_common_root_attack.md":
        "da50990516dbadbc77d718977b5a081fec6bc62ae3d26592451bec0631a73ff5",
    "response_minimal_masked_common_root_r826.sha256":
        "6433b995a5b411741c082a442d3f79c2b31026301599e05869fc75b97c82518f",
    "r832_fixed_payload_projective_interpolation_attack.md":
        "791a3e9ed16fdade287e501e724378ec8b439cd096907f5eb1ed8b848fcda5fd",
    "verify_r832_fixed_payload_projective_interpolation_attack.py":
        "dd37aa9df1efb7198fb75205d91faae5ea9cfe56b579cbea2b040ff6c0818405",
    "fixed_payload_projective_interpolation_r832.sha256":
        "f7cc6fcee1e947317068f9a3866d9ea11c715fb183cc511ed9c9835146112d7a",
    "audit_r832_fixed_payload_projective_interpolation_hostile.md":
        "3f468c8312332da838b670ac96f4e97cf3be60e04c900de037adb99b4db779fe",
    "audit_fixed_payload_projective_interpolation_r836.sha256":
        "224e433cbb5b9a027a7c7bf16942d24642d09049ff552a076e5679e7c76ce4a9",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def matrix_rank(matrix) -> int:
    work = [[Fraction(value) for value in row] for row in matrix]
    rows = len(work)
    columns = len(work[0]) if work else 0
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        pivot_value = work[rank][column]
        work[rank] = [value / pivot_value for value in work[rank]]
        for row in range(rows):
            if row == rank or not work[row][column]:
                continue
            scale = work[row][column]
            work[row] = [left - scale * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def check_multiplicity_scalar_lift_obstruction() -> None:
    # On one multiplicity-two spectral fiber U is scalar and hence commutes
    # with every matrix.  P h is not collinear with h, so no scalar
    # multiplier can implement P on the endpoint vector.
    projection = ((1, 0), (0, 0))
    endpoint = (1, 1)
    projected = (
        sum(projection[row][column] * endpoint[column] for column in range(2))
        for row in range(2)
    )
    projected = tuple(projected)
    assert projected == (1, 0)
    assert all(tuple(phi * value for value in endpoint) != projected
               for phi in (Fraction(0), Fraction(1)))

    # If the endpoint fiber is contained in Ran P, the scalar indicator one
    # works, matching Theorem 1.1.
    range_endpoint = (1, 0)
    assert tuple(sum(projection[row][column] * range_endpoint[column]
                     for column in range(2)) for row in range(2)) \
           == range_endpoint


def normalized_inner(left, right):
    return sum(Fraction(a) * Fraction(b)
               for row_left, row_right in zip(left, right)
               for a, b in zip(row_left, row_right)) / 9


def check_local_response_and_projection() -> None:
    e = (
        (-3, -1, 4),
        (1, -3, 2),
        (2, 4, -6),
    )
    h = (
        (-1, 0, 1),
        (1, -1, 0),
        (0, 1, -1),
    )
    for matrix in (e, h):
        assert all(sum(row) == 0 for row in matrix)
        assert all(sum(matrix[row][column] for row in range(3)) == 0
                   for column in range(3))

    assert normalized_inner(h, e) == Fraction(7, 3)
    assert normalized_inner(e, e) == Fraction(32, 3)
    coefficient = normalized_inner(h, e) / normalized_inner(e, e)
    assert coefficient == Fraction(7, 32)
    p = tuple(tuple(coefficient * value for value in row) for row in e)

    a = tuple(tuple((Fraction(2) - h[row][column]) / 3
                    for column in range(3)) for row in range(3))
    b = tuple(tuple((Fraction(2) - p[row][column]) / 3
                    for column in range(3)) for row in range(3))
    assert min(value for row in a for value in row) == Fraction(1, 3)
    assert max(value for row in a for value in row) == 1
    assert min(value for row in b for value in row) == Fraction(3, 8)
    assert max(value for row in b for value in row) == Fraction(53, 48)
    assert b[2][2] == Fraction(53, 48)

    # Local density D=1+r(x)e(y,z)/12 is positive and all pair marginals
    # are uniform.  Work with exact density weights before division by 27.
    source = (-1, 0, 1)
    density = {
        (x, y, z): Fraction(1) + Fraction(source[x] * e[y][z], 12)
        for x in range(3) for y in range(3) for z in range(3)
    }
    assert min(density.values()) == Fraction(1, 2)
    assert max(density.values()) == Fraction(3, 2)
    assert sum(density.values()) == 27
    for fixed in range(3):
        assert sum(density[(fixed, y, z)] for y in range(3)
                   for z in range(3)) == 9
        assert sum(density[(x, fixed, z)] for x in range(3)
                   for z in range(3)) == 9
        assert sum(density[(x, y, fixed)] for x in range(3)
                   for y in range(3)) == 9
    for x in range(3):
        for y in range(3):
            assert sum(density[(x, y, z)] for z in range(3)) == 3
        for z in range(3):
            assert sum(density[(x, y, z)] for y in range(3)) == 3
    for y in range(3):
        for z in range(3):
            assert sum(density[(x, y, z)] for x in range(3)) == 3

    # Conditional Markov matrix from nine remote symbols to three source
    # symbols has rank two, with row space span{1,e}.
    q_site = [[density[(x, y, z)] / 9
               for y in range(3) for z in range(3)]
              for x in range(3)]
    assert matrix_rank(q_site) == 2
    constant = [Fraction(1)] * 9
    e_flat = [Fraction(value) for row in e for value in row]
    assert matrix_rank([constant, e_flat]) == 2
    assert matrix_rank(q_site + [constant, e_flat]) == 2


def check_tensor_block_amplification() -> None:
    lam = Fraction(53, 48)
    inverse = Fraction(48, 53)
    # A k-site input block has sup norm one.  Its projected value on the
    # all-(2,2) cylinder is lambda^k; weighting by k lambda^-k leaves k.
    for size in range(1, 20):
        input_sup = Fraction(1)
        projected_cylinder_value = lam ** size
        coefficient = size * inverse ** size
        assert input_sup == 1
        assert coefficient * projected_cylinder_value == size

    # The infinite coefficient sum is finite; its exact value is useful for
    # the normalized fixed bounded function f.
    coefficient_sum = inverse / (1 - inverse) ** 2
    assert coefficient_sum == Fraction(2544, 25)


def check_fixed_two_term_endpoint_formula() -> None:
    # Formal coefficient ledger for xi=(f tensor 1+1 tensor f)/2.
    # B_n(f tensor 1)=f and B_n(1 tensor f)=U^n f.
    payload_terms = (
        (Fraction(1, 2), "f", "1"),
        (Fraction(1, 2), "1", "f"),
    )
    endpoint_terms = []
    for coefficient, left, right in payload_terms:
        if right == "1":
            endpoint_terms.append((coefficient, left))
        elif left == "1":
            endpoint_terms.append((coefficient, "U^n f"))
        else:
            raise AssertionError
    assert endpoint_terms == [
        (Fraction(1, 2), "f"),
        (Fraction(1, 2), "U^n f"),
    ]
    assert sum(abs(coefficient) for coefficient, _left, _right
               in payload_terms) == 1


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "**EXACT SPECTRAL CRITERION / MIXING ONE-`T` ENDPOINT-GRAPH FIREWALL / SOURCE-GRAPH ORIGIN OPEN.**",
        "G_source-graph-forces-Wiener-payload-tightness",
        "Theorem 1.1 (scalar von Neumann lift criterion)",
        "Corollary 1.2 (the extra Wiener condition)",
        "A local pairwise-independent response with a non-Markov support projection",
        "The mixing one-`T` fixed-payload firewall",
        "G notin L-infinity",
        "not the cluster of a separated scalar-power",
        "not a counterexample to multiple mixing",
        "### Not proved here",
        "zero entropy;                                                     NO",
    )
    for needle in required:
        assert needle in text, needle


def main() -> None:
    check_pins()
    check_multiplicity_scalar_lift_obstruction()
    check_local_response_and_projection()
    check_tensor_block_amplification()
    check_fixed_two_term_endpoint_formula()
    check_report_scope()
    print("R-840 cyclic spectral one-T payload checks: PASS")


if __name__ == "__main__":
    main()

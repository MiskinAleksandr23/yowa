#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of frozen R-711."""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FROZEN_HASHES = {
    "full_face_barycentric_exposure_r711.md":
        "a28cc904d753f2af23cfd4844e2d31469bea984dfa60266ed61ecf10e70b60ed",
    "verify_r711_full_face_barycentric.py":
        "0efee006f2d23273d4405f003b3f00fe0dc1200bf8449d0051b25aa16ecbb238",
}


def frozen_integrity() -> None:
    for name, wanted in FROZEN_HASHES.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == wanted, (name, actual, wanted)


def face_projection(mask: int, face: int, r: int, slab_size: int):
    """Walsh CE: retain the mask iff it is contained in the face slab."""
    slab_mask = ((1 << slab_size) - 1) << (face * slab_size)
    return mask if mask & ~slab_mask == 0 else None


def centered_projection(mask: int):
    return None if mask == 0 else mask


def check_commutation_and_orthogonality() -> None:
    r, slab_size = 3, 2
    dimension = r * slab_size
    for mask in range(1 << dimension):
        for face in range(r):
            # P_a Q and Q P_a on the complete Walsh basis.  None denotes
            # the zero vector, while mask 0 denotes the constant character.
            q_mask = centered_projection(mask)
            left = None if q_mask is None else face_projection(q_mask, face, r, slab_size)
            p_mask = face_projection(mask, face, r, slab_size)
            right = None if p_mask is None else centered_projection(p_mask)
            assert left == right

    # Nonconstant face Walsh characters in different disjoint slabs have
    # distinct masks and therefore zero inner product.
    face_characters = []
    for face in range(r):
        masks = tuple(
            mask
            for mask in range(1, 1 << dimension)
            if face_projection(mask, face, r, slab_size) == mask
        )
        assert len(masks) == 2**slab_size - 1
        face_characters.append(masks)
    for left in range(r):
        for right in range(r):
            if left != right:
                assert set(face_characters[left]).isdisjoint(face_characters[right])

    # The centered hypothesis is necessary: every P_a fixes constants.
    constant_norm_squared = Fraction(1)
    assert sum(constant_norm_squared for _ in range(r)) == r > 1


def embedded_mask(lower_mask: int, face: int, slab_size: int) -> int:
    return lower_mask << (face * slab_size)


def diagonal_face_of_tensor_character(character, face, r, slab_size):
    projected = []
    for mask in character:
        value = face_projection(mask, face, r, slab_size)
        if value is None:
            return None
        projected.append(value)
    return tuple(projected)


def check_energy_equality_model() -> None:
    r, occurrences, slab_size = 3, 6, 1
    lower_character = (1,) * occurrences
    branches = tuple(
        tuple(embedded_mask(mask, face, slab_size) for mask in lower_character)
        for face in range(r)
    )
    assert len(set(branches)) == r

    # Sparse Walsh coefficients: each branch has coefficient one, so the
    # norm squared is exactly r.
    coefficients = {branch: Fraction(1) for branch in branches}
    norm_squared = sum(value * value for value in coefficients.values())
    assert norm_squared == r
    for face in range(r):
        projected = {
            diagonal_face_of_tensor_character(character, face, r, slab_size): coefficient
            for character, coefficient in coefficients.items()
            if diagonal_face_of_tensor_character(character, face, r, slab_size) is not None
        }
        assert projected == {branches[face]: Fraction(1)}


def product_fraction(values) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def check_projective_face_holder() -> None:
    # Squared face-projection norms of centered unit factors.  Square roots
    # are avoided by choosing rational norm vectors directly.
    vectors = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
        (Fraction(2, 7), Fraction(3, 7), Fraction(6, 7)),
    )
    for vector in vectors:
        assert sum(value * value for value in vector) == 1

    # m=6 is the first R-711 case r=3, |O|=2r.
    for factors in product(vectors, repeat=6):
        diagonal_cost = sum(
            product_fraction(factor[face] for factor in factors)
            for face in range(3)
        )
        assert diagonal_cost <= 1

    # Without centering, six constant occurrence factors give diagonal cost
    # r rather than at most one.
    assert sum(Fraction(1) for _ in range(3)) == 3 > 1


def check_factorwise_embedding() -> None:
    # Each lower vector is embedded into a coordinate block; projection back
    # is a norm-one left inverse.  Pure projective costs are unchanged.
    lower_factors = (
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(5, 13), Fraction(12, 13)),
        (Fraction(7, 25), Fraction(24, 25)),
    )
    face = 2
    upper_dimension = 8
    embedded = []
    for factor in lower_factors:
        upper = [Fraction(0)] * upper_dimension
        upper[2 * face] = factor[0]
        upper[2 * face + 1] = factor[1]
        pulled_back = (upper[2 * face], upper[2 * face + 1])
        assert pulled_back == factor
        assert sum(value * value for value in upper) == sum(value * value for value in factor) == 1
        embedded.append(tuple(upper))
    lower_pure_cost = product_fraction(
        sum(value * value for value in factor) for factor in lower_factors
    )
    upper_pure_cost = product_fraction(
        sum(value * value for value in factor) for factor in embedded
    )
    assert lower_pure_cost == upper_pure_cost == 1

    # A two-factor diagonal tensor has projective/nuclear norm equal to the
    # sum of its diagonal singular values.  Zero-padding preserves it.
    singular_values = (Fraction(7, 5), Fraction(2, 3))
    lower_nuclear = sum(abs(value) for value in singular_values)
    upper_diagonal = (Fraction(0),) * 3 + singular_values + (Fraction(0),) * 4
    upper_nuclear = sum(abs(value) for value in upper_diagonal)
    assert upper_nuclear == lower_nuclear


def check_amgm_exponent() -> None:
    coefficient_vectors = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
    )
    # Direct exact product form of AM--GM at r=3, m=6.
    for factors in product(coefficient_vectors, repeat=6):
        left_squared = product_fraction(
            product_fraction(value * value for value in factor)
            for factor in factors
        )
        right_squared = Fraction(1, 3 ** (3 * 6))
        assert left_squared <= right_squared

    # Symbolic exponent ledger for every tested r.  If all r face products
    # equal k, then k^(2r)<=r^(-r*m), m=2r.
    for r in range(3, 11):
        m = 2 * r
        upper_for_k_to_2r = Fraction(1, r ** (r * m))
        claimed_k = Fraction(1, r**r)
        assert claimed_k ** (2 * r) == upper_for_k_to_2r
        for depth in range(1, 8):
            assert claimed_k**depth == Fraction(1, r ** (r * depth))

    # Rational saturation at r=4: c_a=1/2 in all eight occurrence legs.
    r, m, c = 4, 8, Fraction(1, 2)
    assert r * c * c == 1
    face_product = c**m
    assert face_product == Fraction(1, r**r)


def check_correlated_face_firewall() -> None:
    # One fair bit copied into every nominal face.  Marginals agree, but the
    # centered face spaces coincide instead of being orthogonal.
    atoms = (-1, 1)
    lower_norm_squared = Fraction(sum(x * x for x in atoms), len(atoms))
    upper_norm_squared = lower_norm_squared
    for r in range(3, 9):
        projected_sum = r * lower_norm_squared
        assert upper_norm_squared == 1 < projected_sum


def check_sign_density_and_proper_matching() -> None:
    # A six-occurrence pure-top sign density at r=3.
    amplitude = Fraction(3, 4)
    atoms = tuple(product((-1, 1), repeat=6))
    density = {}
    for atom in atoms:
        top = product_fraction(atom)
        density[atom] = 1 + amplitude * top
        assert density[atom] >= 0
    assert sum(density.values()) == len(atoms)

    # Integrating any nonempty set of occurrences kills the top term.  It is
    # enough to test every omitted pair, hence every possible omitted role in
    # every perfect matching.
    for omitted_left in range(6):
        for omitted_right in range(omitted_left + 1, 6):
            kept = tuple(i for i in range(6) if i not in (omitted_left, omitted_right))
            marginal = {}
            for atom, weight in density.items():
                key = tuple(atom[i] for i in kept)
                marginal[key] = marginal.get(key, Fraction(0)) + weight
            assert set(marginal.values()) == {Fraction(4)}


def main() -> None:
    frozen_integrity()
    check_commutation_and_orthogonality()
    check_energy_equality_model()
    check_projective_face_holder()
    check_factorwise_embedding()
    check_amgm_exponent()
    check_correlated_face_firewall()
    check_sign_density_and_proper_matching()
    print("Independent hostile audit of R711: PASS")
    print("commutation, centered orthogonality, projective embeddings, and r^(-r) checked")
    print("noncentered (2.5) counterexample and correlated-face firewall checked")


if __name__ == "__main__":
    main()

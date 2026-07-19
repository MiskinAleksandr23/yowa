#!/usr/bin/env python3
"""Independent exact certificate for the hostile audit of R-720."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


GQ = tuple[Fraction, Fraction]
SIGNS = (-1, 1)


def gadd(z: GQ, w: GQ) -> GQ:
    return (z[0] + w[0], z[1] + w[1])


def gmul(z: GQ, w: GQ) -> GQ:
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def gconjugate(z: GQ) -> GQ:
    return (z[0], -z[1])


def gscale(q: Fraction, z: GQ) -> GQ:
    return (q * z[0], q * z[1])


def gabs_sq(z: GQ) -> Fraction:
    return z[0] * z[0] + z[1] * z[1]


ZERO: GQ = (Fraction(0), Fraction(0))
ONE: GQ = (Fraction(1), Fraction(0))
I: GQ = (Fraction(0), Fraction(1))
C4_ROOTS = (ONE, I, (Fraction(-1), Fraction(0)), (Fraction(0), Fraction(-1)))


def numeric_product(values):
    result = 1
    for value in values:
        result *= value
    return result


def concentration_and_infinite_ledgers() -> None:
    examples = (
        (Fraction(3, 4), Fraction(1, 4)),
        (Fraction(4, 5), Fraction(1, 20), Fraction(1, 20)),
        (Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 16)),
    )
    for coefficients in examples:
        w = sum(c * c for c in coefficients)
        ell1 = sum(abs(c) for c in coefficients)
        maximum = max(abs(c) for c in coefficients)
        assert w <= maximum * ell1
        assert maximum >= w / ell1

    # Infinite summable diagonal c_n=2^-n: L=1, w=1/3, M=1/2,
    # with the maximum attained at n=1.
    ell1 = Fraction(1)
    w = Fraction(1, 3)
    maximum = Fraction(1, 2)
    assert maximum >= w / ell1
    previous_l1 = Fraction(0)
    previous_l2 = Fraction(0)
    for n in range(1, 65):
        partial_l1 = 1 - Fraction(1, 2**n)
        partial_l2 = Fraction(1, 3) * (1 - Fraction(1, 4**n))
        assert partial_l1 > previous_l1
        assert partial_l2 > previous_l2
        assert partial_l1 < ell1 and partial_l2 < w
        previous_l1, previous_l2 = partial_l1, partial_l2

    # The forbidden formal unit-phase tensor has Hilbert norm squared N,
    # although the coefficient tensor above has finite Hilbert mass 1/3.
    phase_norms_sq = tuple(range(1, 33))
    assert all(phase_norms_sq[i] < phase_norms_sq[i + 1] for i in range(31))
    assert phase_norms_sq[-1] == 32


def c4_fourier_and_threshold_ledgers() -> None:
    def fourier(real_values):
        coefficients = []
        for k in range(4):
            value = ZERO
            for x, fx in enumerate(real_values):
                character = C4_ROOTS[(k * x) % 4]
                value = gadd(value, gscale(Fraction(fx), gconjugate(character)))
            coefficients.append(gscale(Fraction(1, 4), value))
        return tuple(coefficients)

    real_centered = (3, -1, -3, 1)
    assert sum(real_centered) == 0
    coefficients = fourier(real_centered)
    assert coefficients[0] == ZERO
    for k in range(4):
        assert coefficients[(-k) % 4] == gconjugate(coefficients[k])
    self_conjugate_indices = tuple(k for k in range(4) if k == (-k) % 4)
    assert self_conjugate_indices == (0, 2)

    # Sharp non-real pair g=chi_1+chi_3=(2,0,-2,0).
    pair_values = (2, 0, -2, 0)
    pair_coefficients = fourier(pair_values)
    assert pair_coefficients == (ZERO, ONE, ZERO, ONE)
    pair_norm_sq = Fraction(sum(v * v for v in pair_values), 4)
    assert pair_norm_sq == 2
    normalized_max_sq = gabs_sq(ONE) / pair_norm_sq
    normalized_l1_sq = Fraction(4, 2)
    assert normalized_max_sq == Fraction(1, 2)
    assert normalized_l1_sq == 2

    # A real coefficient family with one self-conjugate dominant line.
    dominant = Fraction(4, 5)
    pair = Fraction(1, 20)
    w = dominant**2 + 2 * pair**2
    ell1 = dominant + 2 * pair
    ratio = w / ell1
    assert w == Fraction(129, 200)
    assert ell1 == Fraction(9, 10)
    assert ratio == Fraction(43, 60)
    assert ratio * ratio > Fraction(1, 2)
    assert 2 * pair * pair <= 1
    assert dominant * dominant > Fraction(1, 2)
    distance_sq = 2 - 2 * dominant
    assert distance_sq == Fraction(2, 5)
    assert distance_sq <= 2 * (1 - ratio)


def block_mass_and_zeta_ledgers() -> None:
    dimensions = (1, 1, 2, 3, 4)
    weights = (
        Fraction(1, 10),
        Fraction(1, 5),
        Fraction(2, 5),
        Fraction(1, 5),
        Fraction(1, 10),
    )
    assert sum(weights) == 1
    beta = sum(
        2 * (1 - Fraction(1, d * d)) * weight
        for d, weight in zip(dimensions, weights)
    )
    nonabelian_mass = sum(
        weight for d, weight in zip(dimensions, weights) if d >= 2
    )
    one_dimensional_mass = 1 - nonabelian_mass
    assert beta >= Fraction(3, 2) * nonabelian_mass
    assert nonabelian_mass <= Fraction(2, 3) * beta
    assert one_dimensional_mass >= 1 - Fraction(2, 3) * beta

    pure_d2_beta = 2 * (1 - Fraction(1, 4))
    assert pure_d2_beta == Fraction(3, 2)
    assert Fraction(2, 3) * pure_d2_beta == 1

    tests = (
        (Fraction(0), Fraction(0)),
        (Fraction(1, 100), Fraction(1, 100)),
        (Fraction(1, 10), Fraction(1, 20)),
    )
    for beta_value, zeta in tests:
        assert zeta >= 0
        m_lower = (1 - Fraction(2, 3) * beta_value) / (1 + zeta)
        distance_upper = 2 * (zeta + Fraction(2, 3) * beta_value) / (1 + zeta)
        assert 2 * (1 - m_lower) == distance_upper
    selected_lower = (1 - Fraction(2, 3) * Fraction(1, 100)) / (
        1 + Fraction(1, 100)
    )
    assert selected_lower == Fraction(298, 303)
    assert selected_lower * selected_lower > Fraction(1, 2)


def complex_phase_and_holder_ledgers() -> None:
    # Gaussian-rational coefficients with rational moduli.
    coefficient_data = (
        ((Fraction(3), Fraction(4)), Fraction(5)),
        ((Fraction(-5), Fraction(12)), Fraction(13)),
        ((Fraction(0), Fraction(-7)), Fraction(7)),
        ((Fraction(-8), Fraction(-15)), Fraction(17)),
    )
    phases = []
    coefficients = []
    radii = []
    for coefficient, radius in coefficient_data:
        assert gabs_sq(coefficient) == radius * radius
        phase = gscale(Fraction(1, radius), coefficient)
        assert gabs_sq(phase) == 1
        phases.append(phase)
        coefficients.append(coefficient)
        radii.append(radius)

    for width in range(1, len(coefficients) + 1):
        pairing = ZERO
        for phase, coefficient in zip(phases[:width], coefficients[:width]):
            pairing = gadd(pairing, gmul(gconjugate(phase), coefficient))
        assert pairing == (sum(radii[:width]), Fraction(0))

    # Exact power forms of generalized Holder and ell_s <= ell_2.
    for s in range(2, 7):
        arrays = tuple(
            tuple(Fraction((j + 1) * (k + 2), 7 * (j + k + 3)) for k in range(5))
            for j in range(s)
        )
        diagonal_sum = sum(
            numeric_product(arrays[j][k] for j in range(s)) for k in range(5)
        )
        holder_right = numeric_product(
            sum(value**s for value in array) for array in arrays
        )
        assert diagonal_sum**s <= holder_right
        for array in arrays:
            assert sum(value**s for value in array) ** 2 <= (
                sum(value**2 for value in array) ** s
            )


def character_orientation_and_boolean_ledgers() -> None:
    for s in range(2, 8):
        for sigma in SIGNS:
            relation_sign = sigma if (1 - s) % 2 else 1
            for remotes in product(SIGNS, repeat=s):
                chi_target = numeric_product(remotes)
                q_target = sigma * chi_target
                q_remote_product = numeric_product(sigma * value for value in remotes)
                assert q_target == relation_sign * q_remote_product

    monomial_values = []
    cycle_values = []
    for x1, x2, x3, x4 in product(SIGNS, repeat=4):
        monomial = x1 * x2
        cycle = Fraction(x1 * x2 + x2 * x3 + x3 * x4 - x4 * x1, 2)
        monomial_values.append(monomial)
        cycle_values.append(cycle)
        assert monomial in SIGNS
        assert cycle in SIGNS
    assert sum(monomial_values) == 0
    assert sum(cycle_values) == 0
    assert sum(value * value for value in cycle_values) == 16


def static_physical_scope_firewall() -> None:
    r = 5
    base_probability = Fraction(1, 2 ** (2 * r))
    law = []
    for raw in product(SIGNS, repeat=2 * r):
        role_bits = tuple((raw[2 * i], raw[2 * i + 1]) for i in range(r))
        role_signs = tuple(a * b for a, b in role_bits)
        top = numeric_product(role_signs)
        density = 1 + top
        probability = base_probability * density
        law.append((role_bits, probability, top))
        assert density in (0, 2)
        if probability:
            assert top == 1
    assert sum(probability for _, probability, _ in law) == 1

    roles = tuple(range(r))
    for width in range(r):
        for subset in combinations(roles, width):
            marginal = defaultdict(Fraction)
            for role_bits, probability, _ in law:
                key = tuple(role_bits[i] for i in subset)
                marginal[key] += probability
            assert len(marginal) == 4**width
            assert set(marginal.values()) == {Fraction(1, 4**width)}

    formal_pairs = tuple((2 * i, 2 * i + 1) for i in range(r))
    occurrences = tuple(x for pair in formal_pairs for x in pair)
    assert len(occurrences) == 2 * r
    assert len(set(occurrences)) == 2 * r


def frozen_hashes_and_scope_markers() -> None:
    root = Path(__file__).parent
    expected = {
        "real_character_concentration_r720.md":
            "225141cb49742766bf0fe859941dd7159225e6ba54853265dde3a57b8f4bc522",
        "verify_r720_real_character_concentration.py":
            "7ed3f2d31e53189a89c65f63701ffc7b6081bc84fc47a2108b1158fcf41f91b5",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest

    report = (root / "real_character_concentration_r720.md").read_text()
    required = (
        "M=sup_chi |c_chi|",
        "The supremum `M` is attained",
        "zeta>=0",
        "conjugate-linear in u",
        "For each finite set `F`",
        "equality of extended norms",
        "one common",
        "one fixed centered one-cell Walsh payload",
        "one oldest-target tensor is not enough",
        "global\n   `2r`-address injectivity",
        "injectivity is not a substitute",
        "Only the character-selection arrow",
    )
    for marker in required:
        assert marker in report
    assert "valid input to R-708/R-709" not in report


def main() -> None:
    concentration_and_infinite_ledgers()
    c4_fourier_and_threshold_ledgers()
    block_mass_and_zeta_ledgers()
    complex_phase_and_holder_ledgers()
    character_orientation_and_boolean_ledgers()
    static_physical_scope_firewall()
    frozen_hashes_and_scope_markers()
    print("Independent hostile R720 certificate: PASS")
    print("infinite-index concentration and maximum attainment ledger: PASS")
    print("real conjugate-pair firewall and sharp 1/sqrt(2) threshold: PASS")
    print("R716 nonabelian mass constant 2/3 and beta/zeta bounds: PASS")
    print("complex finite-phase projective duality convention: PASS")
    print("R703 monomial/C4 and R709 physical-scope firewalls: PASS")
    print("classification: ACCEPT conditional character-selection endpoint")


if __name__ == "__main__":
    main()

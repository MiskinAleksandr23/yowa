#!/usr/bin/env python3
"""Finite audits for R-614 Baire/leash standardization.

The checker verifies finite counterparts of the exact statements used in
the report:

* the moving-witness U_N definition is tautological, even with half-sets;
* empirical noisy-parity classifiers harden while the best rolewise
  rectangle coefficient stays fixed;
* the Boolean threshold/Mobius expansion is exact and its l1 catalogue
  weight grows;
* an all-orders-mixing primitive Markov coefficient can vanish ordinarily
  while one fixed infinite-copy tail event separates every finite row;
* an oriented pure-top probability law can be invisible to every repeated
  one-set test while a mixed tuple of half-sets detects it;
* changing marks only on summable marker cells obeys the uniform
  2 sum_i mu(A_i triangle B_i) correlation bound for signed times.

The category and infinite-product assertions are proved in the report; a
finite script cannot replace those proofs.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import comb, exp
from random import Random


F = Fraction


def compose(first: tuple[int, ...], second: tuple[int, ...]) -> tuple[int, ...]:
    """Permutation first after second."""

    return tuple(first[second[x]] for x in range(len(first)))


def inverse(permutation: tuple[int, ...]) -> tuple[int, ...]:
    answer = [0] * len(permutation)
    for x, image in enumerate(permutation):
        answer[image] = x
    return tuple(answer)


def power(permutation: tuple[int, ...], exponent: int) -> tuple[int, ...]:
    if exponent < 0:
        return power(inverse(permutation), -exponent)
    answer = tuple(range(len(permutation)))
    base = permutation
    while exponent:
        if exponent & 1:
            answer = compose(base, answer)
        base = compose(base, base)
        exponent //= 2
    return answer


def image(permutation: tuple[int, ...], subset: frozenset[int]) -> frozenset[int]:
    return frozenset(permutation[x] for x in subset)


def correlation(
    permutation: tuple[int, ...],
    sets: tuple[frozenset[int], ...],
    times: tuple[int, ...],
) -> Fraction:
    universe_size = len(permutation)
    moved = [image(power(permutation, n), set_) for set_, n in zip(sets, times)]
    intersection = set(moved[0]).intersection(*moved[1:])
    intersection_mass = F(len(intersection), universe_size)
    product_mass = F(1)
    for set_ in sets:
        product_mass *= F(len(set_), universe_size)
    return intersection_mass - product_mass


def audit_moving_witness_trap() -> None:
    size = 32
    # One long finite cycle is enough: the identity is measure-algebraic and
    # does not use mixing or the finite model's periodicity.
    transformation = tuple((x + 1) % size for x in range(size))
    times = (-19, 0, 23)
    half = frozenset(range(size // 2))
    witnesses = tuple(
        image(power(transformation, -n), half) for n in times
    )
    defect = correlation(transformation, witnesses, times)
    assert defect == F(1, 2) - F(1, 2) ** len(times)
    assert defect == F(3, 8)
    print("moving-witness U_N half-set identity: PASS")


def noisy_parity_table(r: int, depth: int, rho: Fraction):
    role_states = list(product((-1, 1), repeat=depth))
    uniform = F(1, len(role_states) ** r)
    law = {}
    for row in product(role_states, repeat=r):
        likelihood = F(1)
        for coordinate in range(depth):
            parity = 1
            for role in range(r):
                parity *= row[role][coordinate]
            likelihood *= 1 + rho * parity
        law[row] = uniform * likelihood
    return role_states, law, uniform


def exact_sign_injective_norm(role_states, law, uniform) -> Fraction:
    """Optimize the third sign pointwise after exhausting the first two."""

    size = len(role_states)
    sign_functions = list(product((-1, 1), repeat=size))
    optimum = F(0)
    for first in sign_functions:
        for second in sign_functions:
            total = F(0)
            for z in role_states:
                slice_value = sum(
                    (
                        (law[(x, y, z)] - uniform)
                        * first[i]
                        * second[j]
                        for i, x in enumerate(role_states)
                        for j, y in enumerate(role_states)
                    ),
                    F(0),
                )
                total += abs(slice_value)
            optimum = max(optimum, total)
    return optimum


def binomial_tail(depth: int, parameter: Fraction, cutoff: int) -> Fraction:
    return sum(
        (
            F(comb(depth, successes))
            * parameter**successes
            * (1 - parameter) ** (depth - successes)
            for successes in range(cutoff, depth + 1)
        ),
        F(0),
    )


def threshold_coefficients(depth: int, cutoff: int) -> dict[frozenset[int], int]:
    coefficients: dict[frozenset[int], int] = {}
    for width in range(cutoff, depth + 1):
        coefficient = (-1) ** (width - cutoff) * comb(width - 1, cutoff - 1)
        for subset in combinations(range(depth), width):
            coefficients[frozenset(subset)] = coefficient
    return coefficients


def audit_empirical_hardening_and_catalogue() -> None:
    rho = F(1, 2)
    p = (1 + rho) / 2  # parity +1 under the joining
    q = F(1, 2)  # parity +1 under product
    delta = p - q
    gaps = []
    weights = []
    for depth in (8, 32, 128):
        cutoff_fraction = depth * (p + q) / 2
        assert cutoff_fraction.denominator == 1
        cutoff = cutoff_fraction.numerator
        true_positive = binomial_tail(depth, p, cutoff)
        false_positive = binomial_tail(depth, q, cutoff)
        false_negative = 1 - true_positive
        hoeffding = exp(-depth * float(delta * delta) / 2)
        assert float(false_negative) <= hoeffding + 1e-15
        assert float(false_positive) <= hoeffding + 1e-15
        gaps.append(true_positive - false_positive)
        weights.append(
            sum(
                comb(depth, width) * comb(width - 1, cutoff - 1)
                for width in range(cutoff, depth + 1)
            )
        )
    assert gaps[0] < gaps[1] < gaps[2]
    assert weights[0] < weights[1] < weights[2]

    # Truth-table audit of the exact Mobius rectangle expansion.
    depth, cutoff = 8, 5
    coefficients = threshold_coefficients(depth, cutoff)
    for bits in product((0, 1), repeat=depth):
        value = sum(
            coefficient
            for subset, coefficient in coefficients.items()
            if all(bits[index] for index in subset)
        )
        assert value == int(sum(bits) >= cutoff)
    assert sum(map(abs, coefficients.values())) == weights[0]

    # At two copy coordinates the full rolewise injective norm is still rho.
    role_states, law, uniform = noisy_parity_table(3, 2, rho)
    assert exact_sign_injective_norm(role_states, law, uniform) == rho
    print("empirical hardening, threshold expansion, rectangle attenuation: PASS")


def audit_good_markov_tail_singularization() -> None:
    # For the symmetric primitive two-state Markov chain,
    # P(X_m=+ | X_0=+)=(1+theta^m)/2.  The Markov property gives the exact
    # three-time formula used in (2.23).  Every value is above product but
    # converges ordinarily to product, while infinite iid copies distinguish
    # any strict mean difference by the SLLN.
    theta = F(1, 2)
    product_mean = F(1, 8)
    means = [F(1, 8) * (1 + theta**m) ** 2 for m in range(1, 13)]
    assert all(mean > product_mean for mean in means)
    assert all(means[j + 1] < means[j] for j in range(len(means) - 1))
    assert means[-1] - product_mean < F(1, 10_000)
    print("good primitive-Markov fixed tail-separator stress: PASS")


def marginal(law, retained: tuple[int, ...]):
    answer = {}
    for row, probability in law.items():
        key = tuple(row[index] for index in retained)
        answer[key] = answer.get(key, F(0)) + probability
    return answer


def audit_oriented_single_halfset_no_go() -> None:
    points = tuple(range(4))
    f = (1, -1, 0, 0)
    g = (0, 0, 1, -1)
    h = f
    epsilon = F(1, 2)
    product_mass = F(1, 4**3)
    law = {}
    for x, y, z in product(points, repeat=3):
        top = (f[x] * g[y] - g[x] * f[y]) * h[z]
        law[(x, y, z)] = product_mass * (1 + epsilon * top)
    assert min(law.values()) >= 0
    assert sum(law.values(), F(0)) == 1
    for width in (1, 2):
        for retained in combinations(range(3), width):
            observed = marginal(law, retained)
            assert set(observed.values()) == {F(1, 4**width)}

    # Antisymmetry makes every repeated-set diagonal test exactly blind.
    for mask in range(1 << 4):
        set_ = frozenset(x for x in points if (mask >> x) & 1)
        joined = sum(
            (law[(x, y, z)] for x in set_ for y in set_ for z in set_),
            F(0),
        )
        product_probability = F(len(set_), 4) ** 3
        assert joined == product_probability

    # Three differently typed half-sets do detect the oriented top tensor.
    sets = (
        frozenset((0, 3)),
        frozenset((0, 2)),
        frozenset((0, 2)),
    )
    assert all(len(set_) == 2 for set_ in sets)
    joined = sum(
        (law[(x, y, z)] for x in sets[0] for y in sets[1] for z in sets[2]),
        F(0),
    )
    assert joined != F(1, 2) ** 3
    print("oriented pure-top single-half-set no-go: PASS")


def audit_marker_attenuation() -> None:
    rng = Random(614)
    size = 96
    values = list(range(size))
    rng.shuffle(values)
    transformation = tuple(values)
    times = (-37, 11, 52)

    for marker_size in (1, 2, 4, 8):
        baseline = []
        encoded = []
        distances = []
        for role in range(3):
            base = frozenset(x for x in range(size) if rng.randrange(2))
            marker = frozenset(rng.sample(range(size), marker_size))
            changed = base.symmetric_difference(marker)
            baseline.append(base)
            encoded.append(changed)
            distances.append(F(len(marker), size))
        difference = abs(
            correlation(transformation, tuple(encoded), times)
            - correlation(transformation, tuple(baseline), times)
        )
        assert difference <= 2 * sum(distances, F(0))

    weights = [F(1, 2 ** (j + 1)) for j in range(1, 12)]
    assert sum(weights, F(0)) < 1
    bounds = [2 * 3 * weight for weight in weights]
    assert all(bounds[j + 1] < bounds[j] for j in range(len(bounds) - 1))
    assert bounds[-1] < F(1, 500)
    print("summable marker correlation attenuation for signed times: PASS")


def main() -> None:
    audit_moving_witness_trap()
    audit_empirical_hardening_and_catalogue()
    audit_good_markov_tail_singularization()
    audit_oriented_single_halfset_no_go()
    audit_marker_attenuation()
    print("R-614 finite checker: ALL PASS")


if __name__ == "__main__":
    main()

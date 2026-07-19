#!/usr/bin/env python3
"""Exact finite ledgers for R-645's multiwindow-tail audit.

The report's infinite statements concern conditional expectations in a
Bernoulli/product chart.  This checker verifies the finite algebraic cores:

* common translation preserves every signed internal gap while remote
  windows can be placed arbitrarily far apart;
* finite-head tail expectations fix typewriter characters exactly although
  the full finite family has only constants in its common range;
* two nearly coincident conditional-expectation ranges have scalar
  intersection but arbitrarily poor alternating-product contraction;
* two conjugate finite product-deletion matchings have scalar intersection
  and exact angle energy of order the inverse square of the cycle length;
* commuting ergodic Markov deletion mixtures admit almost-invariant Walsh
  characters and arbitrarily ineffective preassigned contraction blocks;
* shared-source resampling has exactly twice the projection-defect energy;
* averaging mutually orthogonal translates kills only their average, not
  any individual reader; and
* a stationary paired mask returns a translated key, never a fixed key.

No finite ledger proves mixing or an infinite tail limit.  The finite models
are deliberately used only to refute uniform algebraic/spectral inferences.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from math import prod


def separation(times: tuple[int, ...]) -> int:
    return min(abs(a - b) for a, b in combinations(times, 2))


def translate(times: tuple[int, ...], start: int) -> tuple[int, ...]:
    return tuple(start + time for time in times)


def check_signed_window_arithmetic() -> None:
    def audit_shape(
        shape: tuple[int, ...], lower_bound: int, required_window_gap: int
    ) -> None:
        diameter = max(shape) - min(shape)
        lower_starts = tuple(
            max(lower_bound, 1)
            + level * (diameter + max(required_window_gap, 1))
            for level in range(8)
        )
        anchor_starts = tuple(start - min(shape) for start in lower_starts)
        assert all(
            left < right for left, right in zip(anchor_starts, anchor_starts[1:])
        )

        original_differences = tuple(
            shape[j] - shape[i]
            for i in range(len(shape))
            for j in range(i + 1, len(shape))
        )
        windows = []
        for anchor_start, lower_start in zip(anchor_starts, lower_starts):
            placed = translate(shape, anchor_start)
            differences = tuple(
                placed[j] - placed[i]
                for i in range(len(placed))
                for j in range(i + 1, len(placed))
            )
            assert differences == original_differences
            assert min(placed) == lower_start
            windows.append((min(placed), max(placed)))

        assert windows[0][0] >= lower_bound
        for left, right in zip(windows, windows[1:]):
            assert right[0] - left[1] >= required_window_gap

    audit_shape((-17, 4, 29, -3), lower_bound=10_000, required_window_gap=31)
    # The residual statement only accepts positive cutoffs and lengths; the
    # proof uses max(M, 1), max(D, 1), and max(R, 1).  Audit D=0 and M=R=0.
    audit_shape((7, 7, 7), lower_bound=0, required_window_gap=0)
    audit_shape((5,), lower_bound=0, required_window_gap=0)


def deletion_eigenvalue(deleted: int, support: frozenset[int]) -> int:
    return 0 if deleted in support else 1


def head_tail_eigenvalue(head_size: int, support: frozenset[int]) -> int:
    return int(not support.intersection(range(head_size)))


def shifted_support(support: frozenset[int], shift: int) -> frozenset[int]:
    return frozenset(site + shift for site in support)


def conjugated_tail_eigenvalue(
    head_size: int, start: int, anchored_support: frozenset[int]
) -> int:
    moved = shifted_support(anchored_support, start)
    return head_tail_eigenvalue(head_size, moved)


def check_tail_typewriter() -> None:
    # P_p kills the first p coordinates and converges strongly to constants,
    # but the moving character at coordinate p is fixed exactly.
    for dimension in range(4, 20):
        for head_size in range(1, dimension):
            moving = frozenset({head_size})
            assert head_tail_eigenvalue(head_size, moving) == 1

            # Pull the moving character back to the fixed anchor x_0.
            anchor = frozenset({0})
            for start in (head_size, head_size + 3, head_size + 11):
                assert conjugated_tail_eigenvalue(head_size, start, anchor) == 1

    # After every coordinate is deleted, exactly the empty Walsh support
    # survives.  Exhaust all supports on several finite cubes, not only the
    # singleton characters.
    for dimension in range(4, 13):
        for mask in range(1 << dimension):
            support = frozenset(
                site for site in range(dimension) if mask & (1 << site)
            )
            retained = prod(
                deletion_eigenvalue(deleted, support)
                for deleted in range(dimension)
            )
            assert retained == int(not support)


def correlated_bit_projection_ledger(eta: Fraction) -> tuple[Fraction, Fraction]:
    """Return defect^2 and one E_X E_Y alternating-cycle eigenvalue.

    X,Y are fair signs with P(X != Y)=eta.  Then
    E[X|Y]=(1-2 eta)Y and E[Y|X]=(1-2 eta)X.
    """

    assert 0 < eta < Fraction(1, 2)
    rho = 1 - 2 * eta
    defect_squared = 1 - rho**2
    alternating_eigenvalue = rho**2
    return defect_squared, alternating_eigenvalue


def check_bad_angles_and_contraction_length() -> None:
    previous_defect = Fraction(2)
    previous_cycle = Fraction(0)
    for denominator in (4, 8, 32, 128, 512):
        eta = Fraction(1, denominator)
        defect_squared, cycle = correlated_bit_projection_ledger(eta)
        assert defect_squared == 4 * eta * (1 - eta)
        assert defect_squared < previous_defect
        assert cycle > previous_cycle
        previous_defect = defect_squared
        previous_cycle = cycle

        # A contraction length fixed before eta can be defeated by taking
        # eta smaller: the centered unit X remains close to itself.
        preassigned_cycles = 7
        if denominator >= 128:
            assert cycle**preassigned_cycles > Fraction(4, 5)

    # Full support of all four (X,Y) pairs forces
    # L^2(sigma(X)) intersection L^2(sigma(Y)) to consist of constants:
    # a(+)=b(+)=a(-)=b(-) follows around the four-edge square.
    vertices = ((1, 1), (1, -1), (-1, 1), (-1, -1))
    neighbors: dict[tuple[str, int], set[tuple[str, int]]] = {
        (kind, sign): set() for kind in ("x", "y") for sign in (-1, 1)
    }
    for x, y in vertices:
        neighbors[("x", x)].add(("y", y))
        neighbors[("y", y)].add(("x", x))
    seen = {("x", 1)}
    frontier = [("x", 1)]
    while frontier:
        node = frontier.pop()
        for neighbor in neighbors[node]:
            if neighbor not in seen:
                seen.add(neighbor)
                frontier.append(neighbor)
    assert len(seen) == 4


def pair_projection(
    values: tuple[Fraction, ...], pairs: tuple[tuple[int, int], ...]
) -> tuple[Fraction, ...]:
    out = list(values)
    for left, right in pairs:
        average = (values[left] + values[right]) / 2
        out[left] = average
        out[right] = average
    return tuple(out)


def normalized_squared_norm(values: tuple[Fraction, ...]) -> Fraction:
    return sum((value * value for value in values), Fraction(0)) / len(values)


def check_conjugate_deletion_cycle_angles() -> None:
    previous_ratio = Fraction(2)
    for half_size in range(2, 30):
        size = 2 * half_size
        first_matching = tuple((2 * j, 2 * j + 1) for j in range(half_size))
        second_matching = tuple(
            (2 * j + 1, (2 * j + 2) % size) for j in range(half_size)
        )

        # The union of the two matchings is the full cycle, so a function
        # constant on every edge is constant globally.
        seen = {0}
        frontier = [0]
        neighbors: dict[int, set[int]] = {site: set() for site in range(size)}
        for left, right in first_matching + second_matching:
            neighbors[left].add(right)
            neighbors[right].add(left)
        while frontier:
            site = frontier.pop()
            for neighbor in neighbors[site]:
                if neighbor not in seen:
                    seen.add(neighbor)
                    frontier.append(neighbor)
        assert len(seen) == size

        raw = tuple(
            Fraction(min(site, size - site)) for site in range(size)
        )
        mean = sum(raw, Fraction(0)) / size
        centered = tuple(value - mean for value in raw)
        variance = normalized_squared_norm(centered)
        assert variance == Fraction(half_size**2 + 2, 12)

        for matching in (first_matching, second_matching):
            projected = pair_projection(centered, matching)
            residual = tuple(
                value - approximation
                for value, approximation in zip(centered, projected)
            )
            residual_energy = normalized_squared_norm(residual)
            assert residual_energy == Fraction(1, 4)
            normalized_ratio = residual_energy / variance
            assert normalized_ratio == Fraction(3, half_size**2 + 2)
            assert normalized_ratio < previous_ratio
        previous_ratio = Fraction(3, half_size**2 + 2)


def markov_mixture_eigenvalue(
    weights: tuple[Fraction, ...], support: frozenset[int]
) -> Fraction:
    return 1 - sum((weights[site] for site in support), Fraction(0))


def check_commuting_ergodic_markov_blocks() -> None:
    multiplicities = (1, 2, 5, 11, 23)
    number_selected = len(multiplicities)
    tiny_weights = tuple(
        Fraction(1, 200 * number_selected * multiplicity)
        for multiplicity in multiplicities
    )
    remainder = 1 - sum(tiny_weights, Fraction(0))
    weights = (remainder,) + tiny_weights
    assert all(weight > 0 for weight in weights)
    assert sum(weights, Fraction(0)) == 1

    # Every nonempty Walsh character has eigenvalue strictly below one, so
    # the Markov mixture has scalar fixed space in this finite cube.
    for mask in range(1, 1 << len(weights)):
        support = frozenset(
            site for site in range(len(weights)) if mask & (1 << site)
        )
        eigenvalue = markov_mixture_eigenvalue(weights, support)
        assert 0 <= eigenvalue < 1

    # Conjugate so that the fixed anchored character sees each chosen tiny
    # weight.  All coordinate deletion mixtures commute on Walsh characters.
    block_eigenvalues = tuple(1 - weight for weight in tiny_weights)
    retained = prod(
        eigenvalue**multiplicity
        for eigenvalue, multiplicity in zip(block_eigenvalues, multiplicities)
    )
    union_bound = 1 - sum(
        (multiplicity * weight)
        for multiplicity, weight in zip(multiplicities, tiny_weights)
    )
    assert retained >= union_bound
    assert union_bound == Fraction(199, 200)


def check_shared_source_energy() -> None:
    # In the correlated-bit model, conditionally independent X,X' over Y
    # satisfy E[(X-X')^2]=2 E[Var(X|Y)].
    for denominator in (3, 5, 17, 101):
        eta = Fraction(1, denominator)
        rho = 1 - 2 * eta
        projection_defect_squared = 1 - rho**2
        # Given Y, two iid copies disagree with probability 2 eta(1-eta),
        # and their squared sign difference is then four.
        shared_source_difference_energy = 8 * eta * (1 - eta)
        assert shared_source_difference_energy == 2 * projection_defect_squared


def check_mixing_average_is_not_individual_collapse() -> None:
    # q orthonormal translates model the exact zero-cross-correlation ledger.
    # Their normalized average has squared norm 1/q, while every summand
    # remains a unit vector.
    for number_of_starts in range(1, 30):
        coefficient = Fraction(1, number_of_starts)
        average_norm_squared = number_of_starts * coefficient**2
        assert average_norm_squared == Fraction(1, number_of_starts)
        individual_norms_squared = tuple(
            Fraction(1) for _ in range(number_of_starts)
        )
        assert all(norm == 1 for norm in individual_norms_squared)


def symmetric_difference(left: frozenset[int], right: frozenset[int]) -> frozenset[int]:
    return left.symmetric_difference(right)


def check_stationary_paired_key() -> None:
    # Walsh supports multiply by symmetric difference.  If a_n=U^n a and
    # b_n=U^n(k a), then a_n b_n=U^n k, a moving key.
    mask = frozenset({2, 5})
    key = frozenset({0, 3})
    encoded = symmetric_difference(key, mask)
    for time in (-11, -2, 0, 7, 19):
        a_n = shifted_support(mask, time)
        b_n = shifted_support(encoded, time)
        recovered = symmetric_difference(a_n, b_n)
        assert recovered == shifted_support(key, time)
        if time:
            assert recovered != key


def main() -> None:
    check_signed_window_arithmetic()
    check_tail_typewriter()
    check_bad_angles_and_contraction_length()
    check_conjugate_deletion_cycle_angles()
    check_commuting_ergodic_markov_blocks()
    check_shared_source_energy()
    check_mixing_average_is_not_individual_collapse()
    check_stationary_paired_key()
    print("R-645 multiwindow alternating-tail ledgers: PASS")


if __name__ == "__main__":
    main()

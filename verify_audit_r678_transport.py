#!/usr/bin/env python3
"""Independent exact checks for the audit of R-678.

This checker deliberately goes beyond ``verify_r678_ordered_gap_transport.py``.
It tests both endpoint orientations on a nonreversible stationary Markov
shift, large signed jumps on periodic lifts, complex sesquilinear filter
coefficients and the zero cases, the rank obstruction for a shared random
root, every anchor pair of a signed/interlaced affine row, and multi-step
independence of the primitive parity compiler's syndromes.

All probabilistic and polynomial calculations use exact rational arithmetic.
The finite computations support, but do not replace, the proofs in
``audit_r678_transport.md``.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product


def product_values(values):
    out = 1
    for value in values:
        out *= value
    return out


def sign_words(length):
    return product((-1, 1), repeat=length)


def matmul(left, right):
    return tuple(
        tuple(
            sum((left[i][k] * right[k][j] for k in range(len(right))), Fraction(0))
            for j in range(len(right[0]))
        )
        for i in range(len(left))
    )


def matrix_power(matrix, exponent):
    size = len(matrix)
    out = tuple(
        tuple(Fraction(i == j) for j in range(size)) for i in range(size)
    )
    base = matrix
    while exponent:
        if exponent & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        exponent >>= 1
    return out


def apply_matrix(matrix, vector):
    return tuple(
        sum((row[j] * vector[j] for j in range(len(vector))), Fraction(0))
        for row in matrix
    )


def markov_moment(stationary, transition, times, functions):
    """Moment of one-site functions at increasing times in a Markov shift."""
    assert tuple(times) == tuple(sorted(times))
    powers = {
        times[i] - times[i - 1]: matrix_power(
            transition, times[i] - times[i - 1]
        )
        for i in range(1, len(times))
    }
    total = Fraction(0)
    for states in product(range(len(stationary)), repeat=len(times)):
        probability = stationary[states[0]]
        value = functions[0][states[0]]
        for i in range(1, len(times)):
            probability *= powers[times[i] - times[i - 1]][states[i - 1]][states[i]]
            value *= functions[i][states[i]]
        total += probability * value
    return total


def l2_square(stationary, vector):
    return sum(
        (stationary[i] * vector[i] * vector[i] for i in range(len(vector))),
        Fraction(0),
    )


def check_endpoint_prediction_corridor():
    # A nonreversible, doubly stochastic three-state chain.  Its two-sided
    # stationary shift is invertible; the present-state partition is finite.
    transition = (
        (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        (Fraction(1, 6), Fraction(1, 2), Fraction(1, 3)),
        (Fraction(1, 3), Fraction(1, 6), Fraction(1, 2)),
    )
    stationary = (Fraction(1, 3),) * 3
    assert all(sum(row, Fraction(0)) == 1 for row in transition)
    assert all(
        sum((transition[i][j] for i in range(3)), Fraction(0)) == 1
        for j in range(3)
    )
    assert transition != tuple(zip(*transition))

    times = (-8, -3, 6)
    functions = (
        (Fraction(2), Fraction(-1), Fraction(3)),
        (Fraction(-2), Fraction(3), Fraction(1)),
        (Fraction(-1), Fraction(0), Fraction(1)),  # centered right endpoint
    )
    moment = markov_moment(stationary, transition, times, functions)
    right_gap = times[-1] - times[-2]
    prior_sup_square = product_values(
        max(abs(value) for value in function) ** 2 for function in functions[:-1]
    )
    previous_norm = None
    for distance in range(1, right_gap + 1):
        predictor = apply_matrix(matrix_power(transition, distance), functions[-1])
        norm_square = l2_square(stationary, predictor)
        assert moment * moment <= prior_sup_square * norm_square
        if previous_norm is not None:
            assert norm_square <= previous_norm
        previous_norm = norm_square

    # Reverse time for the first endpoint.  The reverse transition is the
    # transpose here because the stationary law is uniform, and is genuinely
    # different from the forward transition.
    reverse = tuple(tuple(transition[j][i] for j in range(3)) for i in range(3))
    first_functions = (
        (Fraction(2), Fraction(-1), Fraction(-1)),  # centered left endpoint
        functions[1],
        (Fraction(4), Fraction(-2), Fraction(1)),
    )
    first_moment = markov_moment(stationary, transition, times, first_functions)
    first_gap = times[1] - times[0]
    later_sup_square = product_values(
        max(abs(value) for value in function) ** 2 for function in first_functions[1:]
    )
    for distance in range(1, first_gap + 1):
        predictor = apply_matrix(matrix_power(reverse, distance), first_functions[0])
        assert first_moment * first_moment <= later_sup_square * l2_square(
            stationary, predictor
        )


def jump_current(source, target, edge):
    if source <= edge < target:
        return 1
    if target <= edge < source:
        return -1
    return 0


def periodic_flux(weights, kernel, edge):
    period = len(weights)
    current = Fraction(0)
    load = Fraction(0)
    for offset, probability in kernel.items():
        if offset > 0:
            sources = range(edge - offset + 1, edge + 1)
            orientation = 1
        elif offset < 0:
            sources = range(edge + 1, edge - offset + 1)
            orientation = -1
        else:
            sources = ()
            orientation = 0
        for source in sources:
            mass = probability * weights[source % period]
            current += orientation * mass
            load += mass
    return current, load


def check_line_transport_finite_and_infinite_orientations():
    # A single jump gives +divergence at its source and -divergence at its
    # destination, in both orientations (and zero for a stationary jump).
    for source, target in ((-4, 7), (6, -5), (3, 3)):
        for site in range(min(source, target) - 2, max(source, target) + 3):
            divergence = Fraction(site == source) - Fraction(site == target)
            assert divergence == jump_current(source, target, site) - jump_current(
                source, target, site - 1
            )

    # Periodic fields, averaged over a uniform root, are finite stationary
    # models of the infinite-line identity.  Offsets deliberately wrap around
    # a period more than once; the chosen integer lift records that winding.
    kernel = {
        -9: Fraction(1, 10),
        -2: Fraction(1, 5),
        0: Fraction(1, 10),
        4: Fraction(1, 4),
        11: Fraction(7, 20),
    }
    assert sum(kernel.values(), Fraction(0)) == 1
    mean_displacement = sum(
        (offset * probability for offset, probability in kernel.items()), Fraction(0)
    )
    mean_absolute = sum(
        (abs(offset) * probability for offset, probability in kernel.items()),
        Fraction(0),
    )
    for period in (3, 5, 8):
        weights = tuple(
            Fraction(((7 * index + 3) % 11) + 1, 13) for index in range(period)
        )
        incoming = tuple(
            sum(
                (
                    probability * weights[(site - offset) % period]
                    for offset, probability in kernel.items()
                ),
                Fraction(0),
            )
            for site in range(period)
        )
        flux_load = tuple(
            periodic_flux(weights, kernel, edge) for edge in range(period)
        )
        current = tuple(item[0] for item in flux_load)
        load = tuple(item[1] for item in flux_load)
        for site in range(period):
            assert weights[site] - incoming[site] == current[site] - current[site - 1]
            assert abs(current[site]) <= load[site]
        mean_weight = sum(weights, Fraction(0)) / period
        assert sum(incoming, Fraction(0)) == sum(weights, Fraction(0))
        assert sum(current, Fraction(0)) / period == mean_weight * mean_displacement
        assert sum(load, Fraction(0)) / period == mean_weight * mean_absolute

    # A diameter-D line interval has D edges, exactly D common translates
    # through a fixed edge, total all-edge charge D*a, and root intensity one.
    for diameter in range(0, 24):
        edge = -3
        starts = [
            start
            for start in range(edge - diameter - 2, edge + 3)
            if start <= edge < start + diameter
        ]
        assert starts == list(range(edge - diameter + 1, edge + 1))
        assert len(starts) == diameter
        charge = Fraction(5, 7)
        assert sum((charge for _ in starts), Fraction(0)) == diameter * charge
        if diameter:
            raw = tuple(Fraction(index + 1) for index in range(diameter))
            normalizer = sum(raw, Fraction(0))
            root_law = tuple(value / normalizer for value in raw)
            # The start e-r is the unique translated interval whose relative
            # root offset r lands at e.
            assert sum(root_law, Fraction(0)) == 1


@dataclass(frozen=True)
class GaussianRational:
    real: Fraction = Fraction(0)
    imag: Fraction = Fraction(0)

    @staticmethod
    def coerce(value):
        if isinstance(value, GaussianRational):
            return value
        return GaussianRational(Fraction(value), Fraction(0))

    def __add__(self, other):
        other = self.coerce(other)
        return GaussianRational(self.real + other.real, self.imag + other.imag)

    __radd__ = __add__

    def __neg__(self):
        return GaussianRational(-self.real, -self.imag)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __mul__(self, other):
        other = self.coerce(other)
        return GaussianRational(
            self.real * other.real - self.imag * other.imag,
            self.real * other.imag + self.imag * other.real,
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Fraction(other)
        return GaussianRational(self.real / other, self.imag / other)

    def conjugate(self):
        return GaussianRational(self.real, -self.imag)

    def __bool__(self):
        return bool(self.real or self.imag)


ZERO = GaussianRational()
ONE = GaussianRational(Fraction(1))
I = GaussianRational(Fraction(0), Fraction(1))


def complex_cross_correlation(alpha, beta):
    out = defaultdict(lambda: ZERO)
    for exponent_a, coefficient_a in alpha.items():
        for exponent_b, coefficient_b in beta.items():
            out[exponent_a - exponent_b] = (
                out[exponent_a - exponent_b]
                + coefficient_a * coefficient_b.conjugate()
            )
    return {lag: coefficient for lag, coefficient in out.items() if coefficient}


def polynomial_width(poly):
    support = tuple(exponent for exponent, coefficient in poly.items() if coefficient)
    if not support:
        return None
    return max(support) - min(support)


def bernoulli_filtered_inner_product(alpha, beta, lag):
    # A=xi_0 and B=xi_lag.  With U xi_j=xi_(j+1), the right filtered
    # coordinates are lag+t, and the Hilbert inner product conjugates them.
    coordinates = sorted(set(alpha) | {lag + exponent for exponent in beta})
    coordinate_index = {coordinate: index for index, coordinate in enumerate(coordinates)}
    total = ZERO
    for word in sign_words(len(coordinates)):
        left = ZERO
        right = ZERO
        for exponent, coefficient in alpha.items():
            left += coefficient * word[coordinate_index[exponent]]
        for exponent, coefficient in beta.items():
            right += coefficient * word[coordinate_index[lag + exponent]]
        total += left * right.conjugate() / (2 ** len(coordinates))
    return total


def check_complex_root_filter_rigidity_and_shared_root():
    palette = (ZERO, ONE, -ONE, I, ONE + I)
    exponents = (-1, 0, 1)
    filters = []
    for coefficients in product(palette, repeat=len(exponents)):
        poly = {
            exponent: coefficient
            for exponent, coefficient in zip(exponents, coefficients)
            if coefficient
        }
        if poly:
            filters.append(poly)

    # Exhaustive exact complex check of width addition, nonzero products,
    # the common-exponent conclusion, and the universal c=0 zero case.
    for alpha in filters:
        for beta in filters:
            correlation = complex_cross_correlation(alpha, beta)
            assert correlation  # C[z,z^-1] has no zero divisors
            assert polynomial_width(correlation) == (
                polynomial_width(alpha) + polynomial_width(beta)
            )
            if set(correlation) == {0}:
                assert polynomial_width(alpha) == 0
                assert polynomial_width(beta) == 0
                assert next(iter(alpha)) == next(iter(beta))
    assert complex_cross_correlation({}, filters[0]) == {}
    assert complex_cross_correlation(filters[0], {}) == {}

    alpha = {-2: ONE + I, 0: -I, 3: GaussianRational(Fraction(2), Fraction(-1))}
    beta = {-1: GaussianRational(Fraction(3), Fraction(2)), 2: ONE - I}
    correlation = complex_cross_correlation(alpha, beta)
    for lag in range(-7, 8):
        assert bernoulli_filtered_inner_product(alpha, beta, lag) == correlation.get(
            lag, ZERO
        )

    # The lag orientation and coefficient conjugation are both visible here.
    a = GaussianRational(Fraction(2), Fraction(3))
    b = GaussianRational(Fraction(-1), Fraction(4))
    monomial_a = {5: a}
    monomial_b = {2: b}
    mono_corr = complex_cross_correlation(monomial_a, monomial_b)
    assert mono_corr == {3: a * b.conjugate()}

    # A shared random root is a joint diagonal kernel, not an outer-product
    # kernel from two separately averaged scalar readers.  Its two-by-two
    # minor is nonzero as soon as two root weights are positive.
    root_law = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    diagonal_minor = root_law[0] * root_law[1]
    outer_kernel = tuple(
        tuple(root_law[i] * root_law[j] for j in range(len(root_law)))
        for i in range(len(root_law))
    )
    outer_minor = (
        outer_kernel[0][0] * outer_kernel[1][1]
        - outer_kernel[0][1] * outer_kernel[1][0]
    )
    assert diagonal_minor != 0 and outer_minor == 0
    independent_diagonal = sum((weight * weight for weight in root_law), Fraction(0))
    assert independent_diagonal < 1
    for lag in range(-3, 4):
        shared_value = Fraction(lag == 0) * sum(root_law, Fraction(0))
        assert shared_value == Fraction(lag == 0)


def cyclic_average(values):
    return sum(values, Fraction(0)) / len(values)


def check_collision_anchoring_for_signed_interlaced_rows():
    slopes = (5, -3, 8, 0, 3, -6)
    intercepts = (2, 11, -4, 7, -9, 13)
    order = tuple(sorted(range(len(slopes)), key=slopes.__getitem__))
    assert order == (5, 1, 3, 4, 0, 2)

    def time(role, row):
        return slopes[role] * row + intercepts[role]

    for row in (100, 1000):
        ordered_times = tuple(time(role, row) for role in order)
        assert ordered_times == tuple(sorted(ordered_times))
        assert min(
            ordered_times[index + 1] - ordered_times[index]
            for index in range(len(order) - 1)
        ) >= row - 20

    # For every chronological cut and every anchor pair, symbolic slope
    # classes are exactly the bounded-difference classes.  Both anchors have
    # rooted slope zero, so there are at most r-1 classes.
    for cut in range(1, len(order)):
        left = order[:cut]
        right = order[cut:]
        for left_anchor in left:
            for right_anchor in right:
                rooted_coefficients = {}
                rooted_constants = {}
                for role in left:
                    rooted_coefficients[role] = slopes[role] - slopes[left_anchor]
                    rooted_constants[role] = intercepts[role] - intercepts[left_anchor]
                for role in right:
                    rooted_coefficients[role] = slopes[role] - slopes[right_anchor]
                    rooted_constants[role] = intercepts[role] - intercepts[right_anchor]
                classes = defaultdict(list)
                for role, coefficient in rooted_coefficients.items():
                    classes[coefficient].append(role)
                assert len(classes) <= len(order) - 1
                assert left_anchor in classes[0] and right_anchor in classes[0]
                for roles in classes.values():
                    for first, second in combinations(roles, 2):
                        for row in (100, 1000):
                            first_address = rooted_coefficients[first] * row + rooted_constants[first]
                            second_address = rooted_coefficients[second] * row + rooted_constants[second]
                            assert first_address - second_address == (
                                rooted_constants[first] - rooted_constants[second]
                            )
                for first_coefficient, second_coefficient in combinations(classes, 2):
                    first = classes[first_coefficient][0]
                    second = classes[second_coefficient][0]
                    difference_100 = abs(
                        (first_coefficient - second_coefficient) * 100
                        + rooted_constants[first]
                        - rooted_constants[second]
                    )
                    difference_1000 = abs(
                        (first_coefficient - second_coefficient) * 1000
                        + rooted_constants[first]
                        - rooted_constants[second]
                    )
                    assert difference_1000 > difference_100

    # Directly verify K_(p,q)=C(t_q-t_p), including the sign of the lag, on
    # an invertible finite rotation.  This is an identity, not a mixing test.
    period = 17
    readers = tuple(
        tuple(Fraction(((role + 2) * site + 3 * role + 1) % 9 - 4) for site in range(period))
        for role in range(len(order))
    )
    row = 23
    times = {role: time(role, row) for role in range(len(order))}
    for cut in range(1, len(order)):
        left = order[:cut]
        right = order[cut:]

        def block(roles, point):
            return product_values(
                readers[role][(point + times[role]) % period] for role in roles
            )

        for left_anchor in left:
            for right_anchor in right:
                rooted = cyclic_average(
                    tuple(
                        block(left, point - times[left_anchor])
                        * block(right, point - times[right_anchor])
                        for point in range(period)
                    )
                )
                lag = times[right_anchor] - times[left_anchor]
                correlation = cyclic_average(
                    tuple(
                        block(left, point + lag) * block(right, point)
                        for point in range(period)
                    )
                )
                assert rooted == correlation


def pure_parity_law(arity, rho):
    return {
        word: (1 + rho * product_values(word)) / (2**arity)
        for word in sign_words(arity)
    }


def marginal(law, indices):
    out = defaultdict(Fraction)
    for word, probability in law.items():
        out[tuple(word[index] for index in indices)] += probability
    return dict(out)


def compiler_transition(state, appended, shape, rho):
    word = state + (appended,)
    return Fraction(1, 2) * (
        1 + rho * product_values(word[index] for index in shape)
    )


def check_parity_and_primitive_compilers():
    for arity in range(3, 8):
        for rho in (Fraction(-1), Fraction(-2, 5), Fraction(0), Fraction(3, 7), Fraction(1)):
            law = pure_parity_law(arity, rho)
            assert sum(law.values(), Fraction(0)) == 1
            assert all(probability >= 0 for probability in law.values())
            for size in range(arity):
                for indices in combinations(range(arity), size):
                    got = marginal(law, indices)
                    assert all(
                        probability == Fraction(1, 2**size)
                        for probability in got.values()
                    )
            for cut in range(1, arity):
                left_indices = tuple(range(cut))
                masses = defaultdict(Fraction)
                numerators = defaultdict(Fraction)
                for word, probability in law.items():
                    key = tuple(word[index] for index in left_indices)
                    masses[key] += probability
                    numerators[key] += probability * product_values(word[cut:])
                energy = Fraction(0)
                for key in masses:
                    conditional = numerators[key] / masses[key]
                    assert conditional == rho * product_values(key)
                    energy += masses[key] * conditional * conditional
                assert energy == rho * rho

    shapes = (
        ((0, 1, 4), Fraction(-2, 5)),
        ((0, 2, 5, 9), Fraction(3, 7)),
        ((0, 1, 3, 4, 7), Fraction(1, 3)),
    )
    for shape, rho in shapes:
        diameter = shape[-1]
        states = tuple(sign_words(diameter))
        transitions = {}
        for state in states:
            row_sum = Fraction(0)
            for appended in (-1, 1):
                probability = compiler_transition(state, appended, shape, rho)
                assert probability > 0
                target = state[1:] + (appended,)
                transitions[(state, target)] = probability
                row_sum += probability
            assert row_sum == 1
        for target in states:
            column_sum = Fraction(0)
            for predecessor in (-1, 1):
                source = (predecessor,) + target[:-1]
                column_sum += transitions[(source, target)]
            assert column_sum == 1
        plus = (1,) * diameter
        assert transitions[(plus, plus)] > 0

        # Every chosen target is reached by appending its D symbols.  Testing
        # all targets from representative sources is enough to exercise the
        # de Bruijn orientation without a quadratic state explosion.
        for source in (states[0], states[len(states) // 2], states[-1]):
            for target in states:
                state = source
                probability = Fraction(1)
                for appended in target:
                    next_state = state[1:] + (appended,)
                    probability *= transitions[(state, next_state)]
                    state = next_state
                assert state == target and probability > 0

        block_law = {}
        for word in sign_words(diameter + 1):
            probability = Fraction(1, 2**diameter) * compiler_transition(
                word[:-1], word[-1], shape, rho
            )
            block_law[word] = probability
        selected = defaultdict(Fraction)
        for word, probability in block_law.items():
            selected[tuple(word[index] for index in shape)] += probability
        assert dict(selected) == pure_parity_law(len(shape), rho)

        # The report says the recurrence innovations (syndromes) are iid.
        # Check the joint law of three consecutive syndromes, not merely the
        # one-step transition or selected one-shape marginal.
        syndrome_law = defaultdict(Fraction)
        syndrome_count = 3
        for word in sign_words(diameter + syndrome_count):
            probability = Fraction(1, 2**diameter)
            for index in range(syndrome_count):
                state = word[index : index + diameter]
                appended = word[index + diameter]
                probability *= compiler_transition(state, appended, shape, rho)
            syndromes = tuple(
                product_values(word[index + offset] for offset in shape)
                for index in range(syndrome_count)
            )
            syndrome_law[syndromes] += probability
        for syndromes in sign_words(syndrome_count):
            expected = product_values(
                Fraction(1, 2) * (1 + rho * syndrome) for syndrome in syndromes
            )
            assert syndrome_law[syndromes] == expected

        # One prediction norm rho^2 is reused at each of the D line cuts.
        assert sum((rho * rho for _ in range(diameter)), Fraction(0)) == diameter * rho * rho

    # Hard parity has zero transition probabilities and is therefore not the
    # primitive compiler claimed only for |rho|<1.
    hard_shape = (0, 2, 5)
    hard_states = tuple(sign_words(hard_shape[-1]))
    hard_probabilities = {
        compiler_transition(state, appended, hard_shape, Fraction(1))
        for state in hard_states
        for appended in (-1, 1)
    }
    assert hard_probabilities == {Fraction(0), Fraction(1)}


def main():
    check_endpoint_prediction_corridor()
    check_line_transport_finite_and_infinite_orientations()
    check_complex_root_filter_rigidity_and_shared_root()
    check_collision_anchoring_for_signed_interlaced_rows()
    check_parity_and_primitive_compilers()
    print("Independent R-678 transport audit checks: PASS")
    print("  endpoint corridor, both orientations and exact Markov predictors: exact")
    print("  line divergence/current/load, winding lifts, and diameter count: exact")
    print("  complex sesquilinear Laurent rigidity and zero cases: exact")
    print("  shared-root rank exclusion and collision-lag orientation: exact")
    print("  parity marginals and primitive compiler iid syndromes: exact")


if __name__ == "__main__":
    main()

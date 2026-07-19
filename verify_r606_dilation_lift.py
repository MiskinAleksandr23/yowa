#!/usr/bin/env python3
"""Exact finite ledgers for the R-606 dilation-lift audit.

Laurent polynomials over F_2 are represented by their odd-support exponent
sets.  The dynamical assertions in the report (mixing, zero entropy, and
subsequence extraction) are theorems rather than finite computations.  This
checker covers every algebraic/probability ledger on which those assertions
act, including signed root times, repeated gcd roots, the sharp certificate
law, and the primitive-recurrence fixed-catalogue stress.
"""

from __future__ import annotations

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import comb, lcm
from random import Random


Poly = frozenset[int]
ONE: Poly = frozenset((0,))


def add(*polys: Poly) -> Poly:
    out: set[int] = set()
    for poly in polys:
        out.symmetric_difference_update(poly)
    return frozenset(out)


def mul(left: Poly, right: Poly) -> Poly:
    out: set[int] = set()
    for a in left:
        for b in right:
            exponent = a + b
            if exponent in out:
                out.remove(exponent)
            else:
                out.add(exponent)
    return frozenset(out)


def shift(poly: Poly, amount: int) -> Poly:
    return frozenset(exponent + amount for exponent in poly)


def dilate(poly: Poly, amount: int) -> Poly:
    return frozenset(amount * exponent for exponent in poly)


def normalize(poly: Poly) -> Poly:
    if not poly:
        return poly
    return shift(poly, -min(poly))


def poly_divmod(dividend: Poly, divisor: Poly) -> tuple[Poly, Poly]:
    dividend = normalize(dividend)
    divisor = normalize(divisor)
    assert divisor
    quotient: Poly = frozenset()
    remainder = dividend
    degree = max(divisor)
    while remainder and max(remainder) >= degree:
        amount = max(remainder) - degree
        monomial = frozenset((amount,))
        quotient = add(quotient, monomial)
        remainder = add(remainder, shift(divisor, amount))
    return quotient, remainder


def poly_gcd(left: Poly, right: Poly) -> Poly:
    left, right = normalize(left), normalize(right)
    while right:
        _, remainder = poly_divmod(left, right)
        left, right = right, remainder
    return normalize(left)


def quotient_if_divides(divisor: Poly, dividend: Poly) -> Poly | None:
    quotient, remainder = poly_divmod(dividend, divisor)
    return None if remainder else quotient


def binomial_divisible_by(divisor: Poly, exponent: int) -> bool:
    """Fast test divisor | (1+u^exponent), without building a long quotient."""
    divisor = normalize(divisor)
    if divisor == ONE:
        return True
    result = ONE
    base = frozenset((1,))
    power = exponent
    while power:
        if power & 1:
            _, result = poly_divmod(mul(result, base), divisor)
        _, base = poly_divmod(mul(base, base), divisor)
        power >>= 1
    return not add(ONE, result)


def rank_polys(polys: list[Poly]) -> int:
    """Rank of finite Laurent vectors over F_2."""
    exponents = sorted(set().union(*polys)) if polys else []
    column = {exponent: index for index, exponent in enumerate(exponents)}
    rows = []
    for poly in polys:
        row = 0
        for exponent in poly:
            row ^= 1 << column[exponent]
        rows.append(row)
    rank = 0
    for bit in reversed(range(len(exponents))):
        pivot = next((j for j in range(rank, len(rows)) if rows[j] >> bit & 1), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for j in range(len(rows)):
            if j != rank and rows[j] >> bit & 1:
                rows[j] ^= rows[rank]
        rank += 1
    return rank


def root_coordinate(t: int, k: int) -> tuple[int, int]:
    """Internal coordinate and T-power seen at coordinate zero of R_k^t."""
    quotient, residue = divmod(t, k)
    return residue, quotient


def iterate_root_labels(t: int, k: int) -> tuple[int, int]:
    """Literal signed iteration of R_k(x_0,...)= (x_1,...,T x_0)."""
    labels = [(j, 0) for j in range(k)]
    if t >= 0:
        for _ in range(t):
            labels = labels[1:] + [(labels[0][0], labels[0][1] + 1)]
    else:
        for _ in range(-t):
            labels = [(labels[-1][0], labels[-1][1] - 1)] + labels[:-1]
    return labels[0]


def canonical_phi(filter_poly: Poly, character: Poly, theta: Fraction) -> Fraction:
    """Walsh law of the primitive biased-syndrome recurrence for filter_poly."""
    if not character:
        return Fraction(1)
    quotient = quotient_if_divides(filter_poly, character)
    if quotient is None:
        return Fraction(0)
    return theta ** len(quotient)


def check_signed_residue_and_root_ledgers() -> None:
    rng = Random(606)
    for maximum in range(2, 8):
        modulus = lcm(*range(1, maximum + 1))
        for _ in range(30):
            times = tuple(rng.sample(range(-80, 81), 4))
            residues = tuple(time % modulus for time in times)
            quotients = tuple((time - residue) // modulus for time, residue in zip(times, residues))
            for scale in range(1, maximum + 1):
                for lane in range(1, maximum + 1):
                    lifted = tuple(
                        residue + (modulus // lane) * scale * quotient
                        for residue, quotient in zip(residues, quotients)
                    )
                    if lane == scale:
                        assert lifted == times

                # A nonconstant coordinate assignment has only proper fibres.
                for assignment in product(range(1, maximum + 1), repeat=len(times)):
                    if len(set(assignment)) > 1:
                        fibres = [assignment.count(lane) for lane in set(assignment)]
                        assert all(0 < size < len(times) for size in fibres)

    for k in range(1, 10):
        for t in range(-60, 61):
            assert root_coordinate(t, k) == iterate_root_labels(t, k)

    # An exact root-lane expansion in one canonical nonnegative-Walsh source.
    times = (-7, 2, 13)
    bad_filter = frozenset(times)
    theta = Fraction(3, 5)
    weights = {k: Fraction(1, 2**k) for k in range(1, 6)}
    for scale in range(1, 6):
        total = Fraction(0)
        retained = None
        for assignment in product(range(1, 6), repeat=3):
            term = Fraction(1)
            groups: dict[tuple[int, int], Poly] = defaultdict(frozenset)
            for role, lane in enumerate(assignment):
                residue, quotient = root_coordinate(scale * times[role], lane)
                key = (lane, residue)
                groups[key] = add(groups[key], frozenset((quotient,)))
                term *= weights[lane]
            for character in groups.values():
                term *= canonical_phi(bad_filter, character, theta)
            assert term >= 0
            total += term
            if assignment == (scale,) * 3:
                retained = term
        assert retained == weights[scale] ** 3 * theta
        assert total >= retained

    print("signed residues, cyclic roots, and nonnegative expansion: PASS")


def check_threshold_and_convolution_ledgers() -> None:
    # Independent threshold uniforms give the product of conditional means.
    hs = (Fraction(-3, 4), Fraction(1, 4), Fraction(1, 2), Fraction(7, 8))
    threshold_moment = Fraction(1)
    for h in hs:
        p_plus = (1 + h) / 2
        threshold_moment *= p_plus - (1 - p_plus)
    expected = Fraction(1)
    for h in hs:
        expected *= h
    assert threshold_moment == expected

    # The zero-entropy replacement uses ||g_h-g_h'||_1=|h-h'|.
    for h, h_prime in combinations(hs, 2):
        threshold = (1 + h) / 2
        threshold_prime = (1 + h_prime) / 2
        l1_distance = 2 * abs(threshold - threshold_prime)
        assert l1_distance == abs(h - h_prime)

    # Coordinatewise multiplication of two iid sign vectors squares every
    # Walsh coefficient, with no independence-in-time assumption.
    law = {
        (-1, -1, -1): Fraction(1, 10),
        (-1, 1, 1): Fraction(2, 10),
        (1, -1, 1): Fraction(3, 10),
        (1, 1, -1): Fraction(4, 10),
    }

    def moment(vector_law, subset):
        return sum(
            mass
            * product_sign(state[index] for index in subset)
            for state, mass in vector_law.items()
        )

    squared_law: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for left, p_left in law.items():
        for right, p_right in law.items():
            state = tuple(a * b for a, b in zip(left, right))
            squared_law[state] += p_left * p_right
    for mask in range(1 << 3):
        subset = tuple(index for index in range(3) if mask >> index & 1)
        assert moment(squared_law, subset) == moment(law, subset) ** 2
        assert moment(squared_law, subset) >= 0

    print("threshold rounding and exact convolution-square Walsh table: PASS")


def product_sign(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def factor_multiplicity(poly: Poly, factor: Poly) -> int:
    count = 0
    current = poly
    while current:
        quotient = quotient_if_divides(factor, current)
        if quotient is None:
            break
        count += 1
        current = quotient
    return count


def check_power_sum_gcd_with_repeated_roots() -> None:
    tested = 0
    for weight in range(2, 8):
        for tail in combinations(range(1, 11), weight - 1):
            exponents = (0,) + tail
            filters = [frozenset(scale * exponent for exponent in exponents) for scale in range(1, weight + 1)]
            common = filters[0]
            for filter_poly in filters[1:]:
                common = poly_gcd(common, filter_poly)
            if weight % 2:
                assert common == ONE, (weight, exponents, common)
            else:
                period = lcm(*(abs(a - b) for a, b in combinations(exponents, 2)))
                frobenius = 1
                while frobenius <= max(common):
                    frobenius *= 2
                assert binomial_divisible_by(common, period * frobenius)
                assert quotient_if_divides(frozenset((0, 1)), common) is not None
            tested += 1

    # Explicit inseparable inputs: distinct exponents can still give repeated
    # algebraic roots in characteristic two.
    repeated_even = frozenset((0, 2))             # (1+u)^2
    common_even = poly_gcd(repeated_even, dilate(repeated_even, 2))
    assert common_even == repeated_even
    assert factor_multiplicity(common_even, frozenset((0, 1))) == 2

    repeated_odd = frozenset((0, 2, 4))           # (1+u+u^2)^2
    common_odd = repeated_odd
    for scale in (2, 3):
        common_odd = poly_gcd(common_odd, dilate(repeated_odd, scale))
    assert common_odd == ONE

    # Negative Laurent exponents are harmless units after normalization.
    negative = frozenset((-9, -3, 8))
    common_negative = negative
    for scale in (2, 3):
        common_negative = poly_gcd(common_negative, dilate(negative, scale))
    assert common_negative == ONE

    print(f"power-sum gcd, cyclotomic divisibility, repeated roots ({tested} cases): PASS")


def certificate_data(a: int, b: int) -> tuple[Poly, Poly, Poly, Poly, list[Poly]]:
    x = frozenset((a,))
    y = frozenset((b,))
    p = add(ONE, x, y)
    p2 = dilate(p, 2)
    p3 = dilate(p, 3)
    one_plus_x = add(ONE, x)
    q = add(mul(y, y), mul(y, one_plus_x), mul(one_plus_x, one_plus_x))
    factors = [p3] + [shift(p, exponent) for exponent in sorted(q)]
    return p, p2, p3, q, factors


def sharp_full_product_law(count: int) -> dict[tuple[int, ...], Fraction]:
    law: dict[tuple[int, ...], Fraction] = {}
    law[(1,) * count] = Fraction(1, 2)
    for negative in range(count):
        state = tuple(-1 if index == negative else 1 for index in range(count))
        law[state] = Fraction(1, 2 * count)
    return law


def law_moment(law: dict[tuple[int, ...], Fraction], subset: tuple[int, ...]) -> Fraction:
    return sum(mass * product_sign(state[index] for index in subset) for state, mass in law.items())


def check_trinomial_certificate_and_sharp_law() -> None:
    for a in range(1, 10):
        for b in range(a + 1, 13):
            p, p2, p3, q, factors = certificate_data(a, b)
            endpoint = frozenset((a, 2 * a))
            assert len(q) <= 5
            assert add(*factors) == endpoint
            assert add(p3, mul(q, p)) == endpoint
            assert poly_gcd(p, p3) == ONE
            # P(u^2) is independent of every occurrence in the certificate.
            assert rank_polys(factors + [p2]) == len(factors) + 1

    # The generic certificate has six occurrences; the AP cancellation has four.
    assert len(certificate_data(2, 7)[4]) == 6
    assert len(certificate_data(2, 4)[4]) == 4
    for count in (4, 6):
        law = sharp_full_product_law(count)
        assert sum(law.values()) == 1
        for mask in range(1 << count):
            subset = tuple(index for index in range(count) if mask >> index & 1)
            value = law_moment(law, subset)
            assert value == 1 - Fraction(len(subset), count)
            assert value >= 0
        assert law_moment(law, tuple(range(count))) == 0
        assert law_moment(law, (0,)) == 1 - Fraction(1, count)

    # Add the independent P(u^2) character to the generic six-occurrence law.
    six_law = sharp_full_product_law(6)
    p2_law = {(1,): Fraction(11, 12), (-1,): Fraction(1, 12)}
    seven_law: dict[tuple[int, ...], Fraction] = {}
    for first, mass_first in six_law.items():
        for last, mass_last in p2_law.items():
            seven_law[first + last] = mass_first * mass_last
    for mask in range(1 << 7):
        subset = tuple(index for index in range(7) if mask >> index & 1)
        assert law_moment(seven_law, subset) >= 0
    assert all(law_moment(seven_law, (index,)) == Fraction(5, 6) for index in range(7))
    assert law_moment(seven_law, tuple(range(6))) == 0

    print("trinomial identity, character independence, and sharp local Walsh law: PASS")


def selector_pattern_probability(times: tuple[int, ...], bits: tuple[int, ...], flip: Fraction) -> Fraction:
    """Stationary symmetric two-state Markov probability on selected times."""
    assert tuple(sorted(times)) == times
    probability = Fraction(1, 2)
    correlation = 1 - 2 * flip
    for left, right, bit_left, bit_right in zip(times, times[1:], bits, bits[1:]):
        gap = right - left
        same = (1 + correlation**gap) / 2
        probability *= same if bit_left == bit_right else 1 - same
    return probability


def selector_stress_phi(character: Poly, p: Poly, p3: Poly, theta: Fraction, flip: Fraction) -> Fraction:
    times = tuple(sorted(character))
    total = Fraction(0)
    for bits in product((0, 1), repeat=len(times)):
        probability = selector_pattern_probability(times, bits, flip)
        assigned_p = frozenset(time for time, bit in zip(times, bits) if bit == 0)
        assigned_p3 = frozenset(time for time, bit in zip(times, bits) if bit == 1)
        total += probability * canonical_phi(p, assigned_p, theta) * canonical_phi(p3, assigned_p3, theta)
    return total


def debruijn_is_primitive(degree: int) -> bool:
    count = 1 << degree
    mask = count - 1
    adjacency = [[((state << 1) & mask), ((state << 1) & mask) | 1] for state in range(count)]
    reached = {0}
    queue = deque((0,))
    while queue:
        state = queue.popleft()
        for target in adjacency[state]:
            if target not in reached:
                reached.add(target)
                queue.append(target)
    # State zero has a self-loop, so strong connectivity implies aperiodicity.
    reverse_reached = {0}
    reverse_queue = deque((0,))
    reverse: list[list[int]] = [[] for _ in range(count)]
    for state, targets in enumerate(adjacency):
        for target in targets:
            reverse[target].append(state)
    while reverse_queue:
        state = reverse_queue.popleft()
        for source in reverse[state]:
            if source not in reverse_reached:
                reverse_reached.add(source)
                reverse_queue.append(source)
    return len(reached) == count == len(reverse_reached) and 0 in adjacency[0]


def check_literal_stationary_mixing_catalogue_stress() -> None:
    a, b = 2, 7
    p, p2, p3, _, _ = certificate_data(a, b)
    endpoint = frozenset((a, 2 * a))
    theta = Fraction(999, 1000)
    flip = Fraction(1, 1_000_000)

    assert canonical_phi(p, p, theta) == theta
    assert canonical_phi(p, p2, theta) == theta**3
    assert canonical_phi(p3, p3, theta) == theta
    assert canonical_phi(p, endpoint, theta) == 0
    assert canonical_phi(p3, endpoint, theta) == 0

    values = {
        1: selector_stress_phi(p, p, p3, theta, flip),
        2: selector_stress_phi(p2, p, p3, theta, flip),
        3: selector_stress_phi(p3, p, p3, theta, flip),
    }
    assert values[1] >= Fraction(1, 2) * (1 - flip) ** b * theta
    assert values[2] >= Fraction(1, 2) * (1 - flip) ** (2 * b) * theta**3
    assert values[3] >= Fraction(1, 2) * (1 - flip) ** (3 * b) * theta
    assert min(values.values()) > Fraction(49, 100)
    assert selector_stress_phi(endpoint, p, p3, theta, flip) == 0

    # Every selector expansion term is a product of nonnegative canonical
    # coefficients.  Check a broad finite family, not merely the catalogue.
    rng = Random(1606)
    for _ in range(300):
        character = frozenset(index for index in range(25) if rng.randrange(5) == 0)
        assert selector_stress_phi(character, p, p3, theta, flip) >= 0

    # Positive-noise recurrences have both outgoing de Bruijn edges.  The
    # support graph is primitive, hence their stationary chains mix of all orders.
    assert debruijn_is_primitive(3)
    assert debruijn_is_primitive(9)

    print("literal stationary all-orders-mixing fixed-catalogue stress: PASS")


def check_summable_all_dilation_walsh_stress() -> None:
    count = 9
    biases = tuple(Fraction(1, 2 ** (index + 2)) for index in range(count))
    assert sum(biases) < 1
    law: dict[tuple[int, ...], Fraction] = {}
    for state in product((-1, 1), repeat=count):
        density = 1 + sum(bias * sign for bias, sign in zip(biases, state))
        assert density > 0
        law[state] = density / (2**count)
    assert sum(law.values()) == 1
    for mask in range(1 << count):
        subset = tuple(index for index in range(count) if mask >> index & 1)
        value = law_moment(law, subset)
        if len(subset) == 0:
            assert value == 1
        elif len(subset) == 1:
            assert value == biases[subset[0]]
        else:
            assert value == 0
        assert value >= 0

    print("summable all-dilation singleton-bias Walsh density: PASS")


def main() -> None:
    check_signed_residue_and_root_ledgers()
    check_threshold_and_convolution_ledgers()
    check_power_sum_gcd_with_repeated_roots()
    check_trinomial_certificate_and_sharp_law()
    check_literal_stationary_mixing_catalogue_stress()
    check_summable_all_dilation_walsh_stress()
    print("R-606 dilation-lift audit checker: PASS")


if __name__ == "__main__":
    main()

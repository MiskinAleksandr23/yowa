#!/usr/bin/env python3
"""Exact checks for R-664's licensed rematching calculation.

Only integer/rational assertions are used.  No numerical eigensolver is
needed for the matching-semigroup and invariant-cycle checks.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import factorial


R = 5
VERTICES = tuple(range(2 * R))


def canon_edge(a, b):
    return (a, b) if a < b else (b, a)


def perfect_matchings(vertices):
    vertices = tuple(vertices)
    if not vertices:
        yield frozenset()
        return
    a = vertices[0]
    for index in range(1, len(vertices)):
        b = vertices[index]
        rest = vertices[1:index] + vertices[index + 1 :]
        for tail in perfect_matchings(rest):
            yield tail | {canon_edge(a, b)}


def odd_double_factorial(k):
    """Return (2k-1)!!, including (-1)!!=1 at k=0."""
    answer = 1
    for value in range(1, 2 * k, 2):
        answer *= value
    return answer


def partial_matching_count(n_pairs, size):
    return factorial(2 * n_pairs) // (
        2**size * factorial(size) * factorial(2 * n_pairs - 2 * size)
    )


def overlay_half_cycle_type(p, q):
    adjacency = {x: [] for x in VERTICES}
    for edge in p | q:
        a, b = edge
        adjacency[a].append(b)
        adjacency[b].append(a)
    assert all(len(adjacency[x]) == 2 for x in VERTICES)
    unseen = set(VERTICES)
    half_lengths = []
    while unseen:
        start = next(iter(unseen))
        stack = [start]
        component = set()
        while stack:
            x = stack.pop()
            if x in component:
                continue
            component.add(x)
            stack.extend(adjacency[x])
        unseen.difference_update(component)
        assert len(component) % 2 == 0
        half_lengths.append(len(component) // 2)
    return tuple(sorted(half_lengths, reverse=True))


def labeled_address(matching, ordered_edges):
    label = {}
    assert frozenset(ordered_edges) == matching
    for digit, edge in enumerate(ordered_edges):
        for vertex in edge:
            label[vertex] = digit
    return tuple(label[x] for x in VERTICES)


MATCHINGS = tuple(perfect_matchings(VERTICES))
assert len(MATCHINGS) == odd_double_factorial(R) == 945
assert len(set(MATCHINGS)) == 945

P_EDGES = ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9))
Q_EDGES = ((1, 2), (3, 4), (5, 6), (7, 8), (0, 9))
P = frozenset(P_EDGES)
Q = frozenset(Q_EDGES)
assert P in MATCHINGS and Q in MATCHINGS and not (P & Q)

DISJOINT_FROM_P = tuple(q for q in MATCHINGS if not (P & q))
assert len(DISJOINT_FROM_P) == 544
assert Counter(overlay_half_cycle_type(P, q) for q in DISJOINT_FROM_P) == {
    (5,): 384,
    (3, 2): 160,
}

# Exact intersection closure: sizes 0,1,2,3,5 and no size 4.
intersection_closure = {frozenset()}
intersection_closure.update(MATCHINGS)
intersection_closure.update(p & q for p in MATCHINGS for q in MATCHINGS)
state_sizes = Counter(map(len, intersection_closure))
assert state_sizes == {0: 1, 1: 45, 2: 630, 3: 3150, 5: 945}
assert len(intersection_closure) == 4771

# Every cross edge is present in a licensed edge-disjoint next matching.
# Together with within-P edge swaps, this certifies all transpositions and
# hence the full tensor-axis permutation group S_10.
all_edges = {canon_edge(a, b) for a, b in combinations(VERTICES, 2)}
covered_edges = set(P)
for matching in DISJOINT_FROM_P:
    covered_edges.update(matching)
assert covered_edges == all_edges


def injective_word_count(depth):
    answer = 0
    for j in range(R + 1):
        answer += (
            (-1) ** j
            * partial_matching_count(R, j)
            * odd_double_factorial(R - j) ** depth
        )
    return answer


expected_unlabeled = (
    0,
    514_080,
    793_860_480,
    792_055_514_880,
    753_057_650_782_080,
)
assert tuple(injective_word_count(d) for d in range(1, 6)) == expected_unlabeled
expected_labeled = (
    0,
    7_402_752_000,
    1_371_790_909_440_000,
    164_240_631_565_516_800_000,
    18_738_484_135_940_653_056_000_000,
)
assert tuple(
    injective_word_count(d) * factorial(R) ** d for d in range(1, 6)
) == expected_labeled

# Exact distribution by the size of the common-edge state C_d.
expected_state_distributions = {
    1: {5: 945},
    2: {0: 514_080, 1: 283_500, 2: 75_600, 3: 18_900, 5: 945},
    3: {0: 793_860_480, 1: 48_081_600, 2: 1_890_000, 3: 75_600, 5: 945},
    4: {
        0: 792_055_514_880,
        1: 5_406_741_900,
        2: 31_147_200,
        3: 245_700,
        5: 945,
    },
}


def exact_common_edge_distribution(depth):
    distribution = {}
    for j in range(R + 1):
        number_of_states = partial_matching_count(R, j)
        exact_per_state = 0
        for k in range(R - j + 1):
            exact_per_state += (
                (-1) ** k
                * partial_matching_count(R - j, k)
                * odd_double_factorial(R - j - k) ** depth
            )
        if number_of_states * exact_per_state:
            distribution[j] = number_of_states * exact_per_state
    return distribution


for depth, expected in expected_state_distributions.items():
    actual = exact_common_edge_distribution(depth)
    assert actual == expected
    assert sum(actual.values()) == len(MATCHINGS) ** depth

# The explicit two-coordinate address is injective.
p_address = labeled_address(P, P_EDGES)
q_address = labeled_address(Q, Q_EDGES)
address_pairs = tuple(zip(p_address, q_address))
assert address_pairs == (
    (0, 4),
    (0, 0),
    (1, 0),
    (1, 1),
    (2, 1),
    (2, 2),
    (3, 2),
    (3, 3),
    (4, 3),
    (4, 4),
)
assert len(set(address_pairs)) == 2 * R

# A shared proper-image transverse letter is a pointwise Schur fixed vector.
theta = tuple(x % 2 for x in VERTICES)


def split(matching, letter):
    return all(letter[a] != letter[b] for a, b in matching)


def all_two(letter):
    return sorted(Counter(letter).values()) == [2] * R


assert split(P, theta) and split(Q, theta)
assert Counter(theta) == {0: 5, 1: 5}
assert not all_two(theta)

# R-502's aligned constant is strictly below one, by squaring rational
# comparisons; the cycle cut f=(0,2) is crossed for both P and Q.  Capping
# an unavailable crossed-cut estimate by the ambient contraction bound one
# therefore gives a diagonal loss product exactly one on f.
assert 3_075_968 < 1_754**2
assert 6_528 < 81**2
assert 1_754 + 9 * 81 < 3_125
F = canon_edge(0, 2)
assert F not in P and F not in Q
loss_on_f = Fraction(1, 1) * Fraction(1, 1)
assert loss_on_f == 1


# Crossed-target Gram matrix.  The target cut is (0,2), so the remaining
# vertices are the P-partners of 0 and 2 followed by three intact P-edges.
ROWS = tuple(product(range(R), repeat=2))


def multiplicities(row):
    counts = [0] * R
    for label in row:
        counts[label] += 1
    return tuple(counts)


@lru_cache(maxsize=None)
def balanced_completion_count(base, forbidden_first, forbidden_second):
    target = tuple(2 - count for count in multiplicities(base))
    if min(target) < 0:
        return 0
    states = {(0,) * R: 1}
    for forbidden in (set(forbidden_first), set(forbidden_second)):
        next_states = defaultdict(int)
        for counts, weight in states.items():
            for label in range(R):
                if label in forbidden or counts[label] >= target[label]:
                    continue
                changed = list(counts)
                changed[label] += 1
                next_states[tuple(changed)] += weight
        states = next_states
    for _ in range(R - 2):
        next_states = defaultdict(int)
        for counts, weight in states.items():
            for first in range(R):
                if counts[first] >= target[first]:
                    continue
                for second in range(R):
                    if second == first or counts[second] >= target[second]:
                        continue
                    changed = list(counts)
                    changed[first] += 1
                    changed[second] += 1
                    next_states[tuple(changed)] += weight
        states = next_states
    return states.get(target, 0)


def crossed_gram_entry(x, y):
    forbidden_first = tuple(sorted({x[0], y[0]}))
    forbidden_second = tuple(sorted({x[1], y[1]}))
    unrestricted = (
        (R - len(forbidden_first))
        * (R - len(forbidden_second))
        * (R * (R - 1)) ** (R - 2)
    )
    balance_x = balanced_completion_count(
        x, forbidden_first, forbidden_second
    )
    balance_y = balanced_completion_count(
        y, forbidden_first, forbidden_second
    )
    balance_both = balance_x if multiplicities(x) == multiplicities(y) else 0
    return unrestricted - balance_x - balance_y + balance_both


CROSS_GRAM = [
    [crossed_gram_entry(x, y) for y in ROWS]
    for x in ROWS
]
assert all(
    CROSS_GRAM[i][j] == CROSS_GRAM[j][i]
    for i in range(25)
    for j in range(25)
)
assert sum(CROSS_GRAM[i][i] for i in range(25)) == 3_134_720
assert Counter(CROSS_GRAM[i][i] for i in range(25)) == {
    126_368: 5,
    125_144: 20,
}


def matrix_product(a, b):
    n = len(a)
    return [
        [sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def exact_characteristic_coefficients(matrix):
    """Faddeev-LeVerrier, returning descending monic coefficients."""
    n = len(matrix)
    current = [[int(i == j) for j in range(n)] for i in range(n)]
    coefficients = [1]
    for k in range(1, n + 1):
        product_matrix = matrix_product(matrix, current)
        trace = sum(product_matrix[i][i] for i in range(n))
        assert trace % k == 0
        coefficient = -trace // k
        coefficients.append(coefficient)
        for i in range(n):
            product_matrix[i][i] += coefficient
        current = product_matrix
    return coefficients


def polynomial_product_ascending(a, b):
    answer = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            answer[i + j] += x * y
    return answer


def polynomial_power_ascending(polynomial, exponent):
    answer = [1]
    for _ in range(exponent):
        answer = polynomial_product_ascending(answer, polynomial)
    return answer


factored_charpoly = [1]
for factor, exponent in (
    ([-8_384, 1], 6),
    ([-12_176, 1], 5),
    ([-125_504, 1], 4),
    ([1_396_716_544, -135_664, 1], 4),
    ([19_915_450_624, -1_978_864, 1], 1),
):
    factored_charpoly = polynomial_product_ascending(
        factored_charpoly, polynomial_power_ascending(factor, exponent)
    )
assert list(reversed(factored_charpoly)) == exact_characteristic_coefficients(
    CROSS_GRAM
)

# Exact positivity of both quadratic root pairs.
assert 135_664**2 > 4 * 1_396_716_544
assert 1_978_864**2 > 4 * 19_915_450_624

# Integer lower bounds for the nuclear norm in (3.6).
assert 91**2 < 8_384
assert 110**2 < 12_176
assert 354**2 < 125_504
assert 368**2 < 135_664
assert 1_406**2 < 1_978_864
crossed_nuclear_lower_bound = (
    6 * 91 + 5 * 110 + 4 * 354 + 4 * 368 + 1_406
)
assert crossed_nuclear_lower_bound == 5_390 > R**R
assert 40 * crossed_nuclear_lower_bound > 45 * R**R

# Frobenius mask norm alone is below one, but the Schatten-dual domain cost
# at p=2 already exceeds one.  Power-mean monotonicity then leaves p=1 as
# the smallest crossed Schatten bound, and that bound is >1 above.
assert 3_134_720 < (R**R) ** 2
assert 25 * 3_134_720 > (R**R) ** 2


# The shared-mask rank: proper 5-colorings of the P/Q 10-cycle minus the
# balanced (all-two) proper colorings, counted by an exact finite DP.
def balanced_proper_cycle_count():
    total = 0
    for first in range(R):
        states = {(first, tuple(1 if x == first else 0 for x in range(R))): 1}
        for _position in range(1, 2 * R):
            next_states = defaultdict(int)
            for (last, counts), weight in states.items():
                for label in range(R):
                    if label == last or counts[label] >= 2:
                        continue
                    changed = list(counts)
                    changed[label] += 1
                    next_states[(label, tuple(changed))] += weight
            states = next_states
        total += sum(
            weight
            for (last, counts), weight in states.items()
            if last != first and counts == (2,) * R
        )
    return total


proper_cycle_colorings = (R - 1) ** (2 * R) + (R - 1)
assert proper_cycle_colorings == 1_048_580
assert balanced_proper_cycle_count() == 35_160
assert proper_cycle_colorings - balanced_proper_cycle_count() == 1_013_420

print("R-664 exact rematching checks passed")

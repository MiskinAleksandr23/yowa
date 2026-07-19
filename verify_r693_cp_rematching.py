#!/usr/bin/env python3
"""Exact/rational checks for R-693's finite rematching frontier.

The only floating-point facility used is NumPy's storage and integer matrix
multiplication.  Every asserted inequality is an integer or Fraction
inequality.  In particular, the inverse square root used in the polar
stress is enclosed by an exact rational residual calculation.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

import numpy as np


R = 5
NVERT = 2 * R
P_EDGES = ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9))
Q_EDGES = ((1, 2), (3, 4), (5, 6), (7, 8), (9, 0))
F = (0, 2)


def edge_labels(edges):
    answer = [None] * NVERT
    for label, edge in enumerate(edges):
        for vertex in edge:
            answer[vertex] = label
    return tuple(answer)


# The two all-two coordinates are globally injective.
p_label = edge_labels(P_EDGES)
q_label = edge_labels(Q_EDGES)
addresses = tuple(zip(p_label, q_label))
assert addresses == (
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
assert len(set(addresses)) == NVERT


# One-level positive completion: Haar measure on the even-parity subgroup
# of F_2^10.  Every proper four-block marginal is product for either P or
# Q, and the pair-parity mode has coefficient one in both groupings.
even_words = tuple(
    word for word in product((0, 1), repeat=NVERT) if sum(word) % 2 == 0
)
assert len(even_words) == 2 ** (NVERT - 1)


def block_projection(word, matching, omitted):
    return tuple(
        bit
        for index, (a, b) in enumerate(matching)
        if index != omitted
        for bit in (word[a], word[b])
    )


for matching in (P_EDGES, Q_EDGES):
    for omitted in range(R):
        counts = Counter(block_projection(word, matching, omitted) for word in even_words)
        assert len(counts) == 2 ** (2 * (R - 1))
        assert set(counts.values()) == {2}
    for word in even_words:
        block_parities = tuple(word[a] ^ word[b] for a, b in matching)
        assert sum(block_parities) % 2 == 0


# The algebraic core of the hard face-square obstruction.  For nonzero
# F_2 vectors a,b, a tensor b=b tensor a forces the same line.  Pair
# incidence vectors have no scalar ambiguity over F_2.  The finite checks
# include the below-scope arities 3 and 4 as well as r=5.
def incidence(n, edge):
    answer = [0] * n
    for vertex in edge:
        answer[vertex] = 1
    return tuple(answer)


def tensor2(a, b):
    return tuple(x & y for x in a for y in b)


for arity in (3, 4, 5):
    vectors = {
        edge: incidence(2 * arity, edge)
        for edge in combinations(range(2 * arity), 2)
    }
    for edge_a, a in vectors.items():
        for edge_b, b in vectors.items():
            assert (tensor2(a, b) == tensor2(b, a)) == (edge_a == edge_b)


# -----------------------------------------------------------------------
# The R-664 scaled-polar tensor is not one simultaneous cochannel.
# -----------------------------------------------------------------------

TOTAL = R ** NVERT
indices = np.arange(TOTAL, dtype=np.int64)
digits = np.empty((NVERT, TOTAL), dtype=np.uint8)
quotient = indices.copy()
for coordinate in range(NVERT - 1, -1, -1):
    digits[coordinate] = quotient % R
    quotient //= R

counts = np.stack([(digits == label).sum(axis=0) for label in range(R)])
balanced = np.all(counts == 2, axis=0)


def crossed_mask(matching):
    allowed = ~balanced
    for a, b in matching:
        allowed &= digits[a] != digits[b]
    permutation = list(F) + [vertex for vertex in range(NVERT) if vertex not in F]
    matrix = (
        allowed.reshape((R,) * NVERT)
        .transpose(permutation)
        .reshape(R * R, -1)
    )
    return matrix, permutation


# Degree-six interpolation of x^(-1/2) on the seven distinct eigenvalues
# of the exact crossed Gram matrix.  The decimal strings are rational,
# not floating-point constants.  The residual below independently proves
# that the resulting matrix is an extremely tight inverse-square-root
# enclosure, so correctness does not rely on how the coefficients were
# found.
POLAR_POLYNOMIAL = tuple(
    map(
        Fraction,
        (
            "0.022082692592799162041274958971117193873737902260886479565527766303684752873997080936486726",
            "-0.000002288222841149188418973116456225542874018135684376661810770104987481335440241978951603616",
            "1.5009493210024458393991160061077661669428253786401718194642247376358909025368668386120974268E-10",
            "-4.712819684753565175467202943383876167607853227059862130063458260127897441879150155520687447E-15",
            "5.2239213666168880771143072960082936029805541363457878437149132865145231884693805039468834476E-20",
            "-1.9518198750774121230449132934418963505630859221999067916958731672145608032932459530484104263E-25",
            "8.6270122472086934538332516565554091970240094786248853431110613571634182638707853278300691114E-32",
        ),
    )
)


def fraction_matrix_product(a, b):
    n = len(a)
    return [
        [
            sum((a[i][k] * b[k][j] for k in range(n)), Fraction())
            for j in range(n)
        ]
        for i in range(n)
    ]


def rational_inverse_sqrt_enclosure(mask):
    integer_mask = mask.astype(np.int64, copy=False)
    gram_np = integer_mask @ integer_mask.T
    gram = [[Fraction(int(value)) for value in row] for row in gram_np]
    n = len(gram)
    identity = [
        [Fraction(i == j) for j in range(n)]
        for i in range(n)
    ]
    powers = [identity]
    for _ in range(6):
        powers.append(fraction_matrix_product(powers[-1], gram))
    approximate = [
        [
            sum(
                (POLAR_POLYNOMIAL[k] * powers[k][i][j] for k in range(7)),
                Fraction(),
            )
            for j in range(n)
        ]
        for i in range(n)
    ]

    # Exact LDL^T positivity.  Together with commutation (the matrix is a
    # polynomial in G), this selects the positive inverse-square-root
    # branch rather than the negative one.
    lower = [[Fraction() for _ in range(n)] for _ in range(n)]
    diagonal = [Fraction() for _ in range(n)]
    for i in range(n):
        diagonal[i] = approximate[i][i] - sum(
            lower[i][k] * lower[i][k] * diagonal[k] for k in range(i)
        )
        assert diagonal[i] > 0
        lower[i][i] = 1
        for j in range(i + 1, n):
            lower[j][i] = (
                approximate[j][i]
                - sum(
                    lower[j][k] * lower[i][k] * diagonal[k]
                    for k in range(i)
                )
            ) / diagonal[i]

    residual_matrix = fraction_matrix_product(
        fraction_matrix_product(approximate, gram), approximate
    )
    residual = max(
        sum(
            abs(residual_matrix[i][j] - Fraction(i == j))
            for j in range(n)
        )
        for i in range(n)
    )
    assert residual < Fraction(1, 10**70)

    # Round only for fast integer enumeration.  Its distance from the
    # polynomial matrix is bounded entrywise by 1/(2D).
    denominator = 10**8

    def nearest_integer(value):
        numerator = value.numerator * denominator
        sign = -1 if numerator < 0 else 1
        quotient, remainder = divmod(abs(numerator), value.denominator)
        if 2 * remainder >= value.denominator:
            quotient += 1
        return sign * quotient

    rounded = np.array(
        [[nearest_integer(value) for value in row] for row in approximate],
        dtype=np.int64,
    )

    # lambda_min(G)>91^2.  Since approximate and G commute and the former
    # is positive, the residual bounds its distance from G^(-1/2) by
    # residual/91.  Frobenius norm of M is below 1771.
    error = Fraction(1771) * (
        Fraction(25, 2 * denominator) + residual / 91
    )
    assert error < Fraction(1, 4000)
    return rounded, denominator, error, gram_np


def constant_row_rayleigh_numerators(mask, permutation, rounded, denominator):
    # U_0=B_0 M has denominator `denominator`.  Restore its ten tensor
    # axes, then test the normalized all-one vector on every two-leg cut.
    numerator = rounded @ mask.astype(np.int64, copy=False)
    tensor = numerator.reshape((R,) * NVERT).transpose(np.argsort(permutation))
    answers = {}
    for edge in combinations(range(NVERT), 2):
        rest = [vertex for vertex in range(NVERT) if vertex not in edge]
        realigned = tensor.transpose(list(edge) + rest).reshape(R * R, -1)
        column_sums = realigned.sum(axis=0, dtype=np.int64)
        square_sum = sum(int(value) * int(value) for value in column_sums)
        # The normalized all-one row vector has entries 1/5.
        answers[edge] = Fraction(square_sum, 25 * denominator * denominator)
    return answers


rayleigh = []
for matching in (P_EDGES, Q_EDGES):
    mask, permutation = crossed_mask(matching)
    rounded, denominator, error, gram = rational_inverse_sqrt_enclosure(mask)
    assert int(np.trace(gram)) == 3_134_720
    values = constant_row_rayleigh_numerators(
        mask, permutation, rounded, denominator
    )
    rayleigh.append(values)


# Any perfect matching containing f=(0,2) must use an edge inside this
# five-vertex set: only three remaining vertices lie outside it.
forced_set = frozenset((4, 5, 6, 7, 8))


def perfect_matchings(vertices):
    vertices = tuple(sorted(vertices))
    if not vertices:
        yield tuple()
        return
    first = vertices[0]
    for index in range(1, len(vertices)):
        second = vertices[index]
        remainder = vertices[1:index] + vertices[index + 1 :]
        for tail in perfect_matchings(remainder):
            yield ((first, second),) + tail


for tail in perfect_matchings(set(range(NVERT)) - set(F)):
    assert any(a in forced_set and b in forced_set for a, b in tail)


# Each relevant one-axis realignment has norm >367/100 before the rigorous
# error 1/4000 is subtracted.  The two-axis polar is a Kronecker product,
# so its realigned norm is the product of the two one-axis norms.
for edge in combinations(sorted(forced_set), 2):
    assert rayleigh[0][edge] > Fraction(367**2, 100**2)
    assert rayleigh[1][edge] > Fraction(367**2, 100**2)

true_one_axis_lower = Fraction(367, 100) - Fraction(1, 4000)

# Exact upper bound tau_x<6000 for the crossed nuclear norm in R-664.
assert 8_384 < 92**2
assert 12_176 < 111**2
assert 125_504 < 355**2
assert 1_396_716_544 < 37_400**2
assert 135_664 + 2 * 37_400 < 459**2
assert 19_915_450_624 < 141_200**2
assert 1_978_864 + 2 * 141_200 < 1_504**2
tau_upper = 6 * 92 + 5 * 111 + 4 * 355 + 4 * 459 + 1_504
assert tau_upper == 5_867 < 6_000
scale_lower = Fraction(3_125, 6_000)
assert scale_lower**2 * true_one_axis_lower**2 > 1

print("R-693 exact CP/rematching frontier checks passed")

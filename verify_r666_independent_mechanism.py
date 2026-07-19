#!/usr/bin/env python3
"""Exact finite checks for R-666's cumulant spectral-polymeasure audit."""

from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path


def set_partitions(items):
    items = tuple(items)
    if not items:
        yield tuple()
        return
    first = items[0]
    for tail in set_partitions(items[1:]):
        yield (frozenset((first,)),) + tail
        for index in range(len(tail)):
            changed = list(tail)
            changed[index] = changed[index] | {first}
            yield tuple(changed)


def canonical_partition(partition):
    return tuple(sorted((tuple(sorted(block)) for block in partition)))


def all_partitions(n):
    answer = {
        canonical_partition(partition)
        for partition in set_partitions(tuple(range(n)))
    }
    return tuple(tuple(frozenset(block) for block in partition) for partition in answer)


def stirling_second(n, k):
    table = [[0] * (k + 1) for _ in range(n + 1)]
    table[0][0] = 1
    for a in range(1, n + 1):
        for b in range(1, min(a, k) + 1):
            table[a][b] = table[a - 1][b - 1] + b * table[a - 1][b]
    return table[n][k]


def split_constant(n):
    return sum(stirling_second(n, k) * factorial(k) for k in range(1, n + 1))


def moment(distribution, subset):
    return sum(probability * product_value(state[i] for i in subset)
               for state, probability in distribution.items())


def product_value(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def cumulant(distribution, n):
    answer = Fraction(0)
    for partition in all_partitions(n):
        coefficient = Fraction(((-1) ** (len(partition) - 1)) * factorial(len(partition) - 1))
        term = coefficient
        for block in partition:
            term *= moment(distribution, block)
        answer += term
    return answer


def check_partition_counts_and_constants():
    bell = (1, 2, 5, 15, 52, 203)
    constants = (1, 3, 13, 75, 541, 4683)
    for n in range(1, 7):
        assert len(all_partitions(n)) == bell[n - 1]
        assert split_constant(n) == constants[n - 1]


def check_independent_split_cancellation():
    # X0=X1=A and X2=X3=B with independent fair signs A,B.
    distribution = {}
    for a, b in product((-1, 1), repeat=2):
        distribution[(a, a, b, b)] = Fraction(1, 4)
    assert moment(distribution, frozenset(range(4))) == 1
    assert cumulant(distribution, 4) == 0


def check_pure_top_parity():
    rho = Fraction(2, 5)
    distribution = {}
    for state in product((-1, 1), repeat=4):
        distribution[state] = Fraction(1, 16) * (1 + rho * product_value(state))
    assert sum(distribution.values()) == 1
    for size in range(1, 4):
        for subset in __import__("itertools").combinations(range(4), size):
            assert moment(distribution, frozenset(subset)) == 0
    assert moment(distribution, frozenset(range(4))) == rho
    assert cumulant(distribution, 4) == rho


def antidiagonal_fourier(q, a, b):
    # Uniform measure on {(k,-k): k in Z/qZ}; character orthogonality.
    return int((a - b) % q == 0)


def check_antidiagonal():
    q = 101
    for n in range(1, 40):
        assert antidiagonal_fourier(q, n, n) == 1
    fixed = 7
    assert [antidiagonal_fourier(q, a, fixed) for a in range(20, 40)] == [0] * 20
    assert [antidiagonal_fourier(q, fixed, b) for b in range(20, 40)] == [0] * 20


def reflection_conjugate(q, n, k):
    # U^n R U^{-n} sends Fourier basis e_k to e_(2n-k).
    return (2 * n - k) % q


def check_reflection_noncommutation():
    q = 101
    n = 9
    for k in range(q):
        r0_rn = (-reflection_conjugate(q, n, k)) % q
        rn_r0 = reflection_conjugate(q, n, (-k) % q)
        assert r0_rn == (k - 2 * n) % q
        assert rn_r0 == (k + 2 * n) % q
    assert any((k - 2 * n) % q != (k + 2 * n) % q for k in range(q))


def conjugated_diagonal(values, shift):
    q = len(values)
    return tuple(values[(index + shift) % q] for index in range(q))


def check_multiplication_orbit_commutation():
    # In physical coordinates every Koopman conjugate remains diagonal, so
    # the commutator vanishes entry by entry for arbitrary signed shifts.
    f = (2, -1, 3, 0, -4, 5, 1)
    g = (-3, 2, 0, 4, 1, -2, 6)
    for a in range(-9, 10):
        fa = conjugated_diagonal(f, a)
        for b in range(-9, 10):
            gb = conjugated_diagonal(g, b)
            assert tuple(fa[i] * gb[i] for i in range(len(f))) == tuple(
                gb[i] * fa[i] for i in range(len(f))
            )


def direct_cyclic_word(functions, gaps):
    q = len(functions[0])
    total = Fraction(0)
    for x in range(q):
        time = 0
        value = functions[0][x]
        for index, gap in enumerate(gaps, start=1):
            time += gap
            value *= functions[index][(x + time) % q]
        total += value
    return total / q


def nested_cyclic_word(functions, gaps):
    q = len(functions[0])
    tail = list(functions[-1])
    for index in range(len(gaps) - 1, -1, -1):
        shifted = [tail[(x + gaps[index]) % q] for x in range(q)]
        tail = [functions[index][x] * shifted[x] for x in range(q)]
    return sum(tail, Fraction(0)) / q


def check_cumulative_word():
    functions = (
        (Fraction(1), Fraction(-1), Fraction(2), Fraction(-2), Fraction(0)),
        (Fraction(2), Fraction(0), Fraction(-1), Fraction(1), Fraction(-2)),
        (Fraction(-1), Fraction(2), Fraction(1), Fraction(0), Fraction(-2)),
        (Fraction(0), Fraction(1), Fraction(-2), Fraction(2), Fraction(-1)),
    )
    gaps = (2, -1, 3)
    assert nested_cyclic_word(functions, gaps) == direct_cyclic_word(functions, gaps)


def matrix_multiply(left, right):
    return [
        [sum(left[i][k] * right[k][j] for k in range(len(right)))
         for j in range(len(right[0]))]
        for i in range(len(left))
    ]


def matrix_vector(matrix, vector):
    return [sum(row[j] * vector[j] for j in range(len(vector))) for row in matrix]


def inner(left, right):
    return sum(left[i] * right[i] for i in range(len(left))) / len(left)


def check_finite_semivariation_bound():
    # Spectral projections for the two-cycle Koopman operator, in physical
    # coordinates and with the probability-space inner product.
    half = Fraction(1, 2)
    projections = (
        ((half, half), (half, half)),
        ((half, -half), (-half, half)),
    )
    f0 = (Fraction(1), Fraction(-1, 2))
    f1 = (Fraction(2, 3), Fraction(-1, 3))
    f2 = (Fraction(-1, 4), Fraction(3, 4))
    gram = []
    for pa in projections:
        row = []
        for pb in projections:
            tail = matrix_vector(pb, f2)
            tail = [f1[i] * tail[i] for i in range(2)]
            tail = matrix_vector(pa, tail)
            tail = [f0[i] * tail[i] for i in range(2)]
            row.append(inner((Fraction(1), Fraction(1)), tail))
        gram.append(row)

    semivariation_on_signs = max(
        abs(sum(sa[i] * sb[j] * gram[i][j] for i in range(2) for j in range(2)))
        for sa in product((-1, 1), repeat=2)
        for sb in product((-1, 1), repeat=2)
    )
    norm0_squared = inner(f0, f0)
    norm2_squared = inner(f2, f2)
    norm1 = max(map(abs, f1))
    assert semivariation_on_signs**2 <= norm0_squared * norm2_squared * norm1**2


# Walsh polynomials are dictionaries from parity sets to rational coefficients.
def walsh_add(left, right):
    answer = dict(left)
    for monomial, coefficient in right.items():
        answer[monomial] = answer.get(monomial, Fraction(0)) + coefficient
        if not answer[monomial]:
            del answer[monomial]
    return answer


def walsh_multiply(left, right):
    answer = {}
    for a, x in left.items():
        for b, y in right.items():
            monomial = a ^ b
            answer[monomial] = answer.get(monomial, Fraction(0)) + x * y
    return {m: c for m, c in answer.items() if c}


def walsh_shift(polynomial, amount):
    return {
        frozenset((lane, time + amount) for lane, time in monomial): coefficient
        for monomial, coefficient in polynomial.items()
    }


def walsh_expectation(polynomial):
    return polynomial.get(frozenset(), Fraction(0))


def lane_readers(catalogue, coefficients):
    r = len(coefficients)
    readers = [dict() for _ in range(r)]
    for label, address in enumerate(catalogue):
        for role in range(r - 1):
            monomial = frozenset((((label, role), -address[role]),))
            readers[role] = walsh_add(
                readers[role], {monomial: coefficients[role][label]}
            )
        final_monomial = frozenset(
            (((label, role), -address[-1]) for role in range(r - 1))
        )
        readers[-1] = walsh_add(
            readers[-1], {final_monomial: coefficients[-1][label]}
        )
    return readers


def lane_moment(readers, address, roles=None):
    if roles is None:
        roles = range(len(readers))
    polynomial = {frozenset(): Fraction(1)}
    for role in roles:
        polynomial = walsh_multiply(polynomial, walsh_shift(readers[role], address[role]))
    return walsh_expectation(polynomial)


def check_finite_lane_compiler():
    catalogue = ((0, 5, 11), (0, -4, 9), (-7, 3, 15))
    coefficients = (
        (Fraction(1, 2), Fraction(2, 3), Fraction(-1, 4)),
        (Fraction(3, 5), Fraction(-1, 2), Fraction(4, 7)),
        (Fraction(-2, 3), Fraction(5, 8), Fraction(7, 9)),
    )
    readers = lane_readers(catalogue, coefficients)
    for label, address in enumerate(catalogue):
        predicted = product_value(coefficients[role][label] for role in range(3))
        assert lane_moment(readers, address) == predicted
        # Common translation leaves the quotient address unchanged.
        translated = tuple(value - 13 for value in address)
        assert lane_moment(readers, translated) == predicted
        for roles in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2)):
            assert lane_moment(readers, address, roles) == 0
    assert lane_moment(readers, (0, 20, 50)) == 0


def main():
    report = Path(__file__).with_name("independent_mechanism_r666.md").read_text()
    assert "||f_i||_infinity<=1" in report
    check_partition_counts_and_constants()
    check_independent_split_cancellation()
    check_pure_top_parity()
    check_antidiagonal()
    check_reflection_noncommutation()
    check_multiplication_orbit_commutation()
    check_cumulative_word()
    check_finite_semivariation_bound()
    check_finite_lane_compiler()
    print("R-666 exact cumulant/polymeasure checks passed")


if __name__ == "__main__":
    main()

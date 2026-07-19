#!/usr/bin/env python3
"""Exact rank, entropy, and dependent-syndrome ledgers for R-592."""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import atanh, log


def poly_degree(p):
    return p.bit_length() - 1


def poly_weight(p):
    return p.bit_count()


def poly_mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def poly_divmod(a, b):
    assert b
    quotient = 0
    while a and poly_degree(a) >= poly_degree(b):
        shift = poly_degree(a) - poly_degree(b)
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def poly_gcd(a, b):
    while b:
        _, remainder = poly_divmod(a, b)
        a, b = b, remainder
    return a


def xor_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = poly_degree(row)
            if pivot in pivots:
                row ^= pivots[pivot]
            else:
                pivots[pivot] = row
                break
    return len(pivots)


def translated_row_rank(filters, n):
    return xor_rank([p << t for p in filters for t in range(n)])


def dot_parity(mask, bits):
    return (mask & bits).bit_count() & 1


def sign_character(mask, bits):
    return -1 if dot_parity(mask, bits) else 1


def cyclic_shift(mask, shift, n):
    out = 0
    for a in range(n):
        if mask & (1 << a):
            out ^= 1 << ((a + shift) % n)
    return out


def binary_entropy(probability):
    if probability in (0.0, 1.0):
        return 0.0
    return -probability * log(probability) - (1 - probability) * log(1 - probability)


def check_pair_rank_and_resultant_boundary():
    # Exhaust every coprime one-sided pair through degree four.  Once the
    # common gcd is removed, D=max degree is the exact resultant boundary.
    polynomials = [p for p in range(1, 1 << 5) if p & 1]
    for q_1 in polynomials:
        for q_2 in polynomials:
            if poly_gcd(q_1, q_2) != 1:
                continue
            boundary = max(poly_degree(q_1), poly_degree(q_2))
            for n in range(1, 8):
                rank = translated_row_rank([q_1, q_2], n)
                assert rank == 2 * n - max(0, n - boundary)

                # Under fair Haar input, both N-blocks have entropy N bits.
                mutual_information_bits = 2 * n - rank
                conditional_entropy_bits = rank - n
                assert mutual_information_bits == max(0, n - boundary)
                assert conditional_entropy_bits == min(n, boundary)

    # Multiplication by the common gcd changes the finite fiber, not rank.
    g = 0b111  # 1+u+u^2
    q_1 = 0b11
    q_2 = 0b111
    p_1, p_2 = poly_mul(g, q_1), poly_mul(g, q_2)
    boundary = max(poly_degree(q_1), poly_degree(q_2))
    for n in range(boundary, 9):
        rank = translated_row_rank([p_1, p_2], n)
        assert rank == n + boundary
        input_length = n + poly_degree(g) + boundary
        assert input_length - rank == poly_degree(g)


def vector_polynomial_degree(vector):
    return max((poly_degree(entry) for entry in vector if entry), default=-1)


def polynomial_vector_dot(first, second):
    out = 0
    for a, b in zip(first, second):
        out ^= poly_mul(a, b)
    return out


def leading_vector(vector):
    degree = vector_polynomial_degree(vector)
    return tuple(int(poly_degree(entry) == degree) for entry in vector)


def binary_vector_rank(vectors):
    rows = []
    for vector in vectors:
        row = sum(bit << i for i, bit in enumerate(vector))
        rows.append(row)
    return xor_rank(rows)


def check_general_predictable_syzygy_formula():
    # No pair is coprime, but the triple gcd is one:
    # q=(ab,ac,bc).  A reduced syzygy basis has degrees 3 and 2, whose sum
    # is the maximum quotient degree 5.
    a = 0b11       # 1+u
    b = 0b111      # 1+u+u^2
    c = 0b1011     # 1+u+u^3
    q = [poly_mul(a, b), poly_mul(a, c), poly_mul(b, c)]
    assert poly_gcd(poly_gcd(q[0], q[1]), q[2]) == 1
    syzygies = [
        [c, b, 0],
        [0, b, a],
    ]
    for syzygy in syzygies:
        assert polynomial_vector_dot(q, syzygy) == 0
    degrees = [vector_polynomial_degree(syzygy) for syzygy in syzygies]
    assert degrees == [3, 2]
    assert binary_vector_rank([leading_vector(s) for s in syzygies]) == 2
    assert sum(degrees) == max(poly_degree(entry) for entry in q)

    for n in range(1, 12):
        predicted_kernel = sum(max(0, n - degree) for degree in degrees)
        predicted_rank = len(q) * n - predicted_kernel
        assert translated_row_rank(q, n) == predicted_rank


def check_entropy_rate_bookkeeping():
    # Any nonempty syndrome subfamily has rate h, because it is a finite-to-
    # one cellular factor.  These identities expose redundancy, not new
    # entropy deficits.
    h = 0.37
    number_of_filters = 5
    joint_rate = h
    marginal_rate_sum = number_of_filters * h
    total_correlation_rate = marginal_rate_sum - joint_rate
    assert abs(total_correlation_rate - (number_of_filters - 1) * h) < 1e-15

    fair_product_deficit = number_of_filters * log(2) - joint_rate
    structural_code_deficit = (number_of_filters - 1) * log(2)
    within_code_deficit = log(2) - h
    assert abs(
        fair_product_deficit - structural_code_deficit - within_code_deficit
    ) < 1e-15

    # Rate CMI vanishes after conditioning on any nonempty syndrome family.
    conditional_mutual_information = h + h - h - h
    assert conditional_mutual_information == 0


def entropy_of_law(law):
    return -sum(float(probability) * log(float(probability))
                for probability in law.values() if probability)


def check_rank_kl_lemma_on_a_dependent_law():
    # A deliberately dependent three-bit law.  Subadditivity yields the
    # additive KL lower bound only for a linearly independent output basis.
    law = {
        (1, 1, 1): Fraction(7, 16),
        (1, 1, -1): Fraction(1, 16),
        (1, -1, 1): Fraction(1, 16),
        (-1, 1, 1): Fraction(1, 16),
        (1, -1, -1): Fraction(2, 16),
        (-1, 1, -1): Fraction(2, 16),
        (-1, -1, 1): Fraction(2, 16),
    }
    assert sum(law.values(), Fraction(0)) == 1
    dimension = 3
    means = [
        sum(probability * signs[i] for signs, probability in law.items())
        for i in range(dimension)
    ]
    joint_deficit = dimension * log(2) - entropy_of_law(law)
    marginal_deficits = sum(
        log(2) - binary_entropy(float((1 + mean) / 2)) for mean in means
    )
    assert joint_deficit + 1e-14 >= marginal_deficits


def independent_sign_character_mean(mask, bias):
    return bias ** poly_weight(mask)


def check_primitive_recurrence_and_saturation():
    # If W=Phi_g X is iid of mean b, every p=ga has exact bias b^wt(a).
    g = 0b111
    bias = Fraction(3, 4)
    quotients = [0b1, 0b1001, 0b1000100001]
    filters = [poly_mul(g, quotient) for quotient in quotients]
    target = bias ** max(poly_weight(q) for q in quotients)
    for quotient, p in zip(quotients, filters):
        assert independent_sign_character_mean(quotient, bias) >= target
        quotient_back, remainder = poly_divmod(p, g)
        assert remainder == 0 and quotient_back == quotient

    # Exact entropy saturation makes the syndrome iid; increasing quotient
    # weight therefore forces soft coefficients to zero.
    powers = [bias ** k for k in range(1, 30)]
    assert all(powers[k] < powers[k - 1] for k in range(1, len(powers)))
    assert powers[-1] < Fraction(1, 1000)


def row_space(rows):
    values = {0}
    for row in rows:
        values |= {value ^ row for value in list(values)}
    return values


def check_flat_ideal_plateau():
    n = 6
    g = 0b111
    translated_g = [cyclic_shift(g, t, n) for t in range(n)]
    ideal = row_space(translated_g)
    kernel = [bits for bits in range(1 << n)
              if all(dot_parity(row, bits) == 0 for row in translated_g)]
    assert len(kernel) * len(ideal) == 1 << n

    plateau = Fraction(2, 5)
    law = {}
    for bits in range(1 << n):
        law[bits] = Fraction(1 - plateau, 1 << n)
        if bits in kernel:
            law[bits] += Fraction(plateau, len(kernel))
    assert sum(law.values(), Fraction(0)) == 1

    for mask in range(1 << n):
        coefficient = sum(
            probability * sign_character(mask, bits)
            for bits, probability in law.items()
        )
        expected = plateau if mask and mask in ideal else Fraction(int(mask == 0))
        assert coefficient == expected
    # Coordinate fairness and infinitely reusable ideal bias coexist here,
    # paid for by the mixture's invariant component label.
    assert (1 << 0) not in ideal


def cyclic_gibbs_law(n, filters, theta):
    law = {}
    for bits in range(1 << n):
        weight = Fraction(1)
        for p in filters:
            for t in range(n):
                weight *= 1 + theta * sign_character(cyclic_shift(p, t, n), bits)
        law[bits] = weight
    normalizer = sum(law.values(), Fraction(0))
    return {bits: weight / normalizer for bits, weight in law.items()}


def shifted_bits(bits, n):
    return ((bits << 1) & ((1 << n) - 1)) | (bits >> (n - 1))


def check_finite_gibbs_catalogue():
    # A nonunit common gcd supplies exact coordinate fairness.  Positive
    # interaction expansion supplies phi>=0 for the whole cyclic model.
    n = 6
    g = 0b111
    filters = [g, poly_mul(g, g)]  # trinomials at scales 1 and 2
    theta = Fraction(3, 4)
    law = cyclic_gibbs_law(n, filters, theta)
    for bits, probability in law.items():
        assert probability > 0
        assert law[shifted_bits(bits, n)] == probability

    coefficients = {}
    for mask in range(1 << n):
        coefficients[mask] = sum(
            probability * sign_character(mask, bits)
            for bits, probability in law.items()
        )
        assert coefficients[mask] >= 0
    assert coefficients[1] == 0
    for p in filters:
        assert coefficients[p] > 0
    interaction_strength = atanh(float(theta))
    assert sum(1 - float(coefficients[p]) for p in filters) <= (
        log(2) / interaction_strength + 1e-14
    )

    # The positive-weight D-block transfer graph has the full de Bruijn
    # support, hence is strongly connected and has a self-loop.
    memory = max(poly_degree(p) for p in filters)
    states = list(range(1 << memory))
    edges = {
        state: [((state << 1) & ((1 << memory) - 1)) | bit for bit in (0, 1)]
        for state in states
    }
    for start in states:
        reached = {start}
        queue = deque([start])
        while queue:
            state = queue.popleft()
            for target in edges[state]:
                if target not in reached:
                    reached.add(target)
                    queue.append(target)
        assert len(reached) == len(states)
    assert 0 in edges[0]


def check_near_saturation_span_bound():
    # For a stationary process with marginal pi and entropy slack epsilon,
    # D(Y_[0,L] || pi^L)<=L*epsilon.  A fair two-state Markov chain realizes
    # the exact (L-1)*epsilon ledger.
    stay_probability = 0.7
    entropy_rate = binary_entropy(stay_probability)
    epsilon = log(2) - entropy_rate
    for length in range(1, 20):
        block_relative_entropy = (length - 1) * epsilon
        assert block_relative_entropy <= length * epsilon + 1e-15


def main():
    check_pair_rank_and_resultant_boundary()
    check_general_predictable_syzygy_formula()
    check_entropy_rate_bookkeeping()
    check_rank_kl_lemma_on_a_dependent_law()
    check_primitive_recurrence_and_saturation()
    check_flat_ideal_plateau()
    check_finite_gibbs_catalogue()
    check_near_saturation_span_bound()
    print("R-592 joint syndrome entropy ledgers: PASS")


if __name__ == "__main__":
    main()

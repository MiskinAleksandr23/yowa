#!/usr/bin/env python3
"""Finite Ramsey, moment, code, entropy, and phase ledgers for R-594."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import log


def binary_entropy_from_mean(mean):
    probability = (1.0 + float(mean)) / 2.0
    if probability in (0.0, 1.0):
        return 0.0
    return -probability * log(probability) - (1.0 - probability) * log(
        1.0 - probability
    )


def entropy(law):
    return -sum(float(p) * log(float(p)) for p in law.values() if p)


def sign_probability(sign, mean):
    return (1 + sign * mean) / 2


def poly_degree(p):
    return p.bit_length() - 1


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


def translated_rank(filters, width):
    return xor_rank([p << t for p in filters for t in range(width)])


def dot_parity(mask, bits):
    return (mask & bits).bit_count() & 1


def character(mask, bits):
    return -1 if dot_parity(mask, bits) else 1


def cyclic_shift(mask, amount, length):
    amount %= length
    out = 0
    for index in range(length):
        if mask & (1 << index):
            out ^= 1 << ((index + amount) % length)
    return out


def cyclic_reduce(mask, length):
    out = 0
    exponent = 0
    while mask:
        if mask & 1:
            out ^= 1 << (exponent % length)
        exponent += 1
        mask >>= 1
    return out


def row_space(rows):
    space = {0}
    for row in rows:
        space |= {old ^ row for old in tuple(space)}
    return space


def is_homogeneous(ground, arity, coloring):
    colors = {coloring(item) for item in combinations(ground, arity)}
    return len(colors) <= 1


def largest_homogeneous_subset(ground, arity, coloring):
    for size in range(len(ground), arity - 1, -1):
        for candidate in combinations(ground, size):
            if is_homogeneous(candidate, arity, coloring):
                return candidate
    raise AssertionError("no homogeneous subset")


def check_finite_ramsey_diagonal():
    # A literal finite-color Ramsey thinning.  The physical order is kept;
    # no permutation symmetry is asserted at this stage.
    ground = tuple(range(9))
    pair_color = lambda pair: (pair[0] * pair[1] + pair[0] + pair[1]) % 2
    retained = largest_homogeneous_subset(ground, 2, pair_color)
    assert len(retained) >= 3
    assert is_homogeneous(retained, 2, pair_color)

    # A nested finite analogue of the metric diagonal: future selected
    # points lie in every earlier homogeneous tail.
    universe = tuple(range(64))
    tails = [tuple(i for i in universe if i % (1 << stage) == 0)
             for stage in range(1, 5)]
    assert all(set(tails[s + 1]).issubset(tails[s]) for s in range(3))
    for stage, tail in enumerate(tails, start=1):
        for arity in range(1, stage + 1):
            # This is a genuinely nonconstant finite coloring on the full
            # universe; it is constant on the retained residue-zero tail.
            color = lambda item, stage=stage: tuple(
                i % (1 << stage) for i in item
            )
            assert is_homogeneous(tail, arity, color)

    # A finite exact syndrome-law homogeneity statement.  For bounded time
    # masks, every sufficiently separated increasing label tuple has the
    # same complete Walsh signature.
    offsets = [20 * m for m in range(2, 9)]
    time_masks = list(range(1 << 3))
    for arity in range(1, 4):
        for patterns in product(time_masks, repeat=arity):
            weights = set()
            for labels in combinations(offsets, arity):
                combined = 0
                for shift, mask in zip(labels, patterns):
                    combined ^= mask
                    combined ^= mask << shift
                weights.add(combined.bit_count())
            assert len(weights) == 1


def latent_parity_law(number_labels, number_times, hidden_mean, noise_mean):
    """Law of Z_(i,t)=A_t B_(i,t), with all latent signs independent."""
    law = {}
    latent_count = number_times + number_labels * number_times
    for latent_bits in range(1 << latent_count):
        hidden = []
        noise = {}
        probability = Fraction(1)
        cursor = 0
        for time in range(number_times):
            sign = -1 if latent_bits & (1 << cursor) else 1
            cursor += 1
            hidden.append(sign)
            probability *= sign_probability(sign, hidden_mean)
        for label in range(number_labels):
            for time in range(number_times):
                sign = -1 if latent_bits & (1 << cursor) else 1
                cursor += 1
                noise[label, time] = sign
                probability *= sign_probability(sign, noise_mean)
        output = tuple(
            hidden[time] * noise[label, time]
            for label in range(number_labels)
            for time in range(number_times)
        )
        law[output] = law.get(output, Fraction(0)) + probability
    assert sum(law.values(), Fraction(0)) == 1
    return law


def walsh_moment(law, selected):
    return sum(
        probability
        * product_value([out[index] for index in selected])
        for out, probability in law.items()
    )


def product_value(values):
    out = 1
    for value in values:
        out *= value
    return out


def permute_label_output(output, permutation, number_labels, number_times):
    return tuple(
        output[permutation[label] * number_times + time]
        for label in range(number_labels)
        for time in range(number_times)
    )


def check_common_root_and_abstract_moments():
    # Bernoulli far-filter limit Z_i=A B_i.  Exhaust all Walsh characters on
    # a three-label, three-time window and compare with beta^(|F|+o(F)).
    beta = Fraction(1, 3)
    labels, times = 3, 3
    law = latent_parity_law(labels, times, beta, beta)
    for mask in range(1 << (labels * times)):
        selected = [i for i in range(labels * times) if mask & (1 << i)]
        odd_times = 0
        for time in range(times):
            count = sum(
                bool(mask & (1 << (label * times + time)))
                for label in range(labels)
            )
            odd_times += count % 2
        expected = beta ** (len(selected) + odd_times)
        assert walsh_moment(law, selected) == expected
        assert expected >= 0

    # Label exchangeability is exact.
    for permutation in permutations(range(labels)):
        for output, probability in law.items():
            assert law[permute_label_output(output, permutation, labels, times)] == probability

    # Abstract noisy parity permits different hidden and row-noise biases.
    hidden_mean, noise_mean = Fraction(1, 4), Fraction(1, 2)
    labels, times = 3, 2
    abstract_law = latent_parity_law(
        labels, times, hidden_mean, noise_mean
    )
    for mask in range(1 << (labels * times)):
        selected = [i for i in range(labels * times) if mask & (1 << i)]
        odd_times = sum(
            sum(
                bool(mask & (1 << (label * times + time)))
                for label in range(labels)
            )
            % 2
            for time in range(times)
        )
        expected = hidden_mean ** odd_times * noise_mean ** len(selected)
        assert walsh_moment(abstract_law, selected) == expected
        assert expected >= 0
    one_site_mean = walsh_moment(abstract_law, [0])
    assert one_site_mean == hidden_mean * noise_mean > 0


def one_time_common_root_joint(number_labels, beta):
    joint = {}
    z_law = {}
    for a in (-1, 1):
        for noises in product((-1, 1), repeat=number_labels):
            probability = sign_probability(a, beta)
            for noise in noises:
                probability *= sign_probability(noise, beta)
            z = tuple(a * noise for noise in noises)
            joint[a, z] = joint.get((a, z), Fraction(0)) + probability
            z_law[z] = z_law.get(z, Fraction(0)) + probability
    return joint, z_law


def conditional_entropy_a_given_z(joint, z_law):
    answer = 0.0
    for z, p_z in z_law.items():
        for a in (-1, 1):
            p_joint = joint.get((a, z), Fraction(0))
            if p_joint:
                posterior = float(p_joint / p_z)
                answer -= float(p_joint) * log(posterior)
    return answer


def check_entropy_jumps():
    beta = Fraction(1, 3)
    h = binary_entropy_from_mean(beta)

    # Far monomial shifts: one physical entropy stream converges locally to
    # k independent complete Bernoulli streams.
    for number_labels in range(1, 7):
        one_time_law = {}
        for signs in product((-1, 1), repeat=number_labels):
            probability = Fraction(1)
            for sign in signs:
                probability *= sign_probability(sign, beta)
            one_time_law[signs] = probability
        limit_rate = entropy(one_time_law)
        assert abs(limit_rate - number_labels * h) < 1e-15
        if number_labels > 1:
            assert limit_rate > h

    # Common-root two-tap limit.  H(Z^k)=(k+1)h-H(A|Z^k) and is at least
    # the k-row conditional entropy k h.
    posterior_entropies = []
    for number_labels in range(1, 8):
        joint, z_law = one_time_common_root_joint(number_labels, beta)
        posterior = conditional_entropy_a_given_z(joint, z_law)
        posterior_entropies.append(posterior)
        exact = (number_labels + 1) * h - posterior
        assert abs(entropy(z_law) - exact) < 1e-12
        assert entropy(z_law) + 1e-12 >= number_labels * h
    assert all(
        posterior_entropies[i + 1] < posterior_entropies[i]
        for i in range(len(posterior_entropies) - 1)
    )

    # Internally dissociated fixed-weight r filters have iid limiting rows
    # of one-site mean beta^r, despite one-stream physical entropy.
    for weight in (2, 3, 4):
        row_limit_entropy = binary_entropy_from_mean(beta ** weight)
        assert row_limit_entropy > h
        assert 4 * row_limit_entropy > h


def check_moving_code_and_decorations():
    first_gap, second_gap = 16, 64
    p = 1 | (1 << first_gap)
    q = 1 | (1 << second_gap)

    # The pair has a long quotient boundary.  Every window below it looks
    # like two independent Haar rows; eventually the exact rank is one
    # stream plus a fixed boundary.
    g = poly_gcd(p, q)
    assert g == p
    quotient, remainder = poly_divmod(q, g)
    assert remainder == 0
    boundary = poly_degree(quotient)
    assert boundary == second_gap - first_gap
    for width in range(1, 70):
        predicted = 2 * width - max(0, width - boundary)
        assert translated_rank([p, q], width) == predicted
    assert translated_rank([p, q], 8) == 16

    # Moving cross-syzygy: both operation orders give the same polynomial,
    # but the new subset-sum site is not in either single row support.
    cross_left = poly_mul(p, q)
    cross_right = poly_mul(q, p)
    assert cross_left == cross_right
    expected_support = {0, first_gap, second_gap, first_gap + second_gap}
    actual_support = {i for i in range(poly_degree(cross_left) + 1)
                      if cross_left & (1 << i)}
    assert actual_support == expected_support
    assert first_gap + second_gap not in {0, first_gap, second_gap}

    # Fully separated monomial labels have unit gcd and exactly full local
    # rank, although every finite complete tuple is a recoding of one path.
    monomials = [1 << shift for shift in (0, 20, 45, 80)]
    assert poly_gcd(poly_gcd(monomials[0], monomials[1]), monomials[2]) == 1
    assert translated_rank(monomials, 10) == 40


def check_flat_ideal_phase():
    length = 6
    d = 0b111
    translated_d = [cyclic_shift(d, t, length) for t in range(length)]
    ideal = row_space(translated_d)
    kernel = [
        bits
        for bits in range(1 << length)
        if all(dot_parity(row, bits) == 0 for row in translated_d)
    ]
    assert len(ideal) * len(kernel) == 1 << length

    alpha = Fraction(2, 5)
    law = {}
    for bits in range(1 << length):
        law[bits] = Fraction(1 - alpha, 1 << length)
        if bits in kernel:
            law[bits] += Fraction(alpha, len(kernel))
    assert sum(law.values(), Fraction(0)) == 1
    for mask in range(1 << length):
        coefficient = sum(
            probability * character(mask, bits)
            for bits, probability in law.items()
        )
        expected = (
            Fraction(1)
            if mask == 0
            else alpha if mask in ideal else Fraction(0)
        )
        assert coefficient == expected
    assert 1 not in ideal  # coordinate fairness

    # Frobenius trinomials are ideal members with fixed weight three.
    frobenius = [1 | (1 << (1 << m)) | (1 << (2 << m)) for m in range(1, 6)]
    assert all(p.bit_count() == 3 for p in frobenius)
    assert all(poly_divmod(p, d)[1] == 0 for p in frobenius)

    # The same ideal contains a fixed escaping binomial correlation, so the
    # plateau source deliberately fails mixing.
    assert poly_divmod(1 | (1 << 3), d)[1] == 0

    # On the Haar component, fixed bounded row windows are independent far
    # down the d-adic tower: no bounded-coefficient syzygy remains.
    far_filters = frobenius[2:5]
    assert translated_rank(far_filters, 3) == len(far_filters) * 3

    # On the kernel component all selected outputs are identically plus.
    for bits in kernel:
        for p in frobenius[:2]:
            cyclic_p = cyclic_reduce(p, length)
            for shift in range(length):
                assert character(cyclic_shift(cyclic_p, shift, length), bits) == 1


def cyclic_gibbs_law(length, filters, theta):
    law = {}
    for bits in range(1 << length):
        weight = Fraction(1)
        for p in filters:
            for shift in range(length):
                weight *= 1 + theta * character(
                    cyclic_shift(p, shift, length), bits
                )
        law[bits] = weight
    normalizer = sum(law.values(), Fraction(0))
    return {bits: weight / normalizer for bits, weight in law.items()}


def rotate_bits(bits, length):
    return ((bits << 1) & ((1 << length) - 1)) | (bits >> (length - 1))


def check_finite_gibbs_prefix():
    length = 6
    d = 0b111
    filters = [d, poly_mul(d, d)]
    theta = Fraction(3, 4)
    law = cyclic_gibbs_law(length, filters, theta)
    for bits, probability in law.items():
        assert probability > 0
        assert law[rotate_bits(bits, length)] == probability

    coefficients = {}
    for mask in range(1 << length):
        coefficients[mask] = sum(
            probability * character(mask, bits)
            for bits, probability in law.items()
        )
        assert coefficients[mask] >= 0
    assert coefficients[1] == 0
    assert all(coefficients[p] > 0 for p in filters)


def main():
    check_finite_ramsey_diagonal()
    check_common_root_and_abstract_moments()
    check_entropy_jumps()
    check_moving_code_and_decorations()
    check_flat_ideal_phase()
    check_finite_gibbs_prefix()
    print("R-594 exchangeable syndrome-label ledgers: PASS")


if __name__ == "__main__":
    main()

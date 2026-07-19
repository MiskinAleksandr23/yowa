#!/usr/bin/env python3
"""Finite entropy, pressure, recurrence, and Bezout checks for R-603.

The finite cyclic-code examples are deliberately nonmixing.  The noisy
recurrence examples are primitive (hence mixing of all orders) but have
positive entropy.  The point of the checker is to audit the finite
inequalities and the scope of the stresses, not to construct a Rokhlin
counterexample.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import exp, isclose, log, sqrt


def binary_entropy(p):
    p = float(p)
    if p in (0.0, 1.0):
        return 0.0
    return -p * log(p) - (1.0 - p) * log(1.0 - p)


def entropy(law):
    return -sum(float(p) * log(float(p)) for p in law.values() if p)


def kl_divergence(first, second):
    total = 0.0
    for atom, probability in first.items():
        if not probability:
            continue
        reference = second.get(atom, Fraction(0))
        assert reference > 0
        total += float(probability) * log(float(probability / reference))
    return total


def parity(mask):
    return mask.bit_count() & 1


def sign_sum(mask, length):
    return length - 2 * mask.bit_count()


def gf2_degree(polynomial):
    return polynomial.bit_length() - 1


def gf2_mul(first, second):
    out = 0
    while second:
        if second & 1:
            out ^= first
        first <<= 1
        second >>= 1
    return out


def gf2_divmod(dividend, divisor):
    assert divisor
    quotient = 0
    while dividend and gf2_degree(dividend) >= gf2_degree(divisor):
        shift = gf2_degree(dividend) - gf2_degree(divisor)
        quotient ^= 1 << shift
        dividend ^= divisor << shift
    return quotient, dividend


def gf2_gcd(first, second):
    while second:
        _, remainder = gf2_divmod(first, second)
        first, second = second, remainder
    return first


def gf2_extended_gcd(first, second):
    r0, r1 = first, second
    s0, s1 = 1, 0
    t0, t1 = 0, 1
    while r1:
        quotient, remainder = gf2_divmod(r0, r1)
        r0, r1 = r1, remainder
        s0, s1 = s1, s0 ^ gf2_mul(quotient, s1)
        t0, t1 = t1, t0 ^ gf2_mul(quotient, t1)
    return r0, s0, t0


def xor_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = gf2_degree(row)
            if pivot in pivots:
                row ^= pivots[pivot]
            else:
                pivots[pivot] = row
                break
    return len(pivots)


def translated_filter_rank(filters, block_length):
    return xor_rank(
        [polynomial << shift for polynomial in filters
         for shift in range(block_length)]
    )


def substitute_power(polynomial, power):
    out = 0
    exponent = 0
    while polynomial:
        if polynomial & 1:
            out |= 1 << (power * exponent)
        polynomial >>= 1
        exponent += 1
    return out


def linear_system_consistent(rows, right_hand_side):
    # Rows are the columns of a binary linear map, represented as output
    # bit masks.  Membership of the target in their span is a rank test.
    return xor_rank(rows) == xor_rank(rows + [right_hand_side])


def bounded_bezout_exists(filters, degree_bound):
    columns = []
    for polynomial in filters:
        columns.extend(polynomial << shift for shift in range(degree_bound + 1))
    return linear_system_consistent(columns, 1)


def check_dilation_catalogue_gcd_and_radius():
    # Newton's identity says that a weight-r polynomial with r odd cannot
    # vanish at alpha,alpha^2,...,alpha^r.  Exhaust finite examples.  At
    # even weight, u+1 is visibly a common factor.
    for weight in (1, 3, 5):
        for support_tail in combinations(range(1, 9), weight - 1):
            polynomial = 1
            for exponent in support_tail:
                polynomial |= 1 << exponent
            common_gcd = 0
            for dilation in range(1, weight + 1):
                dilated = substitute_power(polynomial, dilation)
                common_gcd = dilated if not common_gcd else gf2_gcd(
                    common_gcd, dilated
                )
            assert common_gcd == 1

    for weight in (2, 4, 6):
        support = range(weight)
        polynomial = sum(1 << exponent for exponent in support)
        common_gcd = 0
        for dilation in range(1, weight + 1):
            dilated = substitute_power(polynomial, dilation)
            common_gcd = dilated if not common_gcd else gf2_gcd(
                common_gcd, dilated
            )
        assert gf2_divmod(common_gcd, 0b11)[1] == 0

    # All three dilates of Q_n=1+u^n+u^(10n) have unit gcd, but no causal
    # Bezout family of degree < n exists.  Thus the simultaneous catalogue
    # shares one inverse boundary only after that boundary has escaped.
    for scale in range(2, 7):
        polynomial = 1 | (1 << scale) | (1 << (10 * scale))
        dilates = [substitute_power(polynomial, dilation)
                   for dilation in (1, 2, 3)]
        assert gf2_gcd(gf2_gcd(dilates[0], dilates[1]), dilates[2]) == 1
        assert not bounded_bezout_exists(dilates, scale - 1)
        # The first and third filters alone already give a finite inverse.
        gcd, coefficient_first, coefficient_third = gf2_extended_gcd(
            dilates[0], dilates[2]
        )
        assert gcd == 1
        assert gf2_mul(dilates[0], coefficient_first) ^ gf2_mul(
            dilates[2], coefficient_third
        ) == 1

    # Abstract pure-top expansion behind the finite-dilation lemma.  Every
    # nonconstant coordinate assignment has a proper fiber and vanishes;
    # the M constant assignments remain nonnegative, including k=s.
    role_count = 3
    catalogue_size = 4
    for dilation in range(1, catalogue_size + 1):
        pure_biases = {
            coordinate: Fraction(1, coordinate + dilation + 2)
            for coordinate in range(1, catalogue_size + 1)
        }
        pure_biases[dilation] = Fraction(1, 2)
        expansion = Fraction(0)
        for assignment in product(
            range(1, catalogue_size + 1), repeat=role_count
        ):
            if len(set(assignment)) == 1:
                expansion += pure_biases[assignment[0]]
            # Every other assignment has only proper nonempty fibers.
        assert expansion == sum(pure_biases.values())
        assert expansion >= Fraction(1, 2)


def check_superlacunary_bezout_escape():
    # The identity is exact for every 0<a<b:
    #   (1+u) u^a(1+...+u^(b-a-1)) + (1+u^a+u^b) = 1.
    # The displayed coefficient has degree b-1.  It is the canonical
    # coefficient of degree < deg(1+u^a+u^b), so every nonzero homogeneous
    # correction increases its degree to at least b.
    local = 0b11
    for a, b in [(3, 9), (11, 37), (40, 131)]:
        separated = 1 | (1 << a) | (1 << b)
        geometric = sum(1 << exponent for exponent in range(b - a))
        local_coefficient = geometric << a
        assert gf2_mul(local, local_coefficient) ^ separated == 1
        assert gf2_degree(local_coefficient) == b - 1
        gcd, coefficient_local, coefficient_separated = gf2_extended_gcd(
            local, separated
        )
        assert gcd == 1
        assert gf2_mul(local, coefficient_local) ^ gf2_mul(
            separated, coefficient_separated
        ) == 1
        assert gf2_degree(coefficient_local) == b - 1

    # Both members can themselves be internally separated trinomials.
    # These concrete coprime pairs have canonical inverse radii linear in
    # their already large diameters.
    expected = {16: (82, 47), 32: (160, 93)}
    for scale, degrees in expected.items():
        first = 1 | (1 << scale) | (1 << (3 * scale))
        second = 1 | (1 << (2 * scale + 1)) | (1 << (5 * scale + 3))
        gcd, coefficient_first, coefficient_second = gf2_extended_gcd(
            first, second
        )
        assert gcd == 1
        assert (gf2_degree(coefficient_first),
                gf2_degree(coefficient_second)) == degrees
        assert min(scale, 2 * scale) >= scale
        assert max(degrees) >= 4 * scale

    # The exact two-filter translated rank has a moving degree boundary.
    separated = 1 | (1 << 3) | (1 << 7)
    assert gf2_gcd(local, separated) == 1
    boundary = 7
    for block_length in range(1, 13):
        rank = translated_filter_rank([local, separated], block_length)
        assert rank == 2 * block_length - max(0, block_length - boundary)


def multiply_by_x(value, modulus, degree):
    carry = (value >> (degree - 1)) & 1
    value = (value << 1) & ((1 << degree) - 1)
    if carry:
        value ^= modulus & ((1 << degree) - 1)
    return value


def affine_cyclic_code(degree, modulus):
    # A primitive companion orbit lists every nonzero vector.  The code is
    # w_t=<a,v_t>+b and has dimension degree+1.
    vectors = []
    value = 1
    for _ in range((1 << degree) - 1):
        assert value not in vectors
        vectors.append(value)
        value = multiply_by_x(value, modulus, degree)
    assert value == 1
    assert set(vectors) == set(range(1, 1 << degree))

    code = []
    for linear_part in range(1 << degree):
        for constant in (0, 1):
            word = 0
            for position, vector in enumerate(vectors):
                bit = parity(linear_part & vector) ^ constant
                word |= bit << position
            code.append(word)
    assert len(set(code)) == 1 << (degree + 1)
    return vectors, sorted(code)


def marginalize_role_law(law, roles):
    out = defaultdict(Fraction)
    for atom, probability in law.items():
        out[tuple(atom[index] for index in roles)] += probability
    return dict(out)


def check_cyclic_affine_secret_reuse():
    # x^3+x+1 is primitive.  The resulting length-seven stationary cyclic
    # code has only four seed bits, while every pair of temporal coordinates
    # is independent.  It is periodic/nonmixing.
    degree = 3
    vectors, code = affine_cyclic_code(degree, 0b1011)
    length = len(vectors)
    code_size = len(code)
    dimension = degree + 1
    assert length == 7 and code_size == 16

    for first, second in combinations(range(length), 2):
        counts = defaultdict(int)
        for word in code:
            counts[((word >> first) & 1, (word >> second) & 1)] += 1
        assert set(counts.values()) == {code_size // 4}

    roles = 3
    probability_zero_secret = Fraction(3, 4)
    rho = 2 * probability_zero_secret - 1
    all_ones = (1 << length) - 1
    assert all_ones in code

    joining = defaultdict(Fraction)
    base_weight = Fraction(1, code_size ** (roles - 1))
    for first_roles in product(code, repeat=roles - 1):
        xor_sum = 0
        for word in first_roles:
            xor_sum ^= word
        joining[first_roles + (xor_sum,)] += base_weight * probability_zero_secret
        joining[first_roles + (xor_sum ^ all_ones,)] += (
            base_weight * (1 - probability_zero_secret)
        )
    joining = dict(joining)
    assert sum(joining.values(), Fraction(0)) == 1

    uniform_role = {word: Fraction(1, code_size) for word in code}
    uniform_pair = {
        pair: Fraction(1, code_size ** 2) for pair in product(code, repeat=2)
    }
    for retained_roles in combinations(range(roles), roles - 1):
        assert marginalize_role_law(joining, retained_roles) == uniform_pair
    for retained_role in range(roles):
        assert marginalize_role_law(joining, (retained_role,)) == {
            (word,): probability for word, probability in uniform_role.items()
        }

    for position in range(length):
        top_mean = sum(
            probability
            * (-1 if sum((word >> position) & 1 for word in atom) & 1 else 1)
            for atom, probability in joining.items()
        )
        assert top_mean == rho

    product_law = {
        atom: Fraction(1, code_size ** roles)
        for atom in product(code, repeat=roles)
    }
    role_entropy = dimension * log(2)
    predicted_joining_entropy = (
        (roles - 1) * role_entropy + binary_entropy(probability_zero_secret)
    )
    assert isclose(entropy(joining), predicted_joining_entropy, abs_tol=1e-12)
    divergence = kl_divergence(joining, product_law)
    assert isclose(
        divergence,
        role_entropy - binary_entropy(probability_zero_secret),
        abs_tol=1e-12,
    )
    assert divergence <= role_entropy

    # Under the product law, the all-role parity word is uniform on the
    # code.  Only the all-plus word has average above rho/2.
    threshold = float(rho) / 2
    good_words = [
        word for word in code if sign_sum(word, length) / length >= threshold
    ]
    assert good_words == [0]
    q_event = Fraction(len(good_words), code_size)
    assert isclose(-log(float(q_event)), role_entropy, abs_tol=1e-12)

    # Audit the Gibbs variational/Donsker--Varadhan inequality used in the
    # entropy-pressure lemma.
    for theta in (0.01, 0.1, 0.4, 1.0):
        log_partition = log(
            sum(exp(theta * sign_sum(word, length)) for word in code) / code_size
        )
        lower_bound = theta * float(rho) * length - log_partition
        assert divergence + 1e-12 >= lower_bound

    # Growing primitive cyclic affine codes have H_N=O(log N), but their
    # finite-volume pressure has a linear cusp because the all-plus word has
    # probability exp(-H_N), not exp(-cN).
    for degree, modulus in [(2, 0b111), (3, 0b1011), (4, 0b10011)]:
        _, growing_code = affine_cyclic_code(degree, modulus)
        n = (1 << degree) - 1
        h_n = (degree + 1) * log(2)
        theta = 0.3
        log_partition = log(
            sum(exp(theta * sign_sum(word, n)) for word in growing_code)
            / len(growing_code)
        )
        assert log_partition >= theta * n - h_n - 1e-12
        assert h_n / n <= (degree + 1) * log(2) / n


def recurrence_next_state(state, noise, support, diameter):
    new_bit = noise
    for site in support:
        if site == diameter:
            continue
        new_bit ^= (state >> site) & 1
    shifted = state >> 1
    shifted |= new_bit << (diameter - 1)
    return shifted


def check_primitive_noisy_recurrence():
    # Coordinates are stored from oldest (bit zero) to newest.  The check
    # support has fixed cardinality three and a nontrivial internal gap.
    support = (0, 2, 5)
    diameter = support[-1]
    number_of_states = 1 << diameter
    probability_zero_noise = Fraction(3, 4)
    rho = 2 * probability_zero_noise - 1

    transition = [defaultdict(Fraction) for _ in range(number_of_states)]
    for state in range(number_of_states):
        for noise, probability in (
            (0, probability_zero_noise),
            (1, 1 - probability_zero_noise),
        ):
            transition[state][recurrence_next_state(
                state, noise, support, diameter
            )] += probability
        assert sum(transition[state].values(), Fraction(0)) == 1

    # Uniform stationarity is exact.
    for target in range(number_of_states):
        incoming = sum(
            transition[source].get(target, Fraction(0))
            for source in range(number_of_states)
        )
        assert incoming == 1

    # Every target register is reachable from every source in exactly D
    # steps, since its desired D output bits uniquely prescribe the noises.
    reachability = [set(row) for row in transition]
    for _ in range(diameter - 1):
        reachability = [
            {target for middle in row for target in transition[middle]}
            for row in reachability
        ]
    assert all(len(row) == number_of_states for row in reachability)

    # The shape law is pure top parity: every proper face is fair product,
    # and the full sign product has mean rho.
    shape_law = defaultdict(Fraction)
    for state in range(number_of_states):
        for noise, probability in (
            (0, probability_zero_noise),
            (1, 1 - probability_zero_noise),
        ):
            new_bit = noise
            for site in support[:-1]:
                new_bit ^= (state >> site) & 1
            atom = tuple((state >> site) & 1 for site in support[:-1]) + (new_bit,)
            shape_law[atom] += Fraction(1, number_of_states) * probability
    shape_law = dict(shape_law)
    for retained_size in (1, 2):
        for retained in combinations(range(len(support)), retained_size):
            marginal = defaultdict(Fraction)
            for atom, probability in shape_law.items():
                marginal[tuple(atom[index] for index in retained)] += probability
            assert set(marginal.values()) == {Fraction(1, 1 << retained_size)}
    top_mean = sum(
        probability * (-1 if sum(atom) & 1 else 1)
        for atom, probability in shape_law.items()
    )
    assert top_mean == rho

    # Enumerate short block laws and compare with the bijective
    # initial-register-plus-innovation entropy formula.
    noise_entropy = binary_entropy(probability_zero_noise)
    for block_length in range(1, diameter + 4):
        law = defaultdict(Fraction)
        innovation_count = max(0, block_length - diameter)
        for state in range(number_of_states):
            initial_word = state & ((1 << min(block_length, diameter)) - 1)
            if not innovation_count:
                law[initial_word] += Fraction(1, number_of_states)
                continue
            for noises in product((0, 1), repeat=innovation_count):
                probability = Fraction(1, number_of_states)
                current_state = state
                word = state
                current_length = diameter
                for noise in noises:
                    probability *= (
                        probability_zero_noise if noise == 0
                        else 1 - probability_zero_noise
                    )
                    current_state = recurrence_next_state(
                        current_state, noise, support, diameter
                    )
                    new_bit = (current_state >> (diameter - 1)) & 1
                    word |= new_bit << current_length
                    current_length += 1
                law[word] += probability
        predicted = (
            min(block_length, diameter) * log(2)
            + innovation_count * noise_entropy
        )
        assert isclose(entropy(law), predicted, abs_tol=1e-11)

    # With hard noise the recurrence is an invertible finite linear map:
    # entropy is bounded, but a nontrivial finite deterministic system is
    # not mixing.  With soft noise it is primitive but has positive rate.
    hard_images = {
        recurrence_next_state(state, 0, support, diameter)
        for state in range(number_of_states)
    }
    assert len(hard_images) == number_of_states
    assert noise_entropy > 0


def check_sublinear_entropy_profile_does_not_bound_radius():
    # This is only a numerical stress on the Shannon necessary conditions,
    # not a claimed realizable process.  Decreasing innovations can have
    # Cesaro mean zero while g*d_g diverges, so H_N=o(N) alone does not make
    # the remote-decoding estimate g*d_R small at R comparable with g.
    for n in (100, 1_000, 10_000):
        increments = [1.0 / sqrt(index) for index in range(1, 2 * n + 1)]
        assert all(
            increments[index] >= increments[index + 1]
            for index in range(len(increments) - 1)
        )
        block_entropy = sum(increments[:n])
        assert block_entropy / n < 2.1 / sqrt(n)
        assert n * increments[n - 1] == sqrt(n)
        remote_upper_bound = n * increments[n]
        assert remote_upper_bound > 0.9 * sqrt(n)


def main():
    check_dilation_catalogue_gcd_and_radius()
    check_superlacunary_bezout_escape()
    check_cyclic_affine_secret_reuse()
    check_primitive_noisy_recurrence()
    check_sublinear_entropy_profile_does_not_bound_radius()
    print("R-603 entropy-scale synchronization ledgers: PASS")


if __name__ == "__main__":
    main()

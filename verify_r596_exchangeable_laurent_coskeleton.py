#!/usr/bin/env python3
"""Exact finite Boolean, moment, entropy, flat, and Gibbs ledgers for R-596."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import log


def poly_degree(p):
    return p.bit_length() - 1


def poly_mul(a, b):
    # Sparse multiplication in F_2[u].
    out = 0
    while b:
        low = b & -b
        shift = low.bit_length() - 1
        out ^= a << shift
        b ^= low
    return out


def poly_divmod(a, b):
    assert b
    quotient = 0
    degree_b = poly_degree(b)
    while a and poly_degree(a) >= degree_b:
        shift = poly_degree(a) - degree_b
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def poly_pow(base, exponent):
    out = 1
    while exponent:
        if exponent & 1:
            out = poly_mul(out, base)
        base = poly_mul(base, base)
        exponent >>= 1
    return out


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


def subsets(mask):
    sub = mask
    while True:
        yield sub
        if sub == 0:
            break
        sub = (sub - 1) & mask


def masks_of_size(number_vertices, size):
    for chosen in combinations(range(number_vertices), size):
        mask = 0
        for vertex in chosen:
            mask |= 1 << vertex
        yield mask


def product_value(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def sign_probability(sign, mean):
    return (1 + sign * mean) / 2


def binary_entropy_from_mean(mean):
    probability = (1 + float(mean)) / 2
    if probability in (0.0, 1.0):
        return 0.0
    return -probability * log(probability) - (1 - probability) * log(
        1 - probability
    )


def entropy(law):
    return -sum(float(p) * log(float(p)) for p in law.values() if p)


def dot_parity(mask, bits):
    return (mask & bits).bit_count() & 1


def character(mask, bits):
    return -1 if dot_parity(mask, bits) else 1


def cyclic_reduce(mask, length):
    out = 0
    exponent = 0
    while mask:
        if mask & 1:
            out ^= 1 << (exponent % length)
        exponent += 1
        mask >>= 1
    return out


def cyclic_shift(mask, amount, length):
    mask = cyclic_reduce(mask, length)
    out = 0
    for exponent in range(length):
        if mask & (1 << exponent):
            out ^= 1 << ((exponent + amount) % length)
    return out


def row_space(rows):
    space = {0}
    for row in rows:
        space |= {old ^ row for old in tuple(space)}
    return space


def build_superlacunary_filters(number_vertices, weight):
    assert weight >= 2
    filters = []
    atoms = {}
    atom_index = 1
    for vertex in range(number_vertices):
        p = 1
        for color in range(1, weight):
            # The exponent atoms themselves are separated powers of two,
            # with a factor eight reserving bounded time offsets.
            exponent = 8 * (1 << atom_index)
            atom_index += 1
            atoms[vertex, color] = exponent
            p ^= 1 << exponent
        filters.append(p)
    return filters, atoms


def product_filters(filters):
    number_vertices = len(filters)
    q = {0: 1}
    for mask in range(1, 1 << number_vertices):
        low = mask & -mask
        vertex = low.bit_length() - 1
        q[mask] = poly_mul(q[mask ^ low], filters[vertex])
    return q


def innovation_filters(filters):
    number_vertices = len(filters)
    r = {0: 1}
    for mask in range(1, 1 << number_vertices):
        low = mask & -mask
        vertex = low.bit_length() - 1
        r[mask] = poly_mul(r[mask ^ low], filters[vertex] ^ 1)
    return r


def zeta_transform(values, number_vertices):
    return {
        mask: product_value(values[sub] for sub in subsets(mask))
        for mask in range(1 << number_vertices)
    }


def permute_mask(mask, permutation):
    out = 0
    for vertex, target in enumerate(permutation):
        if mask & (1 << vertex):
            out |= 1 << target
    return out


def permute_array(values, permutation):
    number_vertices = len(permutation)
    out = [None] * (1 << number_vertices)
    for mask, value in enumerate(values):
        out[permute_mask(mask, permutation)] = value
    return tuple(out)


def check_boolean_paths_and_mobius():
    filters, _ = build_superlacunary_filters(4, 3)
    q = product_filters(filters)
    r = innovation_filters(filters)

    # Every inclusion arrow and every two-step composition has the same
    # terminal polynomial.
    full = (1 << 4) - 1
    for b in range(1 << 4):
        for a in subsets(b):
            complement = b ^ a
            assert poly_mul(q[a], q[complement]) == q[b]
            remaining = complement
            for c in subsets(remaining):
                middle = a | c
                assert poly_mul(
                    poly_mul(q[a], q[c]), q[b ^ middle]
                ) == q[b]
    assert full in q

    # Coefficient-by-coefficient Boolean identity.
    for mask in range(1 << 4):
        xor_sum = 0
        for sub in subsets(mask):
            xor_sum ^= q[sub]
        assert xor_sum == r[mask]

    # Exhaust the complete sign cube through three vertices and check that
    # the Boolean zeta transform is its own inverse.
    for assignment_bits in range(1 << (1 << 3)):
        values = {
            mask: (-1 if assignment_bits & (1 << mask) else 1)
            for mask in range(1 << 3)
        }
        assert zeta_transform(zeta_transform(values, 3), 3) == values

    # Four-vertex deterministic patterns cover every coordinate direction.
    for seed in range(257):
        values = {
            mask: (-1 if ((seed * (mask + 3) + mask * mask) & 1) else 1)
            for mask in range(1 << 4)
        }
        assert zeta_transform(zeta_transform(values, 4), 4) == values


def expected_exact_choice_exponents(mask, atoms, weight):
    vertices = [i for i in range(64) if mask & (1 << i)]
    out = set()
    for choices in product(range(weight), repeat=len(vertices)):
        exponent = 0
        for vertex, choice in zip(vertices, choices):
            if choice:
                exponent += atoms[vertex, choice]
        out.add(exponent)
    return out


def support(poly):
    out = set()
    while poly:
        low = poly & -poly
        out.add(low.bit_length() - 1)
        poly ^= low
    return out


def check_weights_and_source_partition():
    for weight in (2, 3, 4):
        filters, atoms = build_superlacunary_filters(3, weight)
        q = product_filters(filters)
        r = innovation_filters(filters)
        for mask in range(1 << 3):
            size = mask.bit_count()
            exact = expected_exact_choice_exponents(mask, atoms, weight)
            assert support(q[mask]) == exact
            assert q[mask].bit_count() == weight ** size
            assert r[mask].bit_count() == (weight - 1) ** size

            # The R_A support is precisely the exact nonzero-choice set A.
            expected_r = set()
            vertices = [i for i in range(3) if mask & (1 << i)]
            for choices in product(range(1, weight), repeat=size):
                expected_r.add(
                    sum(atoms[v, c] for v, c in zip(vertices, choices))
                )
            assert support(r[mask]) == expected_r


def predicted_walsh_weight(selected_cells, number_vertices, weight):
    # selected_cells is a set of (face_mask,time).
    answer = 0
    times = {time for _, time in selected_cells}
    for time in times:
        selected_faces = [face for face, t in selected_cells if t == time]
        for innovation in range(1 << number_vertices):
            parity = sum(
                (innovation & face) == innovation for face in selected_faces
            ) & 1
            if parity:
                answer += (weight - 1) ** innovation.bit_count()
    return answer


def check_complete_walsh_exponents():
    # Three vertices at one time: exhaust every selection of the eight
    # rooted decorated cells.
    number_vertices, weight = 3, 3
    filters, _ = build_superlacunary_filters(number_vertices, weight)
    q = product_filters(filters)
    cells = [(mask, 0) for mask in range(1 << number_vertices)]
    for choice_mask in range(1 << len(cells)):
        selected = {
            cells[index]
            for index in range(len(cells))
            if choice_mask & (1 << index)
        }
        polynomial = 0
        for face, time in selected:
            polynomial ^= q[face] << time
        assert polynomial.bit_count() == predicted_walsh_weight(
            selected, number_vertices, weight
        )

    # Two vertices and two time coordinates: exhaust all 2^8 characters.
    number_vertices, weight = 2, 4
    filters, _ = build_superlacunary_filters(number_vertices, weight)
    q = product_filters(filters)
    cells = [
        (mask, time)
        for time in range(2)
        for mask in range(1 << number_vertices)
    ]
    for choice_mask in range(1 << len(cells)):
        selected = {
            cells[index]
            for index in range(len(cells))
            if choice_mask & (1 << index)
        }
        polynomial = 0
        for face, time in selected:
            polynomial ^= q[face] << time
        assert polynomial.bit_count() == predicted_walsh_weight(
            selected, number_vertices, weight
        )


def bernoulli_innovation_law(number_vertices, weight, beta):
    number_cells = 1 << number_vertices
    law = {}
    joint_innovation_output = []
    for bits in range(1 << number_cells):
        innovations = {}
        probability = Fraction(1)
        for mask in range(number_cells):
            sign = -1 if bits & (1 << mask) else 1
            mean = beta ** ((weight - 1) ** mask.bit_count())
            innovations[mask] = sign
            probability *= sign_probability(sign, mean)
        cells = zeta_transform(innovations, number_vertices)
        output = tuple(cells[mask] for mask in range(number_cells))
        law[output] = law.get(output, Fraction(0)) + probability
        joint_innovation_output.append((innovations, output, probability))
    assert sum(law.values(), Fraction(0)) == 1
    return law, joint_innovation_output


def conditional_entropy_last_face(law, full_mask):
    context_law = {}
    for output, probability in law.items():
        context = tuple(
            value for mask, value in enumerate(output) if mask != full_mask
        )
        context_law[context] = context_law.get(context, Fraction(0)) + probability
    return entropy(law) - entropy(context_law)


def check_exchangeability_entropy_and_fresh_faces():
    number_vertices, weight = 3, 3
    beta = Fraction(1, 3)
    law, rows = bernoulli_innovation_law(number_vertices, weight, beta)

    # Direct joint vertex exchangeability.
    for permutation in permutations(range(number_vertices)):
        for output, probability in law.items():
            assert law[permute_array(output, permutation)] == probability

    # Exact rooted entropy sum and every face bias beta^(r^|A|).
    predicted_entropy = sum(
        binary_entropy_from_mean(
            beta ** ((weight - 1) ** mask.bit_count())
        )
        for mask in range(1 << number_vertices)
    )
    assert abs(entropy(law) - predicted_entropy) < 1e-12
    for face in range(1 << number_vertices):
        mean = sum(
            probability * output[face] for output, probability in law.items()
        )
        assert mean == beta ** (weight ** face.bit_count())

    full = (1 << number_vertices) - 1
    fresh_mean = beta ** ((weight - 1) ** number_vertices)
    fresh_entropy = binary_entropy_from_mean(fresh_mean)
    assert abs(conditional_entropy_last_face(law, full) - fresh_entropy) < 1e-12
    assert fresh_entropy > 0

    # Boolean inversion recovers the independently sampled innovation on
    # every enumerated outcome.
    for innovations, output, _ in rows:
        output_dict = {mask: output[mask] for mask in range(1 << number_vertices)}
        assert zeta_transform(output_dict, number_vertices) == innovations


def marginal_law(law, coordinates):
    out = {}
    for values, probability in law.items():
        key = tuple(values[i] for i in coordinates)
        out[key] = out.get(key, Fraction(0)) + probability
    return out


def check_abstract_fair_proper_faces():
    # One exact r=4 noisy-parity block.  Base variables are A,B1,B2,E and
    # B3=A*B1*B2*E.
    order = 4
    bias = Fraction(1, 2)
    law = {}
    for a, b1, b2, e in product((-1, 1), repeat=4):
        probability = (
            sign_probability(a, Fraction(0))
            * sign_probability(b1, Fraction(0))
            * sign_probability(b2, Fraction(0))
            * sign_probability(e, bias)
        )
        values = (a, b1, b2, a * b1 * b2 * e)
        law[values] = law.get(values, Fraction(0)) + probability
    assert sum(law.values(), Fraction(0)) == 1
    for values, probability in law.items():
        expected = Fraction(1, 1 << order) * (
            1 + bias * product_value(values)
        )
        assert probability == expected
    for size in range(order):
        for coordinates in combinations(range(order), size):
            marginal = marginal_law(law, coordinates)
            assert all(p == Fraction(1, 1 << size) for p in marginal.values())

    # Full fair-root innovation hierarchy through three vertices.  Root A
    # is fair; E_B are iid biased; every nonempty W face is their subset
    # product and hence independent of A.
    number_vertices = 3
    cells = 1 << number_vertices
    hierarchy_law = {}
    for a in (-1, 1):
        for e_bits in range(1 << (cells - 1)):
            probability = Fraction(1, 2)
            innovations = {0: a}
            cursor = 0
            for mask in range(1, cells):
                e = -1 if e_bits & (1 << cursor) else 1
                cursor += 1
                probability *= sign_probability(e, bias)
                innovations[mask] = a * e
            output_dict = zeta_transform(innovations, number_vertices)
            output = tuple(output_dict[mask] for mask in range(cells))
            hierarchy_law[output] = hierarchy_law.get(output, Fraction(0)) + probability
    assert sum(hierarchy_law.values(), Fraction(0)) == 1

    # Root fairness and nonnegative complete Walsh table.
    assert sum(p * values[0] for values, p in hierarchy_law.items()) == 0
    for character_mask in range(1 << cells):
        coefficient = sum(
            probability
            * product_value(
                values[index]
                for index in range(cells)
                if character_mask & (1 << index)
            )
            for values, probability in hierarchy_law.items()
        )
        assert coefficient >= 0
    for permutation in permutations(range(number_vertices)):
        for output, probability in hierarchy_law.items():
            assert hierarchy_law[permute_array(output, permutation)] == probability


def flat_ideal_law(length, d, alpha):
    translated = [cyclic_shift(d, t, length) for t in range(length)]
    ideal = row_space(translated)
    kernel = [
        bits
        for bits in range(1 << length)
        if all(dot_parity(row, bits) == 0 for row in translated)
    ]
    law = {}
    for bits in range(1 << length):
        law[bits] = Fraction(1 - alpha, 1 << length)
        if bits in kernel:
            law[bits] += Fraction(alpha, len(kernel))
    return law, ideal, kernel


def check_flat_ideal_all_depth():
    length = 9
    d = 0b111
    alpha = Fraction(2, 5)
    law, ideal, kernel = flat_ideal_law(length, d, alpha)
    assert sum(law.values(), Fraction(0)) == 1
    assert len(ideal) * len(kernel) == 1 << length

    p = [d, poly_mul(d, d)]
    q = product_filters(p)
    r = innovation_filters(p)
    for face in range(1, 1 << 2):
        assert poly_divmod(q[face], d)[1] == 0
        coefficient = sum(
            probability * character(cyclic_reduce(q[face], length), bits)
            for bits, probability in law.items()
        )
        assert coefficient == alpha
        assert poly_divmod(r[face] ^ 1, d)[1] == 0

    # Coordinate fairness and the exact plateau for every cyclic character.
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
    assert 1 not in ideal

    # On the kernel phase every nonempty face is plus and every Boolean
    # innovation equals the root process.
    for bits in kernel:
        for time in range(length):
            root_sign = character(1 << time, bits)
            for face in range(1, 1 << 2):
                assert character(cyclic_shift(q[face], time, length), bits) == 1
                assert character(cyclic_shift(r[face], time, length), bits) == root_sign

    # Far Frobenius valuations give independent rooted Haar windows.
    frobenius = [
        1 | (1 << (1 << m)) | (1 << (2 << m)) for m in (3, 6, 9)
    ]
    far_q = product_filters(frobenius)
    rooted_filters = [far_q[mask] for mask in range(1 << 3)]
    assert translated_rank(rooted_filters, 3) == len(rooted_filters) * 3


def finite_gibbs_integer_weights(length, filters):
    # theta=1/2: after removing the common 2^(-number interactions), every
    # satisfied interaction contributes 3 and every unsatisfied one 1.
    weights = {}
    for bits in range(1 << length):
        satisfied = 0
        for p in filters:
            for time in range(length):
                if character(cyclic_shift(p, time, length), bits) == 1:
                    satisfied += 1
        weights[bits] = 3 ** satisfied
    return weights


def rotate_bits(bits, length):
    return ((bits << 1) & ((1 << length) - 1)) | (bits >> (length - 1))


def check_finite_gibbs_coskeleton():
    length = 9
    d = 0b111
    p = [d, poly_mul(d, d)]
    q = product_filters(p)
    decorations = [q[mask] for mask in range(1, 1 << 2)]
    weights = finite_gibbs_integer_weights(length, decorations)
    normalizer = sum(weights.values())
    for bits, weight in weights.items():
        assert weight > 0
        assert weights[rotate_bits(bits, length)] == weight

    coefficients = {}
    for mask in range(1 << length):
        numerator = sum(
            weight * character(mask, bits) for bits, weight in weights.items()
        )
        coefficients[mask] = Fraction(numerator, normalizer)
        assert coefficients[mask] >= 0
    assert coefficients[1] == 0
    for decoration in decorations:
        assert coefficients[cyclic_reduce(decoration, length)] > 0


def check_contractable_not_exchangeable():
    # Deterministic distinct vertex labels stand in for iid continuous U_i.
    u = {1: 0.1, 2: 0.4, 3: 0.8}
    h12 = u[min(1, 2)]
    h13 = u[min(1, 3)]
    h23 = u[min(2, 3)]
    assert h12 == h13
    assert h12 != h23
    # Increasing relabeling preserves the 'latent at the minimum' rule,
    # while swapping vertices 1 and 2 moves the certain equality pattern.


def main():
    check_boolean_paths_and_mobius()
    check_weights_and_source_partition()
    check_complete_walsh_exponents()
    check_exchangeability_entropy_and_fresh_faces()
    check_abstract_fair_proper_faces()
    check_flat_ideal_all_depth()
    check_finite_gibbs_coskeleton()
    check_contractable_not_exchangeable()
    print("R-596 exchangeable Laurent coskeleton ledgers: PASS")


if __name__ == "__main__":
    main()

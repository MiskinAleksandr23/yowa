#!/usr/bin/env python3
"""Exact Laurent/factor-direction ledgers for R-582."""

from itertools import product


def degree(p):
    return p.bit_length() - 1


def mul(p, q):
    out = 0
    while q:
        if q & 1:
            out ^= p
        q >>= 1
        p <<= 1
    return out


def divmod2(p, q):
    quotient = 0
    while p and degree(p) >= degree(q):
        shift = degree(p) - degree(q)
        quotient ^= 1 << shift
        p ^= q << shift
    return quotient, p


def exact_div(p, q):
    quotient, remainder = divmod2(p, q)
    assert remainder == 0
    return quotient


def gcd2(p, q):
    while q:
        _, remainder = divmod2(p, q)
        p, q = q, remainder
    return p


def trinomial_dilate(length):
    return 1 ^ (1 << length) ^ (1 << (2 * length))


def phi_cyclic(bits, polynomial):
    length = len(bits)
    support = [j for j in range(polynomial.bit_length())
               if polynomial & (1 << j)]
    return tuple(sum(bits[(t + j) % length] for j in support) % 2
                 for t in range(length))


def recurrence_state_permutation(polynomial):
    width = degree(polynomial)
    assert polynomial & 1 and polynomial & (1 << width)
    lower_support = [j for j in range(width)
                     if polynomial & (1 << j)]
    transition = {}
    for state in product((0, 1), repeat=width):
        next_bit = sum(state[j] for j in lower_support) % 2
        transition[state] = state[1:] + (next_bit,)
    return transition


def check_factor_direction():
    h = 0b111
    filters = [trinomial_dilate(1 << n) for n in range(5)]
    for left, right in zip(filters, filters[1:]):
        quotient = exact_div(right, left)
        assert mul(left, quotient) == right
        for bits in product((0, 1), repeat=9):
            direct = phi_cyclic(bits, right)
            composed = phi_cyclic(phi_cyclic(bits, left), quotient)
            assert direct == composed

    # Stable tail example: every pair of consecutive shapes has gcd h.
    for m in range(1, 15):
        p = trinomial_dilate(3 * m + 1)
        p_next = trinomial_dilate(3 * (m + 1) + 1)
        assert gcd2(p, p_next) == h
        assert exact_div(p, h).bit_count() == 4 * m + 1


def check_bilateral_kernel_size():
    for polynomial in (0b11, 0b111, 0b1011, trinomial_dilate(4)):
        width = degree(polynomial)
        transition = recurrence_state_permutation(polynomial)
        assert len(transition) == 2 ** width
        # Constant coefficient one makes the state update bijective, so all
        # initial blocks extend uniquely in both directions and are periodic.
        assert len(set(transition.values())) == 2 ** width
        for start in transition:
            seen = set()
            state = start
            while state not in seen:
                seen.add(state)
                state = transition[state]
            assert state == start


def kernel_sequences(polynomial):
    """One full common-period table for the finite bilateral kernel."""
    transition = recurrence_state_permutation(polynomial)
    # A common period divides the lcm of cycle lengths; their product is a
    # sufficient finite common multiple for the small ledgers here.
    cycle_lengths = []
    for start in transition:
        state = transition[start]
        length = 1
        while state != start:
            state = transition[state]
            length += 1
        cycle_lengths.append(length)
    common_period = 1
    for length in cycle_lengths:
        common_period *= length
    sequences = []
    for start in transition:
        state = start
        sequence = []
        for _ in range(common_period):
            sequence.append(state[0])
            state = transition[state]
        sequences.append(tuple(sequence))
    return sequences


def character(sequence, polynomial):
    return (-1) ** (sum(sequence[j % len(sequence)]
                       for j in range(polynomial.bit_length())
                       if polynomial & (1 << j)) % 2)


def check_kernel_character_average():
    g = 0b111
    kernel = kernel_sequences(g)
    assert len(kernel) == 2 ** degree(g)
    for q in range(1, 1 << 7):
        average = sum(character(sequence, q) for sequence in kernel) / len(kernel)
        divisible = divmod2(q, g)[1] == 0
        assert average == (1 if divisible else 0)


def check_haar_frobenius_escape():
    filters = [trinomial_dilate(1 << n) for n in range(7)]
    assert all(filters[n].bit_count() == 3 for n in range(len(filters)))
    assert all(divmod2(filters[n + 1], filters[n])[1] == 0
               for n in range(len(filters) - 1))
    # Every named finite character eventually has degree below the tail gcd
    # and is therefore absent from the Haar factor Walsh ideal.
    for q in range(1, 1 << 12):
        late = next(g for g in filters if degree(g) > degree(q))
        assert divmod2(q, late)[1] != 0


def check_moving_diagonal_quotients():
    # In the strict Frobenius chain, the diagonal quotient P_N/g_N is one,
    # although the generator and its law change with N.
    for n in range(8):
        p = trinomial_dilate(1 << n)
        assert exact_div(p, p) == 1


def main():
    check_factor_direction()
    check_bilateral_kernel_size()
    check_kernel_character_average()
    check_haar_frobenius_escape()
    check_moving_diagonal_quotients()
    print("R-582 tail-factor algebra ledgers: PASS")


if __name__ == "__main__":
    main()

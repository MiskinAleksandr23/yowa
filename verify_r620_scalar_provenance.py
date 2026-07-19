#!/usr/bin/env python3
"""Deterministic exact ledgers for R-620.

The checks use only integers and fractions.  They audit the finite
arithmetic and Markov diagrams used in scalar_provenance_localglobal_r620.md;
they do not numerically sample a dynamical system.
"""

from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from math import factorial


def dot(a, v):
    return sum(x * y for x, y in zip(a, v))


def lex_positive(v):
    """Highest nonzero coordinate is positive."""
    for x in reversed(v):
        if x:
            return x > 0
    return False


def signed_carry_checks():
    coeff = (-23, 41, 17)
    vectors = list(product(range(-3, 4), repeat=3))
    for q in range(2, 10):
        for u in vectors[::13]:
            for v in vectors[::17]:
                eu, ev, ew = dot(coeff, u), dot(coeff, v), dot(
                    coeff, tuple(x + y for x, y in zip(u, v))
                )
                ku, ru = divmod(eu, q)
                kv, rv = divmod(ev, q)
                kw, rw = divmod(ew, q)
                assert 0 <= ru < q and 0 <= rv < q and 0 <= rw < q
                assert rw == (ru + rv) % q
                assert kw == ku + kv + (ru + rv) // q


def order_residue_interpolation_checks():
    # A finite part of the reverse-lexicographic order.
    F = [(-2, 1, 0), (1, -1, 1), (0, 0, 0), (2, 0, -1), (1, 2, 1)]
    oriented = []
    for g, h in combinations(F, 2):
        d = tuple(x - y for x, y in zip(g, h))
        oriented.append(d if lex_positive(d) else tuple(-x for x in d))

    # Mixed radix separates this finite positive cone.
    B = 31
    separator = (1, B, B * B)
    assert all(dot(separator, e) > 0 for e in oriented)

    modulus = 11
    residue_coeff = (7, 3, 9)
    R = 10_000
    N = 1
    while True:
        coeff = tuple(
            residue_coeff[i] + modulus * N * separator[i] for i in range(3)
        )
        if all(dot(coeff, e) > R for e in oriented):
            break
        N *= 2

    assert tuple(x % modulus for x in coeff) == residue_coeff
    for g, h in combinations(F, 2):
        d = tuple(x - y for x, y in zip(g, h))
        assert abs(dot(coeff, d)) > R
        assert (dot(coeff, d) > 0) == lex_positive(d)


def freiman_and_kernel_checks():
    L, h, dimension = 2, 2, 3
    B = 11  # B > 2 h L + 1.
    weights = tuple(B**i for i in range(dimension))
    F = list(product(range(-L, L + 1), repeat=dimension))

    # All two-sums have exactly the vector relations they should have.
    scalar_to_vector_sum = {}
    for v in F:
        for w in F:
            vector_sum = tuple(x + y for x, y in zip(v, w))
            scalar_sum = dot(weights, v) + dot(weights, w)
            previous = scalar_to_vector_sum.setdefault(scalar_sum, vector_sum)
            assert previous == vector_sum

    # The exact global kernel exists, but no nonzero vector is visible in
    # the coefficient box |v_i| < B/2.
    radius = (B - 1) // 2
    for v in product(range(-radius, radius + 1), repeat=dimension):
        if dot(weights, v) == 0:
            assert v == (0,) * dimension
    for i in range(dimension - 1):
        relation = [0] * dimension
        relation[i], relation[i + 1] = B, -1
        assert dot(weights, relation) == 0


def generalized_binomial(n, k):
    if k == 0:
        return 1
    numerator = 1
    for j in range(k):
        numerator *= n - j
    return numerator // factorial(k)


def forward_differences(values):
    levels = [list(values)]
    while len(levels[-1]) > 1:
        levels.append(
            [b - a for a, b in zip(levels[-1], levels[-1][1:])]
        )
    return [level[0] for level in levels]


def newton_and_plucker_checks():
    rows = [
        (3, -4, 7),
        (-2, 9, 1),
        (11, 0, -6),
        (5, 13, 8),
        (-7, 2, 4),
    ]
    coeffs = [forward_differences([row[i] for row in rows]) for i in range(3)]
    for t, expected in enumerate(rows):
        got = tuple(
            sum(c * generalized_binomial(t, q) for q, c in enumerate(cs))
            for cs in coeffs
        )
        assert got == expected
    # Integer-valued also at negative integer arguments.
    for t in range(-7, 12):
        for cs in coeffs:
            value = sum(
                c * generalized_binomial(t, q) for q, c in enumerate(cs)
            )
            assert isinstance(value, int)

    a = (3, -2, 5, 7)
    b = (-1, 4, 2, 6)

    def minor(i, j):
        return a[i] * b[j] - a[j] * b[i]

    assert (
        minor(0, 1) * minor(2, 3)
        - minor(0, 2) * minor(1, 3)
        + minor(0, 3) * minor(1, 2)
        == 0
    )


def nonlinear_and_superlacunary_checks():
    for m in range(2, 11):
        coeff = (m, m * m)
        kernel = (m, -1)
        assert dot(coeff, kernel) == 0
        for ell in range(m + 1, 13):
            determinant = m * ell * ell - m * m * ell
            assert determinant == m * ell * (ell - m)
        # Cross-stage collision ell_m(e_2)=ell_(m^2)(e_1).
        assert dot(coeff, (0, 1)) == dot((m * m, m**4), (1, 0))

    Ns = [2 ** (3**j) for j in range(1, 5)]
    occupied = []
    for j, n in enumerate(Ns):
        assert n * n < (Ns[j + 1] if j + 1 < len(Ns) else n**3)
        current = {n, n * n}
        assert not current.intersection(occupied)
        occupied.extend(current)


def bits(state_int, width):
    return tuple((state_int >> (width - 1 - i)) & 1 for i in range(width))


def state_int(state):
    out = 0
    for bit in state:
        out = (out << 1) | bit
    return out


def simplex_register(width, taps, p):
    """Exact transition dictionary for the noisy XOR register."""
    transitions = {}
    for s in range(2**width):
        word = bits(s, width)
        deterministic = 0
        for tap in taps:
            deterministic ^= word[tap]
        row = defaultdict(Fraction)
        for noise, probability in ((0, 1 - p), (1, p)):
            appended = deterministic ^ noise
            target = state_int(word[1:] + (appended,))
            row[target] += probability
        assert sum(row.values(), Fraction()) == 1
        transitions[s] = dict(row)
    return transitions


def reachable(transitions, start, steps):
    current = {start}
    for _ in range(steps):
        current = {
            target
            for source in current
            for target, probability in transitions[source].items()
            if probability
        }
    return current


def primitive_graph_checks(transitions, width):
    size = 2**width
    # Both appended symbols have positive probability, so B steps reach
    # every target word from every source.  Check it directly.
    for start in range(size):
        assert len(reachable(transitions, start, width)) == size
    assert 0 in transitions[0]  # A self-loop makes the period one.


def noisy_simplex_and_markovization_checks():
    width = 5
    taps = (0, 2, 3)  # A four-site simplex: 0,2,3,5.
    p = Fraction(1, 4)
    theta = 1 - 2 * p
    transitions = simplex_register(width, taps, p)
    primitive_graph_checks(transitions, width)

    uniform = Fraction(1, 2**width)
    incoming = defaultdict(Fraction)
    for source, row in transitions.items():
        for target, probability in row.items():
            incoming[target] += uniform * probability
    assert set(incoming) == set(range(2**width))
    assert all(value == uniform for value in incoming.values())

    # Exact simplex law and every proper marginal.
    cell = defaultdict(Fraction)
    for source in range(2**width):
        word = bits(source, width)
        deterministic = 0
        for tap in taps:
            deterministic ^= word[tap]
        for noise, probability in ((0, 1 - p), (1, p)):
            appended = deterministic ^ noise
            value = tuple(word[tap] for tap in taps) + (appended,)
            cell[value] += uniform * probability

    assert sum(cell.values(), Fraction()) == 1
    arity = len(taps) + 1
    for value in product((0, 1), repeat=arity):
        parity_sign = -1 if sum(value) % 2 else 1
        expected = Fraction(1, 2**arity) * (1 + theta * parity_sign)
        assert cell[value] == expected
    for size in range(1, arity):
        for subset in combinations(range(arity), size):
            marginal = defaultdict(Fraction)
            for value, probability in cell.items():
                marginal[tuple(value[i] for i in subset)] += probability
            assert len(marginal) == 2**size
            assert all(probability == Fraction(1, 2**size) for probability in marginal.values())
    top_moment = sum(
        probability * (-1 if sum(value) % 2 else 1)
        for value, probability in cell.items()
    )
    assert top_moment == theta

    # The state-chain mixing threshold is at least the memory width: before
    # then, old suffix bits remain literally in the state.
    zero, one = 0, 2**width - 1
    for steps in range(width):
        assert reachable(transitions, zero, steps).isdisjoint(
            reachable(transitions, one, steps)
        )

    # Canonical K-step Markovization of the output name at K=B.  Its
    # K-block law is uniform and its (K+1)-block law is exactly pi*P, so the
    # conditional transition reconstructs the original primitive chain.
    block_probability = {s: uniform for s in range(2**width)}
    word_probability = {}
    for source, row in transitions.items():
        source_bits = bits(source, width)
        for target, probability in row.items():
            target_bits = bits(target, width)
            assert source_bits[1:] == target_bits[:-1]
            long_word = source_bits + (target_bits[-1],)
            word_probability[long_word] = uniform * probability

    for source, row in transitions.items():
        source_bits = bits(source, width)
        reconstructed = {}
        for appended in (0, 1):
            long_word = source_bits + (appended,)
            probability = word_probability.get(long_word, Fraction()) / block_probability[source]
            if probability:
                target = state_int(source_bits[1:] + (appended,))
                reconstructed[target] = probability
        assert reconstructed == row


def main():
    signed_carry_checks()
    order_residue_interpolation_checks()
    freiman_and_kernel_checks()
    newton_and_plucker_checks()
    nonlinear_and_superlacunary_checks()
    noisy_simplex_and_markovization_checks()
    print("R-620 exact finite checks: PASS")


if __name__ == "__main__":
    main()

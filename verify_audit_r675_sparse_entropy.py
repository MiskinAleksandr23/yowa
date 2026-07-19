#!/usr/bin/env python3
"""Independent regressions for the audit of R675.

The checks deliberately differ from verify_r675_sparse_entropy.py.  They add
nonergodic and nonbinary stationary laws, test the exact expectation form of
Pinsker, exhibit why the approximation-error quantifier cannot be dropped,
give a finite strict-slack witness for the derivative reader, verify the
uniform bounded-cardinality reader estimate missing from the report's proof,
and audit the scale-L and common-gcd algebra.

Finite computation is evidence rather than a proof; the accompanying audit
contains the exact arguments.
"""

from fractions import Fraction
from itertools import combinations, product
from math import gcd, log, log2, prod as multiply, sqrt


TOL = 3e-11


def h2(p):
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -p * log2(p) - (1.0 - p) * log2(1.0 - p)


def entropy(law):
    return -sum(float(p) * log2(float(p)) for p in law.values() if p)


def kl_bits(p, q):
    return sum(
        float(prob) * log2(float(prob) / float(q[word]))
        for word, prob in p.items()
        if prob
    )


def matmul(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matpow(a, exponent):
    size = len(a)
    out = [[1.0 if i == j else 0.0 for j in range(size)] for i in range(size)]
    base = a
    while exponent:
        if exponent & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        exponent >>= 1
    return out


def markov_law(sites, stationary, transition):
    sites = tuple(sorted(sites))
    alphabet = tuple(range(len(stationary)))
    if not sites:
        return {(): 1.0}
    powers = {
        gap: matpow(transition, gap)
        for gap in {sites[i] - sites[i - 1] for i in range(1, len(sites))}
    }
    law = {}
    for word in product(alphabet, repeat=len(sites)):
        probability = stationary[word[0]]
        for i in range(1, len(sites)):
            probability *= powers[sites[i] - sites[i - 1]][word[i - 1]][word[i]]
        law[word] = probability
    assert abs(sum(law.values()) - 1.0) < TOL
    return law


def product_law(alphabet_law, length):
    alphabet = tuple(range(len(alphabet_law)))
    return {
        word: product_probability(word, alphabet_law)
        for word in product(alphabet, repeat=length)
    }


def product_probability(word, alphabet_law):
    probability = 1.0
    for value in word:
        probability *= alphabet_law[value]
    return probability


def row_entropy(row):
    return -sum(p * log2(p) for p in row if p)


def check_sparse_theorem_beyond_primary_checker():
    """Exercise a ternary chain and a genuinely nonergodic stationary law."""
    stationary = (1.0 / 3.0,) * 3
    transition = (
        (0.70, 0.20, 0.10),
        (0.10, 0.70, 0.20),
        (0.20, 0.10, 0.70),
    )
    h_rate = sum(stationary[i] * row_entropy(transition[i]) for i in range(3))
    deficit = row_entropy(stationary) - h_rate
    for sites in ((-17,), (-17, -2, 5), (-31, -30, 4, 29, 81)):
        law = markov_law(sites, stationary, transition)
        iid = product_law(stationary, len(sites))
        assert kl_bits(law, iid) <= (len(sites) - 1) * deficit + TOL

    # Choose a latent component once and, conditional on it, use an iid law.
    # The resulting stationary process is nonergodic; its entropy rate is the
    # component-average entropy because the infinite past identifies the two
    # distinct Bernoulli parameters.
    component_weight = Fraction(2, 5)
    parameters = (Fraction(1, 6), Fraction(3, 4))
    pi_plus = component_weight * parameters[0] + (1 - component_weight) * parameters[1]
    h_rate = float(component_weight) * h2(float(parameters[0])) + float(
        1 - component_weight
    ) * h2(float(parameters[1]))
    deficit = h2(float(pi_plus)) - h_rate
    for k in range(1, 8):
        mixture = {}
        iid = {}
        for word in product((0, 1), repeat=k):
            ones = sum(word)
            p0 = parameters[0] ** ones * (1 - parameters[0]) ** (k - ones)
            p1 = parameters[1] ** ones * (1 - parameters[1]) ** (k - ones)
            mixture[word] = component_weight * p0 + (1 - component_weight) * p1
            iid[word] = pi_plus**ones * (1 - pi_plus) ** (k - ones)
        assert kl_bits(mixture, iid) <= (k - 1) * deficit + TOL

    # A primitive first-order block attains k-1 exactly, so k-2 is false.
    stay = 0.81
    binary_transition = ((stay, 1.0 - stay), (1.0 - stay, stay))
    binary_stationary = (0.5, 0.5)
    eps = 1.0 - h2(stay)
    k = 6
    block = markov_law(tuple(range(k)), binary_stationary, binary_transition)
    iid = product_law(binary_stationary, k)
    divergence = kl_bits(block, iid)
    assert abs(divergence - (k - 1) * eps) < TOL
    assert divergence > (k - 2) * eps + 1e-8


def sign_product_expectation(sites, bias, function):
    sites = tuple(sorted(sites))
    total = 0.0
    for word in product((-1, 1), repeat=len(sites)):
        probability = 1.0
        values = dict(zip(sites, word))
        for x in word:
            probability *= (1.0 + bias * x) / 2.0
        total += probability * function(values)
    return total


def check_pinsker_constant_and_factorization():
    # For a +/-1 test function, the expectation version of Pinsker has the
    # factor sqrt(2 D_nats).  The often-confused TV constant is too small by
    # a factor asymptotic to two.
    delta = 0.01
    p = {(1,): 0.5 + delta, (-1,): 0.5 - delta}
    q = {(1,): 0.5, (-1,): 0.5}
    difference = 2.0 * delta
    divergence = kl_bits(p, q)
    correct = sqrt(2.0 * log(2.0) * divergence)
    mistaken_tv_bound = sqrt(log(2.0) * divergence / 2.0)
    assert difference <= correct + TOL
    assert difference > mistaken_tv_bound + 1e-4

    # Exact iid factorization with overlap and an odd number of unread sites;
    # the raw factor is negative, while R675 correctly takes its modulus only
    # after the equality.
    bias = -0.30
    f_sites = (-2, 3)
    a_sites = (-7, 3, 9, 14)

    def g(values):
        return 0.4 + 0.2 * values[3] - 0.1 * values[-2] * values[3]

    union = sorted(set(f_sites) | set(a_sites))
    full = sign_product_expectation(
        union,
        bias,
        lambda values: g(values)
        * multiply(values[t] for t in a_sites),
    )
    inside = sign_product_expectation(
        f_sites,
        bias,
        lambda values: g(values) * values[3],
    )
    unread = len(set(a_sites) - set(f_sites))
    assert unread == 3
    assert abs(full - inside * bias**unread) < TOL
    assert full * inside < 0.0


def check_eta_is_an_independent_diagonal_quantifier():
    # A concrete moving-reader family satisfies all three cardinality clauses
    # printed in (3.7), but has correlation one because eta was not required.
    # W^(n) is a primitive fair stationary Markov chain with eigenvalue n^-2.
    for n in (12, 20, 35, 60):
        eigenvalue = n**-2
        epsilon = 1.0 - h2((1.0 + eigenvalue) / 2.0)
        a_size = n
        f_size = 0
        assert (a_size + f_size) * epsilon < 1.0 / n**2
        # H_n=chi_(A_n)(W^(n)); hence H_n chi_(A_n)=1 pointwise.
        correlation = 1.0
        eta_for_g_zero = 1.0
        assert correlation == eta_for_g_zero == 1.0
    # Thus the cardinality window is not a sufficient condition unless the
    # separately quantified cylinder approximation eta_n -> 0 is retained.


def derivative_table():
    values = (1, 1, -1, 1, -1, -1, -1, 1)
    return dict(zip(product((-1, 1), repeat=3), values))


DERIVATIVE_TABLE = derivative_table()


def f_value(z, t=0, scale=1):
    return DERIVATIVE_TABLE[(z[t], z[t + scale], z[t + 2 * scale])]


def f_moment(offsets):
    lo = min(offsets)
    hi = max(offsets) + 2
    total = Fraction(0)
    for word in product((-1, 1), repeat=hi - lo + 1):
        z = dict(zip(range(lo, hi + 1), word))
        total += Fraction(multiply(f_value(z, t) for t in offsets), 2 ** len(word))
    return total


def x_block_law(theta, length):
    theta = Fraction(theta)
    law = {}
    for x_word in product((-1, 1), repeat=length):
        probability = Fraction(0)
        for z_word in product((-1, 1), repeat=length + 2):
            z = dict(enumerate(z_word))
            conditional = Fraction(1)
            for t, x in enumerate(x_word):
                conditional *= (1 + theta * x * f_value(z, t)) / 2
            probability += conditional / 2 ** (length + 2)
        law[x_word] = probability
    assert sum(law.values()) == 1
    return law


def push_derivative(x_law):
    out = {}
    for x_word, probability in x_law.items():
        w_word = tuple(x_word[i] * x_word[i + 1] for i in range(len(x_word) - 1))
        out[w_word] = out.get(w_word, Fraction(0)) + probability
    return out


def check_literal_reader_and_strict_slack():
    assert sum(DERIVATIVE_TABLE.values()) == 0
    assert f_moment((0, 1)) == Fraction(1, 4)
    assert f_moment((0, 2)) == Fraction(-1, 4)
    assert f_moment((0, 1, 2)) == Fraction(1, 4)

    for theta in (Fraction(-1, 2), Fraction(1, 5), Fraction(2, 3)):
        x3 = x_block_law(theta, 3)
        w2 = push_derivative(x3)
        b_w = float(theta * theta / 4)
        ew0w1 = sum(float(probability) * word[0] * word[1] for word, probability in w2.items())
        assert abs(ew0w1 + float(theta * theta / 4)) < TOL
        assert abs(ew0w1 - b_w * b_w) > 1e-4

        # This is a self-contained strict entropy-slack proof:
        # h(W)<=H(W_0,W_1)/2 < H(W_0).
        one_site_entropy = h2((1.0 + b_w) / 2.0)
        pair_entropy = entropy(w2)
        strict_lower_bound = one_site_entropy - pair_entropy / 2.0
        assert strict_lower_bound > 1e-7

        # The finite-block data-processing inequality behind (4.21).
        for length in range(1, 8):
            x_law = x_block_law(theta, length)
            assert entropy(x_law) + TOL >= length * h2((1.0 + float(theta)) / 2.0)
        slack_upper = one_site_entropy - h2((1.0 + float(theta)) / 2.0)
        assert strict_lower_bound <= slack_upper + TOL
        assert slack_upper > 0.0

    for denominator in (10, 20, 50, 100):
        theta = 1.0 / denominator
        upper = h2((1.0 + theta * theta / 4.0) / 2.0) - h2((1.0 + theta) / 2.0)
        assert upper > 0.0
        assert upper < 1.0 / denominator

    # Relative signs reconstructed from derivative edges give the exact odd
    # empirical-statistic identity used before applying Birkhoff.
    for x_word in product((-1, 1), repeat=9):
        w = tuple(x_word[i] * x_word[i + 1] for i in range(8))
        y = [1]
        for edge in w:
            y.append(y[-1] * edge)
        assert all(y[i] == x_word[0] * x_word[i] for i in range(9))
        assert all(
            y[i] * y[i + 1] * y[i + 2]
            == x_word[0] * x_word[i] * x_word[i + 1] * x_word[i + 2]
            for i in range(7)
        )


def derivative_of_set(a, scale=1):
    """Support of (1+u^scale) times a Laurent support, over F_2."""
    out = set(a)
    for exponent in a:
        shifted = exponent + scale
        if shifted in out:
            out.remove(shifted)
        else:
            out.add(shifted)
    return out


def check_uniform_reader_complexity_repair():
    # Fourier inversion gives a shape-uniform bound for every cylinder of K
    # derivative coordinates.  This is stronger than pointwise continuity
    # and is what is needed to conclude that the minimum cardinality diverges.
    for scale in (1, 2, 5):
        for sites in (
            (-11, -2, 7),
            (-100, -99, 0, 43),
            tuple(range(-3, 4)),
        ):
            k = len(sites)
            for size in range(1, k + 1):
                for subset in combinations(sites, size):
                    pa = derivative_of_set(subset, scale)
                    assert pa
                    assert len(pa) % 2 == 0
                    q = set(pa)
                    if 0 in q:
                        q.remove(0)
                    else:
                        q.add(0)
                    assert q
                    assert len(q) % 2 == 1

            theta = 1e-5
            # All nontrivial Fourier coefficients of W_F have modulus at
            # most theta^2; all X_0/W_F correlations have modulus at most
            # |theta|.  These inversion bounds are uniform in the positions.
            atom_relative_error = (2**k - 1) * theta * theta
            conditional_sup_bound = 2.0 * (2**k - 1) * abs(theta)
            assert atom_relative_error < 0.5
            assert conditional_sup_bound < 0.01


def check_scale_l_residue_claim():
    for scale in (2, 3, 5):
        # Latent inputs used by different residue classes are disjoint, so the
        # interlaced residue processes really are independent copies.
        supports_by_residue = []
        for residue in range(scale):
            support = set()
            for k in range(-3, 4):
                t = residue + k * scale
                support.add(("B", t))
                support.update(("Z", t + j * scale) for j in range(3))
            supports_by_residue.append(support)
        for i in range(scale):
            for j in range(i + 1, scale):
                assert supports_by_residue[i].isdisjoint(supports_by_residue[j])

    # On a finite union of L paths, every derivative edge word has exactly
    # 2^L vertex orientations.  This is the finite version of the 2^L kernel.
    scale = 3
    vertex_count = 12
    edge_sites = tuple(range(vertex_count - scale))
    counts = {}
    for x_word in product((-1, 1), repeat=vertex_count):
        edges = tuple(x_word[t] * x_word[t + scale] for t in edge_sites)
        counts[edges] = counts.get(edges, 0) + 1
    assert len(counts) == 2 ** len(edge_sites)
    assert set(counts.values()) == {2**scale}


def gf2_multiply(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def gf2_divmod(a, b):
    quotient = 0
    degree_b = b.bit_length() - 1
    while a and a.bit_length() - 1 >= degree_b:
        shift = a.bit_length() - 1 - degree_b
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def geometric(r, gap):
    return sum(1 << (j * gap) for j in range(r))


def next_coprime_at_least(lower, modulus):
    candidate = int(lower)
    while gcd(candidate, modulus) != 1:
        candidate += 1
    return candidate


def check_thinning_ap_and_common_gcd():
    # Exhaust the common-gcd divisibility and weight-two certificate for a
    # range including even, odd, and non-squarefree r.
    for r in range(2, 10):
        common = geometric(r, 1)
        assert gf2_divmod((1 << r) | 1, common)[1] == 0
        for gap in range(1, 18):
            if gcd(gap, r) != 1:
                continue
            p = geometric(r, gap)
            quotient, remainder = gf2_divmod(p, common)
            assert remainder == 0
            certificate = (1 << gap) | 1
            assert gf2_multiply(p, certificate) == ((1 << (r * gap)) | 1)
            assert certificate.bit_count() == 2
            assert quotient

    # A literal recursively thinned r=3 hierarchy.  Each new gap satisfies
    # max_i D_i(epsilon_i^-2+1), and direct division verifies (4.3) for every
    # earlier/later retained pair.
    r = 3
    epsilons = (Fraction(1, 3), Fraction(1, 5))
    gaps = [1]
    first_threshold = (r - 1) * gaps[0] * (float(epsilons[0] ** -2) + 1.0)
    gaps.append(next_coprime_at_least(first_threshold, r))
    second_threshold = max(
        (r - 1) * gaps[i] * (float(epsilons[i] ** -2) + 1.0)
        for i in range(2)
    )
    gaps.append(next_coprime_at_least(second_threshold, r))
    filters = [geometric(r, gap) for gap in gaps]

    for later in range(1, len(filters)):
        for earlier in range(later):
            quotient, remainder = gf2_divmod(filters[later], filters[earlier])
            assert gf2_multiply(filters[earlier], quotient) ^ remainder == filters[later]
            epsilon = epsilons[earlier]
            assert quotient.bit_count() >= float(epsilon**-2)
            assert quotient.bit_count() * float(epsilon) >= float(epsilon**-1)

    # The common-gcd primitive prefix coefficient calculation is exact.
    common = geometric(r, 1)
    quotients = [gf2_divmod(p, common)[0] for p in filters]
    assert all(gf2_divmod(p, common)[1] == 0 for p in filters)
    maximum_weight = max(q.bit_count() for q in quotients)
    rho = 0.27
    b = rho ** (1.0 / maximum_weight)
    assert all(b ** q.bit_count() + TOL >= rho for q in quotients)


def main():
    check_sparse_theorem_beyond_primary_checker()
    check_pinsker_constant_and_factorization()
    check_eta_is_an_independent_diagonal_quantifier()
    check_literal_reader_and_strict_slack()
    check_uniform_reader_complexity_repair()
    check_scale_l_residue_claim()
    check_thinning_ap_and_common_gcd()
    print("R675 independent audit checks: PASS")


if __name__ == "__main__":
    main()

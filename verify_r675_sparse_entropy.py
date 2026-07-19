#!/usr/bin/env python3
"""Finite regressions for R675 sparse entropy stability.

These checks are evidence, not a proof.  They exercise arbitrary signed
coordinate sets in stationary Markov laws, the finite-cylinder reader
estimate, a parity-reader complexity stress, and hierarchical Laurent
quotient overshoot with bounded same-row binomial certificates.
"""

from itertools import product
from math import ceil, gcd, log, log2, prod, sqrt


TOL = 2e-11


def h2(p):
    if p in (0.0, 1.0):
        return 0.0
    return -p * log2(p) - (1.0 - p) * log2(1.0 - p)


def entropy(law):
    return -sum(p * log2(p) for p in law.values() if p)


def stationary_markov_law(sites, p_plus, eigenvalue):
    """Joint law on arbitrary integer sites of a stationary two-state chain.

    The transition kernel is Pi + lambda (I-Pi), so its gap-d kernel is
    Pi + lambda**d (I-Pi).  Words are tuples of signs in sorted-site order.
    """
    sites = tuple(sorted(sites))
    if not sites:
        return {(): 1.0}

    def marginal(x):
        return p_plus if x == 1 else 1.0 - p_plus

    def transition(x, y, gap):
        py = marginal(y)
        return py + eigenvalue ** gap * ((1.0 if x == y else 0.0) - py)

    law = {}
    for word in product((-1, 1), repeat=len(sites)):
        prob = marginal(word[0])
        for i in range(1, len(sites)):
            prob *= transition(word[i - 1], word[i], sites[i] - sites[i - 1])
        law[word] = prob
    assert abs(sum(law.values()) - 1.0) < TOL
    assert min(law.values()) >= -TOL
    return law


def product_law(sites, p_plus):
    sites = tuple(sorted(sites))
    law = {}
    for word in product((-1, 1), repeat=len(sites)):
        law[word] = product_probability(word, p_plus)
    return law


def product_probability(word, p_plus):
    ans = 1.0
    for x in word:
        ans *= p_plus if x == 1 else 1.0 - p_plus
    return ans


def kl_bits(law, reference):
    ans = 0.0
    for word, p in law.items():
        if p:
            ans += p * log2(p / reference[word])
    return ans


def markov_entropy_rate(p_plus, eigenvalue):
    def row_entropy(x):
        p_y_plus = p_plus + eigenvalue * (
            (1.0 if x == 1 else 0.0) - p_plus
        )
        return h2(p_y_plus)

    return p_plus * row_entropy(1) + (1.0 - p_plus) * row_entropy(-1)


def expectation_on_sites(law, sites, fn):
    sites = tuple(sorted(sites))
    return sum(prob * fn(dict(zip(sites, word))) for word, prob in law.items())


def check_sparse_kl_chain_rule():
    """Check D(W_A||pi^A) <= (|A|-1) epsilon on signed sparse A."""
    examples = [
        (-0.30, 0.12, (-19, -4, 0, 7, 31)),
        (0.20, 0.35, (-11, -10, 3, 18)),
        (0.00, 0.73, (-40, -3, 2, 99)),
        (-0.44, 0.08, (-7, 0)),
    ]
    for bias, lam, sites in examples:
        p_plus = (1.0 + bias) / 2.0
        law = stationary_markov_law(sites, p_plus, lam)
        iid = product_law(sites, p_plus)
        deficit = h2(p_plus) - markov_entropy_rate(p_plus, lam)
        divergence = kl_bits(law, iid)
        assert divergence <= (len(sites) - 1) * deficit + TOL, (
            bias, lam, sites, divergence, deficit
        )

        # Consecutive coordinates attain the strengthened constant exactly
        # for every stationary first-order Markov chain.
        consecutive = tuple(range(-3, 5))
        block = stationary_markov_law(consecutive, p_plus, lam)
        block_iid = product_law(consecutive, p_plus)
        block_divergence = kl_bits(block, block_iid)
        assert abs(block_divergence - (len(consecutive) - 1) * deficit) < TOL

    # Span can be arbitrarily worse than cardinality.  The actual dependence
    # of a primitive chain also decays as the holes grow.
    p_plus, lam = 0.5, 0.41
    deficit = 1.0 - markov_entropy_rate(p_plus, lam)
    sites = (-1000, 0, 1000)
    divergence = kl_bits(
        stationary_markov_law(sites, p_plus, lam), product_law(sites, p_plus)
    )
    assert divergence <= 2.0 * deficit + TOL
    assert 2.0 * deficit < (sites[-1] - sites[0] + 1) * deficit


def conditional_table(p_plus, lam, source_sites, f_sites, h_fn):
    all_sites = tuple(sorted(set(source_sites) | set(f_sites)))
    law = stationary_markov_law(all_sites, p_plus, lam)
    numer = {}
    denom = {}
    for word, prob in law.items():
        vals = dict(zip(all_sites, word))
        key = tuple(vals[t] for t in f_sites)
        numer[key] = numer.get(key, 0.0) + prob * h_fn(vals)
        denom[key] = denom.get(key, 0.0) + prob
    return {key: numer[key] / denom[key] for key in denom}


def check_reader_bound():
    """Check the R675 cylinder/Pinsker estimate with negative one-site mean."""
    p_plus, lam = 0.35, 0.12
    bias = 2.0 * p_plus - 1.0
    source_sites = (-5, -1, 2, 8)
    f_sites = (-1, 2)
    a_sites = (-9, -1, 4, 11)

    def h_fn(vals):
        parity = vals[-5] * vals[-1] * vals[2] * vals[8]
        return 0.45 * parity + 0.25 * vals[-5] - 0.15 * vals[-1] * vals[2]

    table = conditional_table(p_plus, lam, source_sites, f_sites, h_fn)

    def g_fn(vals):
        return table[tuple(vals[t] for t in f_sites)]

    error_sites = tuple(sorted(set(source_sites) | set(f_sites)))
    eta = expectation_on_sites(
        stationary_markov_law(error_sites, p_plus, lam),
        error_sites,
        lambda vals: abs(h_fn(vals) - g_fn(vals)),
    )

    lhs_sites = tuple(sorted(set(source_sites) | set(a_sites)))
    lhs = expectation_on_sites(
        stationary_markov_law(lhs_sites, p_plus, lam),
        lhs_sites,
        lambda vals: h_fn(vals) * prod(vals[t] for t in a_sites),
    )

    inside = tuple(t for t in a_sites if t in set(f_sites))
    beta = 0.0
    for word, prob in product_law(f_sites, p_plus).items():
        vals = dict(zip(f_sites, word))
        beta += prob * g_fn(vals) * prod(vals[t] for t in inside)
    beta = abs(beta)

    # Also verify the exact iid factorization before taking absolute values.
    union = tuple(sorted(set(a_sites) | set(f_sites)))
    iid_full = expectation_on_sites(
        product_law(union, p_plus),
        union,
        lambda vals: g_fn(vals) * prod(vals[t] for t in a_sites),
    )
    iid_inside = expectation_on_sites(
        product_law(f_sites, p_plus),
        f_sites,
        lambda vals: g_fn(vals) * prod(vals[t] for t in inside),
    )
    assert abs(iid_full - iid_inside * bias ** len(set(a_sites) - set(f_sites))) < TOL

    deficit = h2(p_plus) - markov_entropy_rate(p_plus, lam)
    # D is measured in bits, hence the conversion factor ln(2).
    pinsker = sqrt(2.0 * log(2.0) * (len(union) - 1) * deficit)
    rhs = eta + beta * abs(bias) ** len(set(a_sites) - set(f_sites)) + pinsker
    assert abs(lhs) <= min(1.0, rhs) + TOL, (lhs, eta, beta, pinsker, rhs)


def check_parity_reader_complexity():
    """A moving iid parity reader needs every one of its target sites."""
    target = tuple(range(7))
    for omitted in target:
        f_sites = tuple(t for t in target if t != omitted)
        conditional = {}
        for f_word in product((-1, 1), repeat=len(f_sites)):
            total = 0.0
            for missing in (-1, 1):
                vals = dict(zip(f_sites, f_word))
                vals[omitted] = missing
                total += 0.5 * prod(vals[t] for t in target)
            conditional[f_word] = total
        assert all(abs(value) < TOL for value in conditional.values())

    # Product with an independent primitive binary Markov coordinate gives a
    # primitive four-symbol process of exactly this entropy-rate deficit.
    for flip in (0.35, 0.42, 0.46, 0.48):
        deficit = 1.0 - h2(flip)
        reader_size = ceil(deficit ** -2)
        assert reader_size * deficit >= deficit ** -1
        one_site_entropy = 2.0
        entropy_rate = 1.0 + h2(flip)
        assert abs(one_site_entropy - entropy_rate - deficit) < TOL


def literal_reader_truth_table():
    words = tuple(product((-1, 1), repeat=3))
    values = (1, 1, -1, 1, -1, -1, -1, 1)
    return dict(zip(words, values))


def check_literal_derivative_reader_stress():
    """Check the finite identities behind the literal P=1+u^L stress."""
    table = literal_reader_truth_table()
    assert sum(table.values()) == 0

    def f(z, t):
        return table[(z[t], z[t + 1], z[t + 2])]

    moments = {}
    for offsets in ((0, 1), (0, 2), (0, 1, 2)):
        last = max(offsets) + 2
        total = 0.0
        for word in product((-1, 1), repeat=last + 1):
            z = dict(enumerate(word))
            total += prod(f(z, t) for t in offsets) / 2 ** (last + 1)
        moments[offsets] = total
    assert abs(moments[(0, 1)] - 0.25) < TOL
    assert abs(moments[(0, 2)] + 0.25) < TOL
    assert abs(moments[(0, 1, 2)] - 0.25) < TOL

    # Finite-block data processing: X_t=B_t F_t has divergence from fair iid
    # no larger than the divergence of the biased iid B block.
    for theta in (-0.45, -0.20, 0.15, 0.40):
        for n in range(1, 7):
            x_law = {}
            for x_word in product((-1, 1), repeat=n):
                probability = 0.0
                for z_word in product((-1, 1), repeat=n + 2):
                    z = dict(enumerate(z_word))
                    conditional = 1.0
                    for t, x in enumerate(x_word):
                        conditional *= (1.0 + theta * x * f(z, t)) / 2.0
                    probability += conditional / 2 ** (n + 2)
                x_law[x_word] = probability
            assert abs(sum(x_law.values()) - 1.0) < TOL
            assert entropy(x_law) + TOL >= n * h2((1.0 + theta) / 2.0)

        syndrome_bias = theta * theta * moments[(0, 1)]
        assert abs(syndrome_bias - theta * theta / 4.0) < TOL
        triple_x = theta ** 3 * moments[(0, 1, 2)]
        assert abs(triple_x - theta ** 3 / 4.0) < TOL
        slack_upper = (
            h2((1.0 + syndrome_bias) / 2.0)
            - h2((1.0 + theta) / 2.0)
        )
        assert slack_upper >= -TOL

    # The derivative determines relative signs.  The empirical odd triple of
    # these relative signs is X_0 times the physical odd triple.
    for x_word in product((-1, 1), repeat=8):
        w = tuple(x_word[t] * x_word[t + 1] for t in range(7))
        y = [1]
        for edge in w:
            y.append(y[-1] * edge)
        assert all(y[t] == x_word[0] * x_word[t] for t in range(8))
        for t in range(6):
            assert (
                y[t] * y[t + 1] * y[t + 2]
                == x_word[0] * x_word[t] * x_word[t + 1] * x_word[t + 2]
            )

    # At theta=0, iid vertex signs leave the global derivative orientation
    # exactly fair on every finite edge cylinder.
    counts = {}
    signed_counts = {}
    for x_word in product((-1, 1), repeat=9):
        w = tuple(x_word[t] * x_word[t + 1] for t in range(8))
        counts[w] = counts.get(w, 0) + 1
        signed_counts[w] = signed_counts.get(w, 0) + x_word[0]
    assert all(count == 2 for count in counts.values())
    assert all(value == 0 for value in signed_counts.values())


def gf2_mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def gf2_divmod(a, b):
    assert b
    q = 0
    db = b.bit_length() - 1
    while a and a.bit_length() - 1 >= db:
        shift = a.bit_length() - 1 - db
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def geometric_filter(r, gap):
    return sum(1 << (j * gap) for j in range(r))


def check_hierarchical_quotient_stress():
    """Cross quotients overshoot while every same-row certificate has weight 2."""
    r = 3
    gaps = (1, 37, 4811)
    artificial_slacks = (1.0 / 4.0, 1.0 / 8.0)
    filters = tuple(geometric_filter(r, gap) for gap in gaps)

    for gap, p in zip(gaps, filters):
        assert gcd(gap, r) == 1
        certificate = 1 | (1 << gap)
        assert gf2_mul(p, certificate) == (1 | (1 << (r * gap)))
        assert certificate.bit_count() == 2

    for j, slack in enumerate(artificial_slacks):
        for m in range(j + 1, len(filters)):
            quotient, remainder = gf2_divmod(filters[m], filters[j])
            assert gf2_mul(filters[j], quotient) ^ remainder == filters[m]
            # This finite hierarchy has already jumped over the useful window
            # wt(A) << 1/epsilon at every later row.
            assert quotient.bit_count() * slack > 1.0 / slack, (
                j, m, quotient.bit_count(), slack
            )

    # Since gcd(gap,r)=1, the fixed filter g_r(u) divides every g_r(u^gap).
    # Its primitive iid-syndrome compiler realizes every finite prefix at
    # bias at least rho by moving b toward one with the largest quotient.
    common = geometric_filter(r, 1)
    quotients = []
    for p in filters:
        quotient, remainder = gf2_divmod(p, common)
        assert remainder == 0
        quotients.append(quotient)
    largest_weight = max(q.bit_count() for q in quotients)
    rho = 0.30
    b = rho ** (1.0 / largest_weight)
    assert 0.0 < b < 1.0
    for quotient in quotients:
        coefficient = b ** quotient.bit_count()
        assert coefficient + TOL >= rho
        slack = h2((1.0 + coefficient) / 2.0) - h2((1.0 + b) / 2.0)
        assert slack >= -TOL


def main():
    check_sparse_kl_chain_rule()
    check_reader_bound()
    check_parity_reader_complexity()
    check_literal_derivative_reader_stress()
    check_hierarchical_quotient_stress()
    print("R675 sparse entropy stability checks: PASS")


if __name__ == "__main__":
    main()

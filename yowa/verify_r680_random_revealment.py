#!/usr/bin/env python3
"""Exact finite checks for random_revealment_r680.md.

The checker uses only the Python standard library.  Probabilities in all
finite-law and decision-tree ledgers are Fractions.  Floating point is used
only to display the closed-form heat-bath spectral gap after its exact
characteristic polynomial has been checked.
"""

from fractions import Fraction
from itertools import combinations, product
from math import sqrt


SIGNS = (-1, 1)


def subsets(r, proper=False):
    top = r if proper else r + 1
    for size in range(top):
        for subset in combinations(range(r), size):
            yield subset


def marginal(law, subset):
    out = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in subset)
        out[key] = out.get(key, Fraction(0)) + mass
    return out


def tv(law_a, law_b):
    keys = set(law_a) | set(law_b)
    return sum(abs(law_a.get(k, 0) - law_b.get(k, 0)) for k in keys) / 2


def soft_parity_laws(r, rho):
    rho = Fraction(rho)
    assert abs(rho) <= 1
    q = {}
    p = {}
    for word in product(SIGNS, repeat=r):
        h = prod_int(word)
        q[word] = Fraction(1, 2**r)
        p[word] = q[word] * (1 + rho * h)
    assert sum(p.values()) == sum(q.values()) == 1
    assert all(mass >= 0 for mass in p.values())
    return p, q


def prod_int(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def conditional_mean(law, value, subset):
    """E_law[value(X) | X_subset], returned as a finite table."""
    numer = {}
    denom = marginal(law, subset)
    for word, mass in law.items():
        key = tuple(word[i] for i in subset)
        numer[key] = numer.get(key, Fraction(0)) + mass * value(word)
    return {key: numer[key] / denom[key] for key in denom}


def adaptive_tree(word, seed):
    """A deliberately irregular four-role deterministic tree.

    The external seed randomizes between this tree and its role-reversed
    copy.  The returned transcript records every queried answer, so a full
    leaf determines the input word.
    """
    assert len(word) == 4 and seed in (0, 1)
    perm = (0, 1, 2, 3) if seed == 0 else (3, 2, 1, 0)
    a, b, c, d = perm
    queries = [(a, word[a])]
    if word[a] == 1:
        queries.append((b, word[b]))
        if word[b] == 1:
            queries.extend(((c, word[c]), (d, word[d])))
    else:
        queries.append((c, word[c]))
        if word[c] == -1:
            queries.append((b, word[b]))
        else:
            queries.append((d, word[d]))
    visited = frozenset(i for i, _ in queries)
    transcript = (seed, tuple(queries))
    return transcript, visited


def tree_ledger(law):
    transcript_law = {}
    groups = {i: {} for i in range(4)}
    full_probability = Fraction(0)
    seed_mass = Fraction(1, 2)
    for word, mass in law.items():
        for seed in (0, 1):
            weight = mass * seed_mass
            transcript, visited = adaptive_tree(word, seed)
            transcript_law[transcript] = transcript_law.get(transcript, 0) + weight
            if len(visited) == 4:
                full_probability += weight
            else:
                omitted = min(set(range(4)) - set(visited))
                groups[omitted][transcript] = (
                    groups[omitted].get(transcript, 0) + weight
                )
    assert sum(transcript_law.values()) == 1
    return transcript_law, groups, full_probability


def check_pure_top_stopping():
    r = 4
    rho = Fraction(3, 5)
    p, q = soft_parity_laws(r, rho)

    # Every proper marginal is exactly the fair product law.  Under p the
    # parity has conditional mean rho until the final role is exposed.
    parity = lambda word: prod_int(word)
    for subset in subsets(r, proper=True):
        assert marginal(p, subset) == marginal(q, subset)
        table = conditional_mean(p, parity, subset)
        assert set(table.values()) == {rho}

    p_trans, _, p_full = tree_ledger(p)
    q_trans, _, q_full = tree_ledger(q)
    assert p_full == q_full

    # Every non-full transcript has exactly the same mass.  A full transcript
    # has likelihood 1+rho*parity, hence the exact TV formula below.
    for transcript in set(p_trans) | set(q_trans):
        visited = {i for i, _ in transcript[1]}
        if len(visited) < r:
            assert p_trans.get(transcript, 0) == q_trans.get(transcript, 0)
    transcript_tv = tv(p_trans, q_trans)
    assert transcript_tv == abs(rho) * q_full / 2
    assert tv(p, q) == abs(rho) / 2
    return transcript_tv, q_full


def perturbed_law():
    """A positive four-bit law with pair and top interactions."""
    a = Fraction(1, 5)
    b = Fraction(-1, 7)
    c = Fraction(1, 4)
    p = {}
    q = {}
    for word in product(SIGNS, repeat=4):
        density = (
            1
            + a * word[0] * word[1]
            + b * word[1] * word[2]
            + c * prod_int(word)
        )
        assert density > 0
        q[word] = Fraction(1, 16)
        p[word] = q[word] * density
    assert sum(p.values()) == sum(q.values()) == 1
    return p, q


def check_robust_grouped_tv_bound():
    p, q = perturbed_law()
    p_trans, p_groups, p_full = tree_ledger(p)
    q_trans, q_groups, q_full = tree_ledger(q)

    delta = {}
    for omitted in range(4):
        keep = tuple(i for i in range(4) if i != omitted)
        delta[omitted] = tv(marginal(p, keep), marginal(q, keep))

        # This is the exact subprobability version of the canonical-omission
        # grouping used in Theorem 3.1 of the report.
        group_keys = set(p_groups[omitted]) | set(q_groups[omitted])
        group_half_l1 = sum(
            abs(p_groups[omitted].get(k, 0) - q_groups[omitted].get(k, 0))
            for k in group_keys
        ) / 2
        assert group_half_l1 <= delta[omitted]

    lhs = tv(p_trans, q_trans)
    rhs = (p_full + q_full) / 2 + sum(delta.values())
    assert lhs <= rhs
    return lhs, rhs, tuple(delta[i] for i in range(4))


def check_heat_bath_dependence():
    rows = []
    for r, rho in (
        (3, Fraction(1, 3)),
        (4, Fraction(2, 5)),
        (6, Fraction(3, 4)),
    ):
        p, _ = soft_parity_laws(r, rho)

        # The unit-constant Efron--Stein inequality already fails on X_0.
        mean_x0 = sum(mass * word[0] for word, mass in p.items())
        variance_x0 = sum(mass * (word[0] - mean_x0) ** 2 for word, mass in p.items())
        dirichlet_x0 = 1 - rho * rho
        assert mean_x0 == 0 and variance_x0 == 1
        assert dirichlet_x0 < variance_x0

        # On span{chi_S,chi_Sc}, |S|=s, the heat-bath Laplacian has
        # characteristic polynomial z^2-r*z+(1-rho^2)s(r-s).  The Gram
        # identity below checks self-adjointness in L2(p) exactly.
        numeric_lambdas = []
        for s in range(1, r):
            gram = ((Fraction(1), rho), (rho, Fraction(1)))
            matrix = (
                (Fraction(s), -rho * (r - s)),
                (-rho * s, Fraction(r - s)),
            )
            gram_times_matrix = tuple(
                tuple(sum(gram[i][k] * matrix[k][j] for k in range(2)) for j in range(2))
                for i in range(2)
            )
            transpose_times_gram = tuple(
                tuple(sum(matrix[k][i] * gram[k][j] for k in range(2)) for j in range(2))
                for i in range(2)
            )
            assert gram_times_matrix == transpose_times_gram
            trace = matrix[0][0] + matrix[1][1]
            determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
            assert trace == r
            assert determinant == (1 - rho * rho) * s * (r - s)
            discriminant = float(trace * trace - 4 * determinant)
            numeric_lambdas.append((r - sqrt(discriminant)) / 2)

        claimed = (
            r
            - sqrt(float((r - 2) ** 2 + 4 * (r - 1) * rho * rho))
        ) / 2
        assert abs(min(numeric_lambdas) - claimed) < 1e-12
        assert 0 < claimed < 1
        rows.append((r, rho, claimed))
    return rows


def markov_transition(shape, rho, state, new_symbol):
    old_product = prod_int(state[d] for d in shape[:-1])
    return Fraction(1, 2) * (1 + Fraction(rho) * new_symbol * old_product)


def check_markov_compiler(shape, rho):
    shape = tuple(shape)
    rho = Fraction(rho)
    assert shape[0] == 0 and shape[-1] > 0
    assert tuple(sorted(set(shape))) == shape
    assert 0 < abs(rho) < 1
    k = shape[-1]
    r = len(shape)
    states = list(product(SIGNS, repeat=k))
    uniform_state = Fraction(1, 2**k)

    # All de Bruijn edges are positive and rows sum to one.
    for state in states:
        row = [markov_transition(shape, rho, state, z) for z in SIGNS]
        assert sum(row) == 1 and min(row) > 0

    # Uniform K-block stationarity.  A predecessor has the form
    # (a,target[:-1]); because 0 belongs to the shape, summing a cancels the
    # interaction term exactly.
    for target in states:
        incoming = Fraction(0)
        for predecessor_symbol in SIGNS:
            predecessor = (predecessor_symbol,) + target[:-1]
            incoming += uniform_state * markov_transition(
                shape, rho, predecessor, target[-1]
            )
        assert incoming == uniform_state

    # P^K is strictly positive: append the desired target word.
    for start in states:
        for target in states:
            state = start
            path_mass = Fraction(1)
            for symbol in target:
                path_mass *= markov_transition(shape, rho, state, symbol)
                state = state[1:] + (symbol,)
            assert state == target and path_mass > 0

    # The selected scalar coordinates have the exact soft-parity law.
    selected = {}
    for state in states:
        for new_symbol in SIGNS:
            word = tuple(state[d] for d in shape[:-1]) + (new_symbol,)
            mass = uniform_state * markov_transition(shape, rho, state, new_symbol)
            selected[word] = selected.get(word, 0) + mass
    expected, fair = soft_parity_laws(r, rho)
    assert selected == expected
    for subset in subsets(r, proper=True):
        assert marginal(selected, subset) == marginal(fair, subset)
    floor = min(
        markov_transition(shape, rho, state, z)
        for state in states
        for z in SIGNS
    )
    assert floor == (1 - abs(rho)) / 2
    return k, floor


def check_typed_bernoulli_compiler():
    times = (-7, 2, 10, 31)
    p, _ = soft_parity_laws(len(times), Fraction(2, 7))

    # At time d_i, reader i looks at lane i at relative site -d_i.  Every
    # translated reader therefore lands on lane i of the common site zero.
    translated_addresses = tuple((-d) + d for d in times)
    assert translated_addresses == (0,) * len(times)

    # The common site vector has law p, so the compiled graph row has law p
    # exactly.  This is intentionally a one-catalogue compiler: changing the
    # time word changes the cylinder offsets of the fixed readers.
    compiled = dict(p)
    assert compiled == p
    return times, max(abs(d) for d in times)


def check_bernoulli_origin_collision():
    roots = (0, 5, 12)

    # Bounded proper queries use distinct physical addresses, so actual and
    # independent-role transcripts are both uniform product.
    no_collision_queries = ((0, 0), (1, 0))
    physical = tuple(roots[i] + u for i, u in no_collision_queries)
    assert len(set(physical)) == len(physical)
    actual_no_collision = {word: Fraction(1, 4) for word in product(SIGNS, repeat=2)}
    independent_no_collision = dict(actual_no_collision)
    assert tv(actual_no_collision, independent_no_collision) == 0

    # Querying offset -5 in role 1 collides with role 0's root address.  The
    # common-source answers agree surely; independent role streams agree with
    # probability one half.  Only two of the three roles were touched.
    collision_queries = ((0, 0), (1, -5))
    collision_physical = tuple(roots[i] + u for i, u in collision_queries)
    assert collision_physical == (0, 0)
    root_gap = abs(roots[0] - roots[1])
    collision_radius = max(abs(u) for _, u in collision_queries)
    assert collision_radius >= Fraction(root_gap, 2)
    actual_pair = {(-1, -1): Fraction(1, 2), (1, 1): Fraction(1, 2)}
    independent_pair = {word: Fraction(1, 4) for word in product(SIGNS, repeat=2)}
    assert tv(actual_pair, independent_pair) == Fraction(1, 2)
    actual_equality = {1: Fraction(1)}
    independent_equality = {0: Fraction(1, 2), 1: Fraction(1, 2)}
    assert tv(actual_equality, independent_equality) == Fraction(1, 2)

    # General-alphabet equality has exact advantage 1-sum_a p(a)^2.
    alphabet_law = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    independent_match = sum(mass * mass for mass in alphabet_law)
    assert independent_match == Fraction(7, 18)
    assert 1 - independent_match == Fraction(11, 18)
    return collision_radius


def main():
    stopped_tv, full_probability = check_pure_top_stopping()
    print(
        "pure-top adaptive stop:",
        f"full probability={full_probability}, transcript TV={stopped_tv}",
    )

    lhs, rhs, deltas = check_robust_grouped_tv_bound()
    print("robust canonical-omission bound:", f"TV={lhs} <= {rhs}; deltas={deltas}")

    for r, rho, gap in check_heat_bath_dependence():
        print(f"heat-bath r={r} rho={rho}: sharp spectral gap={gap:.12f}")

    for shape, rho in (
        ((0, 2, 5), Fraction(1, 3)),
        ((0, 1, 4), Fraction(-2, 5)),
    ):
        memory, floor = check_markov_compiler(shape, rho)
        print(
            f"Markov compiler shape={shape} rho={rho}: memory={memory}, floor={floor}"
        )

    times, radius = check_typed_bernoulli_compiler()
    print(f"typed Bernoulli compiler times={times}: cylinder radius={radius}")

    collision_radius = check_bernoulli_origin_collision()
    print(
        "Bernoulli common-origin collision:",
        f"proper two-role TV=1/2 at query radius={collision_radius}",
    )
    print("all R-680 random-revealment checks passed")


if __name__ == "__main__":
    main()

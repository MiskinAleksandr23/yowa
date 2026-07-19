#!/usr/bin/env python3
"""Finite exact checks for R-577 (ordered information flow).

The calculations use rational probabilities wherever possible.  Floating
point is used only for Shannon entropies/logarithms.
"""

from fractions import Fraction
from itertools import combinations, product
from math import log


def entropy(dist):
    return -sum(float(p) * log(float(p)) for p in dist.values() if p)


def marginal(dist, coords):
    coords = tuple(coords)
    out = {}
    for word, p in dist.items():
        key = tuple(word[i] for i in coords)
        out[key] = out.get(key, Fraction(0)) + p
    return out


def h_of(dist, coords):
    return entropy(marginal(dist, coords))


def conditional_mi(dist, a, b, c):
    a, b, c = set(a), set(b), set(c)
    return (
        h_of(dist, sorted(a | c))
        + h_of(dist, sorted(b | c))
        - h_of(dist, sorted(c))
        - h_of(dist, sorted(a | b | c))
    )


def noisy_parity_dist(r, rho):
    ans = {}
    for word in product((0, 1), repeat=r):
        sign = 1 if sum(word) % 2 == 0 else -1
        ans[word] = (Fraction(1) + rho * sign) / (2**r)
    assert sum(ans.values()) == 1
    return ans


def uniform_dist(k):
    return {word: Fraction(1, 2**k) for word in product((0, 1), repeat=k)}


def check_pure_top_information():
    rho = Fraction(1, 2)
    for r in range(3, 7):
        dist = noisy_parity_dist(r, rho)
        full_h = entropy(dist)
        delta = r * log(2) - full_h

        # Every proper marginal is exactly fair product.
        for size in range(r):
            for coords in combinations(range(r), size):
                assert marginal(dist, coords) == uniform_dist(size)

        # Every ordered cut carries exactly the same mutual information.
        for j in range(1, r):
            got = conditional_mi(dist, range(j), range(j, r), ())
            assert abs(got - delta) < 1e-12

        # Any two roles carry Delta after conditioning on all other roles,
        # although their unconditional mutual information is zero.
        for i, j in combinations(range(r), 2):
            rest = set(range(r)) - {i, j}
            got = conditional_mi(dist, (i,), (j,), rest)
            bare = conditional_mi(dist, (i,), (j,), ())
            assert abs(got - delta) < 1e-12
            assert abs(bare) < 1e-12

        # The all-zero rectangle across each cut has covariance rho/2^r.
        all_zero = (0,) * r
        for j in range(1, r):
            p_both = dist[all_zero]
            p_left = marginal(dist, range(j))[(0,) * j]
            p_right = marginal(dist, range(j, r))[(0,) * (r - j)]
            assert p_both - p_left * p_right == rho / (2**r)


def check_conditional_information_nonmonotonicity():
    # X,Y are independent fair bits and Z=X xor Y.  Conditioning on Z
    # creates one bit of X--Y dependence.
    xyz = {}
    xyzw = {}
    for x, y in product((0, 1), repeat=2):
        z = x ^ y
        xyz[(x, y, z)] = Fraction(1, 4)
        # Adding W=X to the conditioning algebra destroys that dependence.
        xyzw[(x, y, z, x)] = Fraction(1, 4)
    assert abs(conditional_mi(xyz, (0,), (1,), ()) - 0.0) < 1e-12
    assert abs(conditional_mi(xyz, (0,), (1,), (2,)) - log(2)) < 1e-12
    assert abs(conditional_mi(xyzw, (0,), (1,), (2, 3)) - 0.0) < 1e-12


def recurrence_transition(shape, rho):
    """Transition matrix for xor_(s in shape) X_(t+s)=E_t.

    The shape must contain 0 and D=max(shape).  States are D consecutive
    bits.  P(E=0)=(1+rho)/2.
    """
    shape = tuple(sorted(shape))
    assert shape[0] == 0
    d = shape[-1]
    states = list(product((0, 1), repeat=d))
    p_e = {0: (1 + rho) / 2, 1: (1 - rho) / 2}
    matrix = {}
    for state in states:
        row = {}
        lower_parity = 0
        for s in shape[:-1]:
            lower_parity ^= state[s]
        for e in (0, 1):
            nxt = lower_parity ^ e
            target = state[1:] + (nxt,)
            row[target] = row.get(target, Fraction(0)) + p_e[e]
        assert sum(row.values()) == 1
        matrix[state] = row
    return states, matrix, p_e


def multiply_row(row, matrix):
    ans = {}
    for state, p in row.items():
        for target, q in matrix[state].items():
            ans[target] = ans.get(target, Fraction(0)) + p * q
    return ans


def check_stationary_recurrence():
    # An AP shape with large adjacent gaps relative to its alphabet: the
    # checker uses L=2, while the proof permits arbitrary L.
    r, gap = 4, 2
    shape = tuple(j * gap for j in range(r))
    d = shape[-1]
    rho = Fraction(1, 2)
    states, matrix, p_e = recurrence_transition(shape, rho)

    # The transition is doubly stochastic, so the D-block state is uniform.
    for target in states:
        assert sum(matrix[source].get(target, 0) for source in states) == 1

    # In D steps every target is reachable.  This is an exact Doeblin
    # minorization: P^D(x,y) >= min_e P(E=e)^D.
    min_path = min(p_e.values()) ** d
    for source in states:
        row = {source: Fraction(1)}
        for _ in range(d):
            row = multiply_row(row, matrix)
        assert set(row) == set(states)
        assert min(row.values()) >= min_path

    # Under the uniform state and one independent innovation, X_shape has
    # the soft pure-parity law.
    local = {}
    state_mass = Fraction(1, len(states))
    for state in states:
        lower = tuple(state[s] for s in shape[:-1])
        lower_parity = sum(lower) % 2
        for e in (0, 1):
            endpoint = lower_parity ^ e
            word = lower + (endpoint,)
            local[word] = local.get(word, Fraction(0)) + state_mass * p_e[e]
    assert local == noisy_parity_dist(r, rho)

    # The map (initial D-block, N innovations) -> length-(D+N) X-block is
    # bijective, and every translated parity syndrome recovers its innovation.
    n = 4
    images = set()
    for initial in states:
        for noises in product((0, 1), repeat=n):
            word = list(initial)
            for t, e in enumerate(noises):
                lower_parity = 0
                for s in shape[:-1]:
                    lower_parity ^= word[t + s]
                word.append(lower_parity ^ e)
            word = tuple(word)
            recovered = []
            for t in range(n):
                syndrome = 0
                for s in shape:
                    syndrome ^= word[t + s]
                recovered.append(syndrome)
            assert tuple(recovered) == noises
            images.add(word)
    assert len(images) == 2 ** (d + n)

    # Exact entropy ledger for N translated constraints.  It is stronger
    # than the generic weighted-Shearer bound and is attained by this model.
    noise_h = entropy(p_e)
    top_deficit = log(2) - noise_h
    block_h = d * log(2) + n * noise_h
    exact_rank_rhs = (d + n) * log(2) - n * top_deficit
    shearer_rhs = (d + n) * log(2) - n * top_deficit / r
    assert abs(block_h - exact_rank_rhs) < 1e-12
    assert block_h <= shearer_rhs + 1e-12


def main():
    check_pure_top_information()
    check_conditional_information_nonmonotonicity()
    check_stationary_recurrence()
    print("R-577 ordered-information-flow checks: PASS")


if __name__ == "__main__":
    main()

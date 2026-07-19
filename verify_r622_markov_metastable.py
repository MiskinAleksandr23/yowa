#!/usr/bin/env python3
"""Exact finite checks for R-622.

The checker uses rational arithmetic for canonical Markov compressions,
Bernoulli de Bruijn transients/conductance, and the R-618 remote-spike
recurrence.  The latter's Walsh action is a weighted permutation, so its
near-unit Perron--Frobenius modes are certified combinatorially rather than
by floating-point eigensolvers.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb


Matrix = list[list[Fraction]]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    rows, mid, cols = len(a), len(b), len(b[0])
    assert len(a[0]) == mid
    out = [[Fraction(0) for _ in range(cols)] for _ in range(rows)]
    for i in range(rows):
        for k in range(mid):
            if not a[i][k]:
                continue
            for j in range(cols):
                if b[k][j]:
                    out[i][j] += a[i][k] * b[k][j]
    return out


def eye(n: int) -> Matrix:
    return [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]


def matpow(a: Matrix, n: int) -> Matrix:
    out = eye(len(a))
    base = a
    while n:
        if n & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        n //= 2
    return out


def bernoulli_block_chain(k: int) -> tuple[tuple[tuple[int, ...], ...], Matrix]:
    states = tuple(product((-1, 1), repeat=k))
    index = {state: i for i, state in enumerate(states)}
    p = [[Fraction(0) for _ in states] for _ in states]
    for i, state in enumerate(states):
        for bit in (-1, 1):
            p[i][index[state[1:] + (bit,)]] += Fraction(1, 2)
    return states, p


def check_bernoulli_transient_and_conductance() -> None:
    for k in (1, 2, 3, 4, 5, 7):
        states, p = bernoulli_block_chain(k)
        projection = [[Fraction(1, len(states)) for _ in states] for _ in states]
        assert matpow(p, k) == projection
        if k > 1:
            assert matpow(p, k - 1) != projection

        if k % 2:
            m = (k - 1) // 2
            in_a = [sum(state) > 0 for state in states]
            pi = Fraction(1, len(states))
            mass_a = sum(pi for flag in in_a if flag)
            assert mass_a == Fraction(1, 2)
            flow = Fraction(0)
            for i, flag in enumerate(in_a):
                if flag:
                    flow += pi * sum(p[i][j] for j, flag_j in enumerate(in_a) if not flag_j)
            conductance = flow / mass_a
            exact = Fraction(comb(k, m), 2**k) * Fraction(m + 1, k)
            assert conductance == exact


def recurrence_word_probability(word: tuple[int, ...], rho: Fraction) -> Fraction:
    """Stationary word law for the N=1 recurrence X_{t+2}~X_t X_{t+1}."""
    if len(word) <= 2:
        return Fraction(1, 2 ** len(word))
    ans = Fraction(1, 4)
    for t in range(len(word) - 2):
        ans *= (1 + rho * word[t + 2] * word[t] * word[t + 1]) / 2
    return ans


def block_distribution(length: int, rho: Fraction) -> dict[tuple[int, ...], Fraction]:
    return {
        word: recurrence_word_probability(word, rho)
        for word in product((-1, 1), repeat=length)
    }


def canonical_transition(k: int, rho: Fraction) -> tuple[
    tuple[tuple[int, ...], ...], dict[tuple[int, ...], Fraction], Matrix
]:
    pk = block_distribution(k, rho)
    pk1 = block_distribution(k + 1, rho)
    states = tuple(word for word, mass in pk.items() if mass)
    index = {state: i for i, state in enumerate(states)}
    p = [[Fraction(0) for _ in states] for _ in states]
    for i, state in enumerate(states):
        for bit in (-1, 1):
            nxt = state[1:] + (bit,)
            p[i][index[nxt]] = pk1[state + (bit,)] / pk[state]
    return states, pk, p


def check_canonical_compression() -> None:
    rho = Fraction(1, 3)
    for k in (1, 2, 3):
        states_k, pk, p_k = canonical_transition(k, rho)
        states_l, pl, p_l = canonical_transition(k + 1, rho)
        index_k = {state: i for i, state in enumerate(states_k)}
        index_l = {state: i for i, state in enumerate(states_l)}

        # Kernel of J* P_{K+1} J, where J reads the last K symbols.
        compressed = [[Fraction(0) for _ in states_k] for _ in states_k]
        for s in states_k:
            i = index_k[s]
            for first in (-1, 1):
                long_state = (first,) + s
                weight = pl[long_state] / pk[s]
                row = p_l[index_l[long_state]]
                for j_long, prob in enumerate(row):
                    if prob:
                        target_suffix = states_l[j_long][1:]
                        compressed[i][index_k[target_suffix]] += weight * prob
        assert compressed == p_k


def walsh_step(mask: int, n: int) -> tuple[int, int]:
    """P chi_mask = rho^weighted chi_newmask for the 2N-register chain."""
    top = 2 * n - 1
    weighted = (mask >> top) & 1
    without_top = mask & ((1 << top) - 1)
    new_mask = without_top << 1
    if weighted:
        new_mask ^= 1
        new_mask ^= 1 << n
    return new_mask, weighted


def check_walsh_cycles() -> None:
    for n in range(1, 7):
        total = 1 << (2 * n)
        seen: set[int] = set()
        minimum = None
        for start in range(total):
            if start in seen:
                continue
            orbit = []
            weights = 0
            current = start
            while current not in orbit:
                orbit.append(current)
                seen.add(current)
                current, weighted = walsh_step(current, n)
                weights += weighted
            assert current == start  # the subset map is a permutation
            if start:
                density = Fraction(weights, len(orbit))
                minimum = density if minimum is None else min(minimum, density)
                assert density >= Fraction(2, 3 * n)
        assert minimum == Fraction(2, 3 * n)

        # The local one-letter character is on a 3N-cycle with two rho edges.
        current, weights = 1, 0
        orbit = []
        for _ in range(3 * n):
            assert current not in orbit
            orbit.append(current)
            current, weighted = walsh_step(current, n)
            weights += weighted
        assert current == 1 and weights == 2


def recurrence_transition(state: tuple[int, ...], bit: int, n: int, rho: Fraction) -> Fraction:
    return (1 + rho * bit * state[0] * state[n]) / 2


def check_delayed_top_coefficient() -> None:
    rho = Fraction(2, 5)
    for n in (1, 2, 3):
        states = tuple(product((-1, 1), repeat=2 * n))
        uniform = Fraction(1, len(states))
        moment = Fraction(0)
        for initial in states:
            law: dict[tuple[int, ...], Fraction] = {initial: Fraction(1)}
            for _ in range(2 * n):
                nxt: defaultdict[tuple[int, ...], Fraction] = defaultdict(Fraction)
                for state, mass in law.items():
                    for bit in (-1, 1):
                        nxt[state[1:] + (bit,)] += mass * recurrence_transition(
                            state, bit, n, rho
                        )
                law = dict(nxt)
            for final, probability in law.items():
                # Initial last symbol is X_0 after reanchoring; the final
                # state contains X_1,...,X_{2N}.
                moment += (
                    uniform
                    * probability
                    * initial[-1]
                    * final[n - 1]
                    * final[-1]
                )
        assert moment == rho


def main() -> None:
    check_bernoulli_transient_and_conductance()
    print("PASS Bernoulli block chains: nilpotent spectrum and exact majority conductance")
    check_canonical_compression()
    print("PASS canonical consistency: J* P_(K+1) J = P_K")
    check_walsh_cycles()
    print("PASS remote-spike Walsh cycles: minimum weight density 2/(3N)")
    check_delayed_top_coefficient()
    print("PASS delayed top coefficient: ||P_(2N)^(2N)||_0 >= rho witness")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite certificate for R-712's fixed-AES MDS list bound."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt


AES_MODULUS = 0x11B
L = (0, 1, 2, 4, 8, 16, 32, 64, 128)
EXCEPTIONAL = {
    (0x02, 0),
    (0x03, 0),
    (0x8C, 0),
    (0x8D, 0),
    (0xF6, 0),
    (0xF7, 0),
}


def gf_mul(left: int, right: int) -> int:
    answer = 0
    while right:
        if right & 1:
            answer ^= left
        right >>= 1
        left <<= 1
        if left & 0x100:
            left ^= AES_MODULUS
    return answer


def gf_pow(value: int, exponent: int) -> int:
    answer = 1
    while exponent:
        if exponent & 1:
            answer = gf_mul(answer, value)
        value = gf_mul(value, value)
        exponent >>= 1
    return answer


def gf_inverse(value: int) -> int:
    assert value
    return gf_pow(value, 254)


def parity(value: int) -> int:
    return value.bit_count() & 1


def adjoint_table():
    """adj[c][xi] is M_c^T xi for the bit-dot pairing."""
    table = [[0] * 256 for _ in range(256)]
    for c in range(256):
        columns = tuple(gf_mul(c, 1 << bit) for bit in range(8))
        for xi in range(256):
            image = 0
            for bit, column in enumerate(columns):
                image |= parity(xi & column) << bit
            table[c][xi] = image
    return tuple(tuple(row) for row in table)


def check_field_and_adjoint(adj) -> None:
    assert gf_mul(0x57, 0x83) == 0xC1  # standard AES example
    for value in range(1, 256):
        inverse = gf_inverse(value)
        assert gf_mul(value, inverse) == 1

    # Testing on the eight basis y's proves the bilinear adjoint identity.
    for c in range(256):
        for xi in range(256):
            for bit in range(8):
                y = 1 << bit
                assert parity(adj[c][xi] & y) == parity(xi & gf_mul(c, y))
    assert all(adj[0][xi] == 0 for xi in range(256))
    assert all(adj[1][xi] == xi for xi in range(256))

    # A spanning test of ad_c ad_d=ad_(cd).
    probes = (0, 1, 2, 3, 5, 17, 85, 128, 255)
    for c in range(256):
        for d in probes:
            for xi in L:
                assert adj[c][adj[d][xi]] == adj[gf_mul(c, d)][xi]


def F(adj, slope: int, u: int, v: int) -> int:
    return u ^ adj[slope][u ^ v]


def incidence_counts(adj, slope: int):
    counts = [0] * 256
    for u in L:
        for v in L:
            value = F(adj, slope, u, v)
            for z in L:
                counts[value ^ z] += 1
    # counts[c] counts the pairs for which F_s(u,v) lies in c+L.
    assert sum(counts) == len(L) ** 3
    return tuple(counts)


def exact_incidence_ledger(adj):
    maxima = Counter()
    exceptional_pairs = set()
    all_counts = {}
    for slope in range(2, 256):
        counts = incidence_counts(adj, slope)
        all_counts[slope] = counts
        maximum = max(counts)
        maxima[maximum] += 1
        for translate, count in enumerate(counts):
            if count == 19:
                exceptional_pairs.add((slope, translate))

    assert maxima == Counter({
        9: 66,
        10: 66,
        11: 30,
        12: 50,
        13: 12,
        14: 18,
        15: 6,
        19: 6,
    })
    assert exceptional_pairs == EXCEPTIONAL
    assert all(count <= 15 or (slope, translate) in EXCEPTIONAL
               for slope, counts in all_counts.items()
               for translate, count in enumerate(counts))
    return all_counts


def exceptional_fourth_slope_ledger(adj) -> None:
    global_maximum = 0
    maximizers = []
    for slope, translate in sorted(EXCEPTIONAL):
        assert translate == 0
        first_set = tuple(
            (u, v)
            for u in L
            for v in L
            if F(adj, slope, u, v) in L
        )
        assert len(first_set) == 19
        for fourth_slope in range(2, 256):
            if fourth_slope == slope:
                continue
            counts = [0] * 256
            for u, v in first_set:
                value = F(adj, fourth_slope, u, v)
                for z in L:
                    counts[value ^ z] += 1
            local_maximum = max(counts)
            assert local_maximum <= 12
            if local_maximum > global_maximum:
                global_maximum = local_maximum
                maximizers = []
            if local_maximum == global_maximum:
                maximizers.extend(
                    (slope, fourth_slope, translate2)
                    for translate2, count in enumerate(counts)
                    if count == local_maximum
                )
    assert global_maximum == 12
    assert (0x02, 0x04, 0) in maximizers


def matching_histories(r: int, matching):
    choices = tuple((a, b) for a in range(r) for b in range(r) if a != b)
    histories = []
    for edge_values in product(choices, repeat=r):
        word = [-1] * (2 * r)
        for (x, y), (a, b) in zip(matching, edge_values):
            word[x], word[y] = a, b
        if tuple(word.count(a) for a in range(r)) != (2,) * r:
            histories.append(tuple(word))
    return tuple(histories)


def check_history_and_collision_arithmetic() -> None:
    P = ((0, 1), (2, 3), (4, 5))
    Q = ((1, 2), (3, 4), (5, 0))
    hp = matching_histories(3, P)
    hq = matching_histories(3, Q)
    assert len(hp) == len(hq) == 168

    address_words = {
        tuple(3 * theta[x] + eta[x] for x in range(6))
        for theta in hp
        for eta in hq
    }
    assert len(address_words) == 168**2 == 28224

    theta = (0, 1, 0, 1, 0, 1)
    eta = (1, 0, 1, 0, 1, 0)
    assert theta in hp and eta in hq
    honest_labels = tuple(
        0 if 3 * theta[x] + eta[x] == 0
        else 1 << (3 * theta[x] + eta[x] - 1)
        for x in range(6)
    )
    assert honest_labels == (1, 4, 1, 4, 1, 4)

    collision_bound = 15 * len(address_words)
    assert collision_bound == 423360 < 729**2
    assert isqrt(collision_bound) == 650
    assert Fraction(collision_bound, 729**2) < 1


def check_normalization(adj) -> None:
    # Exact algebra on a broad deterministic grid of slopes and coefficient
    # probes.  The report proves the identity symbolically from composition.
    slope_pairs = ((0, 1), (2, 173), (17, 201), (128, 255))
    probes = (0, 1, 2, 4, 7, 31, 85, 128, 255)
    for s0, s1 in slope_pairs:
        delta = s0 ^ s1
        inverse = gf_inverse(delta)
        for sx in range(256):
            normalized = gf_mul(sx ^ s0, inverse)
            for a in probes:
                for b in probes:
                    a2 = a ^ adj[s0][b]
                    b2 = adj[delta][b]
                    assert a ^ adj[sx][b] == a2 ^ adj[normalized][b2]


def check_nonlinear_firewall(adj) -> None:
    slopes = (0, 1, 2, 3, 4, 5)
    b = 1
    forbidden = {adj[slope][b] for slope in slopes}
    a = next(value for value in range(1, 256) if value not in forbidden)
    dual_word = tuple(a ^ adj[slope][b] for slope in slopes)
    assert all(dual_word)

    # A transposition of symbols 0 and 1 flips the local character xi=1 at
    # exactly those two symbols and preserves the uniform alphabet law.
    def permutation(value: int) -> int:
        return 1 if value == 0 else 0 if value == 1 else value

    correlation_numerator = 0
    for value in range(256):
        original = -1 if parity(value & 1) else 1
        pulled_back = -1 if parity(permutation(value) & 1) else 1
        correlation_numerator += original * pulled_back
    assert Fraction(correlation_numerator, 256) == Fraction(63, 64)


def main() -> None:
    adj = adjoint_table()
    check_field_and_adjoint(adj)
    check_normalization(adj)
    exact_incidence_ledger(adj)
    exceptional_fourth_slope_ledger(adj)
    check_history_and_collision_arithmetic()
    check_nonlinear_firewall(adj)
    print("R712 fixed-AES MDS list-recovery certificate: PASS")
    print("class_cap=15, collision_M2<=423360, exceptional_fourth_cap=12")
    print("nonlinear_coordinate_firewall=63/64")


if __name__ == "__main__":
    main()

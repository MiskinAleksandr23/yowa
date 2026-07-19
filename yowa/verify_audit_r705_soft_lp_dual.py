#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of frozen R-705."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, isqrt
from pathlib import Path
from random import Random


ROOT = Path(__file__).resolve().parent
FROZEN_HASHES = {
    "soft_lp_dual_r705.md":
        "8c2b112beaf1fd08ce92adfcac0fb47647a2fdaf7f8b3c6afee48d2f9bf2cea0",
    "verify_r705_soft_lp_dual.py":
        "32ad9b631f84552bfd3b8c522dbf7893046315be14d83bd7d871e0e7f6ed5f12",
}


def frozen_integrity() -> None:
    for name, wanted in FROZEN_HASHES.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == wanted, (name, actual, wanted)


def matchings(r: int):
    left = tuple((2 * j, 2 * j + 1) for j in range(r))
    right = tuple((2 * j + 1, (2 * j + 2) % (2 * r)) for j in range(r))
    return left, right


def edge_generated_histories(r: int, edges):
    """Generate by ordered edge colours, not by scanning all site words."""
    pairs = tuple((a, b) for a in range(r) for b in range(r) if a != b)
    answer = []
    for assignments in product(pairs, repeat=r):
        word = [-1] * (2 * r)
        for (x, y), (a, b) in zip(edges, assignments):
            word[x], word[y] = a, b
        assert all(value >= 0 for value in word)
        if tuple(word.count(a) for a in range(r)) != (2,) * r:
            answer.append(tuple(word))
    return tuple(answer)


def balanced_count_by_polynomial(r: int) -> int:
    """Coefficient of prod x_i^2 in (sum_(i!=j) x_i x_j)^r."""
    polynomial = {(0,) * r: 1}
    for _ in range(r):
        next_polynomial = defaultdict(int)
        for exponent, coefficient in polynomial.items():
            for i in range(r):
                for j in range(r):
                    if i == j:
                        continue
                    updated = list(exponent)
                    updated[i] += 1
                    updated[j] += 1
                    if max(updated) <= 2:
                        next_polynomial[tuple(updated)] += coefficient
        polynomial = next_polynomial
    return polynomial[(2,) * r]


def simplex_label(a: int, b: int, r: int = 3) -> int:
    address = r * a + b
    return 0 if address == 0 else 1 << (address - 1)


def history_records(hp, hq):
    records = []
    for theta in hp:
        for eta in hq:
            labels = tuple(simplex_label(theta[x], eta[x]) for x in range(6))
            key = (
                labels[2] ^ labels[0],
                labels[4] ^ labels[0],
                labels[3] ^ labels[1],
                labels[5] ^ labels[1],
            )
            phase = labels[0] | (labels[1] << 8)
            records.append((theta, eta, labels, key, phase))
    return tuple(records)


def fwht(values):
    result = list(values)
    stride = 1
    while stride < len(result):
        for start in range(0, len(result), 2 * stride):
            for offset in range(stride):
                i = start + offset
                a, b = result[i], result[i + stride]
                result[i], result[i + stride] = a + b, a - b
        stride *= 2
    return result


def check_simplex_quotient() -> None:
    # Exhaustively check the one-parity key/kernel equivalence for 9^3 words.
    words = tuple(product(range(9), repeat=3))
    labels = tuple(0 if a == 0 else 1 << (a - 1) for a in range(9))
    buckets = defaultdict(list)
    for word in words:
        z = tuple(labels[a] for a in word)
        buckets[(z[1] ^ z[0], z[2] ^ z[0])].append(z)

    counted_pairs = 0
    for same_key_words in buckets.values():
        for u in same_key_words:
            for v in same_key_words:
                differences = tuple(a ^ b for a, b in zip(u, v))
                assert len(set(differences)) == 1
                counted_pairs += 1

    # Directly enumerate all pairs and count those with constant difference.
    direct_pairs = 0
    for u in words:
        zu = tuple(labels[a] for a in u)
        for v in words:
            zv = tuple(labels[a] for a in v)
            if len({a ^ b for a, b in zip(zu, zv)}) == 1:
                direct_pairs += 1
    assert counted_pairs == direct_pairs

    # The exact partner trichotomy for each source word.
    for u in words:
        zu = tuple(labels[a] for a in u)
        partners = 0
        for v in words:
            zv = tuple(labels[a] for a in v)
            partners += len({a ^ b for a, b in zip(zu, zv)}) == 1
        distinct = len(set(u))
        expected = 9 if distinct == 1 else 2 if distinct == 2 else 1
        assert partners == expected


def check_deleted_edge_toy_model() -> None:
    # Exhaust all syndrome/outside data over F_2^2.  This validates the
    # completion indexing while the proof works for every finite G.
    group = range(4)
    P, Q = matchings(3)
    even, odd = (0, 2, 4), (1, 3, 5)
    for edge in P + Q:
        deleted_even = next(x for x in edge if x % 2 == 0)
        deleted_odd = next(x for x in edge if x % 2 == 1)
        outside = tuple(x for x in range(6) if x not in edge)
        for sigma_even in group:
            for sigma_odd in group:
                for values in product(group, repeat=4):
                    word = [None] * 6
                    for x, value in zip(outside, values):
                        word[x] = value
                    known_even = 0
                    known_odd = 0
                    for x in even:
                        if word[x] is not None:
                            known_even ^= word[x]
                    for x in odd:
                        if word[x] is not None:
                            known_odd ^= word[x]
                    word[deleted_even] = sigma_even ^ known_even
                    word[deleted_odd] = sigma_odd ^ known_odd
                    assert sum((word[x] for x in even), 0) is not None
                    xor_even = word[0] ^ word[2] ^ word[4]
                    xor_odd = word[1] ^ word[3] ^ word[5]
                    assert (xor_even, xor_odd) == (sigma_even, sigma_odd)


def check_r3_orbits_and_all_cosets(hp, hq):
    records = history_records(hp, hq)
    assert len(records) == 168**2 == 28224
    assert len({tuple(3 * t + e for t, e in zip(theta, eta))
                for theta, eta, _, _, _ in records}) == 28224

    classes = defaultdict(list)
    for record in records:
        classes[record[3]].append(record)
    sizes = Counter(len(records_in_class) for records_in_class in classes.values())
    assert sizes == Counter({1: 24948, 2: 1080, 4: 270, 36: 1})
    assert len(classes) == 26299
    assert sum(size * multiplicity for size, multiplicity in sizes.items()) == 28224
    assert max(sizes) == 36
    assert len(classes[(0, 0, 0, 0)]) == 36
    collision_sum = sum(len(c) ** 2 for c in classes.values())
    assert collision_sum == 34884

    # Difference spectrum of representative phases.  Its Walsh transform is
    # E_(C_sigma) V^2 for all 2^16 syndromes simultaneously.
    differences = [0] * (1 << 16)
    for records_in_class in classes.values():
        phases = Counter(record[4] for record in records_in_class)
        for left, left_count in phases.items():
            for right, right_count in phases.items():
                differences[left ^ right] += left_count * right_count
    assert sum(differences) == 34884
    assert differences[0] == 28224
    second_moments = fwht(differences)
    assert min(second_moments) == 27108
    assert max(second_moments) == 34884
    assert second_moments.count(34884) == 1
    assert sorted(set(second_moments))[-2] == 32500
    assert all(0 <= value <= 34884 for value in second_moments)
    assert isqrt(34884) ** 2 < 34884 < 729**2

    # The zero quotient class supplies the affine-coset means.
    mean_spectrum = [0] * (1 << 16)
    for record in classes[(0, 0, 0, 0)]:
        mean_spectrum[record[4]] += 1
    means = fwht(mean_spectrum)
    assert means[0] == 36
    assert max(abs(value) for value in means) == 36


def history_polynomial(histories, signs) -> int:
    total = 0
    for history in histories:
        term = 1
        for x, colour in enumerate(history):
            term *= signs[x][colour]
        total += term
    return total


def conditional_row_matrix(histories, signs, edge):
    result = [[0] * 3 for _ in range(3)]
    p, q = edge
    for history in histories:
        term = 1
        for x, colour in enumerate(history):
            if x not in edge:
                term *= signs[x][colour]
        result[history[p]][history[q]] += term
    return tuple(tuple(row) for row in result)


def direct_conditional_coefficients(hp, hq, s, t, edge):
    """Accumulate B_e from all history pairs, without using a tensor product."""
    p, q = edge
    coefficients = defaultdict(int)
    for theta in hp:
        row_term = 1
        for x, colour in enumerate(theta):
            if x not in edge:
                row_term *= s[x][colour]
        for eta in hq:
            term = row_term
            for x, colour in enumerate(eta):
                if x not in edge:
                    term *= t[x][colour]
            left = 3 * theta[p] + eta[p]
            right = 3 * theta[q] + eta[q]
            coefficients[(left, right)] += term
    return coefficients


def direct_rank_one_value(hp, hq, s, t) -> int:
    total = 0
    for theta in hp:
        for eta in hq:
            term = 1
            for x in range(6):
                term *= s[x][theta[x]] * t[x][eta[x]]
            total += term
    return total


def check_rank_one_factorization(hp, hq):
    P, Q = matchings(3)
    m, p, q = (1, -1, -1), (1, 1, -1), (1, -1, 1)
    points = (
        ((m, m, p, p, q, q), (q,) * 6),
        ((p, p, m, m, q, q), (q, p, p, m, m, q)),
    )
    ledgers = []
    for s, t in points:
        fp = history_polynomial(hp, s)
        fq = history_polynomial(hq, t)
        direct_value = direct_rank_one_value(hp, hq, s, t)
        assert direct_value == fp * fq
        energies = []
        for edge in P + Q:
            AP = conditional_row_matrix(hp, s, edge)
            AQ = conditional_row_matrix(hq, t, edge)
            direct = direct_conditional_coefficients(hp, hq, s, t, edge)
            for i in range(3):
                for k in range(3):
                    for j in range(3):
                        for l in range(3):
                            assert direct[(3 * i + k, 3 * j + l)] == AP[i][j] * AQ[k][l]
            energies.append(sum(value * value for value in direct.values()))
        ledgers.append((fp, fq, direct_value, tuple(energies)))

    assert ledgers[0] == (
        -24, -56, 1344,
        (37632, 37632, 37632, 63232, 63232, 63232),
    )
    assert ledgers[1] == (
        -24, -24, 576,
        (9984, 9984, 9984, 9984, 9984, 9984),
    )
    assert 448 * (1344 - 64) - sum(ledgers[0][3]) == 270848

    # Extra deterministic random points check the algebra away from the two
    # witnesses.  Every sign vector has reference coordinate +1.
    rng = Random(705)
    for _ in range(4):
        s = tuple((1, rng.choice((-1, 1)), rng.choice((-1, 1))) for _ in range(6))
        t = tuple((1, rng.choice((-1, 1)), rng.choice((-1, 1))) for _ in range(6))
        assert direct_rank_one_value(hp, hq, s, t) == history_polynomial(hp, s) * history_polynomial(hq, t)
        for edge in P + Q:
            AP = conditional_row_matrix(hp, s, edge)
            AQ = conditional_row_matrix(hq, t, edge)
            direct = direct_conditional_coefficients(hp, hq, s, t, edge)
            factor_energy = (
                sum(value * value for row in AP for value in row)
                * sum(value * value for row in AQ for value in row)
            )
            assert sum(value * value for value in direct.values()) == factor_energy


def syndrome_bound(r: int, h: int) -> int:
    n = r * r
    S = n + comb(n, 2) * (2**r - 2)
    return h * h + 2 * (n - 1) * S * n**r + (n - 1) ** 2 * S * S


def check_all_r_and_dual() -> None:
    balanced = {r: balanced_count_by_polynomial(r) for r in (3, 4, 5)}
    assert balanced == {3: 48, 4: 1440, 5: 65280}
    histories = {r: (r * (r - 1)) ** r - count for r, count in balanced.items()}
    assert histories == {3: 168, 4: 19296, 5: 3134720}

    M5 = syndrome_bound(5, histories[5])
    assert M5 == 14103853788400 < 5**20
    M4 = syndrome_bound(4, histories[4])
    assert M4 == 4354000896 > 4**16

    # Regression range for the symbolic inequalities proved in the audit.
    for r in range(5, 101):
        n = r * r
        S = n + comb(n, 2) * (2**r - 2)
        assert S < n * n * 2 ** (r - 1)
        h_upper = (r * (r - 1)) ** r
        assert syndrome_bound(r, h_upper) < n ** (2 * r)

    expected_energy = 6 * 28224
    first_energy = 3 * 37632 + 3 * 63232
    second_energy = 6 * 9984
    line_one_slope = expected_energy - first_energy
    line_two_slope = expected_energy - second_energy
    assert (line_one_slope, line_two_slope) == (-133248, 109440)
    intersection = Fraction(1344 - 576, line_two_slope - line_one_slope)
    assert intersection == Fraction(1, 316)
    floor = Fraction(1344) + line_one_slope * intersection
    assert floor == Fraction(72864, 79) > 729
    # For every negative common coefficient, the first lower line is >1344.
    assert line_one_slope < 0


def main() -> None:
    frozen_integrity()
    P, Q = matchings(3)
    hp = edge_generated_histories(3, P)
    hq = edge_generated_histories(3, Q)
    assert len(hp) == len(hq) == 168
    assert len(set(hp)) == len(set(hq)) == 168
    check_simplex_quotient()
    check_deleted_edge_toy_model()
    check_r3_orbits_and_all_cosets(hp, hq)
    check_rank_one_factorization(hp, hq)
    check_all_r_and_dual()
    print("Independent hostile audit of R705: PASS")
    print("r3 classes=26299, multiplicities=24948x1+1080x2+270x4+1x36")
    print("all-syndrome M2 range=27108..34884, affine floor=72864/79")


if __name__ == "__main__":
    main()

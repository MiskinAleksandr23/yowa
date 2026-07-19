#!/usr/bin/env python3
"""Finite sanity checks for R-652.

The script checks only finite combinatorial/probability identities proved in
multiscale_sparse_relay_r652.md.  It does not simulate or assume multiple
mixing.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations, product
from math import isclose


def bounded_sums(qs: list[int], B: int) -> set[int]:
    return {
        sum(a * q for a, q in zip(digits, qs))
        for digits in product(range(B + 1), repeat=len(qs))
    }


def check_additive_criterion() -> None:
    for B, qs in [(1, [1, 2, 4, 8, 16]), (2, [1, 3, 9, 27])]:
        sums = bounded_sums(qs, B)
        top = B * sum(qs)
        assert sums == set(range(top + 1))
        for k in range(len(qs) - 1):
            assert qs[k + 1] <= 1 + B * sum(qs[: k + 1])

    B = 2
    super_qs = [1, 4, 17, 70]
    for k in range(len(super_qs) - 1):
        cap = B * sum(super_qs[: k + 1])
        hole = cap + 1
        assert super_qs[k + 1] > hole
        assert hole not in bounded_sums(super_qs, B)


def minkowski(a: set[int], b: set[int]) -> set[int]:
    return {x + y for x in a for y in b}


def check_support_and_branching() -> None:
    s1 = {5, 6}
    s2 = {10, 12}
    support = minkowski(s1, s2)
    q1, q2 = max(s1) + 1, max(s2) + 1
    w1, w2 = q1 - min(s1), q2 - min(s2)
    d = q1 + q2
    assert support == {15, 16, 17, 18}
    assert min(support) == d - (w1 + w2)
    assert max(support) == d - 2
    assert len(support) <= len(s1) * len(s2)


def majority(bits: tuple[int, ...]) -> int:
    return int(2 * sum(bits) >= len(bits))


DECODERS = [
    ((1, 2, 3), majority),
    ((2, 3, 4), majority),
]


def composite_support(word: tuple[int, ...]) -> set[int]:
    support = {0}
    for k in word:
        support = minkowski(support, set(DECODERS[k][0]))
    return support


def eval_composite(word: tuple[int, ...], origin: int, x: tuple[int, ...]) -> int:
    if not word:
        return x[origin % len(x)]
    sites, decoder = DECODERS[word[0]]
    inner = tuple(eval_composite(word[1:], origin + s, x) for s in sites)
    return decoder(inner)


def cyclic_markov_weights(n: int, flip: float) -> list[tuple[tuple[int, ...], float]]:
    raw: list[tuple[tuple[int, ...], float]] = []
    total = 0.0
    for x in product((0, 1), repeat=n):
        weight = 1.0
        for i in range(n):
            weight *= flip if x[i] != x[(i + 1) % n] else 1.0 - flip
        raw.append((x, weight))
        total += weight
    return [(x, w / total) for x, w in raw]


def tv(p: dict[tuple[int, ...], float], q: dict[tuple[int, ...], float]) -> float:
    return 0.5 * sum(abs(p.get(z, 0.0) - q.get(z, 0.0)) for z in p.keys() | q.keys())


def check_composition_probability() -> None:
    law = cyclic_markov_weights(n=12, flip=0.10)
    one_step_errors = []
    for k, (sites, decoder) in enumerate(DECODERS):
        error = sum(
            w for x, w in law if decoder(tuple(x[s] for s in sites)) != x[0]
        )
        one_step_errors.append(error)
        assert 0.0 < error < 0.5, (k, error)

    word = (0, 1)
    actual = sum(w for x, w in law if eval_composite(word, 0, x) != x[0])
    certified = one_step_errors[0] + len(DECODERS[0][0]) * one_step_errors[1]
    assert actual <= certified + 1e-12

    support = composite_support(word)
    assert support == {3, 4, 5, 6, 7}
    assert len(support) <= 3 * 3

    # Coupling TV for a nontrivial joint statistic: include a remote bit.
    true_law: dict[tuple[int, int], float] = defaultdict(float)
    pred_law: dict[tuple[int, int], float] = defaultdict(float)
    l1_sign = 0.0
    for x, w in law:
        pred = eval_composite(word, 0, x)
        true_law[(x[0], x[8])] += w
        pred_law[(pred, x[8])] += w
        l1_sign += w * abs((2 * pred - 1) - (2 * x[0] - 1))
    assert tv(true_law, pred_law) <= actual + 1e-12
    assert isclose(l1_sign, 2.0 * actual, rel_tol=0.0, abs_tol=1e-12)


def repeated_error_bound(es: list[float], bs: list[int], counts: list[int]) -> float:
    total = 0.0
    prefix = 1
    for e, b, a in zip(es, bs, counts):
        total += e * prefix * sum(b**u for u in range(a))
        prefix *= b**a
    return total


def direct_word_bound(word: list[int], es: list[float], bs: list[int]) -> float:
    total = 0.0
    prefix = 1
    for k in word:
        total += prefix * es[k]
        prefix *= bs[k]
    return total


def check_error_ledgers() -> None:
    es = [0.01, 0.002, 0.0001]
    bs = [2, 3, 4]
    counts = [2, 1, 2]
    word = [0, 0, 1, 2, 2]
    assert isclose(
        repeated_error_bound(es, bs, counts),
        direct_word_bound(word, es, bs),
        rel_tol=0.0,
        abs_tol=1e-15,
    )

    # The branch-prepaid 0-1 schedule works for every nonempty subset.
    eta = 0.125
    arities = [3, 4, 2, 5, 3]
    errors = []
    prior_product = 1
    for k, b in enumerate(arities):
        errors.append(eta * 2 ** (-k - 1) / prior_product)
        prior_product *= b
    for size in range(1, len(arities) + 1):
        for subset in combinations(range(len(arities)), size):
            assert direct_word_bound(list(subset), errors, arities) < eta + 1e-15


def marginal(table: dict[tuple[int, ...], float], keep: tuple[int, ...]) -> dict[tuple[int, ...], float]:
    out: dict[tuple[int, ...], float] = defaultdict(float)
    for row, p in table.items():
        out[tuple(row[i] for i in keep)] += p
    return out


def check_quasigroup_proper_marginals() -> None:
    q = 3
    r = 4
    table: dict[tuple[int, ...], float] = defaultdict(float)
    for prefix in product(range(q), repeat=r - 1):
        last = (-sum(prefix)) % q
        table[prefix + (last,)] += q ** (-(r - 1))
    assert isclose(sum(table.values()), 1.0, abs_tol=1e-12)
    assert len(table) == q ** (r - 1) < q**r

    for size in range(r):
        for keep in combinations(range(r), size):
            got = marginal(table, keep)
            expected = q ** (-size)
            assert len(got) == q**size
            assert all(isclose(p, expected, abs_tol=1e-12) for p in got.values())


def check_typewriter_and_threshold_circle() -> None:
    # Think of e_j as an orthonormal basis and U^n e_j = e_{j+n}.
    ds = [3, 8, 20, 51]
    for d in ds:
        v_index = -d
        assert v_index + d == 0  # <e_0, U^d v_d> = 1.
        for n in (d + 1, d + 7):
            assert v_index + n != 0  # fixed-index correlations eventually vanish.

    B = 2
    previous = [1, 3, 9]
    additive_cap = 1 + B * sum(previous)
    required_threshold = additive_cap + 1
    assert not any(required_threshold <= q <= additive_cap for q in range(1000))


def main() -> None:
    check_additive_criterion()
    check_support_and_branching()
    check_composition_probability()
    check_error_ledgers()
    check_quasigroup_proper_marginals()
    check_typewriter_and_threshold_circle()
    print("R-652 finite checks: all passed")


if __name__ == "__main__":
    main()

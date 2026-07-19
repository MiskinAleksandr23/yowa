#!/usr/bin/env python3
"""Finite ledgers for R-633.

The script checks only finite information/code identities used in the report:

* a soft binary channel saturating the Cauchy--Schwarz Brier bound;
* perfect XOR secret sharing and its iid direct sum;
* the total-correlation identity and the repeated-secret redundancy wall;
* equality in the zero-error list-Fano bound;
* the extremal Sauer class of subsets of bounded Hamming weight; and
* the explicit convex-hull loss for interval-disjoint long shapes.

It does not check any asymptotic mixing, zero-entropy, Brudno, or
least-order-mixing assertion.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, isclose, log, log2
from typing import Callable, Hashable, Iterable


Distribution = dict[Hashable, Fraction]


def normalize(weights: dict[Hashable, Fraction]) -> Distribution:
    total = sum(weights.values(), Fraction(0))
    assert total > 0
    return {x: p / total for x, p in weights.items() if p}


def projected(
    law: Distribution, selector: Callable[[Hashable], Hashable]
) -> Distribution:
    out: defaultdict[Hashable, Fraction] = defaultdict(Fraction)
    for x, p in law.items():
        out[selector(x)] += p
    return dict(out)


def entropy(law: Distribution) -> float:
    assert sum(law.values(), Fraction(0)) == 1
    return -sum(float(p) * log2(float(p)) for p in law.values() if p)


def mutual_information(
    law: Distribution,
    left: Callable[[Hashable], Hashable],
    right: Callable[[Hashable], Hashable],
) -> float:
    h_left = entropy(projected(law, left))
    h_right = entropy(projected(law, right))
    h_joint = entropy(projected(law, lambda x: (left(x), right(x))))
    return h_left + h_right - h_joint


def total_correlation(
    law: Distribution, selectors: Iterable[Callable[[Hashable], Hashable]]
) -> float:
    selectors = tuple(selectors)
    marginal_sum = sum(entropy(projected(law, f)) for f in selectors)
    joint = entropy(projected(law, lambda x: tuple(f(x) for f in selectors)))
    return marginal_sum - joint


def check_soft_binary_channel() -> None:
    # R is fair and B=R xor N with P(N=1)=1/4.  Take p(B)=2B-1.
    law: dict[tuple[int, int], Fraction] = {}
    error = Fraction(1, 4)
    for r, n in product((0, 1), repeat=2):
        prob = Fraction(1, 2) * (error if n else 1 - error)
        law[(r, r ^ n)] = law.get((r, r ^ n), Fraction(0)) + prob

    response = sum(
        prob * (Fraction(r) - Fraction(1, 2)) * (2 * b - 1)
        for (r, b), prob in law.items()
    )
    posterior = {
        b: sum(prob * r for (r, bb), prob in law.items() if bb == b)
        / sum(prob for (r, bb), prob in law.items() if bb == b)
        for b in (0, 1)
    }
    brier_gain = sum(
        prob * (posterior[b] - Fraction(1, 2)) ** 2
        for (r, b), prob in law.items()
    )
    assert response == Fraction(1, 4)
    assert brier_gain == response * response == Fraction(1, 16)

    information = mutual_information(law, lambda x: x[0], lambda x: x[1])
    pinsker_lower = 2 * float(response * response) / log(2)
    assert information + 1e-12 >= pinsker_lower
    print(
        "soft channel:",
        f"response={response}, Brier gain={brier_gain},",
        f"I={information:.12f} >= {pinsker_lower:.12f}",
    )


def xor_share_law(role_count: int) -> Distribution:
    """One fair secret shared among role_count roles by XOR."""
    assert role_count >= 2
    law: defaultdict[tuple[int, tuple[int, ...]], Fraction] = defaultdict(
        Fraction
    )
    atom_weight = Fraction(1, 2**role_count)
    for secret in (0, 1):
        for masks in product((0, 1), repeat=role_count - 1):
            last = secret
            for bit in masks:
                last ^= bit
            shares = (*masks, last)
            law[(secret, shares)] += atom_weight
    return dict(law)


def product_law(single: Distribution, copies: int) -> Distribution:
    out: Distribution = {(): Fraction(1)}
    for _ in range(copies):
        nxt: defaultdict[tuple[Hashable, ...], Fraction] = defaultdict(Fraction)
        for prefix, p in out.items():
            for atom, q in single.items():
                nxt[(*prefix, atom)] += p * q
        out = dict(nxt)
    return out


def check_xor_secret_sharing() -> None:
    roles = 3
    single = xor_share_law(roles)
    assert isclose(entropy(projected(single, lambda x: x[0])), 1.0)
    assert isclose(
        mutual_information(single, lambda x: x[0], lambda x: x[1]), 1.0
    )

    for coalition_size in range(roles):
        for coalition in combinations(range(roles), coalition_size):
            info = mutual_information(
                single,
                lambda x: x[0],
                lambda x, coalition=coalition: tuple(x[1][i] for i in coalition),
            )
            assert isclose(info, 0.0, abs_tol=1e-12)

    copies = 3
    law = product_law(single, copies)
    secrets = lambda row: tuple(atom[0] for atom in row)
    all_shares = lambda row: tuple(atom[1] for atom in row)
    assert isclose(mutual_information(law, secrets, all_shares), float(copies))

    for role in range(roles):
        role_word = lambda row, role=role: tuple(atom[1][role] for atom in row)
        assert isclose(entropy(projected(law, role_word)), float(copies))

        complement = tuple(i for i in range(roles) if i != role)
        complement_word = lambda row, complement=complement: tuple(
            tuple(atom[1][i] for i in complement) for atom in row
        )
        assert isclose(
            mutual_information(law, secrets, complement_word),
            0.0,
            abs_tol=1e-12,
        )

    instance_selectors = tuple(
        (lambda row, j=j: row[j]) for j in range(copies)
    )
    assert isclose(total_correlation(law, instance_selectors), 0.0, abs_tol=1e-12)
    print(f"XOR sharing: roles={roles}, iid copies={copies}, full I={copies}, proper I=0")


def check_tc_identity_and_redundancy() -> None:
    # Every nominal copy repeats the same fair secret H and reveals it exactly.
    copies = 6
    law: Distribution = {
        tuple((h, h) for _ in range(copies)): Fraction(1, 2) for h in (0, 1)
    }
    secret_word = lambda row: tuple(pair[0] for pair in row)
    share_word = lambda row: tuple(pair[1] for pair in row)
    secret_selectors = tuple(
        (lambda row, j=j: row[j][0]) for j in range(copies)
    )
    share_selectors = tuple(
        (lambda row, j=j: row[j][1]) for j in range(copies)
    )
    instance_selectors = tuple(
        (lambda row, j=j: row[j]) for j in range(copies)
    )

    lhs = mutual_information(law, secret_word, share_word)
    sum_single = sum(
        mutual_information(
            law,
            lambda row, j=j: row[j][0],
            lambda row, j=j: row[j][1],
        )
        for j in range(copies)
    )
    tc_s = total_correlation(law, secret_selectors)
    tc_y = total_correlation(law, share_selectors)
    tc_v = total_correlation(law, instance_selectors)
    rhs = sum_single - tc_s - tc_y + tc_v

    assert isclose(lhs, 1.0)
    assert isclose(sum_single, float(copies))
    assert isclose(tc_s, float(copies - 1))
    assert isclose(tc_y, float(copies - 1))
    assert isclose(tc_v, float(copies - 1))
    assert isclose(lhs, rhs)
    assert isclose(lhs, sum_single - tc_s)
    print(
        "repeated secret:",
        f"sum single I={sum_single:g}, joint I={lhs:g}, TC(S)={tc_s:g}",
    )


def check_list_fano_equality() -> None:
    bits = 7
    hidden = 3
    law = normalize({word: Fraction(1) for word in product((0, 1), repeat=bits)})
    observed_prefix = lambda word: word[: bits - hidden]
    h_secret = entropy(law)
    h_observed = entropy(projected(law, observed_prefix))
    conditional = h_secret - h_observed
    list_size = 2**hidden

    # The list contains every completion of the observed prefix, so e=0.
    fano_rhs = log2(list_size)
    assert isclose(h_secret, float(bits))
    assert isclose(conditional, float(hidden))
    assert isclose(conditional, fano_rhs)
    assert isclose(h_observed, float(bits - hidden))
    print(
        "list Fano:",
        f"secret bits={bits}, list size={list_size}, H(S|Y)={conditional:g}",
    )


def is_shattered(words: set[tuple[int, ...]], coordinates: tuple[int, ...]) -> bool:
    traces = {tuple(word[i] for i in coordinates) for word in words}
    return len(traces) == 2 ** len(coordinates)


def check_sauer_extremal_class() -> None:
    dimension = 8
    vc = 3
    words = {
        word for word in product((0, 1), repeat=dimension) if sum(word) <= vc
    }
    expected = sum(comb(dimension, j) for j in range(vc + 1))
    assert len(words) == expected
    assert any(
        is_shattered(words, coordinates)
        for coordinates in combinations(range(dimension), vc)
    )
    assert not any(
        is_shattered(words, coordinates)
        for coordinates in combinations(range(dimension), vc + 1)
    )
    print(f"Sauer class: k={dimension}, VC={vc}, size={len(words)}={expected}")


def check_physical_span() -> None:
    diameter = 11
    copies = 5
    anchors = tuple(j * (diameter + 1) for j in range(copies))
    anchor_hull = anchors[-1] - anchors[0] + 1
    augmented_hull = anchor_hull + diameter
    assert anchor_hull == (copies - 1) * (diameter + 1) + 1
    assert augmented_hull == copies * (diameter + 1)
    assert Fraction(copies, augmented_hull) == Fraction(1, diameter + 1)

    shape = (0, 3, diameter)
    physical_sites = {a + t for a in anchors for t in shape}
    assert len(physical_sites) == copies * len(shape)
    print(
        "interval-disjoint span:",
        f"D={diameter}, copies={copies}, hull={augmented_hull}, density=1/{diameter + 1}",
    )


def main() -> None:
    check_soft_binary_channel()
    check_xor_secret_sharing()
    check_tc_identity_and_redundancy()
    check_list_fano_equality()
    check_sauer_extremal_class()
    check_physical_span()
    print("R-633 finite ledgers: all checks passed")


if __name__ == "__main__":
    main()

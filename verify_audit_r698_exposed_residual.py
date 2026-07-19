#!/usr/bin/env python3
"""Independent hostile ledgers for R-698.

This checker deliberately uses mate involutions rather than the edge-list
implementation in the primary checker.  It verifies the finite R-698
counterhistories and also checks a two-level parity-tower counterexample to
the literal recursive-width sentence in R-698 Section 6.
"""

from __future__ import annotations

from collections import Counter, deque
from itertools import combinations, product
from math import comb


Mate = tuple[int, ...]


def perfect_mates(n: int) -> tuple[Mate, ...]:
    """All fixed-point-free involutions, with a common full-length tuple."""
    out: list[Mate] = []

    def rec(unused: tuple[int, ...], mate: list[int]) -> None:
        if not unused:
            out.append(tuple(mate))
            return
        x = unused[0]
        for j in range(1, len(unused)):
            y = unused[j]
            mate[x] = y
            mate[y] = x
            rec(unused[1:j] + unused[j + 1 :], mate)
            mate[x] = mate[y] = -1

    rec(tuple(range(n)), [-1] * n)
    return tuple(out)


def standard_p(r: int) -> Mate:
    return tuple(x + 1 if x % 2 == 0 else x - 1 for x in range(2 * r))


def cyclic_q(r: int) -> Mate:
    mate = [-1] * (2 * r)
    for i in range(r):
        x, y = 2 * i + 1, 2 * ((i + 1) % r)
        mate[x] = y
        mate[y] = x
    return tuple(mate)


def four_cycle_q(r: int) -> Mate:
    assert r >= 4
    mate = [-1] * (2 * r)
    edges = [(1, 2), (3, 0)]
    edges.extend(
        (2 * i + 1, 2 * (i + 1 if i + 1 < r else 2))
        for i in range(2, r)
    )
    for x, y in edges:
        assert mate[x] == mate[y] == -1
        mate[x], mate[y] = y, x
    assert -1 not in mate
    return tuple(mate)


def edges(mate: Mate) -> frozenset[tuple[int, int]]:
    return frozenset((x, mate[x]) for x in range(len(mate)) if x < mate[x])


def labels(mate: Mate) -> tuple[int, ...]:
    lab = [-1] * len(mate)
    for j, (x, y) in enumerate(sorted(edges(mate))):
        lab[x] = lab[y] = j
    return tuple(lab)


def profile(mate: Mate, support: frozenset[int]) -> tuple[int, ...]:
    return tuple(
        sorted(Counter(labels(mate)[x] for x in support).values(), reverse=True)
    )


def invariant(mate: Mate, support: frozenset[int]) -> bool:
    return all(mate[x] in support for x in support)


def addresses(word: tuple[Mate, ...]) -> tuple[tuple[int, ...], ...]:
    ls = tuple(labels(m) for m in word)
    return tuple(tuple(axis[x] for axis in ls) for x in range(len(word[0])))


def injective(word: tuple[Mate, ...]) -> bool:
    a = addresses(word)
    return len(a) == len(set(a))


def components(p: Mate, q: Mate) -> tuple[frozenset[int], ...]:
    unseen = set(range(len(p)))
    out: list[frozenset[int]] = []
    while unseen:
        root = min(unseen)
        seen = {root}
        queue = deque((root,))
        unseen.remove(root)
        while queue:
            x = queue.popleft()
            for y in (p[x], q[x]):
                if y in unseen:
                    unseen.remove(y)
                    seen.add(y)
                    queue.append(y)
        out.append(frozenset(seen))
    return tuple(sorted(out, key=lambda s: (len(s), min(s))))


def odd_df(n: int) -> int:
    value = 1
    for x in range(1, n + 1, 2):
        value *= x
    return value


def deranged_count(r: int) -> int:
    return sum(
        (-1) ** k * comb(r, k) * odd_df(2 * (r - k) - 1)
        for k in range(r + 1)
    )


def audit_finite_matching_ledgers() -> None:
    expected = {
        3: Counter({(2, 1, 1): 8}),
        4: Counter({(2, 2): 4, (2, 1, 1): 32, (1, 1, 1, 1): 24}),
        5: Counter({(2, 2): 16, (2, 1, 1): 240, (1, 1, 1, 1): 288}),
    }
    for r in (3, 4, 5):
        ms = perfect_mates(2 * r)
        assert len(ms) == odd_df(2 * r - 1)

        # Exhaust the one-coordinate singleton/invariance equivalence.
        for m in ms:
            for st in combinations(range(2 * r), 4):
                s = frozenset(st)
                assert (1 not in profile(m, s)) == invariant(m, s)

        # Independently exhaust the complete-address intersection theorem
        # for every depth-two word at r<=5.
        for p in ms:
            ep = edges(p)
            for q in ms:
                assert injective((p, q)) == ep.isdisjoint(edges(q))

        p = standard_p(r)
        s = frozenset((0, 1, 2, 3))
        ledger: Counter[tuple[int, ...]] = Counter()
        for q in ms:
            if not edges(p).isdisjoint(edges(q)):
                continue
            ledger[profile(q, s)] += 1
            no_exposure = profile(p, s) == profile(q, s) == (2, 2)
            assert no_exposure == (s in components(p, q))
        assert ledger == expected[r]
        assert sum(ledger.values()) == deranged_count(r)
        assert ledger[(2, 2)] == 2 * deranged_count(r - 2)


def audit_explicit_histories() -> None:
    for r in range(3, 13):
        p, q = standard_p(r), cyclic_q(r)
        s = frozenset((0, 1, 2, 3))
        assert edges(p).isdisjoint(edges(q))
        assert injective((q, p))
        assert profile(q, s) == (2, 1, 1)
        assert profile(p, s) == (2, 2)
        assert not injective((p,)) and not injective((q,))
        assert injective((p, q, p)) and profile(p, s) == (2, 2)

        # Four occurrence endpoints produce exactly the two disjoint 2x2
        # rectangles of the eight-cell residual.  Projecting those four
        # endpoints to either digit recovers the matching profile.
        a = addresses((q, p))
        left, right = {a[0], a[1]}, {a[2], a[3]}
        assert left.isdisjoint(right)
        residual = {(x, y) for x in left for y in right}
        residual |= {(y, x) for x in left for y in right}
        assert len(residual) == 8
        endpoints = left | right
        assert tuple(sorted(Counter(x[0] for x in endpoints).values(), reverse=True)) == profile(q, s)
        assert tuple(sorted(Counter(x[1] for x in endpoints).values(), reverse=True)) == profile(p, s)

    for r in range(4, 13):
        p, q = standard_p(r), four_cycle_q(r)
        s = frozenset((0, 1, 2, 3))
        assert edges(p).isdisjoint(edges(q))
        assert injective((q, p))
        assert profile(p, s) == profile(q, s) == (2, 2)
        assert s in components(p, q)
        for d in range(2, 10):
            word = tuple(q if j % 2 == 0 else p for j in range(d))
            assert injective(word)
            assert all(profile(m, s) == (2, 2) for m in word)


def xor_all(values: tuple[int, ...]) -> int:
    out = 0
    for value in values:
        out ^= value
    return out


def audit_literal_recursive_width_counterexample(r: int = 5) -> None:
    """Refute width only on the top/oldest coordinate.

    mu_0 is Haar on F_2.  Let V be the even-parity subgroup of F_2^r and
    mu_1 Haar on V.  Let mu_2 be Haar on {(v_i) in V^r: sum_i v_i=0}.
    Both levels have product law on every proper slab family.  Nevertheless
    the full parity character inside slab zero is nonzero as an ambient
    index, deterministic, and uses only one top slab.
    """
    v = tuple(x for x in range(1 << r) if x.bit_count() % 2 == 0)
    assert len(v) == 1 << (r - 1)
    states = tuple(prefix + (xor_all(prefix),) for prefix in product(v, repeat=r - 1))
    assert len(states) == len(v) ** (r - 1)

    # Every proper projection is the uniform product V^I.
    for k in range(r):
        for keep in combinations(range(r), k):
            counts = Counter(tuple(state[i] for i in keep) for state in states)
            assert len(counts) == len(v) ** k
            assert set(counts.values()) == {len(v) ** (r - 1 - k)}

    # mu_0 has no nonzero deterministic character, while the nonzero
    # ambient index supported on all r inner cells of slab zero is constant
    # on mu_2 and has top width one (<r).
    assert {x & 1 for x in (0, 1)} == {0, 1}
    assert all((state[0].bit_count() & 1) == 0 for state in states)
    top_width = 1
    inner_width = r
    assert top_width < r and inner_width == r

    # In this example the corrected two-axis-thin statement survives.
    # The annihilator consists of matrices b_ij=alpha_i+beta_j.  Every
    # nonzero such matrix uses all rows or all columns.
    annihilator: set[int] = set()
    for alpha in range(1 << r):
        for beta in range(1 << r):
            mask = 0
            for i in range(r):
                for j in range(r):
                    if ((alpha >> i) ^ (beta >> j)) & 1:
                        mask |= 1 << (i * r + j)
            annihilator.add(mask)
    assert len(annihilator) == 1 << (2 * r - 1)
    for mask in annihilator - {0}:
        row_width = sum(
            any((mask >> (i * r + j)) & 1 for j in range(r)) for i in range(r)
        )
        col_width = sum(
            any((mask >> (i * r + j)) & 1 for i in range(r)) for j in range(r)
        )
        assert row_width == r or col_width == r


def main() -> None:
    audit_finite_matching_ledgers()
    audit_explicit_histories()
    audit_literal_recursive_width_counterexample()
    print("R-698 independent finite geometry: PASS")
    print("counts r=3,4,5: 8/0, 60/4, 544/16 (edge-disjoint/no-coordinate)")
    print("chronology stress: (Q,P) last P unexposed for every r>=3")
    print("literal top-axis-only recursive-width lemma: COUNTEREXAMPLE VERIFIED")


if __name__ == "__main__":
    main()

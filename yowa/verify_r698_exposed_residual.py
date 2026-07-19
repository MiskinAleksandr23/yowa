#!/usr/bin/env python3
"""Exact finite ledger for R-698.

The occurrence set has size 2r.  A labelled all-two address coordinate is
a perfect matching; its label on a vertex is the edge containing that
vertex.  On four residual occurrences S, the coordinate is ``exposed''
when the restricted label multiset has a singleton.

The physical convention from R-485 is not encoded analytically here: for
a word (theta_1,...,theta_d), theta_d is the certified innermost letter.
The checker therefore distinguishes

    * exposure by at least one coordinate of the complete word, and
    * exposure by the last coordinate.

All calculations are integer/set calculations.
"""

from __future__ import annotations

from collections import Counter, deque
from itertools import combinations
from math import comb


Edge = tuple[int, int]
Matching = tuple[Edge, ...]


def canon_edge(x: int, y: int) -> Edge:
    return (x, y) if x < y else (y, x)


def canon_matching(edges: tuple[Edge, ...] | list[Edge]) -> Matching:
    return tuple(sorted(canon_edge(x, y) for x, y in edges))


def perfect_matchings(vertices: tuple[int, ...]):
    """Generate every unlabelled perfect matching exactly once."""
    if not vertices:
        yield ()
        return
    x = vertices[0]
    for j in range(1, len(vertices)):
        y = vertices[j]
        rest = vertices[1:j] + vertices[j + 1 :]
        for tail in perfect_matchings(rest):
            yield canon_matching([canon_edge(x, y), *tail])


def standard_p(r: int) -> Matching:
    return canon_matching([(2 * i, 2 * i + 1) for i in range(r)])


def cyclic_q(r: int) -> Matching:
    # b_i -- a_(i+1), so P union Q is one alternating 2r-cycle.
    return canon_matching(
        [(2 * i + 1, 2 * ((i + 1) % r)) for i in range(r)]
    )


def four_cycle_q(r: int) -> Matching:
    """For r>=4, make a 4-cycle on the first two P-edges.

    The remaining r-2 P-edges form one alternating cycle of length
    2(r-2).  This is edge-disjoint from P.
    """
    assert r >= 4
    edges: list[Edge] = [(1, 2), (3, 0)]
    for i in range(2, r):
        successor = i + 1 if i + 1 < r else 2
        edges.append((2 * i + 1, 2 * successor))
    return canon_matching(edges)


def edge_labels(matching: Matching) -> dict[int, int]:
    labels: dict[int, int] = {}
    for label, edge in enumerate(matching):
        for vertex in edge:
            if vertex in labels:
                raise AssertionError("not a matching")
            labels[vertex] = label
    return labels


def addresses(word: tuple[Matching, ...], n: int) -> tuple[tuple[int, ...], ...]:
    maps = [edge_labels(matching) for matching in word]
    return tuple(tuple(label_map[x] for label_map in maps) for x in range(n))


def is_injective_word(word: tuple[Matching, ...], n: int) -> bool:
    values = addresses(word, n)
    return len(set(values)) == n


def restricted_profile(matching: Matching, support: frozenset[int]) -> tuple[int, ...]:
    labels = edge_labels(matching)
    multiplicities = Counter(labels[x] for x in support)
    return tuple(sorted(multiplicities.values(), reverse=True))


def exposed(matching: Matching, support: frozenset[int]) -> bool:
    return 1 in restricted_profile(matching, support)


def invariant_under(matching: Matching, support: frozenset[int]) -> bool:
    return all((x in support) == (y in support) for x, y in matching)


def graph_components(matchings: tuple[Matching, ...], n: int) -> list[frozenset[int]]:
    adjacency = {x: set() for x in range(n)}
    for matching in matchings:
        for x, y in matching:
            adjacency[x].add(y)
            adjacency[y].add(x)
    unseen = set(range(n))
    out: list[frozenset[int]] = []
    while unseen:
        root = min(unseen)
        component = {root}
        queue = deque([root])
        unseen.remove(root)
        while queue:
            x = queue.popleft()
            for y in adjacency[x]:
                if y in unseen:
                    unseen.remove(y)
                    component.add(y)
                    queue.append(y)
        out.append(frozenset(component))
    return sorted(out, key=lambda component: (len(component), min(component)))


def deranged_matching_count(k: int) -> int:
    """Perfect matchings avoiding k prescribed disjoint edges."""
    def odd_double_factorial(j: int) -> int:
        if j <= 0:
            return 1
        out = 1
        for value in range(1, j + 1, 2):
            out *= value
        return out

    return sum(
        (-1) ** j * comb(k, j) * odd_double_factorial(2 * (k - j) - 1)
        for j in range(k + 1)
    )


def walsh_residual_support(a: Edge, c: Edge) -> frozenset[tuple[int, int]]:
    assert set(a).isdisjoint(c)
    return frozenset(
        [(x, y) for x in a for y in c] + [(y, x) for x in a for y in c]
    )


def complete_address_residual(
    left: frozenset[tuple[int, ...]], right: frozenset[tuple[int, ...]]
) -> frozenset[tuple[tuple[int, ...], tuple[int, ...]]]:
    assert len(left) == len(right) == 2
    assert left.isdisjoint(right)
    return frozenset(
        [(x, y) for x in left for y in right]
        + [(y, x) for x in left for y in right]
    )


def check_local_equivalence(r: int) -> None:
    """No singleton iff the four-set is matching-invariant."""
    vertices = tuple(range(2 * r))
    for matching in perfect_matchings(vertices):
        for support_tuple in combinations(vertices, 4):
            support = frozenset(support_tuple)
            assert exposed(matching, support) != invariant_under(matching, support)


def check_cyclic_chronological_counterhistory(r: int) -> None:
    """Depth two is injective but its licensed last P-letter is unexposed."""
    p = standard_p(r)
    q = cyclic_q(r)
    support = frozenset((0, 1, 2, 3))
    word = (q, p)  # R-485 convention: the last letter is evaluated first.

    assert not set(p).intersection(q)
    assert is_injective_word(word, 2 * r)
    assert restricted_profile(p, support) == (2, 2)
    assert not exposed(word[-1], support)
    assert restricted_profile(q, support) == (2, 1, 1)
    assert exposed(word[0], support)
    assert graph_components((p, q), 2 * r) == [frozenset(range(2 * r))]

    # A one-coordinate all-two word can never distinguish both endpoints
    # of any matching edge, so depth two is minimal.
    assert not is_injective_word((p,), 2 * r)
    assert not is_injective_word((q,), 2 * r)

    a, c = p[0], p[1]
    assert frozenset((*a, *c)) == support
    residual = walsh_residual_support(a, c)
    assert len(residual) == 8

    # Repeat the calculation on the literal complete word addresses.  The
    # eight Walsh cells are two disjoint 2x2 rectangles, and their four
    # row/column endpoints have exactly the occurrence profiles above in
    # every digit.
    complete = addresses(word, 2 * r)
    address_a = frozenset(complete[x] for x in a)
    address_c = frozenset(complete[x] for x in c)
    address_residual = complete_address_residual(address_a, address_c)
    assert len(address_residual) == 8
    four_endpoints = address_a | address_c
    for coordinate, matching in enumerate(word):
        digit_profile = tuple(
            sorted(Counter(x[coordinate] for x in four_endpoints).values(), reverse=True)
        )
        assert digit_profile == restricted_profile(matching, support)

    # If one insists on the displayed R-664 prefix (P,Q), its oldest Q
    # letter does expose every residual made from two distinct role/P
    # pairs.  Appending the next alternating P letter gives the first
    # failure for that prescribed prefix, without losing injectivity.
    displayed_prefix = (p, q)
    assert is_injective_word(displayed_prefix, 2 * r)
    for role in range(1, r):
        role_support = frozenset((*p[0], *p[role]))
        assert exposed(displayed_prefix[-1], role_support)
    displayed_continuation = (p, q, p)
    assert is_injective_word(displayed_continuation, 2 * r)
    assert not exposed(displayed_continuation[-1], support)


def exhaustive_q_ledger(r: int) -> Counter[tuple[int, ...]]:
    """Fix P and two of its edges; enumerate every edge-disjoint Q."""
    p = standard_p(r)
    support = frozenset((0, 1, 2, 3))
    ledger: Counter[tuple[int, ...]] = Counter()
    for q in perfect_matchings(tuple(range(2 * r))):
        if set(p).intersection(q):
            continue
        assert is_injective_word((q, p), 2 * r)
        assert restricted_profile(p, support) == (2, 2)
        ledger[restricted_profile(q, support)] += 1

        # The graph/component classification of "no coordinate exposes".
        no_coordinate_exposes = not exposed(p, support) and not exposed(q, support)
        invariant = invariant_under(p, support) and invariant_under(q, support)
        union_of_components = any(
            component == support for component in graph_components((p, q), 2 * r)
        )
        assert no_coordinate_exposes == invariant == union_of_components

    return ledger


def check_strong_no_coordinate_counterhistory(r: int) -> None:
    assert r >= 4
    p = standard_p(r)
    q = four_cycle_q(r)
    support = frozenset((0, 1, 2, 3))
    word = (q, p)

    assert not set(p).intersection(q)
    assert is_injective_word(word, 2 * r)
    assert restricted_profile(p, support) == (2, 2)
    assert restricted_profile(q, support) == (2, 2)
    assert all(not exposed(matching, support) for matching in word)
    assert support in graph_components((p, q), 2 * r)

    # Repeating the two matchings at arbitrary alternating depth changes
    # neither injectivity nor the absence of an exposed coordinate.
    for depth in range(2, 9):
        repeated = tuple(q if j % 2 == 0 else p for j in range(depth))
        assert is_injective_word(repeated, 2 * r)
        assert all(not exposed(matching, support) for matching in repeated)


def main() -> None:
    expected = {
        3: Counter({(2, 1, 1): 8}),
        4: Counter({(2, 2): 4, (2, 1, 1): 32, (1, 1, 1, 1): 24}),
        5: Counter({(2, 2): 16, (2, 1, 1): 240, (1, 1, 1, 1): 288}),
    }

    # Exhaust the local matching/four-set equivalence at the requested
    # arities.  This is 945*210 cases at r=5 and remains tiny.
    for r in (3, 4, 5):
        check_local_equivalence(r)
        check_cyclic_chronological_counterhistory(r)
        ledger = exhaustive_q_ledger(r)
        assert ledger == expected[r]
        assert sum(ledger.values()) == deranged_matching_count(r)
        assert ledger[(2, 2)] == 2 * deranged_matching_count(r - 2)

    for r in (4, 5, 6, 7, 8):
        check_strong_no_coordinate_counterhistory(r)

    # At r=3 a four-cycle component would leave two vertices.  Both P and
    # Q would have to match that complementary pair, contradicting edge
    # disjointness; exhaustive_q_ledger records zero (2,2) cases.
    assert expected[3][(2, 2)] == 0

    print("R-698 exposed-residual ledgers: PASS")
    for r in (3, 4, 5):
        ledger = expected[r]
        print(
            f"r={r}: edge-disjoint Q={sum(ledger.values())}; "
            f"Q profiles {dict(sorted(ledger.items()))}; "
            f"last-P chronological failures={sum(ledger.values())}; "
            f"no-coordinate failures={ledger[(2, 2)]}"
        )
    print("all-r: cyclic (Q,P) gives a depth-2 chronological counterhistory")
    print("all-r>=4: a 4-cycle component gives a no-coordinate counterhistory")


if __name__ == "__main__":
    main()

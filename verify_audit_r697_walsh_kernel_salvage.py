#!/usr/bin/env python3
"""Independent exact audit ledger for frozen R-697.

This checker is deliberately organized around ranks and annihilators rather
than the primary checker's atom enumeration.  It verifies the complete r=3
static common square inside V_5, proper-slab/face ranks and reverse-fibre
ranks, the r=4/r=5 pair-alias boundary, and the r=5 thin residual widths.
All arithmetic is over F_2 and uses Python integers as bit vectors.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations, product


def all_words(r: int, d: int) -> list[tuple[int, ...]]:
    return list(product(range(r), repeat=d))


def rank_f2(vectors: list[int]) -> int:
    pivots: dict[int, int] = {}
    for value in vectors:
        x = value
        while x:
            p = x.bit_length() - 1
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    return len(pivots)


def tensor_even_basis(r: int, d: int) -> tuple[list[tuple[int, ...]], list[int]]:
    """Pure-tensor basis of W_r^{tensor d}, W_r={even vectors}."""
    words = all_words(r, d)
    locate = {w: i for i, w in enumerate(words)}
    basis: list[int] = []
    for pivot_word in product(range(r - 1), repeat=d):
        vector = 0
        for choices in product((0, 1), repeat=d):
            word = tuple(
                pivot_word[q] if choices[q] == 0 else r - 1
                for q in range(d)
            )
            vector ^= 1 << locate[word]
        basis.append(vector)
    assert rank_f2(basis) == (r - 1) ** d
    return words, basis


def mask_of(words: list[tuple[int, ...]], support: set[tuple[int, ...]]) -> int:
    locate = {w: i for i, w in enumerate(words)}
    value = 0
    for word in support:
        value ^= 1 << locate[word]
    return value


def pairing(a: int, x: int) -> int:
    return (a & x).bit_count() & 1


def syndrome(a: int, basis: list[int]) -> tuple[int, ...]:
    return tuple(pairing(a, x) for x in basis)


def face_projection(
    vector: int, r: int, d: int, axis: int, label: int
) -> int:
    source_words = all_words(r, d)
    target_words = all_words(r, d - 1)
    target_pos = {w: i for i, w in enumerate(target_words)}
    out = 0
    for i, word in enumerate(source_words):
        if ((vector >> i) & 1) and word[axis] == label:
            reduced = word[:axis] + word[axis + 1 :]
            out ^= 1 << target_pos[reduced]
    return out


def slab_projection(
    vector: int, r: int, d: int, axis: int, labels: tuple[int, ...]
) -> int:
    block_size = r ** (d - 1)
    blocks = {label: j for j, label in enumerate(labels)}
    out = 0
    for label, block in blocks.items():
        out ^= face_projection(vector, r, d, axis, label) << (block * block_size)
    return out


def verify_recursive_static_ranks() -> None:
    """Verify the finite linear facts behind RP, P, and reverse channels."""
    ledgers = []
    for r, d in ((3, 4), (4, 3)):
        _, high = tensor_even_basis(r, d)
        _, low = tensor_even_basis(r, d - 1)
        low_rank = len(low)
        low_ambient = r ** (d - 1)
        for axis in range(d):
            for label in range(r):
                images = [face_projection(v, r, d, axis, label) for v in high]
                assert rank_f2(images) == low_rank
                for image in images:
                    assert rank_f2(low + [image]) == low_rank

            for size in range(1, r):
                for labels in combinations(range(r), size):
                    images = [slab_projection(v, r, d, axis, labels) for v in high]
                    assert rank_f2(images) == size * low_rank
                    for image in images:
                        for block in range(size):
                            piece = (image >> (block * low_ambient)) & (
                                (1 << low_ambient) - 1
                            )
                            assert rank_f2(low + [piece]) == low_rank

            # Homogeneous differences in a conditional remote fibre are
            # (x_0,...,x_{r-2}) with sum zero.  Use r-2 free coordinates and
            # the last coordinate as their sum, then project every coordinate
            # to a face.  Surjectivity gives constant affine fibre sizes.
            remote_count = r - 1
            reverse_vectors: list[int] = []
            for free_slot in range(r - 2):
                for v in high:
                    qv = face_projection(v, r, d, axis, 0)
                    reverse_vectors.append(
                        (qv << (free_slot * low_ambient))
                        ^ (qv << ((remote_count - 1) * low_ambient))
                    )
            reverse_rank = rank_f2(reverse_vectors)
            expected = (r - 2) * low_rank
            assert reverse_rank == expected
        ledgers.append((r, d, len(high), low_rank))
    print("recursive face/rank ledgers:", ledgers)


def verify_r3_common_square() -> None:
    r = 3
    pairs = [
        {(0, 0), (1, 1)},
        {(0, 2), (2, 1)},
        {(1, 2), (2, 0)},
    ]
    occurrences = [word for edge in pairs for word in sorted(edge)]
    assert len(occurrences) == 6 == len(set(occurrences))

    # Reconstruct both perfect matchings on the six occurrence slots.
    matchings: list[set[tuple[int, int]]] = []
    for q in range(2):
        assert Counter(w[q] for w in occurrences) == Counter({0: 2, 1: 2, 2: 2})
        matching = set()
        for label in range(r):
            slots = tuple(i for i, w in enumerate(occurrences) if w[q] == label)
            assert len(slots) == 2
            matching.add(slots)
        matchings.append(matching)
    assert matchings[0].isdisjoint(matchings[1])

    words2, basis2 = tensor_even_basis(r, 2)
    phases = [mask_of(words2, edge) for edge in pairs]
    phase_syndromes = [syndrome(a, basis2) for a in phases]
    assert phase_syndromes[0] == phase_syndromes[1] == phase_syndromes[2]
    assert any(phase_syndromes[0])

    # The original hard line is an annihilator word in V_3^perp.
    words3, basis3 = tensor_even_basis(r, 3)
    hard_support = {(role,) + u for role, edge in enumerate(pairs) for u in edge}
    hard = mask_of(words3, hard_support)
    assert hard.bit_count() == 6
    assert all(pairing(hard, v) == 0 for v in basis3)

    # Build both ordered copies in the same literal V_5 table.  This checks
    # coexistence/provenance inside the static hierarchy more strongly than
    # checking the residual alone.
    words5, basis5 = tensor_even_basis(r, 5)
    copied: list[int] = []
    copied_supports: list[set[tuple[int, ...]]] = []
    for direction in (0, 1):
        support: set[tuple[int, ...]] = set()
        for role, edge in enumerate(pairs):
            if direction == 0:
                block = {(role,) + x + y for x in pairs[0] for y in edge}
            else:
                block = {(role,) + x + y for x in edge for y in pairs[0]}
            support ^= block
        exponent = mask_of(words5, support)
        assert exponent.bit_count() == 12
        assert all(pairing(exponent, v) == 0 for v in basis5)
        copied.append(exponent)
        copied_supports.append(support)

    cancellation = copied[0] ^ copied[1]
    assert cancellation != 0
    assert all(pairing(cancellation, v) == 0 for v in basis5)
    assert not any(word[0] == 0 for word in copied_supports[0] ^ copied_supports[1])

    # Each remote block is the advertised nonzero weight-eight residual in
    # V_4^perp.  Projection to the two remote role slabs has full dimension
    # 2 dim(V_4), hence their Haar law is exactly the product law.
    words4, basis4 = tensor_even_basis(r, 4)
    for role in (1, 2):
        block_support = {
            word[1:]
            for word in (copied_supports[0] ^ copied_supports[1])
            if word[0] == role
        }
        residual = mask_of(words4, block_support)
        assert residual.bit_count() == 8
        assert all(pairing(residual, v) == 0 for v in basis4)

    remote_projection = [slab_projection(v, r, 5, 0, (1, 2)) for v in basis5]
    assert rank_f2(remote_projection) == 2 * len(basis4) == len(basis5)
    print("r=3 literal common square: hard/copies/residual/product PASS")


def pair_alias_count(r: int) -> tuple[int, dict[tuple[int, ...], list[tuple[int, int]]]]:
    words, basis = tensor_even_basis(r, 2)
    classes: defaultdict[tuple[int, ...], list[tuple[int, int]]] = defaultdict(list)
    for i, j in combinations(range(len(words)), 2):
        exponent = (1 << i) ^ (1 << j)
        syn = syndrome(exponent, basis)
        assert any(syn), "a two-cell phase must be nonzero on V_2 for r>=3"
        classes[syn].append((i, j))
    aliases = 0
    for edges in classes.values():
        for left, right in combinations(edges, 2):
            if set(left).isdisjoint(right):
                aliases += 1
    return aliases, classes


def verify_alias_and_width_boundary() -> None:
    counts = {r: pair_alias_count(r)[0] for r in (3, 4, 5)}
    assert counts == {3: 27, 4: 24, 5: 0}

    # An explicit r=4 equality case: complementary pairs in one full line.
    words4, basis4 = tensor_even_basis(4, 2)
    locate4 = {w: i for i, w in enumerate(words4)}
    left = (1 << locate4[(0, 0)]) ^ (1 << locate4[(0, 1)])
    right = (1 << locate4[(0, 2)]) ^ (1 << locate4[(0, 3)])
    assert syndrome(left, basis4) == syndrome(right, basis4)
    assert (left ^ right).bit_count() == 4

    # The globally injective r=5 P/Q word has residual width at most four
    # in every one of the four chronological square axes.
    addresses = [
        (0, 4), (0, 0), (1, 0), (1, 1), (2, 1),
        (2, 2), (3, 2), (3, 3), (4, 3), (4, 4),
    ]
    assert len(addresses) == len(set(addresses)) == 10
    for coordinate in (0, 1):
        assert Counter(a[coordinate] for a in addresses) == Counter(
            {j: 2 for j in range(5)}
        )
    target = set(addresses[:2])
    for role in range(1, 5):
        remote = set(addresses[2 * role : 2 * role + 2])
        assert target.isdisjoint(remote)
        residual_support = {x + y for x in target for y in remote}
        residual_support ^= {x + y for x in remote for y in target}
        widths = [
            len({word[q] for word in residual_support})
            for q in range(4)
        ]
        assert len(residual_support) == 8
        assert max(widths) <= 4 < 5
    print("pair-alias counts and strict-width boundary:", counts)


def verify_thin_sector_small_exhaustion() -> None:
    # Exhaust the first nontrivial R-394 instances.  This is not used as a
    # proof of Theorem 2.1, whose induction is audited in prose, but it is an
    # independent counterexample search at and below the claimed boundary.
    results = []
    for r in (3, 4):
        words, basis = tensor_even_basis(r, 2)
        survivors = []
        for beta in range(1 << len(words)):
            support = [words[i] for i in range(len(words)) if (beta >> i) & 1]
            widths = [len({w[q] for w in support}) for q in range(2)]
            thin = all(width < r for width in widths)
            deterministic = not any(syndrome(beta, basis))
            if thin and deterministic:
                survivors.append(beta)
        assert survivors == [0]
        results.append((r, len(words), len(survivors)))
    print("thin-sector exhaustive searches:", results)


def main() -> None:
    verify_recursive_static_ranks()
    verify_r3_common_square()
    verify_alias_and_width_boundary()
    verify_thin_sector_small_exhaustion()
    print("independent R-697 audit ledgers: PASS")


if __name__ == "__main__":
    main()

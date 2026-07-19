#!/usr/bin/env python3
"""Independent finite audit for R-757 parity-selector capacity.

This script does not import the primary checker.  It verifies the finite
linear algebra, full deleted-square proper faces, normalization, collision
counts, and rare-selector arithmetic used by the hostile audit.  It does
not certify off-diagonal one-T graph origin or multiple mixing.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r757_parity_selector_capacity.md"
AUDIT = ROOT / "audit_r757_parity_selector_capacity.md"

FROZEN = {
    "r757_parity_selector_capacity.md":
        "27feaff38b5ca20d099a31d4dd26c5d1e48003f345efb83d08a83137869aab01",
    "verify_r757_parity_selector_capacity.py":
        "ed3fafadecab64561cb61097f2b43854dcb432eb43879ce14fe4f6383557b21d",
    "r756_markov_pair_coherence.md":
        "4ee9de0fc3bc371ee13c6b9b4012ec8102c9e37027eb566e68457995be68d1db",
    "r754_same_row_rematching_coherence.md":
        "0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
}


def check_frozen_scope():
    for name, expected in FROZEN.items():
        actual = sha256((ROOT / name).read_bytes()).hexdigest()
        assert actual == expected, (name, actual, expected)

    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    primary_markers = (
        "the full deleted square has all proper faces product",
        "Delta C_Q={(c,c):c in C_Q}",
        "zero-extension",
        "A_0^D=delta_M |D_M|=M^(t/2)",
        "cross-arm Gram diagonal intentionally remains illegal",
        "structures not representable as linear",
        "No integers `n_(d,i)` are supplied",
    )
    audit_markers = (
        "ACCEPT after corrections",
        "full `2t`-role deleted square",
        "arbitrary nonlinear selectors",
        "The constants and exponent are correct",
        "genuine marked nonproduct one-`T` provenance remains open",
        "No statement here settles the universal implication",
    )
    for marker in primary_markers:
        assert marker in primary, marker
    for marker in audit_markers:
        assert marker in audit, marker

    forbidden = (
        r"one-T graph origin[^\n]{0,100}(?:proved|constructed)",
        r"counterexample to (?:the )?Rokhlin",
        r"proof of (?:the )?Rokhlin multiple-mixing",
        r"unconditional(?:ly)? closes G_pair-coherence",
    )
    joined = primary + "\n" + audit
    for pattern in forbidden:
        assert re.search(pattern, joined, re.IGNORECASE) is None, pattern


def reduce_basis(rows):
    pivots = {}
    for row in rows:
        value = row
        while value:
            p = value.bit_length() - 1
            if p in pivots:
                value ^= pivots[p]
            else:
                pivots[p] = value
                break
    return tuple(pivots[p] for p in sorted(pivots, reverse=True))


def rank(rows):
    return len(reduce_basis(rows))


def span(rows):
    answer = {0}
    for row in reduce_basis(rows):
        answer |= {x ^ row for x in tuple(answer)}
    return frozenset(answer)


def role_mask(m, role):
    return ((1 << m) - 1) << (m * role)


def query(label, m):
    value = 0
    for role, coordinate in enumerate(label):
        value |= 1 << (role * m + coordinate)
    return value


def singleton_projections_injective(rows, m, t):
    d = rank(rows)
    return all(
        rank([row & role_mask(m, role) for row in rows]) == d
        for role in range(t)
    )


def section(rows, m, t):
    code = span(rows)
    return tuple(
        label for label in product(range(m), repeat=t)
        if query(label, m) in code
    )


def check_capacity_and_equality():
    for m, t in ((2, 2), (2, 3), (3, 2)):
        catalogue = tuple(query(label, m) for label in product(range(m), repeat=t))
        for bits in range(1 << len(catalogue)):
            rows = [row for j, row in enumerate(catalogue) if bits >> j & 1]
            if not singleton_projections_injective(rows, m, t):
                continue
            learned = section(rows, m, t)
            assert rank(rows) <= m
            assert len(learned) <= m
            if len(learned) == m:
                assert rank(rows) == m
                for role in range(t):
                    assert {label[role] for label in learned} == set(range(m))

    # Explicit equality graph: all learned rows are the permutation graph.
    m, t = 3, 3
    p = (2, 0, 1)
    q = (1, 2, 0)
    rows = [query((e, p[e], q[e]), m) for e in range(m)]
    assert singleton_projections_injective(rows, m, t)
    assert set(section(rows, m, t)) == {(e, p[e], q[e]) for e in range(m)}


def syndrome(rows, x):
    value = 0
    for j, row in enumerate(rows):
        value |= (((row & x).bit_count() & 1) << j)
    return value


def square_single_deletion_product(rows, m, t):
    """Directly enumerate rho={(x0,x1):Qx0=Qx1} and delete each block."""
    n = m * t
    total_pairs = 1 << (2 * n - rank(rows))
    for deleted in range(2 * t):
        deleted_copy, deleted_role = divmod(deleted, t)
        counts = Counter()
        for x0 in range(1 << n):
            sx = syndrome(rows, x0)
            for x1 in range(1 << n):
                if syndrome(rows, x1) != sx:
                    continue
                key = 0
                shift = 0
                for copy, x in enumerate((x0, x1)):
                    for role in range(t):
                        if (copy, role) == (deleted_copy, deleted_role):
                            continue
                        key |= ((x >> (m * role)) & ((1 << m) - 1)) << shift
                        shift += m
                counts[key] += 1
        states = 1 << (m * (2 * t - 1))
        if sum(counts.values()) != total_pairs:
            return False
        if len(counts) != states or len(set(counts.values())) != 1:
            return False
    return True


def check_full_deleted_square():
    m, t = 2, 2
    exact = [query((0, 1), m), query((1, 0), m)]
    bad = [1 << 0]
    redundant_exact = exact + [exact[0] ^ exact[1]]
    for rows in ([], exact, redundant_exact, bad):
        assert square_single_deletion_product(rows, m, t) == (
            singleton_projections_injective(rows, m, t)
        )


def anchor_face_tv(rows, m, t, missing):
    n = m * t
    keep_mask = ((1 << n) - 1) ^ role_mask(m, missing)
    joint = Counter()
    outs = Counter()
    faces = Counter()
    for x in range(1 << n):
        y = syndrome(rows, x)
        face = x & keep_mask
        joint[y, face] += 1
        outs[y] += 1
        faces[face] += 1
    total = 1 << n
    tv = Fraction()
    for y in outs:
        for face in faces:
            tv += abs(
                Fraction(joint[y, face], total)
                - Fraction(outs[y] * faces[face], total * total)
            )
    return tv / 2


def check_tv_formula():
    m, t = 2, 2
    examples = (
        [],
        [query((0, 1), m), query((1, 0), m)],
        [1 << bit for bit in range(m * t)],
        [query((0, 0), m)],
    )
    for rows in examples:
        d = rank(rows)
        for missing in range(t):
            d_i = rank([row & role_mask(m, missing) for row in rows])
            assert anchor_face_tv(rows, m, t, missing) == (
                1 - Fraction(1, 2 ** (d - d_i))
            )


def raw_diagonal_releases(weights, m, t):
    answer = []
    for released in range(t + 1):
        total = Fraction()
        for tail in product(range(m), repeat=t - released):
            prefixes = tuple(product(range(m), repeat=released))
            for left in prefixes:
                for right in prefixes:
                    if left == right:
                        total += weights.get(left + tail, Fraction())
        answer.append(total)
    return answer


def check_permutation_trace_and_zero_extension():
    m = 3
    for t in (2, 3):
        systems = tuple(product(tuple(permutations(range(m))), repeat=t - 1))
        multiplicity = Counter()
        for system in systems:
            for e in range(m):
                multiplicity[(e,) + tuple(p[e] for p in system)] += 1
        weights = {
            label: Fraction(multiplicity[label], len(systems))
            for label in product(range(m), repeat=t)
        }
        assert set(weights.values()) == {Fraction(1, m ** (t - 1))}
        releases = raw_diagonal_releases(weights, m, t)
        assert releases == [Fraction(m)] * (t + 1)
        assert releases[0] ** 2 / m ** t == Fraction(m ** 2, m ** t)

    selected = {(0, 1, 2): Fraction(2), (2, 0, 1): Fraction(5)}
    releases = raw_diagonal_releases(selected, 3, 3)
    assert releases == [Fraction(7)] * 4


def edge(u, v):
    return tuple(sorted((u, v)))


def is_arm_legal(items):
    vertices = [u for item in items for u in item]
    return len(vertices) == len(set(vertices))


def factorization(n):
    fixed = n - 1
    answer = []
    for r in range(n - 1):
        matching = [edge(fixed, r)]
        for k in range(1, n // 2):
            matching.append(edge((r + k) % (n - 1), (r - k) % (n - 1)))
        answer.append(tuple(matching))
    return tuple(answer)


def check_one_factor_legality():
    for n, t in ((8, 2), (12, 3)):
        all_edges = set(combinations(range(n), 2))
        factors = factorization(n)
        assert {item for factor in factors for item in factor} == all_edges
        maps = [dict() for _ in range(t)]
        for factor in factors:
            for start in range(0, len(factor), t):
                group = factor[start:start + t]
                assert len(group) == t and is_arm_legal(group)
                for j, source in enumerate(group):
                    for role in range(t):
                        maps[role][source] = group[(j + role) % t]
        assert all(set(mapping) == all_edges for mapping in maps)
        assert all(set(mapping.values()) == all_edges for mapping in maps)
        assert all(
            is_arm_legal(tuple(mapping[source] for mapping in maps))
            for source in all_edges
        )


def translate(item, shift, n):
    return edge((item[0] + shift) % n, (item[1] + shift) % n)


def vertex_edge_rows(n, shifts):
    rows = []
    supports = []
    for source in combinations(range(n), 2):
        items = tuple(translate(source, c, n) for c in shifts)
        codeword = 0
        for role, item in enumerate(items):
            codeword |= ((1 << item[0]) | (1 << item[1])) << (role * n)
        rows.append(codeword)
        supports.append(items)
    return tuple(rows), tuple(supports)


def check_vertex_even_code():
    for n, shifts in ((7, (0, 1)), (9, (0, 1, 3))):
        t = len(shifts)
        rows, supports = vertex_edge_rows(n, shifts)
        assert rank(rows) == n - 1
        for role in range(t):
            mask = ((1 << n) - 1) << (role * n)
            assert rank([row & mask for row in rows]) == n - 1
        weight_two_section = {
            word for word in span(rows)
            if all(
                ((word >> (role * n)) & ((1 << n) - 1)).bit_count() == 2
                for role in range(t)
            )
        }
        assert weight_two_section == set(rows)
        legal = sum(is_arm_legal(items) for items in supports)
        assert comb(n, 2) - n * comb(t, 2) <= legal <= comb(n, 2)
        if t == 2:
            assert legal == comb(n, 2) - n
        # A duplicated Gram diagonal can never be full cross-arm legal.
        assert all(not is_arm_legal(items + items) for items in supports)


def legal_catalogue_size(n, t):
    answer = 1
    for role in range(t):
        answer *= comb(n - 2 * role, 2)
    return answer


def check_rare_scale():
    # Exact rational critical example: M=4, t=3, delta=4^(3/2)/4^3=1/8.
    m, t = 4, 3
    delta = Fraction(1, 8)
    trace = delta * m ** t
    assert trace == 8 and trace * trace == m ** t
    branch_tv = 1 - Fraction(1, 2 ** ((t - 1) * m))
    epsilon = delta * branch_tv
    assert epsilon <= delta
    assert trace <= m + 2 * t * epsilon * m ** t

    for t in (2, 3, 4):
        ratios = []
        for n in (8 * t + 1, 16 * t + 1, 32 * t + 1):
            m = comb(n, 2)
            legal = legal_catalogue_size(n, t)
            assert legal > m ** (t / 2)
            ratios.append(Fraction(legal, m ** t))
        assert ratios[0] < ratios[1] < ratios[2] < 1


def main():
    check_frozen_scope()
    check_capacity_and_equality()
    check_full_deleted_square()
    check_tv_formula()
    check_permutation_trace_and_zero_extension()
    check_one_factor_legality()
    check_vertex_even_code()
    check_rare_scale()
    print("Independent R-757 parity-selector hostile audit passed.")


if __name__ == "__main__":
    main()

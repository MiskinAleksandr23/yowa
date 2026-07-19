#!/usr/bin/env python3
"""Independent finite ledgers for the R-576 audit of R-572.

The script deliberately rederives the finite identities rather than importing
the R-572 checker.  Infinite iid/one-end assertions are proved in the audit
text; the ledgers here test all finite algebra on which those proofs depend.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations, product


def parity(x: int) -> int:
    return x.bit_count() & 1


def gf2_rank(rows: tuple[int, ...]) -> int:
    pivots: dict[int, int] = {}
    for value in rows:
        x = value
        while x:
            bit = x.bit_length() - 1
            if bit in pivots:
                x ^= pivots[bit]
            else:
                pivots[bit] = x
                break
    return len(pivots)


def subset_boundary(rows: tuple[int, ...], mask: int) -> int:
    answer = 0
    for e, row in enumerate(rows):
        if mask >> e & 1:
            answer ^= row
    return answer


def audit_es_and_random_cluster() -> None:
    # Exhaust all ordered three-row binary matroids on three vertices,
    # including loops and repeated/dependent rows.
    kappas = (Fraction(1, 2), Fraction(1, 3), Fraction(2, 5))
    ps = tuple(2 * k / (1 + k) for k in kappas)
    for rows in product(range(8), repeat=3):
        z: dict[int, Fraction] = {}
        for mask in range(8):
            weight = Fraction(1)
            for e, kappa in enumerate(kappas):
                if mask >> e & 1:
                    weight *= kappa
            f = subset_boundary(rows, mask)
            z[f] = z.get(f, Fraction(0)) + weight

        spin_weights: list[Fraction] = []
        for x in range(8):
            weight = Fraction(1)
            for row, kappa in zip(rows, kappas):
                sign = -1 if parity(row & x) else 1
                weight *= 1 + kappa * sign
            spin_weights.append(weight)
        denominator = sum(spin_weights)
        for f in range(8):
            numerator = sum(
                weight * (-1 if parity(f & x) else 1)
                for x, weight in enumerate(spin_weights)
            )
            assert Fraction(numerator, denominator) == Fraction(z.get(f, 0), z[0])

        # Compute the random-cluster conditional from its rank weight in
        # every context, not merely from the two displayed formulas.
        for e in range(3):
            others = [h for h in range(3) if h != e]
            for bits in range(4):
                closed_rows = tuple(rows[h] for j, h in enumerate(others) if bits >> j & 1)
                r0 = gf2_rank(closed_rows)
                r1 = gf2_rank(closed_rows + (rows[e],))
                common = Fraction(1, 2**r0)
                weight0 = common * (1 - ps[e])
                weight1 = Fraction(1, 2**r1) * ps[e]
                conditional = weight1 / (weight0 + weight1)
                expected = ps[e] if r1 == r0 else ps[e] / (2 - ps[e])
                assert conditional == expected
                assert conditional >= kappas[e]


def audit_latent_full_conditioning() -> None:
    # An adversarial correlated latent backbone law.  Independent private
    # sprinkles must retain the lower insertion bound after observing all
    # other OR-output indicators.
    b_law = {
        0b000: Fraction(1, 10),
        0b011: Fraction(2, 10),
        0b101: Fraction(3, 10),
        0b110: Fraction(1, 10),
        0b111: Fraction(3, 10),
    }
    kappas = (Fraction(1, 3), Fraction(1, 4), Fraction(1, 5))
    eta_law: dict[int, Fraction] = {}
    for backbone, pb in b_law.items():
        for sprinkle in range(8):
            probability = pb
            for e, kappa in enumerate(kappas):
                probability *= kappa if sprinkle >> e & 1 else 1 - kappa
            eta = backbone | sprinkle
            eta_law[eta] = eta_law.get(eta, Fraction(0)) + probability
    assert sum(eta_law.values()) == 1

    for e, kappa in enumerate(kappas):
        other_positions = tuple(h for h in range(3) if h != e)
        for observed in range(4):
            denominator = Fraction(0)
            numerator = Fraction(0)
            for eta, probability in eta_law.items():
                other_code = sum(((eta >> h) & 1) << j for j, h in enumerate(other_positions))
                if other_code == observed:
                    denominator += probability
                    if eta >> e & 1:
                        numerator += probability
            if denominator:
                assert numerator / denominator >= kappa


def record_parents(values: tuple[int, ...]) -> tuple[int, ...]:
    parents = []
    for i in range(len(values) - 1):
        parent = next(j for j in range(i + 1, len(values)) if values[j] < values[i])
        parents.append(parent)
    return tuple(parents)


def ancestor_chain(parents: tuple[int, ...], i: int) -> tuple[int, ...]:
    chain = [i]
    while i < len(parents):
        i = parents[i]
        chain.append(i)
    return tuple(chain)


def audit_record_tree() -> None:
    # Right sentinel -2 is below every permuted label, so every finite
    # parent chain is defined.  A conceptual left sentinel -1 supplies L_j.
    size = 6
    for order in permutations(range(size)):
        values = tuple(order) + (-2,)
        parents = record_parents(values)
        root = size

        # Increasing parents imply acyclicity; every vertex reaches root.
        for i, parent in enumerate(parents):
            assert parent > i
            assert ancestor_chain(parents, i)[-1] == root

        # Finite version of the L_j interception and descendant-cone proof.
        left_guard_value = -1
        for j in range(size):
            lower_left = [i for i in range(j) if values[i] < values[j]]
            last_lower = max(lower_left) if lower_left else -1
            for i, parent in enumerate(parents):
                if parent == j:
                    assert last_lower < i < j
            descendants = [i for i in range(j) if j in ancestor_chain(parents, i)]
            assert all(i > last_lower for i in descendants)
            if last_lower == -1:
                assert left_guard_value < values[j]

        # A first future observation below the whole intervening minimum is
        # visited by both record chains, so arbitrary pairs coalesce.
        for a in range(size):
            for b in range(a + 1, size):
                threshold = min(values[a : b + 1])
                k = next(j for j in range(b + 1, size + 1) if values[j] < threshold)
                assert k in ancestor_chain(parents, a)
                assert k in ancestor_chain(parents, b)

    # Exact type law by order enumeration.
    for d in range(1, 8):
        good = 0
        for order in permutations(range(d + 1)):
            if all(order[j] > order[0] for j in range(1, d)) and order[d] < order[0]:
                good += 1
        assert Fraction(good, len(tuple(permutations(range(d + 1))))) == Fraction(1, d * (d + 1))


def filter_p(d: int) -> int:
    g = 0b111
    return g ^ (g << (4 * d))


def tree_path_edges(parents: tuple[int, ...], a: int, b: int) -> list[int]:
    chain_a = ancestor_chain(parents, a)
    chain_b = ancestor_chain(parents, b)
    set_b = set(chain_b)
    meet = next(v for v in chain_a if v in set_b)
    children: list[int] = []
    v = a
    while v != meet:
        children.append(v)
        v = parents[v]
    v = b
    while v != meet:
        children.append(v)
        v = parents[v]
    return children


def audit_all_path_telescoping() -> None:
    values = (8, 5, 7, 3, 9, 6, 2, 4, 1, 0, -1)
    parents = record_parents(values)
    g = 0b111
    for a in range(10):
        for b in range(10):
            total = 0
            for child in tree_path_edges(parents, a, b):
                d = parents[child] - child
                total ^= filter_p(d) << (4 * child)
            assert total == (g << (4 * a)) ^ (g << (4 * b))


def audit_phase_action_and_recovery() -> None:
    # Exact suspension bookkeeping: four unit rerootings shift the U-index
    # once and the sprinkle base four times, on every initial phase.
    for initial_phase in range(4):
        phase, u_offset, xi_offset = initial_phase, 0, 0
        for _ in range(4):
            if phase:
                phase -= 1
            else:
                phase = 3
                u_offset += 1
            xi_offset += 1
        assert (phase, u_offset, xi_offset) == (initial_phase, 1, 4)

    # Every length-three residue interval meets the backbone residue set in
    # at least two sites, so both triples of every row attach directly.
    for phase in range(4):
        backbone = {phase, (phase + 1) % 4, (phase + 2) % 4}
        for base in range(4):
            triple = {base, (base + 1) % 4, (base + 2) % 4}
            assert len(triple & backbone) >= 2

    # At a nonphase base, q_D is the probability that the first D types are
    # all closed.  Uniformly q_D >= 1-sum kappa_d >= 3/4.  Thus the chance
    # of seeing no empty base among N independent bases is <=4^{-N}.
    for D in range(1, 30):
        q_d = Fraction(1)
        kappa_sum = Fraction(0)
        for d in range(1, D + 1):
            kappa = Fraction(1, 2 ** (d + 2))
            q_d *= 1 - kappa
            kappa_sum += kappa
        assert q_d >= 1 - kappa_sum > Fraction(3, 4)
        for n in range(1, 8):
            assert (1 - q_d) ** n < Fraction(1, 4**n)


def poly_divmod(a: int, b: int) -> tuple[int, int]:
    quotient = 0
    while a and a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def audit_laurent_and_energy_ledger() -> None:
    g = 0b111
    for d in range(1, 40):
        p = filter_p(d)
        quotient, remainder = poly_divmod(p, g)
        assert remainder == 0
        assert quotient == (1 | (1 << (4 * d)))
        support = [i for i in range(p.bit_length()) if p >> i & 1]
        assert support == [0, 1, 2, 4 * d, 4 * d + 1, 4 * d + 2]
        assert len(support) == 6 and min(b - a for a, b in zip(support, support[1:])) == 1

    for n in range(1, 241):
        quotient, remainder = poly_divmod(1 | (1 << n), g)
        assert (remainder == 0) == (n % 3 == 0)
        if remainder:
            continue
        k = n // 3
        expected = sum((1 << (3 * j)) | (1 << (3 * j + 1)) for j in range(k))
        assert quotient == expected
        by_residue = [tuple(i for i in range(expected.bit_length()) if expected >> i & 1 and i % 4 == r) for r in range(4)]
        even = all(len(vertices) % 2 == 0 for vertices in by_residue)
        assert even == (k % 4 == 0)
        if not even:
            continue
        m = k // 4
        assert [len(vertices) for vertices in by_residue] == [2 * m] * 4

        # Pairing proves that |boundary|/2 is the exact minimum in the
        # relaxed complete same-residue catalog.  Therefore the universal
        # lower bound of m edges per nonbackbone residue cannot be defeated
        # by long excursions or cancellation outside the target interval.
        for vertices in by_residue:
            paired_boundary = 0
            edges = 0
            for left, right in zip(vertices[::2], vertices[1::2]):
                assert right > left and (right - left) % 4 == 0
                paired_boundary ^= (1 << left) | (1 << right)
                edges += 1
            target_boundary = sum(1 << v for v in vertices)
            assert paired_boundary == target_boundary and edges == m
        for phase in range(4):
            paid = sum(len(by_residue[r]) // 2 for r in range(4) if r != phase)
            assert paid == 3 * m


def main() -> None:
    audit_es_and_random_cluster()
    audit_latent_full_conditioning()
    audit_record_tree()
    audit_all_path_telescoping()
    audit_phase_action_and_recovery()
    audit_laurent_and_energy_ledger()
    print("R-576 independent insertion-energy audit ledgers: PASS")


if __name__ == "__main__":
    main()

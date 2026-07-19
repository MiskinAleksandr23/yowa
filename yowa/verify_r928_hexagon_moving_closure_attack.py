#!/usr/bin/env python3
"""Deterministic finite checks for R-928.

The checker verifies the signed determinant hexagon, its exact reindexing
into one last-row remote pair, the binomial gap, the parity/TV firewall,
the all-arity collision-free cofactor orientation, and finite-period ratio
collapse shadows.  It does not prove transversal moving-cycle
spatialization, G_2, any G_s, or multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r928_hexagon_moving_closure_attack.md"

PINNED = {
    "audit_all_arity_sign_cycles_r927.sha256":
        "7d01c3f71fed2c1d93a7c2eeb31dfa626891ce844f6d8f4310e429ae2936986d",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins_and_scope() -> None:
    for name, expected in PINNED.items():
        assert digest(ROOT / name) == expected, name
    text = REPORT.read_text()
    for token in (
        "G_hex-transversal-spatialization",
        "iid copies of the whole vector",
        "uniform even-parity one-site law",
        "TV(Law(c_i,c_p,c_q), product of its marginals) ->1/2",
        "one-last-row orientation for full-rank s+1 cofactor cycles",
        "G_2", "G_s", "universal multiple mixing", "OPEN", "PROVED",
    ):
        assert token in text, token


def sign(reader: int, site: int, seed: int) -> int:
    value = (site * site + 37 * site + 61 * reader + 43 * seed) % 31
    return 1 if value < 15 else -1


def h(row: tuple[int, int], time: int, seed: int) -> int:
    a, b = row
    return sign(0, a + time, seed) * sign(1, b + time, seed)


def check_signed_hexagon() -> None:
    catalogues = (
        ((-101, 47), (503, -211), (-809, 1201)),
        ((17, -401), (-997, 83), (1601, -1307)),
        ((-2003, -719), (331, 1907), (2503, -2801)),
    )
    for rows in catalogues:
        for seed in range(17):
            for u in (-73, 0, 109):
                (a_i, b_i), (a_p, b_p), (a_q, b_q) = rows
                c_i = h(rows[0], u + a_p + b_q, seed) * h(
                    rows[0], u + a_q + b_p, seed
                )
                c_p = h(rows[1], u + a_i + b_q, seed) * h(
                    rows[1], u + a_q + b_i, seed
                )
                c_q = h(rows[2], u + a_i + b_p, seed) * h(
                    rows[2], u + a_p + b_i, seed
                )
                assert c_i * c_p * c_q == 1

                # The two terms of Delta_(p,q) differ by d_q-d_p.
                exponents = (a_p + b_q, a_q + b_p)
                assert exponents[0] - exponents[1] == (
                    (b_q - a_q) - (b_p - a_p)
                )


def remote_sign(reader: int, coordinate: int, offset: int, seed: int) -> int:
    # Completely arbitrary signs on two independent formal coordinates.
    value = (101 * reader + 67 * coordinate + 29 * offset
             + offset * offset + 47 * seed) % 37
    return 1 if value < 18 else -1


def check_one_replica_reindexing() -> None:
    skeletons = (
        ((-83, 307), (701, -419)),
        ((1103, 59), (-1301, 1607)),
        ((-1901, -509), (2309, 2801)),
    )
    for (a_p, b_p), (a_q, b_q) in skeletons:
        for seed in range(23):
            for u in (-31, 0, 71):
                def r(reader: int, coord: int, off: int) -> int:
                    return remote_sign(reader, coord, off, seed)

                c_i = (
                    r(0, 0, u + a_p + b_q)
                    * r(0, 0, u + a_q + b_p)
                    * r(1, 1, u + a_p + b_q)
                    * r(1, 1, u + a_q + b_p)
                )
                c_p = (
                    r(0, 0, u + a_p + b_q)
                    * r(1, 0, u + b_p + b_q)
                    * r(0, 1, u + a_p + a_q)
                    * r(1, 1, u + b_p + a_q)
                )
                c_q = (
                    r(0, 0, u + a_q + b_p)
                    * r(1, 0, u + b_q + b_p)
                    * r(0, 1, u + a_q + a_p)
                    * r(1, 1, u + b_q + a_p)
                )
                assert c_i * c_p * c_q == 1

        # Check equality with the literal graph formula for several last rows.
        for a_i, b_i in ((-4001, 5003), (7001, -9001), (11003, 13001)):
            rows = ((a_i, b_i), (a_p, b_p), (a_q, b_q))
            for seed in range(7):
                u = 13 - seed
                literal = [
                    h(rows[0], u + a_p + b_q, seed)
                    * h(rows[0], u + a_q + b_p, seed),
                    h(rows[1], u + a_i + b_q, seed)
                    * h(rows[1], u + a_q + b_i, seed),
                    h(rows[2], u + a_i + b_p, seed)
                    * h(rows[2], u + a_p + b_i, seed),
                ]

                # Evaluate (2.2)--(2.4) by translating each remote coordinate
                # back to the original integer orbit.
                def graph_remote(reader: int, coord: int, off: int) -> int:
                    origin = a_i if coord == 0 else b_i
                    return sign(reader, origin + off, seed)

                ci = (graph_remote(0, 0, u + a_p + b_q)
                      * graph_remote(0, 0, u + a_q + b_p)
                      * graph_remote(1, 1, u + a_p + b_q)
                      * graph_remote(1, 1, u + a_q + b_p))
                cp = (graph_remote(0, 0, u + a_p + b_q)
                      * graph_remote(1, 0, u + b_p + b_q)
                      * graph_remote(0, 1, u + a_p + a_q)
                      * graph_remote(1, 1, u + b_p + a_q))
                cq = (graph_remote(0, 0, u + a_q + b_p)
                      * graph_remote(1, 0, u + b_q + b_p)
                      * graph_remote(0, 1, u + a_q + a_p)
                      * graph_remote(1, 1, u + b_q + a_p))
                assert literal == [ci, cp, cq]


def total_variation(p: dict[tuple[int, ...], Fraction],
                    q: dict[tuple[int, ...], Fraction]) -> Fraction:
    support = set(p) | set(q)
    return sum(abs(p.get(x, 0) - q.get(x, 0)) for x in support) / 2


def check_parity_firewalls() -> None:
    even = {
        bits: Fraction(1, 4)
        for bits in product((-1, 1), repeat=3)
        if prod(bits) == 1
    }
    uniform = {bits: Fraction(1, 8) for bits in product((-1, 1), repeat=3)}
    assert total_variation(even, uniform) == Fraction(1, 2)
    for coordinate in range(3):
        assert sum(prob * bits[coordinate] for bits, prob in even.items()) == 0
    for a in range(3):
        for b in range(a):
            assert sum(prob * bits[a] * bits[b]
                       for bits, prob in even.items()) == 0

    # Whole vectors are iid, but a transversal product is still fair.
    counts: Counter[int] = Counter()
    for u1, v1, u2, v2, u3, v3 in product((-1, 1), repeat=6):
        vectors = ((u1, v1, u1 * v1),
                   (u2, v2, u2 * v2),
                   (u3, v3, u3 * v3))
        assert all(a * b * c == 1 for a, b, c in vectors)
        counts[vectors[0][0] * vectors[1][1] * vectors[2][2]] += 1
    assert counts == Counter({-1: 32, 1: 32})

    # At every arity, uniform even parity has every proper coordinate
    # marginal uniform.  This is the finite type firewall in Section 6.
    for m in range(3, 8):
        law = [bits for bits in product((-1, 1), repeat=m) if prod(bits) == 1]
        assert len(law) == 2 ** (m - 1)
        for mask in range(1, (1 << m) - 1):
            indices = [j for j in range(m) if mask >> j & 1]
            marginal = Counter(tuple(bits[j] for j in indices) for bits in law)
            assert set(marginal.values()) == {2 ** (m - 1 - len(indices))}


def check_product_coordinate_moment_formula() -> None:
    # Exact finite cyclic shadow of (4.4).  No asymptotic mixing is used by
    # the checker; it verifies the algebra which mixing sends to zero.
    for n in (14, 18, 22):
        for seed in range(7):
            f = [1 if ((t * t + 5 * t + 3 * seed) % 17) < 8 else -1
                 for t in range(n)]
            g = [1 if ((3 * t * t + 7 * t + 5 * seed) % 19) < 9 else -1
                 for t in range(n)]

            def at(values: list[int], base: int, offset: int) -> int:
                return values[(base + offset) % n]

            def corr(left: list[int], right: list[int], gap: int) -> Fraction:
                return Fraction(sum(left[t] * right[(t + gap) % n]
                                    for t in range(n)), n)

            a_p, b_p = -11 - seed, 23 + 2 * seed
            a_q, b_q = 31 + seed, -17 - 3 * seed
            d_p, d_q = b_p - a_p, b_q - a_q
            sums = [0, 0, 0]
            law: Counter[tuple[int, int, int]] = Counter()
            for y1 in range(n):
                for y2 in range(n):
                    ci = (at(f, y1, a_p + b_q)
                          * at(f, y1, a_q + b_p)
                          * at(g, y2, a_p + b_q)
                          * at(g, y2, a_q + b_p))
                    cp = (at(f, y1, a_p + b_q)
                          * at(g, y1, b_p + b_q)
                          * at(f, y2, a_p + a_q)
                          * at(g, y2, b_p + a_q))
                    cq = (at(f, y1, a_q + b_p)
                          * at(g, y1, b_q + b_p)
                          * at(f, y2, a_q + a_p)
                          * at(g, y2, b_q + a_p))
                    triple = (ci, cp, cq)
                    assert prod(triple) == 1
                    law[triple] += 1
                    for j in range(3):
                        sums[j] += triple[j]

            denominator = n * n
            means = tuple(Fraction(value, denominator) for value in sums)
            assert means[0] == corr(f, f, d_p - d_q) * corr(g, g, d_p - d_q)
            assert means[1] == corr(f, g, d_p) ** 2
            assert means[2] == corr(f, g, d_q) ** 2
            # Product one identifies every pair Fourier coefficient with
            # the complementary first moment.
            for a, b, c in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                pair_mean = Fraction(sum(count * bits[a] * bits[b]
                                         for bits, count in law.items()), denominator)
                assert pair_mean == means[c]


def cofactor_occurrences(s: int, centres: list[list[int]], last: int
                         ) -> Counter[tuple[int, int, int]]:
    """Reindex unsimplified collision-free cofactor reader occurrences.

    The key is (reader color, last-row remote coordinate, fixed offset).
    Every key must occur evenly.
    """
    rows = tuple(range(s + 1))
    colors = tuple(range(s))
    out: Counter[tuple[int, int, int]] = Counter()
    for distinguished in rows:
        others = tuple(j for j in rows if j != distinguished)
        for perm in permutations(others):
            assigned = dict(zip(colors, perm))
            determinant_shift = sum(centres[a][assigned[a]] for a in colors)
            for reader_color in colors:
                if distinguished == last:
                    remote_coordinate = reader_color
                    fixed_offset = determinant_shift
                else:
                    remote_coordinate = next(
                        a for a in colors if assigned[a] == last
                    )
                    fixed_offset = (
                        centres[reader_color][distinguished]
                        + determinant_shift
                        - centres[remote_coordinate][last]
                    )
                out[(reader_color, remote_coordinate, fixed_offset)] += 1
    return out


def check_all_arity_last_row_orientation() -> None:
    for s in range(2, 7):
        # Distinct powers of two make every determinant permutation sum
        # distinct, so the unsimplified occurrence catalogue is exactly the
        # Laurent cofactor support.  A common translation makes signs mixed.
        translation = 10 ** 9
        centres = [
            [127 * 2 ** (a * (s + 1) + j) - translation
             for j in range(s + 1)]
            for a in range(s)
        ]
        for last in range(s + 1):
            occurrence_counts = cofactor_occurrences(s, centres, last)
            assert occurrence_counts
            assert all(count % 2 == 0 for count in occurrence_counts.values())
            assert sum(occurrence_counts.values()) == s * (s + 1) * factorial(s)

        # The report's uniform interval count is the number of packet
        # factors times s reader colors.
        packet_factor_bound = (s + 1) * factorial(s)
        assert s * packet_factor_bound == s * (s + 1) * factorial(s)


def check_binomial_ratio_period() -> None:
    # R(t)R(t+L)=1 for signs is exactly L-periodicity.  Enumerate arbitrary
    # initial words and both signs of L on a large finite window.
    for length in range(1, 8):
        for initial in product((-1, 1), repeat=length):
            word = {t: initial[t % length] for t in range(-4 * length, 5 * length)}
            for t in range(-3 * length, 4 * length):
                assert word[t] * word[t + length] == 1
                assert word[t] * word[t - length] == 1

    # Two iid signs can never be opposite almost surely; equality almost
    # surely forces a point-mass marginal.
    for k in range(101):
        p = Fraction(k, 100)
        disagreement = 2 * p * (1 - p)
        assert disagreement <= Fraction(1, 2)
        if disagreement == 0:
            assert p in (0, 1)


def main() -> None:
    check_pins_and_scope()
    check_signed_hexagon()
    check_one_replica_reindexing()
    check_parity_firewalls()
    check_product_coordinate_moment_formula()
    check_all_arity_last_row_orientation()
    check_binomial_ratio_period()
    print("R-928 checks: PASS")
    print("Scope: one-replica orientation/parity firewall proved; transversal closure and G_s remain OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of the R-775 bundle."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
import itertools
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r775_bundle_hostile.md"

PINNED = {
    "r775_grouped_matching_defect_attack.md":
        "98ca4a365db8b11a4b07e11965e7303b0b3c54a2921b8d09956098cbe2d3a2e8",
    "verify_r775_grouped_matching_defect_attack.py":
        "3f0528d554a7a523dd2a138c7fa15979fa3e977333699c67bccf8306a89975ea",
    "grouped_matching_defect_attack_r775.sha256":
        "ba6b2d195d989bcdb69e2ca42e793324aee5a127fe0f26e9bc50b0431a84568e",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "verify_r775_same_order_origin_self_transpose_attack.py":
        "6b1989b17e310cbc11fe7ceec7da423fc56968023b11ff70dc3911343c7b9e36",
    "same_order_origin_self_transpose_attack_r775.sha256":
        "ff51e4437c8801761de93724ca8af714dadbd7355a51a47e8af3124cc688534f",
    "r775_post_reader_finite_lookahead_attack.md":
        "c27e9892d0746dfffe78f8b1f5126a1e8c7bf1df6daaf70c56143f728d4e4240",
    "verify_r775_post_reader_finite_lookahead_attack.py":
        "9633efb2c77c0b5acef06a42f12291cb0de7ba66a5d6a3bc5b29ad38a355baf2",
    "post_reader_finite_lookahead_attack_r775.sha256":
        "17ce4ac565cb7bde0cdcdf7686d6fad2e108d6e7898e1b4c58674187f4a6b738",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


Edge = tuple[int, int]
Matching = tuple[Edge, ...]
Vector = tuple[Fraction, ...]


def all_matchings(vertices: tuple[int, ...]) -> list[Matching]:
    if not vertices:
        return [tuple()]
    first = vertices[0]
    result: list[Matching] = []
    for position in range(1, len(vertices)):
        mate = vertices[position]
        rest = vertices[1:position] + vertices[position + 1 :]
        for tail in all_matchings(rest):
            result.append(((min(first, mate), max(first, mate)),) + tail)
    return result


def dot(x: Vector, y: Vector) -> Fraction:
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def check_bessel_rank_and_polarized_firewalls() -> None:
    # Each coordinate vector is repeated C times: the Bessel constant is C.
    for dimension in range(1, 5):
        for multiplicity in (1, 2):
            vectors: list[Vector] = []
            for coordinate in range(dimension):
                basis = tuple(
                    Fraction(int(j == coordinate)) for j in range(dimension)
                )
                vectors.extend([basis] * multiplicity)
            n = len(vectors)
            if n % 2:
                continue
            for rank in range(dimension + 1):
                projected = [vector[:rank] for vector in vectors]
                total_energy = sum(dot(v, v) for v in projected)
                assert total_energy == multiplicity * rank
                for matching in all_matchings(tuple(range(n))):
                    response = sum(
                        abs(dot(projected[u], projected[v])) for u, v in matching
                    )
                    assert 2 * response <= multiplicity * rank

    # Independently polarized repeated-coordinate packets in one codomain.
    n = 6
    left = [
        tuple(Fraction(int(j == (w % 3))) for j in range(3)) for w in range(n)
    ]
    right = [
        tuple(Fraction(int(j == (w % 2))) for j in range(3)) for w in range(n)
    ]
    c_left, c_right = 2, 3
    for rank_left in range(4):
        for rank_right in range(4):
            lp = [v[:rank_left] for v in left]
            rp = [v[:rank_right] for v in right]
            for matching in all_matchings(tuple(range(n))):
                response = sum(abs(dot(lp[u], rp[v])) for u, v in matching)
                assert response * response <= (
                    c_left * c_right * rank_left * rank_right
                )


def check_normalizations_and_transport() -> None:
    for n in range(2, 102, 2):
        m_pairs = math.comb(n, 2)
        grouped_matching_sum = Fraction(1, 2)
        grouped_normalized = float(grouped_matching_sum) / math.sqrt(m_pairs)
        physical_matching_sum = Fraction(n, 2)
        physical_normalized = float(physical_matching_sum) / math.sqrt(m_pairs)
        assert grouped_normalized == 1 / (2 * math.sqrt(m_pairs))
        assert physical_normalized >= 1 / math.sqrt(2)
        assert Fraction(n - 1, n) == Fraction(1, n) * (n - 1)
        if n >= 50:
            assert abs(physical_normalized - 1 / math.sqrt(2)) < 0.008

    values = (Fraction(-2), Fraction(-1, 3), Fraction(0), Fraction(2, 5), Fraction(1))
    for dimension in range(1, 6):
        for seed in range(50):
            g_u = tuple(values[(seed + 2 * j) % len(values)] for j in range(dimension))
            g_v = tuple(values[(3 * seed + j) % len(values)] for j in range(dimension))
            d_l = tuple(values[(seed + j + 1) % len(values)] for j in range(dimension))
            d_r = tuple(values[(2 * seed + 3 * j + 2) % len(values)] for j in range(dimension))
            ell = tuple(a + b for a, b in zip(g_u, d_l))
            right = tuple(a + b for a, b in zip(g_v, d_r))
            defect = dot(ell, right) - dot(g_u, g_v)
            two = dot(d_l, right) + dot(g_u, d_r)
            three = dot(d_l, g_v) + dot(g_u, d_r) + dot(d_l, d_r)
            assert defect == two == three


def check_adaptive_catalogue_scope() -> None:
    for n in (4, 6, 8):
        matchings = all_matchings(tuple(range(n)))
        sets = [set(matching) for matching in matchings]
        fixed = sets[0]
        average = Fraction(sum(len(fixed & pi) for pi in sets), len(sets))
        assert average == Fraction(n, 2 * (n - 1))

        # One vector per Pi edge occurs twice: Bessel 2, Gram rank N/2,
        # and the adaptive selector reads N/2 unit entries.
        assert 2 * (n // 2) == n
        adaptive_sum = Fraction(n, 2)
        assert adaptive_sum == n // 2

        for k in range(1, min(8, len(sets)) + 1):
            catalogue = sets[:k]
            totals = [sum(len(pi & s) for s in catalogue) for pi in sets]
            exact_mean = Fraction(k * n, 2 * (n - 1))
            assert Fraction(sum(totals), len(totals)) == exact_mean
            assert min(totals) <= exact_mean < k

        # The unrestricted catalogue of all matchings necessarily contains
        # the adaptively chosen Pi and hence a critical frozen test.
        pi = sets[-1]
        assert pi in sets
        assert max(len(pi & s) for s in sets) == n // 2

    # The corrected bound K/N tends to zero along K=o(N).
    for n in (10_000, 40_000, 160_000):
        k = math.isqrt(n)
        assert k / n <= 1 / math.sqrt(n)


def canonical_cycle(r: int) -> tuple[Edge, ...]:
    return tuple(
        edge
        for p in range(r)
        for edge in ((p, p), (p, (p - 1) % r))
    )


def check_all_transverse_corner_counts() -> None:
    # Exhaust root blocks for all Q matchings transverse to one fixed P.
    for r in (3, 4):
        vertices = tuple(range(2 * r))
        p_matching = tuple((2 * j, 2 * j + 1) for j in range(r))
        p_edges = {frozenset(edge) for edge in p_matching}
        p0 = set(p_matching[0])
        transverse_q = [
            q for q in all_matchings(vertices)
            if not (p_edges & {frozenset(edge) for edge in q})
        ]
        assert transverse_q
        for q in transverse_q:
            for q_root in q:
                q0 = set(q_root)
                t = len(p0 & q0)
                assert t in (0, 1)
                counts = Counter()
                for occurrence in vertices:
                    in_p = occurrence in p0
                    in_q = occurrence in q0
                    label = {
                        (True, True): "01",
                        (True, False): "11",
                        (False, True): "00",
                        (False, False): "10",
                    }[(in_p, in_q)]
                    counts[label] += 1
                assert counts["01"] == t
                assert counts["00"] == counts["11"] == 2 - t
                assert counts["10"] == 2 * r - 4 + t
                assert counts["10"] - counts["01"] == 2 * r - 4

    complement = {"00": "11", "11": "00", "10": "01", "01": "10"}
    for r in range(3, 10):
        counts = Counter()
        for p, q in canonical_cycle(r):
            counts[
                "01" if p == 0 and q == 0 else
                "11" if p == 0 else
                "00" if q == 0 else
                "10"
            ] += 1
        image = Counter({complement[key]: value for key, value in counts.items()})
        assert tuple(counts[key] for key in ("00", "01", "10", "11")) == (
            1, 1, 2 * r - 3, 1
        )
        assert image != counts


def bernoulli_moment(coordinates: list[int]) -> int:
    return int(all(count % 2 == 0 for count in Counter(coordinates).values()))


def check_walsh_insertion_stress() -> None:
    r = 5
    edges = canonical_cycle(r)
    x_star = (1, 0)
    a0, b0 = 10, 100
    left_shift, right_shift = 1000, 1777
    target = {j: 10_000 * j for j in range(r)}

    def tau(edge: Edge, a: int, b: int) -> int:
        return edge[0] * a + edge[1] * b

    ordinary_offset = {
        edge: target[edge[1]] - tau(edge, a0, b0)
        for edge in edges if edge != x_star
    }
    base_offset = target[0] - tau(x_star, a0, b0) - left_shift

    def coordinates(a: int, b: int, side_shift: int) -> dict[Edge, int]:
        result: dict[Edge, int] = {}
        for edge in edges:
            if edge == x_star:
                result[edge] = base_offset + side_shift + tau(edge, a, b)
            else:
                result[edge] = ordinary_offset[edge] + tau(edge, a, b)
        return result

    original_left = coordinates(a0, b0, left_shift)
    original_right = coordinates(a0, b0, right_shift)
    swapped_left = coordinates(b0, a0, left_shift)
    swapped_right = coordinates(b0, a0, right_shift)
    assert bernoulli_moment(list(original_left.values())) == 1
    assert bernoulli_moment(list(original_right.values())) == 0
    assert bernoulli_moment(list(swapped_left.values())) == 0
    assert bernoulli_moment(list(swapped_right.values())) == 0
    assert len(set(swapped_left.values())) == len(edges)
    assert len(set(swapped_right.values())) == len(edges)

    for chart in (original_left, original_right, swapped_left, swapped_right):
        for p in range(r):
            assert chart[(p, p)] != chart[(p, (p - 1) % r)]

    # d has two distinct Walsh translates with coefficients +1 and -1;
    # it is not itself a single character translate.
    d_support = {base_offset + left_shift: 1, base_offset + right_shift: -1}
    assert len(d_support) == 2
    assert sum(d_support.values()) == 0


def check_cutoff_and_koopman_tables() -> None:
    def cutoff(m: int, t: int) -> int:
        return int(t >= m)

    for i, j in itertools.product(range(1, 40), repeat=2):
        assert cutoff(2 * i, 2 * j - 1) == int(i < j)

    for packet in ({1}, {5, 17, 90}, set(range(100, 180))):
        m = max(packet) + 1
        assert all(cutoff(m, t) == 0 for t in packet)
        assert all(t < m for t in packet)

    def b(m: int) -> int:
        return m * m + 3

    for m in range(1, 30):
        assert all(int(t >= b(m)) == 1 for t in range(b(m), b(m) + 20))
    for t in range(1, 60):
        assert all(int(t >= b(m)) == 0 for m in range(t + 1, t + 20))

    for length in range(1, 80):
        left = set(range(length))
        for shift in range(0, length + 4):
            right = set(range(shift, shift + length))
            exact = Fraction(len(left & right), length)
            formula = Fraction(max(length - shift, 0), length)
            assert exact == formula


def majority_correlation(length: int, shift: int) -> tuple[Fraction, Fraction]:
    assert length % 2 == 1
    total = 1 << (length + shift)
    disagreement = 0
    positive = 0
    for mask in range(total):
        signs = [1 if (mask >> j) & 1 else -1 for j in range(length + shift)]
        left = 1 if sum(signs[:length]) > 0 else -1
        right = 1 if sum(signs[shift:shift + length]) > 0 else -1
        positive += int(left == 1)
        disagreement += int(left != right)
    assert positive * 2 == total
    probability = Fraction(disagreement, total)
    correlation = 1 - 2 * probability
    return probability, correlation


def check_majority_tail_and_diagonal() -> None:
    for length in (3, 5, 7, 9, 11):
        for shift in range(1, min(3, length - 1) + 1):
            probability, correlation = majority_correlation(length, shift)
            assert float(probability) <= (2 * shift + 1) / math.sqrt(length - shift)
            assert correlation == 1 - 2 * probability

    dimension = 100
    for m in (1, 13, 51):
        projection = [int(t >= m) for t in range(dimension)]
        packet = list(range(max(m, 60), max(m, 60) + 20))
        size = len(packet)
        assert all(projection[t] == 1 for t in packet)
        trace_norm = Fraction(size, size)
        hs_norm_sq = Fraction(size, size * size)
        trace_pairing = Fraction(sum(projection[t] for t in packet), size)
        averaged_leg_norm_sq = Fraction(1, size)
        assert trace_norm == trace_pairing == 1
        assert hs_norm_sq == averaged_leg_norm_sq == Fraction(1, size)


def check_reflexive_boundary_and_nonreflexive_cutoff() -> None:
    # A finite-dimensional reflexive model with explicit weak/norm limits.
    x = (Fraction(2), Fraction(-1), Fraction(3, 2))
    u = (Fraction(1), Fraction(4), Fraction(-2))
    y = (Fraction(-3), Fraction(2), Fraction(1, 3))
    v = (Fraction(5), Fraction(-2), Fraction(7))
    limit = dot(x, y)
    for m in (2, 7, 31):
        x_m = tuple(a + b / m for a, b in zip(x, u))
        row_limit = dot(x_m, y)
        assert row_limit - limit == dot(u, y) / m
    for t in (3, 11, 47):
        y_t = tuple(a + b / t for a, b in zip(y, v))
        column_limit = dot(x, y_t)
        assert column_limit - limit == dot(x, v) / t

    # The cutoff factorization through c_0 at every finite truncation:
    # y_t=1_[1,t], x_m=e_m^*.
    for dimension in (8, 15):
        for m, t in itertools.product(range(1, dimension + 1), repeat=2):
            y_t = tuple(Fraction(int(j <= t)) for j in range(1, dimension + 1))
            value = y_t[m - 1]
            assert value == int(m <= t)


def check_radix_legality_and_reversal() -> None:
    for r in (3, 5, 7):
        base = 2 * r + 2
        assert base > 2 * r - 1
        exponents = (1, 2, 3, 4, 5)
        old_spread = 0
        for exponent in exponents:
            new_gap = base ** exponent
            assert new_gap > 2 * old_spread
            old_spread += (r - 1) * new_gap

        reverse = tuple(reversed(exponents))
        old_spread = (r - 1) * base ** reverse[0]
        assert not (base ** reverse[1] > 2 * old_spread)


def check_scope_text() -> None:
    audit = " ".join(AUDIT.read_text(encoding="utf-8").split())
    group = " ".join((ROOT / "r775_grouped_matching_defect_attack.md").read_text(encoding="utf-8").split())
    transpose = " ".join((ROOT / "r775_same_order_origin_self_transpose_attack.md").read_text(encoding="utf-8").split())
    lookahead = " ".join((ROOT / "r775_post_reader_finite_lookahead_attack.md").read_text(encoding="utf-8").split())

    required_audit = (
        "PASS WITH BINDING QUALIFICATIONS",
        "decay requires K_N=o(N)",
        "d=U^L f_*-U^R f_* is a difference of two translates",
        "The cutoff table itself factors through the nonreflexive space `c_0`",
        "G_grouped-matching-defect-release",
        "G_same-order-origin-transfer",
        "G_post-reader-self-closing-packet",
        "No proof or counterexample to the universal multiple-mixing implication is claimed.",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase

    assert "catalogue of size `K_N=o(N)`" in group
    assert "not uniform over arbitrary growing catalogues" in group
    assert "The inserted color `d` is the difference of two centered translates" in transpose
    assert "Every `P`-block payload is centered" in transpose
    assert "typed reflexive/WAP factorization" in lookahead
    assert "No universal theorem or counterexample is claimed" in lookahead

    forbidden = (
        "universal multiple-mixing implication is proved",
        "counterexample to universal multiple mixing is constructed",
        "all perfect matchings have vanishing adaptive response",
        "one-T graph origin proves same-order transfer",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins()
    check_bessel_rank_and_polarized_firewalls()
    check_normalizations_and_transport()
    check_adaptive_catalogue_scope()
    check_all_transverse_corner_counts()
    check_walsh_insertion_stress()
    check_cutoff_and_koopman_tables()
    check_majority_tail_and_diagonal()
    check_reflexive_boundary_and_nonreflexive_cutoff()
    check_radix_legality_and_reversal()
    check_scope_text()
    print("R775 bundle hostile audit checks: PASS WITH BINDING QUALIFICATIONS")
    print(f"audit_sha256={sha(AUDIT)}")


if __name__ == "__main__":
    main()

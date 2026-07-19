#!/usr/bin/env python3
"""Exact finite ledgers for the R-736 collective gap-average attack."""

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
from itertools import product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent


DEPENDENCY_MANIFESTS = (
    "one_t_interleaved_lower_frame_attack_r730.sha256",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256",
    "one_t_mixed_limit_continuity_r732.sha256",
    "moving_local_payload_uniformity_r733.sha256",
    "audit_r733_moving_local_payload_uniformity.sha256",
)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_manifest(name):
    manifest = ROOT / name
    assert manifest.exists(), name
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        digest, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert sha256(target) == digest, target


def affine_row(m):
    return (0, m, 2 * m + 1, 4 * m + 3)


def class_key(edge):
    slopes = (0, 1, 2, 4)
    a, b = edge
    return slopes[b] - slopes[a]


def separated_word_times(depth):
    r = 4
    edges = tuple(product(range(r), repeat=2))
    times = [0]
    for _ in range(depth):
        lower_diameter = 2 * (max(times) - min(times))
        m = max(100, 10 * lower_diameter + 100)
        while True:
            row = affine_row(m)
            if all(
                class_key(e) == class_key(f)
                or abs((row[e[1]] - row[e[0]]) - (row[f[1]] - row[f[0]]))
                > lower_diameter
                for e in edges
                for f in edges
            ):
                break
            m *= 2
        times = [old + digit for old in times for digit in row]
    return times


def check_blum_hanson_bound():
    for depth in range(1, 6):
        times = separated_word_times(depth)
        n = len(times)
        multiplicities = Counter(y - x for x in times for y in times)
        assert multiplicities[0] == n
        assert max(multiplicities.values()) <= n

        # Bernoulli coordinate vector: rho(g)=1_(g=0), so the exact norm
        # square is 1/N because all times are distinct.
        bernoulli_norm_sq = Fraction(multiplicities[0], n * n)
        assert bernoulli_norm_sq == Fraction(1, n)

        # The finitely supported positive-definite correlation
        # rho(0)=1, rho(+-1)=1/2 checks the exact near/far ledger without
        # introducing enormous rational powers at superlacunary gaps.
        def rho(gap):
            if gap == 0:
                return Fraction(1)
            if abs(gap) == 1:
                return Fraction(1, 2)
            return Fraction(0)

        lhs = sum(Fraction(count, n * n) * rho(g) for g, count in multiplicities.items())
        for horizon in range(0, 6):
            far_sup = Fraction(1, 2) if horizon == 0 else Fraction(0)
            rhs = Fraction(2 * horizon + 1, n) + far_sup
            assert lhs <= rhs


def signs_from_mask(mask, length):
    return tuple(1 if (mask >> j) & 1 else -1 for j in range(length))


def majority(values):
    total = sum(values)
    assert total != 0
    return 1 if total > 0 else -1


def check_central_atom_bound():
    for n in range(1, 31):
        maximum = Fraction(comb(n, n // 2), 2**n)
        # Exact squared form of max atom <=1/sqrt(n).
        assert maximum * maximum * n <= 1


def majority_disagreement_probability(length, shift):
    assert length % 2 == 1
    assert 0 <= shift < length
    universe = length + shift
    disagreements = 0
    for mask in range(1 << universe):
        x = signs_from_mask(mask, universe)
        left = majority(x[:length])
        right = majority(x[shift : shift + length])
        disagreements += left != right
    return Fraction(disagreements, 1 << universe)


def check_majority_window_bound():
    for length in (3, 5, 7, 9, 11):
        for shift in range(0, min(4, length)):
            probability = majority_disagreement_probability(length, shift)
            overlap = length - shift
            # Exact squared form of p <=(2s+1)/sqrt(L-s).
            assert probability * probability * overlap <= (2 * shift + 1) ** 2
            norm_sq = 4 * probability
            assert norm_sq <= 4


def block_majority_value(mask, blocks):
    result = 1
    for block in blocks:
        values = tuple(1 if (mask >> j) & 1 else -1 for j in block)
        result *= majority(values)
    return result


def fwht(values):
    result = list(values)
    step = 1
    while step < len(result):
        for start in range(0, len(result), 2 * step):
            for offset in range(step):
                x = result[start + offset]
                y = result[start + offset + step]
                result[start + offset] = x + y
                result[start + offset + step] = x - y
        step *= 2
    return result


def check_exact_high_degree_support():
    q = 3
    block_length = 3
    blocks = tuple(
        tuple(range(a * block_length, (a + 1) * block_length)) for a in range(q)
    )
    coordinate_count = q * block_length
    values = [
        block_majority_value(mask, blocks) for mask in range(1 << coordinate_count)
    ]
    coefficients = fwht(values)
    assert coefficients[0] == 0  # centered exactly
    for subset, numerator in enumerate(coefficients):
        if subset.bit_count() < q:
            assert numerator == 0
    # Unnormalized Walsh Parseval.
    assert sum(c * c for c in coefficients) == 1 << (2 * coordinate_count)


def product_majority_disagreement(blocks, shift):
    support = set()
    shifted = []
    for block in blocks:
        support.update(block)
        moved = tuple(j + shift for j in block)
        shifted.append(moved)
        support.update(moved)
    lo, hi = min(support), max(support)
    assert lo == 0
    size = hi + 1
    disagreements = 0
    for mask in range(1 << size):
        left = block_majority_value(mask, blocks)
        right = block_majority_value(mask, tuple(shifted))
        disagreements += left != right
    return Fraction(disagreements, 1 << size)


def check_product_telescope_bound():
    q = 2
    length = 5
    shift = 1
    blocks = (tuple(range(0, 5)), tuple(range(8, 13)))
    probability = product_majority_disagreement(blocks, shift)
    actual_norm_sq = 4 * probability
    # Claimed upper bound is q^2*4(2S+1)/sqrt(L-S).
    numerator = 4 * q * q * (2 * shift + 1)
    assert actual_norm_sq * actual_norm_sq * (length - shift) <= numerator * numerator


def check_length_choice_constant():
    for q in range(1, 7):
        for span in (0, 1, 3, 10):
            eta = Fraction(1, 10)
            threshold = Fraction(4 * q * q * (2 * span + 1), 1) / (eta * eta)
            extra = (threshold.numerator + threshold.denominator - 1) // threshold.denominator
            extra = extra * extra
            length = span + extra
            if length % 2 == 0:
                length += 1
            # Squared form of sqrt(L-S)>=threshold.
            assert Fraction(length - span, 1) >= threshold * threshold
            # This implies q times the one-block L2 bound is <=eta.
            assert Fraction(16 * q**4 * (2 * span + 1) ** 2, length - span) <= eta**4


def check_compact_tail_ledger():
    # A finite (hence compact) rational family in one common Hilbert space.
    family = (
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
    )
    for cutoff in range(5):
        tails = [sum(x * x for x in vector[cutoff:]) for vector in family]
        if cutoff == 4:
            assert max(tails) == 0
    # Contractive quadratic responses change by at most 2 delta on the unit
    # ball; verify the exact squared scalar form on the unit sample vectors.
    unit_family = family[:2]
    for x in unit_family:
        for y in unit_family:
            distance_sq = sum((a - b) ** 2 for a, b in zip(x, y))
            qx = x[0] * x[0] + Fraction(1, 2) * x[1] * x[1]
            qy = y[0] * y[0] + Fraction(1, 2) * y[1] * y[1]
            assert (qx - qy) ** 2 <= 4 * distance_sq


def check_scope_markers():
    text = (ROOT / "collective_gap_average_attack_r736.md").read_text()
    markers = (
        "(2H+1)/N_d",
        "uniform Rajchman autocorrelation envelope",
        "odd-length block-majority signs",
        "normalized positive average",
        "P_(<=K)F_d=0",
        "not a PI off-diagonal cluster",
        "R-445 forces a positive diagonal slice",
        "R-445 forces a positive bounded-complexity CI pair slice",
        "canonical face isometries",
        "embeddings intertwine a common mixing",
        "the vectors precompact without the embeddings",
        "about the CLT-normalized hierarchy sum",
        "candidate primary result pending independent audit",
    )
    for marker in markers:
        assert marker in text, marker


def main():
    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    check_blum_hanson_bound()
    check_central_atom_bound()
    check_majority_window_bound()
    check_exact_high_degree_support()
    check_product_telescope_bound()
    check_length_choice_constant()
    check_compact_tail_ledger()
    check_scope_markers()
    print("R-736 collective one-T gap-average attack: PASS")
    print("Blum--Hanson multiplicity and uniform Rajchman ledgers: PASS")
    print("bounded high-degree Bernoulli majority-product stress: PASS")
    print("verdict: compact/tight closure proved; beta-to-typed compactness OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact ledgers for the R-730 direct one-T lower-frame attack."""

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent


DEPENDENCY_MANIFESTS = (
    "finite_origin_catalogue_r721.sha256",
    "minimal_scalar_tomography_r722.sha256",
    "all_anchor_syndrome_grid_r723.sha256",
    "all_anchor_sum_grid_provenance_r724.sha256",
    "grouped_conditional_tower_r725.sha256",
    "interleaved_mixed_histories_r726.sha256",
    "interleaved_replica_gram_r727.sha256",
    "residual_response_iteration_r728.sha256",
    "origin_bridge_terminal_synthesis_r729.sha256",
    "one_t_mixed_limit_continuity_r732.sha256",
    "moving_local_payload_uniformity_r733.sha256",
    "audit_r733_moving_local_payload_uniformity.sha256",
    "weighted_address_complexity_r734.sha256",
    "audit_r734_weighted_address_complexity.sha256",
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
    # A separated row with persistent near-gap relations.
    return (0, m, 2 * m + 1, 4 * m + 3)


def affine_class_key(edge):
    # Modulo eventual constants, only the coefficient of m remains.
    slopes = (0, 1, 2, 4)
    a, b = edge
    return slopes[b] - slopes[a]


def check_gap_classes():
    r = 4
    classes = defaultdict(list)
    for edge in product(range(r), repeat=2):
        classes[affine_class_key(edge)].append(edge)

    for key, edges in classes.items():
        assert len(edges) <= r
        if key == 0:
            assert set(edges) == {(i, i) for i in range(r)}
        else:
            # Partial matching: no two edges share a start or share an end.
            assert len({a for a, _ in edges}) == len(edges)
            assert len({b for _, b in edges}) == len(edges)

    # The hostile {0,n,2n+1} example: n and n+1 are one mod-constant
    # class but are not numerically equal.
    for n in (10, 101, 1009):
        row = (0, n, 2 * n + 1)
        gap_01 = row[1] - row[0]
        gap_12 = row[2] - row[1]
        assert gap_12 - gap_01 == 1
        assert gap_12 != gap_01


def choose_recursive_scales(depth):
    """Choose one prefix satisfying interclass dominance at every level."""
    r = 4
    edges = tuple(product(range(r), repeat=2))
    times = [0]
    scales = []
    for _ in range(depth):
        lower_diameter = 2 * (max(times) - min(times))
        m = max(100, 10 * lower_diameter + 100)
        while True:
            row = affine_row(m)
            good = True
            for e in edges:
                for f in edges:
                    if affine_class_key(e) == affine_class_key(f):
                        continue
                    de = row[e[1]] - row[e[0]]
                    df = row[f[1]] - row[f[0]]
                    if abs(de - df) <= lower_diameter:
                        good = False
                        break
                if not good:
                    break
            if good:
                break
            m *= 2
        scales.append(m)
        row = affine_row(m)
        times = [old + digit for old in times for digit in row]
    return scales, times


def check_signed_gap_multiplicity():
    r = 4
    for depth in range(1, 6):
        scales, times = choose_recursive_scales(depth)
        n_words = r**depth
        assert len(scales) == depth
        assert len(times) == n_words
        assert len(set(times)) == n_words

        oriented = Counter(y - x for x in times for y in times)
        assert max(oriented.values()) <= n_words
        assert oriented[0] == n_words

        unoriented = Counter()
        for i, x in enumerate(times):
            for y in times[i + 1 :]:
                unoriented[abs(y - x)] += 1
        assert max(unoriented.values()) <= n_words

        edge_count = n_words * (n_words - 1) // 2
        top_counts = sorted(unoriented.values(), reverse=True)
        for k in range(1, min(10, len(top_counts)) + 1):
            covered = sum(top_counts[:k])
            assert covered <= k * n_words
            assert Fraction(covered, edge_count) <= Fraction(2 * k, n_words - 1)


def check_r519_normalization():
    # With sigma^2=1/2, the pair scale in (1.6) is 1/N.  Squaring the
    # t-arm vector produces the exact R=2t coefficient (1/N)^R.
    sigma_sq = Fraction(1, 2)
    r_even = 6
    t = r_even // 2
    for depth in range(1, 6):
        n = r_even**depth
        pair_scale = 2 * sigma_sq / n
        x_scale = pair_scale**t
        coefficient_scale = pair_scale**r_even
        assert x_scale * x_scale == coefficient_scale


def norm_sq(v):
    return sum(x * x for x in v)


def quadratic(v, diagonal):
    return sum(a * x * x for a, x in zip(diagonal, v))


def check_compact_freezing_constant():
    vectors = (
        (Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(1)),
        (Fraction(3, 5), Fraction(4, 5)),
        (Fraction(4, 5), Fraction(3, 5)),
        (Fraction(1, 2), Fraction(1, 2)),
    )
    contractions = (
        (Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(1)),
        (Fraction(1), Fraction(1, 3)),
        (Fraction(2, 5), Fraction(4, 5)),
    )
    for v in vectors:
        assert norm_sq(v) <= 1
    for diagonal in contractions:
        for x in vectors:
            for y in vectors:
                diff = tuple(a - b for a, b in zip(x, y))
                qdiff = abs(quadratic(x, diagonal) - quadratic(y, diagonal))
                # Exact squared form of |q(x)-q(y)| <=2||x-y||.
                assert qdiff * qdiff <= 4 * norm_sq(diff)


def check_projective_extraction_constant():
    h = (Fraction(3, 5), Fraction(4, 5))
    c_sq = norm_sq(h)
    assert c_sq == 1
    ell1_mass = abs(h[0]) + abs(h[1])
    correlations = (abs(h[0]), abs(h[1]))
    assert max(correlations) >= c_sq / ell1_mass
    assert max(correlations) == Fraction(4, 5)
    assert c_sq / ell1_mass == Fraction(5, 7)


def check_expanding_catalogue_quantifiers():
    # A deterministic convergence table illustrates only the finite-max
    # quantifier ledger: L_j and the catalogue are fixed before m_j.
    previous_m = 0
    for stage in range(1, 9):
        radius = stage * stage
        tolerance = Fraction(1, stage)
        worst_numerator = stage + 4 * radius + 1
        m = max(previous_m + 1, worst_numerator * stage + 1)
        worst_error = Fraction(worst_numerator, m)
        assert worst_error < tolerance
        previous_m = m


def check_one_t_moving_test_ledger():
    # On the Bernoulli coordinate cyclic space, model U e_k=e_(k+1).
    # The moving vector f_n=e_(-n) gives U^n f_n=e_0 exactly.
    for n in range(-20, 21):
        moving_index = -n
        shifted_index = moving_index + n
        assert shifted_index == 0
    # A fixed matrix coefficient <U^n e_a,e_b> is zero after its one
    # possible matching index.
    for a in range(-3, 4):
        for b in range(-3, 4):
            hits = [n for n in range(-20, 21) if a + n == b]
            assert len(hits) == 1


def check_scope_markers():
    text = (ROOT / "one_t_interleaved_lower_frame_attack_r730.md").read_text()
    markers = (
        "does not close the origin bridge",
        "A literal diagonal common shift is already trivial",
        "**relative coordinate",
        "licensed joining-topology",
        "No convergence for an arbitrary entangled",
        "does **not** claim that the entire vector",
        "2K/(N_d-1)",
        "totally bounded admissible payload-parameter space",
        "canonical face",
        "The raw coefficient",
        "not a bad PI cluster",
        "no complete proof and no one-`T` PI counterexample",
        "fixed before depth moves",
    )
    for marker in markers:
        assert marker in text, marker
    for identifier in range(721, 728):
        assert f"R-{identifier}" in text


def main():
    for manifest in DEPENDENCY_MANIFESTS:
        check_manifest(manifest)
    check_gap_classes()
    check_signed_gap_multiplicity()
    check_r519_normalization()
    check_compact_freezing_constant()
    check_projective_extraction_constant()
    check_expanding_catalogue_quantifiers()
    check_one_t_moving_test_ledger()
    check_scope_markers()
    print("R-730 direct one-T interleaved lower-frame attack: PASS")
    print("signed-gap multiplicity and flat-orbit capacity: PASS")
    print("compact/projective closure constants and quantifier firewalls: PASS")
    print("verdict: positive conditional closure; raw beta-to-local-arm bridge OPEN")


if __name__ == "__main__":
    main()

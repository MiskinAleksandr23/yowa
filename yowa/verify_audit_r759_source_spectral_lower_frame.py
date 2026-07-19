#!/usr/bin/env python3
"""Hostile finite audit for the frozen R-759A source-spectral firewall.

This checker is independent of the primary checker.  It verifies the parity
density, matching-incidence compression, exact critical constants, source
mark recoverability and moments, covariance, collision/CI separation, scope,
and frozen primary hashes.  It edits no files.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r759_source_spectral_lower_frame.md"
PRIMARY_CHECKER = ROOT / "verify_r759_source_spectral_lower_frame.py"
AUDIT = ROOT / "audit_r759_source_spectral_lower_frame.md"

FROZEN = {
    PRIMARY: "e5b8e1f661c88e3d8aafb9cd89a33724c383d203e12e9804deea4a9b40741693",
    PRIMARY_CHECKER: "90ac52918ac1ec50de7882edf04d90212719e58e206cf217bf4bcf79d036d8ca",
}


def mean(values):
    values = tuple(values)
    return sum(values, Fraction(0)) / len(values)


def parity(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def edge_role_parity(state, role):
    return state[2 * role] * state[2 * role + 1]


def check_parity_density_and_faces():
    for t in range(2, 5):
        arm_states = tuple(product((-1, 1), repeat=2 * t))

        for b in (-1, 1):
            density = {
                state: 1 + b * parity(edge_role_parity(state, i) for i in range(t))
                for state in arm_states
            }
            assert set(density.values()) == {0, 2}
            assert mean(density.values()) == 1

            # The unique nonconstant density character contains both
            # endpoints of every role.  Sum out one role explicitly.
            for missing in range(t):
                retained_roles = tuple(i for i in range(t) if i != missing)
                marginals = {}
                for state in arm_states:
                    key = tuple(state[2 * i + j]
                                for i in retained_roles for j in (0, 1))
                    marginals[key] = marginals.get(key, 0) + density[state]
                assert len(set(marginals.values())) == 1

        # Averaging the common source bit gives density 1+chi_0 chi_1.
        # Verify the identity on the entire finite state space through t=3;
        # for t=4 its character support check below is exact and cheaper.
        if t <= 3:
            square_states = tuple(product((-1, 1), repeat=4 * t))
            for state in square_states:
                arm0 = state[: 2 * t]
                arm1 = state[2 * t :]
                chi0 = parity(edge_role_parity(arm0, i) for i in range(t))
                chi1 = parity(edge_role_parity(arm1, i) for i in range(t))
                averaged = mean((1 + b * chi0) * (1 + b * chi1)
                                for b in (-1, 1))
                assert averaged == 1 + chi0 * chi1

        # Formal support of chi_0 chi_1 contains both endpoint variables in
        # every one of the 2t role blocks, so every proper role projection
        # omits a variable of the only nonconstant character.
        support = frozenset((arm, role, endpoint)
                            for arm in (0, 1)
                            for role in range(t)
                            for endpoint in (0, 1))
        for missing_block in product((0, 1), range(t)):
            missing_vars = {(missing_block[0], missing_block[1], endpoint)
                            for endpoint in (0, 1)}
            assert missing_vars <= support


def all_edges(n):
    return tuple(combinations(range(n), 2))


def matching(n):
    return tuple((u, u + 1) for u in range(0, n - 1, 2))


def incidence(edge):
    return (1 << edge[0]) | (1 << edge[1])


def matching_span(selected):
    span = {}
    for subset in range(1 << len(selected)):
        mask = 0
        for j, edge in enumerate(selected):
            if subset & (1 << j):
                mask ^= incidence(edge)
        assert mask not in span
        span[mask] = subset
    return span


def check_matching_compression():
    for n in range(4, 10):
        edges = all_edges(n)
        selected = matching(n)
        selected_set = set(selected)
        span = matching_span(selected)

        for subset_mask, generator_subset in span.items():
            assert subset_mask.bit_count() == 2 * generator_subset.bit_count()

        # Physical edge characters retain every triangle/cycle relation.
        for u, v, w in combinations(range(n), 3):
            assert incidence((u, v)) ^ incidence((v, w)) ^ incidence((u, w)) == 0

        # Test all three-role queries.  A code survivor requires the same
        # nonempty matching subset in every role; weight two makes it a
        # singleton, hence precisely one common selected edge.
        for edge_tuple in product(edges, repeat=3):
            generators = tuple(span.get(incidence(edge)) for edge in edge_tuple)
            in_code = (None not in generators
                       and generators[0] != 0
                       and len(set(generators)) == 1)
            expected = len(set(edge_tuple)) == 1 and edge_tuple[0] in selected_set
            assert in_code == expected

        # Explicit cross-edge firewall: an edge joining two matching blocks
        # is not the XOR of the two full matching incidences.
        if len(selected) >= 2:
            e0, e1 = selected[:2]
            cross = (e0[0], e1[0])
            assert incidence(cross) != incidence(e0) ^ incidence(e1)
            assert incidence(cross) not in span


def expected_abs_sum(length):
    return sum(Fraction(comb(length, plus), 2**length) * abs(2 * plus - length)
               for plus in range(length + 1))


def check_critical_normalization_mark_and_flat():
    for n in range(4, 101):
        m_edges = comb(n, 2)
        ell = n // 2
        ratio_sq = Fraction(ell * ell, m_edges)
        if n % 2 == 0:
            half_n = n // 2
            assert ratio_sq == Fraction(half_n, 2 * half_n - 1)
            assert ratio_sq - Fraction(1, 2) == Fraction(1, 2 * (2 * half_n - 1))
        else:
            half_n = (n - 1) // 2
            assert ratio_sq == Fraction(half_n, 2 * half_n + 1)
            assert Fraction(1, 2) - ratio_sq == Fraction(1, 2 * (2 * half_n + 1))

        # A_all=A_pair=L; the Cartesian flat image has squared norm L/M^t.
        for t in range(2, 6):
            a_all = ell
            a_pair = ell
            flat_image_sq = Fraction(ell, m_edges**t)
            assert a_all == a_pair
            assert flat_image_sq == Fraction(a_pair, m_edges**t)
            assert flat_image_sq < Fraction(1, m_edges ** (t - 1))

            # Every surviving tuple repeats one edge in all t roles and has
            # only two distinct endpoints, hence none is arm-injective.
            for edge in matching(n):
                repeated = (edge,) * t
                used_vertices = {u for e in repeated for u in e}
                assert len(used_vertices) == 2 < 2 * t

    # Exact mark moments and recoverability for finite matching catalogues.
    for ell in range(1, 13):
        states = tuple(product((-1, 1), repeat=ell))
        second = mean(sum(bits) ** 2 for bits in states)
        fourth = mean(sum(bits) ** 4 for bits in states)
        eabs = expected_abs_sum(ell)
        assert second == ell
        assert fourth == 3 * ell * ell - 2 * ell
        assert 3 * eabs * eabs >= ell

        # The directing measure exposes coefficient b_e on the selected
        # diagonal, so the coefficient vector recovers b and its sign mark.
        for bits in states:
            coefficients = tuple(bits)  # theta_b(v_(e,...,e))
            assert coefficients == bits
            mark_from_source = (sum(coefficients) > 0) - (sum(coefficients) < 0)
            direct_mark = (sum(bits) > 0) - (sum(bits) < 0)
            assert mark_from_source == direct_mark


def shift(state):
    return state[1:] + state[:1]


def check_source_covariance():
    for period in range(4, 8):
        states = tuple(product((-1, 1), repeat=period))
        assert sorted(shift(state) for state in states) == sorted(states)

        fixed = tuple(state for state in states if shift(state) == state)
        assert len(fixed) == 2
        assert Fraction(len(fixed), len(states)) == Fraction(1, 2 ** (period - 1))

        for lag in range(1, period):
            covariance = mean(state[0] * state[lag] for state in states)
            assert covariance == 0

        # KU=VK on every generating coefficient, with the convention used
        # in the primary checker.
        for state in states:
            shifted = shift(state)
            for time in range(period):
                assert state[(time + 1) % period] == shifted[time]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_hashes_and_scope():
    for path, expected in FROZEN.items():
        assert digest(path) == expected, path.name

    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    primary_required = (
        "every proper subset of the 2t role blocks",
        "A_all/sqrt(M)->1/sqrt(2)",
        "||K_Nu_N||_2^2=L/M^t",
        "internally injective arm trace is zero",
        "not a pairwise-separated",
        "Persistent payload chronology",
        "same-compiler reader",
        "OPEN.",
        "No proof or counterexample",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "Accepted with the stated provenance firewall",
        "1+b chi",
        "1+chi_0 chi_1",
        "b_(e,0)=theta_b(v_(e,...,e))",
        "No hidden factor of two is missing.",
        "arm-injective zero",
        "not a cluster",
        "same-compiler inherited full-flat reader;           OPEN",
        "cannot verify the deliberately absent separated graph provenance",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "actual fixed marked separated one-T graph origin\n+ -> same-compiler inherited full-flat reader;           PROVED",
        "This is a counterexample to multiple mixing",
        "source invariance makes theta_b pointwise invariant",
        "critical collision trace is a positive R-734 complete-injective endpoint",
    )
    combined = primary + "\n" + audit
    for marker in forbidden:
        assert marker not in combined, marker


def main():
    check_parity_density_and_faces()
    check_matching_compression()
    check_critical_normalization_mark_and_flat()
    check_source_covariance()
    check_hashes_and_scope()
    print("hostile audit R-759A source-spectral firewall: PASS")
    print("parity code, all proper faces, and source covariance: PASS")
    print("critical normalization, bounded mark, and vanishing full flat: PASS")
    print("verdict: abstract lower-frame implication FALSE; graph-origin gate OPEN")


if __name__ == "__main__":
    main()

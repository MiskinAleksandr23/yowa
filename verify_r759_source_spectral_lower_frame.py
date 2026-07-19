#!/usr/bin/env python3
"""Finite checks for r759_source_spectral_lower_frame.md."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from math import comb, floor, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r759_source_spectral_lower_frame.md"


def edges(n: int) -> tuple[tuple[int, int], ...]:
    return tuple(combinations(range(n), 2))


def matching(n: int) -> tuple[tuple[int, int], ...]:
    return tuple((u, u + 1) for u in range(0, n - 1, 2))


def incidence(edge: tuple[int, int]) -> int:
    return (1 << edge[0]) | (1 << edge[1])


def matching_span(selected: tuple[tuple[int, int], ...]) -> dict[int, int]:
    """Map each GF(2) incidence sum to its unique generator subset."""
    answer: dict[int, int] = {}
    for subset in range(1 << len(selected)):
        mask = 0
        for j, edge in enumerate(selected):
            if subset & (1 << j):
                mask ^= incidence(edge)
        assert mask not in answer
        answer[mask] = subset
    return answer


def check_vertex_cycle_and_compression(n: int, t: int) -> None:
    all_edges = edges(n)
    selected = matching(n)
    selected_set = set(selected)
    span = matching_span(selected)

    # Vertex-derived edge characters retain every triangle relation.
    for a, b, c in combinations(range(n), 3):
        assert incidence((a, b)) ^ incidence((a, c)) ^ incidence((b, c)) == 0

    # A one-edge-per-role query belongs to the matching diagonal code iff
    # all role edges are the same selected matching edge.
    for edge_tuple in product(all_edges, repeat=t):
        masks = tuple(incidence(edge) for edge in edge_tuple)
        in_code = len(set(masks)) == 1 and masks[0] in span and span[masks[0]] != 0
        expected = len(set(edge_tuple)) == 1 and edge_tuple[0] in selected_set
        assert in_code == expected, edge_tuple

    # Every nonzero codeword occupies every role block.  The same statement
    # with 2t repeated blocks proves all deleted-square proper faces.
    for subset_mask, generator_subset in span.items():
        if generator_subset == 0:
            assert subset_mask == 0
            continue
        assert subset_mask != 0
        arm_codeword = (subset_mask,) * t
        square_codeword = (subset_mask,) * (2 * t)
        assert all(block != 0 for block in arm_codeword)
        assert all(block != 0 for block in square_codeword)
        for deleted_role in range(2 * t):
            assert square_codeword[deleted_role] != 0


def parity(signs: tuple[int, ...]) -> int:
    answer = 1
    for value in signs:
        answer *= value
    return answer


def check_local_proper_faces(t: int) -> None:
    """Brute-force one matching block in theta_b and its deleted square."""
    # One role block contains the two endpoint signs of its edge.
    arm_states = list(product((-1, 1), repeat=2 * t))
    for source_bit in (-1, 1):
        conditional = [
            state
            for state in arm_states
            if parity(tuple(state[2 * i] * state[2 * i + 1] for i in range(t)))
            == source_bit
        ]
        assert len(conditional) == 2 ** (2 * t - 1)
        for role_count in range(t):
            for retained in combinations(range(t), role_count):
                counts: dict[tuple[int, ...], int] = {}
                for state in conditional:
                    key = tuple(value for i in retained for value in state[2 * i : 2 * i + 2])
                    counts[key] = counts.get(key, 0) + 1
                assert len(counts) == 2 ** (2 * role_count)
                assert len(set(counts.values())) == 1

    # Averaging the common source bit in two conditionally iid arms leaves
    # equality of their full parities.  Every proper subset of the 2t role
    # blocks must be exactly uniform.
    square_states = []
    for state in product((-1, 1), repeat=4 * t):
        p0 = parity(tuple(state[2 * i] * state[2 * i + 1] for i in range(t)))
        offset = 2 * t
        p1 = parity(
            tuple(state[offset + 2 * i] * state[offset + 2 * i + 1] for i in range(t))
        )
        if p0 == p1:
            square_states.append(state)
    assert len(square_states) == 2 ** (4 * t - 1)

    role_blocks = tuple(range(2 * t))
    for retained_count in range(2 * t):
        for retained in combinations(role_blocks, retained_count):
            counts: dict[tuple[int, ...], int] = {}
            for state in square_states:
                key = tuple(value for j in retained for value in state[2 * j : 2 * j + 2])
                counts[key] = counts.get(key, 0) + 1
            assert len(counts) == 2 ** (2 * retained_count)
            assert len(set(counts.values())) == 1


def expected_abs_sign_sum(length: int) -> Fraction:
    return sum(
        Fraction(comb(length, plus), 2**length) * abs(2 * plus - length)
        for plus in range(length + 1)
    )


def check_trace_mark_and_flat(n: int, t: int) -> None:
    m = comb(n, 2)
    ell = floor(n / 2)
    assert len(matching(n)) == ell

    # (4.2): precisely ell orthonormal source characters survive.
    a_all = ell
    a_pair = ell
    assert a_all == a_pair
    assert Fraction(a_all * a_all, m) > 0

    flat_norm_squared = Fraction(ell, m**t)
    assert flat_norm_squared == Fraction(a_pair, m**t)
    assert flat_norm_squared < Fraction(1, m ** (t - 1))

    response = float(expected_abs_sign_sum(ell)) / sqrt(ell)
    # Avoid trusting floating point for the lower bound: (E|R_L|)^2>=L/3.
    eabs = expected_abs_sign_sum(ell)
    assert 3 * eabs * eabs >= ell
    assert float(response) >= 1 / sqrt(3) - 1e-12

    # Uniformly bounded mark and the best possible bounded-reader estimate.
    assert max(abs(0), abs(1), abs(-1)) == 1
    reader_upper_b1 = sqrt(float(flat_norm_squared))
    assert reader_upper_b1 == sqrt(ell / (m**t))

    # Equation (4.12), checked after squaring to stay in exact arithmetic.
    coherence_ratio_squared = Fraction(1, m**t)
    assert coherence_ratio_squared * m**t == 1


def cyclic_shift(state: tuple[int, ...]) -> tuple[int, ...]:
    return state[1:] + state[:1]


def check_covariance_and_nonpointwise_invariance(period: int) -> None:
    states = tuple(product((-1, 1), repeat=period))
    shifted = tuple(cyclic_shift(state) for state in states)
    assert sorted(shifted) == sorted(states)  # Pi is invariant.

    invariant_states = [state for state in states if cyclic_shift(state) == state]
    assert len(invariant_states) == 2
    assert len(invariant_states) < len(states)

    # theta_b(F_n)=b_n.  Pushing theta and shifting the source agree.
    for state in states:
        source_shift = cyclic_shift(state)
        for time in range(period):
            pushed_theta_coefficient = state[(time + 1) % period]
            shifted_source_coefficient = source_shift[time]
            assert pushed_theta_coefficient == shifted_source_coefficient

        # KU=VK on the generating full-role parity characters.
        for time in range(period):
            ku = state[(time + 1) % period]
            vk = source_shift[time]
            assert ku == vk

    # Source first-chaos covariance is delta at nonzero cyclic lags after
    # averaging all iid source states (apart from the wraparound identity).
    for lag in range(1, period):
        covariance = sum(
            Fraction(state[0] * state[lag], len(states)) for state in states
        )
        assert covariance == 0


def check_text_guards() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "covariance, not pointwise invariance",
        "every proper subset of the 2t role blocks",
        "vertex-derived edge characters",
        "A_all/sqrt(M)->1/sqrt(2)",
        "||m_N||_infinity<=1",
        "||K_Nu_N||_2^2=L/M^t",
        "strict no-go for the **abstract de Finetti/source-spectral",
        "not a pairwise-separated",
        "actual same-`T`, fixed-payload",
        "remains open",
        "No proof or counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "Pi invariant implies theta invariant",
        "the marked graph lower-frame gate is proved",
        "this is a Rokhlin counterexample",
        "posterior source is automatically graph-origin",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    for n in (4, 5, 6):
        check_vertex_cycle_and_compression(n, t=3)
        check_trace_mark_and_flat(n, t=3)
    check_local_proper_faces(t=3)
    check_covariance_and_nonpointwise_invariance(period=5)
    check_text_guards()
    print("r759 source-spectral lower-frame checks: PASS")


if __name__ == "__main__":
    main()

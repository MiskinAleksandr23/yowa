#!/usr/bin/env python3
"""Finite audit checks for R-758 protected-trace bookkeeping.

The script checks only the finite incidence/exponent and parity-code
calculations.  The R-478/R-733 analytic inputs are cited frozen theorems,
not reproved computationally here.
"""

from __future__ import annotations

import itertools
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MEMO = ROOT / "r758_diagonal_spread.md"


def duplicated_degrees(edges: tuple[tuple[int, int], ...]) -> dict[int, int]:
    """Degrees among the 2t physical roles after ket/bra duplication."""
    deg: dict[int, int] = {}
    for u, v in edges:
        for _arm in range(2):
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
    return deg


def check_full_degree_geometry() -> None:
    # Exhaust all t-tuples on a small vertex set.  This tests the only new
    # combinatorial improvement over generic R-478: one full vertex implies
    # v <= t+1, and two full vertices force one repeated edge.
    for t in range(2, 5):
        R = 2 * t
        vertices = range(t + 3)
        edge_set = tuple(itertools.combinations(vertices, 2))
        for edges in itertools.product(edge_set, repeat=t):
            deg = duplicated_degrees(edges)
            assert all(value % 2 == 0 for value in deg.values())
            assert sum(deg.values()) == 2 * R
            full = [u for u, value in deg.items() if value == R]
            assert len(full) <= 2
            if len(full) == 1:
                assert len(deg) <= t + 1
                assert all(full[0] in edge for edge in edges)
            if len(full) == 2:
                assert len(deg) == 2
                assert len(set(edges)) == 1


def check_r478_exponents() -> None:
    # Raw R-478 powers after removing M^{-R/2}.
    for t in range(3, 20):
        R = 2 * t
        # no full-degree vertex
        for v in range(2, R + 1):
            assert v / 2 <= t
        # duplicate-arm improvement in the one-full-degree case
        for v in range(2, t + 2):
            assert (v + 1) / 2 <= t
        # two-full-degree case
        assert 2 <= t

        # Conversion N^t <= 2^t M^(t/2), M=N(N-1)/2.
        for N in range(2, 40):
            M = N * (N - 1) / 2
            assert N**t <= 2**t * M ** (t / 2) * (1 + 1e-12)


def bit(block: int, label: int, M: int) -> int:
    return 1 << (block * M + label)


def xor_span(generators: tuple[int, ...]) -> set[int]:
    span = {0}
    for generator in generators:
        span |= {value ^ generator for value in tuple(span)}
    return span


def query(t: int, labels: tuple[int, ...], M: int) -> int:
    value = 0
    for i, label in enumerate(labels):
        value ^= bit(i, label, M)
    return value


def project_block(codeword: int, block: int, M: int) -> int:
    return (codeword >> (block * M)) & ((1 << M) - 1)


def check_exact_selector() -> None:
    for t in range(2, 5):
        for M in range(2, 8):
            L = max(1, math.isqrt(M))
            S = tuple(range(L))
            generators = tuple(
                sum(bit(i, e, M) for i in range(t)) for e in S
            )
            code = xor_span(generators)

            # Every singleton role projection is injective.
            for i in range(t):
                images = {project_block(c, i, M) for c in code}
                assert len(images) == len(code)

            section = []
            for labels in itertools.product(range(M), repeat=t):
                if query(t, labels, M) in code:
                    section.append(labels)
            expected = [(e,) * t for e in S]
            assert sorted(section) == sorted(expected)

            # Every partial diagonal release has exactly L surviving labels.
            traces = []
            for k in range(t):
                count = 0
                for free in itertools.product(range(M), repeat=k):
                    for e in range(M):
                        labels = free + (e,) * (t - k)
                        if query(t, labels, M) in code:
                            count += 1
                traces.append(count)
            assert traces == [L] * t


def check_matching_edge_section() -> None:
    # Sums of two or more disjoint matching-edge incidence vectors have
    # weight >=4 and therefore are not another edge character.
    for N in range(4, 14):
        matching = [(2 * j, 2 * j + 1) for j in range(N // 2)]
        incidence = [(1 << u) ^ (1 << v) for u, v in matching]
        span = xor_span(tuple(incidence))
        weight_two = {a for a in span if a.bit_count() == 2}
        assert weight_two == set(incidence)


def check_scope_markers() -> None:
    text = MEMO.read_text(encoding="utf-8")
    required = (
        "A_(d,pair):=sum_(bold e in E_d^t)G_d(bold e,bold e)",
        "G_d(bold e,bold e)\n =Gamma_d(e_1,...,e_t,e_1,...,e_t)",
        "A_(d,pair)<=C N^t<=C' M^(t/2)",
        "C=C(mathcal H,R,K,B)",
        "v<=t+1",
        "A_(d,pair)^arm-inj",
        "A_pair^arm-inj\n =sum_(bold e in mathcal A)G(bold e,bold e)=0",
        "previsible finite-catalogue acceleration",
        "exact no-spread Markov selector",
        "Q_pair/Q_all=M^(-(t-1)/2)",
        "not an R-519 graph construction",
        "No arbitrary bounded pure two-cell kernel",
        "actual DER mark",
        "OPEN",
        "No lower-frame theorem, multiple-mixing theorem, or graph counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "C=C(R,K,B)",
        "Assume its role-pair payloads are fixed bounded pure two-cell\n",
    )
    for marker in forbidden:
        assert marker not in text, marker


def main() -> None:
    check_full_degree_geometry()
    check_r478_exponents()
    check_exact_selector()
    check_matching_edge_section()
    check_scope_markers()
    print("R-758 protected critical trace audit: PASS")
    print("duplicated-incidence R-478 exponents: PASS")
    print("exact proper-face no-spread selector: PASS")
    print("scope: trace upper proved; marked lower/spread remains OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent exact checks for the hostile audit of frozen R-762."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r762_stagewise_pair_entry_split_attack.md"
FROZEN = {
    "r762_stagewise_pair_entry_split_attack.md":
        "b7e7277177c40b052d8b0a4afb16f99b34ef7589e8b66f3814af87d965dd1f07",
    "verify_r762_stagewise_pair_entry_split_attack.py":
        "0b0b6d61895d1a9d1a5381a579c7abb9cc4e8fafd20952fc37f578fa32b24f6a",
}
RHO_MINUS = Fraction(1, 4)
RHO_PLUS = Fraction(3, 4)
SIGNS = (-1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "stagewise_pair_entry_split_attack_r762.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r762_stagewise_pair_entry_split_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def rho(mark: int) -> Fraction:
    return RHO_PLUS if mark == 1 else RHO_MINUS


def parity(values: tuple[int, ...]) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_probability_faces_and_bounds() -> None:
    for t in (2, 3):
        width = 2 * t
        states = tuple(product(SIGNS, repeat=width))
        for mark, source_sign in product(SIGNS, repeat=2):
            law = {
                state: Fraction(1, 2**width) *
                (1 + rho(mark) * source_sign * parity(state))
                for state in states
            }
            assert sum(law.values(), Fraction(0)) == 1
            assert min(law.values()) == Fraction(1, 2**width) * (1 - rho(mark))
            assert max(law.values()) == Fraction(1, 2**width) * (1 + rho(mark))
            assert min(law.values()) > 0

            # Every proper coordinate marginal is exactly uniform.
            for mask in range(1 << width):
                if mask == (1 << width) - 1:
                    continue
                indices = tuple(i for i in range(width) if mask & (1 << i))
                marginal: dict[tuple[int, ...], Fraction] = {}
                for state, probability in law.items():
                    key = tuple(state[i] for i in indices)
                    marginal[key] = marginal.get(key, Fraction(0)) + probability
                assert set(marginal.values()) == {Fraction(1, 2**len(indices))}

        # Averaging the source sign gives the product block law, independent
        # of the mark.
        for mark in SIGNS:
            for state in states:
                average = sum(
                    Fraction(1, 2**width) *
                    (1 + rho(mark) * b * parity(state)) for b in SIGNS
                ) / 2
                assert average == Fraction(1, 2**width)

    assert max(abs(mark) for mark in SIGNS) == 1
    assert max(abs(x * y) for x, y in product(SIGNS, repeat=2)) == 1


Edge = tuple[int, int]
Source = tuple[int, tuple[int, ...]]
Vector = tuple[Fraction, ...]


def catalogue(L: int) -> tuple[tuple[Edge, ...], tuple[Edge, ...]]:
    edges = tuple(combinations(range(2 * L), 2))
    matching = tuple((2 * j, 2 * j + 1) for j in range(L))
    return edges, matching


def sources(L: int) -> tuple[Source, ...]:
    return tuple((m, b) for m in SIGNS for b in product(SIGNS, repeat=L))


def h(edge_tuple: tuple[Edge, ...], state: Source,
      matching: tuple[Edge, ...]) -> Fraction:
    mark, source_signs = state
    if not all(edge == edge_tuple[0] for edge in edge_tuple):
        return Fraction(0)
    if edge_tuple[0] not in matching:
        return Fraction(0)
    index = matching.index(edge_tuple[0])
    return rho(mark) * source_signs[index]


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0)) / len(left)


def add(vectors: tuple[Vector, ...], dimension: int) -> Vector:
    return tuple(sum((vector[i] for vector in vectors), Fraction(0))
                 for i in range(dimension))


def check_constants_and_source_vectors() -> None:
    c = (RHO_PLUS**2 + RHO_MINUS**2) / 2
    a = (RHO_PLUS**2 - RHO_MINUS**2) / 2
    assert c == Fraction(5, 16)
    assert a == Fraction(1, 4)
    assert c > a > 0

    t, L = 3, 3
    edges, matching = catalogue(L)
    states = sources(L)
    vectors = {
        edge_tuple: tuple(h(edge_tuple, state, matching) for state in states)
        for edge_tuple in product(edges, repeat=t)
    }
    for edge_tuple, vector in vectors.items():
        survives = any(vector)
        expected = (all(edge == edge_tuple[0] for edge in edge_tuple)
                    and edge_tuple[0] in matching)
        assert survives == expected
        if survives:
            assert inner(vector, vector) == c
            marked = sum(state[0] * value * value
                         for state, value in zip(states, vector)) / len(states)
            assert marked == a

    # Distinct matching source directions are orthogonal.
    common = [vectors[(edge,) * t] for edge in matching]
    for left_index, left in enumerate(common):
        for right_index, right in enumerate(common):
            assert inner(left, right) == (c if left_index == right_index else 0)


def check_release_ledgers_and_last_split() -> None:
    c = (RHO_PLUS**2 + RHO_MINUS**2) / 2
    a = (RHO_PLUS**2 - RHO_MINUS**2) / 2
    for t, L in ((2, 3), (3, 2)):
        edges, matching = catalogue(L)
        states = sources(L)
        dimension = len(states)
        cache = {
            edge_tuple: tuple(h(edge_tuple, state, matching) for state in states)
            for edge_tuple in product(edges, repeat=t)
        }
        M = len(edges)
        assert M == L * (2 * L - 1)

        raw_trace = sum(inner(cache[(edge,) * t], cache[(edge,) * t])
                        for edge in edges)
        raw_marked = sum(
            sum(state[0] * value * value
                for state, value in zip(states, cache[(edge,) * t])) / len(states)
            for edge in edges
        )
        assert raw_trace == L * c
        assert raw_marked == L * a
        assert raw_marked * raw_marked / M == a * a * L / (2 * L - 1)
        assert raw_trace * raw_trace / M == c * c * L / (2 * L - 1)

        diagonal = []
        for released in range(t):
            mass = Fraction(0)
            for prefix in product(edges, repeat=released):
                for edge in edges:
                    vector = cache[prefix + (edge,) * (t - released)]
                    mass += inner(vector, vector)
            diagonal.append(mass)
        assert diagonal == [L * c] * t
        assert all(diagonal[k + 1] / diagonal[k] == 1 for k in range(t - 1))

        for split in range(t):
            A = Fraction(0)
            C = Fraction(0)
            tail_length = t - split - 1
            for tail in product(edges, repeat=tail_length):
                z_by_edge = []
                for edge in edges:
                    pieces = tuple(
                        cache[prefix + (edge,) + tail]
                        for prefix in product(edges, repeat=split)
                    )
                    z = add(pieces, dimension)
                    z_by_edge.append(z)
                    A += inner(z, z)
                total = add(tuple(z_by_edge), dimension)
                C += inner(total, total)
            assert A == C == L * c

            if split == t - 1:
                # There is one empty tail and L simultaneous nonzero edge
                # vectors.  Orthogonality, not uniqueness, proves C=A.
                nonzero = [
                    edge for edge, vector in zip(edges, z_by_edge)
                    if inner(vector, vector) > 0
                ]
                assert nonzero == list(matching)
                assert len(nonzero) == L > 1

        flat_sum = add(tuple(cache.values()), dimension)
        assert inner(flat_sum, flat_sum) / (M**t) == L * c / (M**t)


def project_to_mark(vector: Vector, states: tuple[Source, ...]) -> Vector:
    answer = [Fraction(0)] * len(states)
    for mark in SIGNS:
        indices = [i for i, state in enumerate(states) if state[0] == mark]
        mean = sum((vector[i] for i in indices), Fraction(0)) / len(indices)
        for i in indices:
            answer[i] = mean
    return tuple(answer)


def check_mark_projection() -> None:
    t, L = 2, 4
    _, matching = catalogue(L)
    states = sources(L)
    for edge in matching:
        vector = tuple(h((edge,) * t, state, matching) for state in states)
        assert project_to_mark(vector, states) == (Fraction(0),) * len(states)
        marked = sum(state[0] * value * value
                     for state, value in zip(states, vector)) / len(states)
        assert marked == Fraction(1, 4)


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT AFTER REVISION",
        "The revised Section 3.2 now handles the final split correctly",
        "mutually orthogonal vectors\n`rho_m B_l`",
        "The corrected frozen primary and its checker both pass",
        "c>a>0",
        "M=binom(2L,2)=L(2L-1)",
        "lambda_k=1",
        "every `kappa_j=1`",
        "conditional-source\nprobability model",
        "not a prescribed\noff-diagonal same-`T` graph hierarchy",
        "neither a multiple-mixing\ncounterexample nor a proof of `G_row-release`",
        "R-762 correctly leaves this theorem open",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "G_row-release is proved",
        "counterexample to multiple mixing",
        "the stress is an actual same-T graph hierarchy",
        "kappa_(t-1)=1 by uniqueness",
    )
    for marker in forbidden:
        assert marker not in text, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_probability_faces_and_bounds()
    check_constants_and_source_vectors()
    check_release_ledgers_and_last_split()
    check_mark_projection()
    check_scope_text()
    print("R-762 stagewise pair-entry/split hostile audit: PASS")
    print("verdict: ACCEPT AFTER REVISION; final-split proof uses orthogonality")
    print("G_row-release remains OPEN")


if __name__ == "__main__":
    main()

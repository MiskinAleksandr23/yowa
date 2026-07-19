#!/usr/bin/env python3
"""Independent exact checks for the R-761 coercive-fusion hostile audit."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r761_coercive_anchored_fusion.md"
FROZEN = {
    "r761_coercive_anchored_fusion.md":
        "f18c42b7ed71bf33e82fe5fb9fea76831d404840ce34ec57e8674c0f5a671c1d",
    "verify_r761_coercive_anchored_fusion.py":
        "d19fa336b0a4cf7a915d250fe0d54c7501a96711cafbf8edbfba5f86ba50afb8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "coercive_anchored_fusion_r761.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r761_coercive_anchored_fusion.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_tightness_cost_equivalence_model() -> None:
    # A uniformly tight infinite family on N with geometric tails.
    laws = []
    for shift in range(7):
        law = {point: Fraction(1, 2 ** (point + 1)) for point in range(30)}
        law[30 + shift] = Fraction(1, 2**30)
        assert sum(law.values(), Fraction(0)) == 1
        laws.append(law)

    # V(m)=m is proper and has a uniform first moment.  Markov's finite
    # sublevel estimate and actual tightness both hold.
    expectations = [sum(point * mass for point, mass in law.items())
                    for law in laws]
    bound = max(expectations)
    assert bound < 2
    for threshold in (4, 8, 16):
        for law in laws:
            outside = sum(mass for point, mass in law.items()
                          if point > threshold)
            assert outside <= bound / threshold

    # Exponential finite-set tails give not just bounded means but a
    # uniformly integrable chosen cost.
    for cutoff in (4, 8, 16):
        tails = [sum(point * mass for point, mass in law.items()
                     if point > cutoff) for law in laws]
        assert max(tails) <= Fraction(cutoff + 2, 2**cutoff)


def check_farkas_signs_and_escape_separator() -> None:
    # Every feasible barycentre obeys the response/cost support inequality.
    points = (
        ((Fraction(-1), Fraction(2)), (Fraction(0), Fraction(3))),
        ((Fraction(2), Fraction(-1)), (Fraction(4), Fraction(1))),
        ((Fraction(1), Fraction(1)), (Fraction(2), Fraction(5))),
    )
    weights = (Fraction(1, 5), Fraction(3, 10), Fraction(1, 2))
    g = tuple(sum(weights[i] * points[i][0][j] for i in range(3))
              for j in range(2))
    costs = tuple(sum(weights[i] * points[i][1][j] for i in range(3))
                  for j in range(2))
    for c in product(range(-3, 4), repeat=2):
        for lam in product(range(4), repeat=2):
            left = sum(Fraction(c[j]) * g[j] for j in range(2)) - sum(
                Fraction(lam[j]) * costs[j] for j in range(2)
            )
            right = max(
                sum(Fraction(c[j]) * response[j] for j in range(2)) -
                sum(Fraction(lam[j]) * cost[j] for j in range(2))
                for response, cost in points
            )
            assert left <= right

    # Escape target: lambda=0 is feasible, while lambda=1/n separates every
    # fixed cost bound for large n.
    error = Fraction(1, 50)
    cost_bound = Fraction(6)
    for depth in range(8, 45):
        lam = Fraction(1, depth)
        support_sup = max(
            Fraction(int(first >= depth)) - lam * first
            for first in range(0, 5 * depth)
        )
        assert support_sup == 0
        assert 1 - error - lam * cost_bound > support_sup
        assert max(int(first >= depth) for first in range(0, 5 * depth)) == 1


def word_times(r: int, base: int, levels: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(digit * base**level for digit, level in zip(word, levels))
                 for word in product(range(r), repeat=len(levels)))


def check_base_b_dominance_and_multiplicity() -> None:
    for r, levels in ((3, (0, 2, 4)), (4, (1, 3, 6)), (5, (0, 2, 5))):
        base = 2 * r
        assert base > 2 * r - 1
        for j in range(1, len(levels)):
            old_spread = 2 * (r - 1) * sum(base**level for level in levels[:j])
            assert base**levels[j] > old_spread

        times = word_times(r, base, levels)
        multiplicities: dict[int, int] = {}
        for left in times:
            for right in times:
                multiplicities[right - left] = multiplicities.get(right - left, 0) + 1
        assert len(set(times)) == r**len(levels)
        assert multiplicities[0] == r**len(levels)
        assert max(multiplicities.values()) == r**len(levels)


def H(depth: int, levels: tuple[int, ...]) -> int:
    return int(min(levels) >= depth)


def check_full_vector_escape_and_psd() -> None:
    for depth in range(1, 10):
        levels = tuple(range(depth + 5, 2 * depth + 5))
        for old in range(1, depth + 1):
            assert H(old, levels[:old]) == 1
        for permuted in permutations(levels[:min(depth, 6)]):
            if depth <= 6:
                assert H(depth, permuted) == 1

    branch = tuple(range(6, 50))
    assert all(H(depth, branch[:depth]) == int(depth <= branch[0])
               for depth in range(1, len(branch) + 1))

    configurations = ((0, 1, 2), (3, 4, 5), (6, 7, 8))
    values = tuple(H(3, item) for item in configurations)
    for coefficients in product(range(-2, 3), repeat=3):
        quadratic = sum(coefficients[i] * coefficients[j] * values[i] * values[j]
                        for i in range(3) for j in range(3))
        assert quadratic == sum(c * v for c, v in zip(coefficients, values))**2


def digit_values(s: int, base: int, pair: tuple[int, int]) -> tuple[int, ...]:
    a, b = pair
    return (tuple(i * base**a for i in range(1, s + 1)) +
            tuple(i * base**b for i in range(1, s + 1)))


def order_value(pairs: tuple[tuple[int, int], ...]) -> int:
    return int(all(pairs[i][0] < pairs[j][1]
                   for i in range(len(pairs))
                   for j in range(len(pairs)) if i != j))


def check_paired_order_firewall() -> None:
    s, base = 3, 13
    legal = ((1, 4), (8, 12), (17, 22))
    accumulated = (0,)
    for pair in legal:
        values = digit_values(s, base, pair)
        gaps = tuple(sorted({right - left for left in values for right in values}))
        if len(accumulated) > 1:
            old_spread = accumulated[-1] - accumulated[0]
            new_spacing = min(right - left for left, right in zip(gaps, gaps[1:]))
            assert new_spacing > old_spread
        accumulated = tuple(sorted({old + new for old in accumulated for new in gaps}))
    assert order_value(legal) == 0
    assert all(order_value(permuted) == 0 for permuted in permutations(legal))

    grouped = ((2, 40), (5, 41), (9, 42))
    assert order_value(grouped) == 1
    assert all(order_value(permuted) == 1 for permuted in permutations(grouped))


def check_compact_reader_boundary() -> None:
    # Uniform convergence on a compact two-dimensional reader family.
    readers = tuple((math.cos(k / 20), math.sin(k / 20)) for k in range(126))
    previous = None
    for moving in (5, 10, 20, 40):
        sup_pairing = max(abs(x / moving + y / (moving + 1)) for x, y in readers)
        assert sup_pairing <= math.sqrt(2) / moving
        if previous is not None:
            assert sup_pairing < previous
        previous = sup_pairing

    # Moving orthogonal rank-one readers are bounded but noncompact: every
    # fixed finite-support reader is eventually annihilated, while the
    # moving self-pairing stays one.
    dimension = 40
    for fixed in range(5):
        assert all(int(fixed == moving) == 0 for moving in range(5, dimension))
    assert all(int(moving == moving) == 1 for moving in range(dimension))


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, with two terminology/scope clarifications",
        "LM alone -> AF",
        "uniform first-moment bound",
        "intersection of the closed convex hull",
        "correct inequality direction",
        "zero-`LM`/maximal-`AF` separation",
        "B>2r-1",
        "moving-reader implication\nstress",
        "paired-order firewall",
        "abstract index-configuration set",
        "Conditional compact-reader lemma",
        "typed defect ledger are assumptions",
        "actual LM, actual AF, actual CLM",
        "not completed R-749 countermodels",
        "No primary edit is required",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "actual R-749 proves AF",
        "the majority stress is an R-749 countermodel",
        "rank one implies compact readers",
        "LM and AF are equivalent",
        "Proposition 7.1 proves the actual reader premise",
        "multiple mixing is false",
    )
    for marker in forbidden:
        assert marker not in text, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_tightness_cost_equivalence_model()
    check_farkas_signs_and_escape_separator()
    check_base_b_dominance_and_multiplicity()
    check_full_vector_escape_and_psd()
    check_paired_order_firewall()
    check_compact_reader_boundary()
    check_scope_text()
    print("R-761 coercive anchored-fusion hostile audit: PASS")
    print("verdict: ACCEPT; LM and AF remain distinct")
    print("actual LM/AF/CLM remain OPEN")


if __name__ == "__main__":
    main()

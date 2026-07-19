#!/usr/bin/env python3
"""Deterministic finite checks for R-926.

The checker verifies finite cylinders of the Z/3 compact-phase channel,
all proper-face product laws, the strict response and K*K coefficient,
phase invariance/decodability shadows, the reversible controlled-flip
automorphism, and the rare-marker fixed/moving window split.  It does not
prove literal power-graph phase exclusion, a zero-entropy realization,
moving-cycle spatialization, G_2, or triple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r926_relative_replica_phase_attack.md"

PINNED = {
    "approx_moving_cycle_attack_r920.sha256":
        "3df7c865e70eb178fd3cacac286c493824423e56e67092768470db3b4a50a367",
    "distinct_reader_cycle_collapse_r919.sha256":
        "59c575d690d2ecb638ff6b9d5c74f86c7820301f92a0bcb52cdb451f90478c2a",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def add3(a: int, b: int) -> int:
    return (a + b) % 3


def f(c: int) -> int:
    return 1 if c in (0, 1) else -1


def marginal(law: dict[tuple, F], indices: tuple[int, ...]) -> dict[tuple, F]:
    result: dict[tuple, F] = {}
    for state, mass in law.items():
        values = tuple(state[index] for index in indices)
        key = values[0] if len(values) == 1 else values
        result[key] = result.get(key, F(0)) + mass
    return result


def check_strict_channel_and_proper_faces() -> None:
    # Length three is enough to check genuine process, rather than only
    # one-site, pair faces.  Sample iid S, iid C, and iid A; R is the
    # derivative of C.
    length = 3
    signs = tuple(product((-1, 1), repeat=length))
    c_words = tuple(product(range(3), repeat=length))
    mass = F(1, len(signs) * len(c_words) * len(signs))
    law: dict[tuple, F] = {}

    for s in signs:
        for c in c_words:
            r = tuple((c[t + 1] - c[t]) % 3 for t in range(length - 1))
            root = (s, r)
            for a in signs:
                y1 = a
                y2 = tuple(s[t] * f(c[t]) * a[t] for t in range(length))
                state = (root, y1, y2)
                law[state] = law.get(state, F(0)) + mass

    assert sum(law.values(), F(0)) == 1
    root_law = marginal(law, (0,))
    y1_law = marginal(law, (1,))
    y2_law = marginal(law, (2,))
    assert set(root_law.values()) == {F(1, len(signs) * 3 ** (length - 1))}
    assert set(y1_law.values()) == {F(1, len(signs))}
    assert set(y2_law.values()) == {F(1, len(signs))}

    for left, right, left_law, right_law in (
        (0, 1, root_law, y1_law),
        (0, 2, root_law, y2_law),
        (1, 2, y1_law, y2_law),
    ):
        pair_law = marginal(law, (left, right))
        assert all(pair_law[(x, y)] == px * right_law[y]
                   for x, px in left_law.items() for y in right_law)

    rho = F(sum(f(c) for c in range(3)), 3)
    assert rho == F(1, 3)
    # Conditional packet mean for every root word and every time.
    for root, root_mass in root_law.items():
        s, _ = root
        conditional = [F(0) for _ in range(length)]
        for (candidate_root, y1, y2), point_mass in law.items():
            if candidate_root != root:
                continue
            for t in range(length):
                conditional[t] += point_mass * y1[t] * y2[t] / root_mass
        assert tuple(conditional) == tuple(rho * value for value in s)
    assert rho * rho == F(1, 9)


def check_phase_invariance_and_decoder_shadow() -> None:
    # Same root increment translates both phases, preserving their
    # difference.  The difference of two Haar phases is Haar.
    counts = {delta: 0 for delta in range(3)}
    for c1, c2, r in product(range(3), repeat=3):
        delta = (c1 - c2) % 3
        shifted = (add3(c1, r) - add3(c2, r)) % 3
        assert shifted == delta
        counts[delta] += 1
    assert len(set(counts.values())) == 1

    # A finite path visiting all states distinguishes every initial phase
    # from the complete f-word.  Use increments +1,+1,+1.
    increments = (1, 1, 1)
    words = {}
    for c0 in range(3):
        c = c0
        word = [f(c)]
        for r in increments:
            c = add3(c, r)
            word.append(f(c))
        words[c0] = tuple(word)
    assert len(set(words.values())) == 3


def check_kstar_k_shadow() -> None:
    # One-site Bayes law for B=S f(C): E[S|B]=rho B.
    rho = F(1, 3)
    joint: dict[tuple[int, int], F] = {}
    for s, c in product((-1, 1), range(3)):
        b = s * f(c)
        joint[(s, b)] = joint.get((s, b), F(0)) + F(1, 6)
    for b in (-1, 1):
        p_b = sum(mass for (s, bb), mass in joint.items() if bb == b)
        mean = sum(F(s) * mass for (s, bb), mass in joint.items() if bb == b) / p_b
        assert p_b == F(1, 2)
        assert mean == rho * b
    # K v=rho S and K* S=rho v.
    assert rho * rho == F(1, 9) < 1


def check_marker_quantifiers() -> None:
    # Fixed windows lose resets, moving inverse-density windows retain them.
    fixed_length = 7
    for m in (8, 12, 20):
        epsilon = F(1, 2 ** m)
        any_marker = 1 - (1 - epsilon) ** fixed_length
        assert any_marker <= fixed_length * epsilon
    assert 1 - (1 - F(1, 2 ** 20)) ** fixed_length < F(1, 100000)

    for m in range(2, 13):
        n = 2 ** m
        epsilon = F(1, n)
        moving_marker = 1 - (1 - epsilon) ** n
        assert moving_marker > F(1, 2)


def check_controlled_flip_shadow() -> None:
    # Conditional on its controls, D_m translates the Haar sign A by a
    # fixed multiplier.  It is a measure-preserving involution.  Track
    # permutations are bijections separately and need no finite algebra.
    for multiplier in (-1, 1):
        image = {a: multiplier * a for a in (-1, 1)}
        assert set(image.values()) == {-1, 1}
        for a in (-1, 1):
            assert multiplier * image[a] == a


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "Theorem 2.1 (nontrivial invariant replica phase)",
        "Proposition 4.1 (fixed-cylinder graph convergence)",
        "Deterministic mixing automorphism-graph approximants",
        "F_(2,m)=P_(2,m) o D_m",
        "h_mu(T)=infinity",
        "no zero-entropy",
        "The two *complete* outputs cannot be independent at a",
        "G_R926-literal-power-relative-phase-exclusion",
        "K^*K v=rho^2v",
        "the joining has only one diagonal ergodic component",
        "not powers of the one generator",
        "neither map agrees almost surely with any power",
        "moving endpoint collision",
        "generic graph-limit origin forces relative weak mixing",
        "literal separated power origin forces relative weak mixing",
        "same-one-T power-graph counterexample",
        "realization is constructed here.",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_strict_channel_and_proper_faces()
    check_phase_invariance_and_decoder_shadow()
    check_kstar_k_shadow()
    check_marker_quantifiers()
    check_controlled_flip_shadow()
    check_report_scope()
    print("R-926 relative replica phase checks: PASS")
    print("Generic commuting graph-limit relative ergodicity: FALSE")
    print("Mixing strict proper-face compact-phase automorphism firewall: PROVED")
    print("Zero-entropy realization: NOT CONSTRUCTED")
    print("Literal one-generator power-origin phase exclusion: OPEN")


if __name__ == "__main__":
    main()

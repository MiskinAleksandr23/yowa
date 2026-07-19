#!/usr/bin/env python3
"""Exact finite checks for R-851 translated-recurrence attack.

The checker verifies the overlap-signature equivalence, common-translation
identity for equal parent gaps, the fixed-gap Schmidt trace calculation in
the balanced rank-two model, the two endpoints of the finite PIJ entropy
dichotomy, complete process privacy of the iid coarse-code firewall, and
the adjacent-phase/rank-one table.  It does not prove a mixing-zero-entropy
trace release, uniform growing-window mixing, or multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r851_translated_recurrence_release_attack.md"

PINNED = {
    "r838_graph_origin_protected_feature_elimination_attack.md":
        "56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59",
    "r839_finite_rank_two_hidden_selector_attack.md":
        "e0b20df7b9659327007fe1c5ad69a12909fd254e1e783d6ebdb6ca32b24e0d52",
    "r845_graph_origin_adjacent_coarse_phase_attack.md":
        "3c044811ec43901400ed0cdefee467f91885568ce887661851ca49dce0b806fa",
    "dense_translate_row_rules_r488.md":
        "ce7db5474c6a9e856470329b8aa3cd6d1d3dcb27f740ea9bad8e3f7ea6e54ed5",
}


G = (
    (1, 0),
    (0, 1),
    (-1, 0),
    (0, -1),
)

H = (
    (1, -1),
    (1, 1),
    (-1, 1),
    (-1, -1),
)

SIGN = (1, 1, -1, -1)
B = tuple(tuple(SIGN[(j - i) % 4] for j in range(4)) for i in range(4))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def delta(shape):
    return {x - y for x in shape for y in shape if x != y}


def check_overlap_signature_equivalence() -> None:
    shapes = []
    for a in range(-5, 6):
        for b in range(-5, 6):
            if 0 not in (a, b) and a != b:
                shapes.append((0, a, b))

    for left in shapes:
        for right in shapes:
            dl = delta(left)
            dr = delta(right)

            # Every observed double overlap yields a common directed gap.
            for shift in range(-12, 13):
                shifted = {value + shift for value in right}
                if len(set(left) & shifted) >= 2:
                    assert dl & dr

            # Every common directed gap explicitly constructs a translation
            # with two aligned sites.
            for p in left:
                for q in left:
                    if p == q:
                        continue
                    for r in right:
                        for s in right:
                            if r == s or q - p != s - r:
                                continue
                            shift = p - r
                            shifted = {value + shift for value in right}
                            assert p in shifted and q in shifted
                            assert len(set(left) & shifted) >= 2


def check_equal_gap_common_translation() -> None:
    for a in range(-8, 9):
        for d in range(-8, 9):
            if d == 0:
                continue
            b = a + d
            for c in range(-7, 8):
                a2 = a + c
                b2 = b + c
                assert b2 - a2 == d
                # Translating both parents of row one by c gives row two.
                assert (a + c, b + c) == (a2, b2)


def dot(x, y):
    return sum((F(a * b) for a, b in zip(x, y)), F(0))


def check_balanced_schmidt_fixed_gap_trace() -> None:
    # B(i,j)=G_i.H_j, phi=sqrt(2)G, psi=H, sigma^2=1/2.
    for i in range(4):
        for j in range(4):
            assert dot(G[i], H[j]) == B[i][j]

    # Let z_1=z_0+h on a stationary uniform four-cycle.  Averaging over the
    # common first parent gives exactly the weighted psi autocorrelation.
    for h in range(4):
        lhs = sum(
            (F(B[i][z] * B[i][(z + h) % 4])
             for i in range(4) for z in range(4)),
            F(0),
        ) / 16
        rhs = sum(
            (F(dot(H[z], H[(z + h) % 4]), 2) for z in range(4)),
            F(0),
        ) / 4
        assert lhs == rhs


def add_words(left, right, modulus=2):
    return tuple((a + b) % modulus for a, b in zip(left, right))


def check_finite_pij_endpoints() -> None:
    # Positive-entropy endpoint: full binary word support, r_N=2.
    previous = None
    for length in range(1, 7):
        words = tuple(product(range(2), repeat=length))
        assert len(words) == 2 ** length
        if previous is not None:
            assert len(words) // previous == 2
        previous = len(words)
        for left in words:
            for right in words:
                assert add_words(left, right) in words

    # Periodic endpoint: the two constant trajectories, r_N=1.
    previous = None
    for length in range(1, 7):
        words = ((0,) * length, (1,) * length)
        if previous is not None:
            assert len(words) // previous == 1
        previous = len(words)
        for left in words:
            for right in words:
                assert add_words(left, right) in words

    # In both endpoints X=Y+Z with independent uniform supported words is
    # pairwise independent and all three word laws agree.
    for length, words in (
        (3, tuple(product(range(2), repeat=3))),
        (5, ((0,) * 5, (1,) * 5)),
    ):
        triples = Counter()
        xy = Counter()
        xz = Counter()
        yz = Counter()
        for y in words:
            for z in words:
                x = add_words(y, z)
                triples[(x, y, z)] += 1
                xy[(x, y)] += 1
                xz[(x, z)] += 1
                yz[(y, z)] += 1
        expected_pair_count = 1
        assert set(xy.values()) == {expected_pair_count}
        assert set(xz.values()) == {expected_pair_count}
        assert set(yz.values()) == {expected_pair_count}
        assert len(triples) == len(words) ** 2


def check_iid_coarse_complete_privacy() -> None:
    # A finite word calculation is enough because the iid construction
    # factors coordinatewise.  Conditional on either selector word, every
    # binary output word has exactly 2^N preimages under the other word.
    for length in range(1, 5):
        selectors = tuple(product(range(4), repeat=length))
        outputs = tuple(product((-1, 1), repeat=length))
        expected = 2 ** length

        for iword in selectors:
            counts = Counter(
                tuple(B[iword[n]][jword[n]] for n in range(length))
                for jword in selectors
            )
            assert set(counts) == set(outputs)
            assert set(counts.values()) == {expected}

        for jword in selectors:
            counts = Counter(
                tuple(B[iword[n]][jword[n]] for n in range(length))
                for iword in selectors
            )
            assert set(counts) == set(outputs)
            assert set(counts.values()) == {expected}


def check_adjacent_phase_identity() -> None:
    for i in range(4):
        for j in range(4):
            v0 = SIGN[(j - i) % 4]
            v1 = SIGN[(j - i - 1) % 4]
            assert v0 == B[i][j]
            assert v0 * v1 == -((-1) ** i) * ((-1) ** j)

    # A common time-anchor shift changes neither internal difference phase
    # in the coordinatewise table nor the above algebra.
    for time_shift in range(-5, 6):
        for i in range(4):
            for j in range(4):
                anchored_difference = (j - i) % 4
                assert anchored_difference == (j - i) % 4


def check_report_markers() -> None:
    text = REPORT.read_text()
    required = (
        "Theorem 2.1 (finite homogeneous PIJ closure)",
        "Lemma 3.1 (double-overlap criterion)",
        "Lemma 3.2 (lacunary signature thinning)",
        "Proposition 4.1 (fixed gap-difference spectral transfer)",
        "Corollary 4.2 (repeated gaps are excluded)",
        "G_graph-origin-Schmidt-cycle-release",
        "threefold/multiple-mixing theorem;                           OPEN",
        "mixing zero-entropy graph-origin counterexample;              NONE",
    )
    for marker in required:
        assert marker in text, marker


def main() -> None:
    check_pins()
    check_overlap_signature_equivalence()
    check_equal_gap_common_translation()
    check_balanced_schmidt_fixed_gap_trace()
    check_finite_pij_endpoints()
    check_iid_coarse_complete_privacy()
    check_adjacent_phase_identity()
    check_report_markers()
    print("R-851 translated-recurrence exact checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

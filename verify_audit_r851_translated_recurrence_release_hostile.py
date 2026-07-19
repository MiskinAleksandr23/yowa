#!/usr/bin/env python3
"""Independent exact checks for the R-854 hostile audit of frozen R-851.

These finite checks pin the primary bundle and verify the algebraic parts of
the all-anchor, quasigroup, overlap, fixed-gap, iid-privacy, and adjacent-phase
claims.  They do not prove the open lacunary same-one-T trace release.
"""

from __future__ import annotations

from collections import Counter
from itertools import product
from pathlib import Path
import cmath
import hashlib
import math


ROOT = Path(__file__).resolve().parent
PRIMARY_MANIFEST = ROOT / "translated_recurrence_release_r851.sha256"
PRIMARY_REPORT = ROOT / "r851_translated_recurrence_release_attack.md"
AUDIT_REPORT = ROOT / "audit_r851_translated_recurrence_release_hostile.md"

PINS = {
    "translated_recurrence_release_r851.sha256":
        "ad1332ba41b1710ff922e805ce050c4f86836ad06deb1d5ed14fb4416edf23f7",
    "r851_translated_recurrence_release_attack.md":
        "cd78f6560f2b9d816f696426895ab46c1eda46377c13dfe21822f79882b44c7d",
    "verify_r851_translated_recurrence_release_attack.py":
        "73fd5c4c48d65e37dafefa0bc0d75003241f3dc01813a290bc589fec76bc31dd",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(left: complex, right: complex, tol: float = 1e-10) -> None:
    assert abs(left - right) < tol, (left, right)


def check_frozen_primary() -> None:
    for name, expected in PINS.items():
        assert sha(ROOT / name) == expected, name

    entries = {}
    for line in PRIMARY_MANIFEST.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        entries[name] = digest
        assert sha(ROOT / name) == digest, name
    assert entries[PRIMARY_REPORT.name] == PINS[PRIMARY_REPORT.name]


def check_all_anchor_identity() -> None:
    # On a finite cycle, U^nF_j and direct translation of both parents agree
    # for arbitrary complex v, including negative anchors and powers.
    size = 11
    table = tuple(
        tuple(complex((3 * y + 5 * z) % 7, (2 * y - z) % 5) for z in range(size))
        for y in range(size)
    )
    a, b = -17, 23
    root = tuple(table[(x + a) % size][(x + b) % size] for x in range(size))
    for n in range(-19, 20):
        shifted = tuple(root[(x + n) % size] for x in range(size))
        direct = tuple(
            table[(x + a + n) % size][(x + b + n) % size]
            for x in range(size)
        )
        assert shifted == direct


def add_words(left, right, modulus):
    return tuple((x + y) % modulus for x, y in zip(left, right))


def uniform_pij(words, modulus) -> None:
    xy = Counter()
    xz = Counter()
    yz = Counter()
    for y in words:
        for z in words:
            x = add_words(y, z, modulus)
            assert x in words
            xy[(x, y)] += 1
            xz[(x, z)] += 1
            yz[(y, z)] += 1
    assert set(xy.values()) == {1}
    assert set(xz.values()) == {1}
    assert set(yz.values()) == {1}


def right_extension_counts(words_n, words_np1):
    counts = Counter(word[:-1] for word in words_np1)
    return {word: counts[word] for word in words_n}


def check_quasigroup_entropy_endpoints() -> None:
    # Full q-shift: uniform block law, common r_N=q, entropy log(q).
    for modulus, max_length in ((2, 5), (3, 4), (5, 3)):
        previous = None
        for length in range(1, max_length + 1):
            words = tuple(product(range(modulus), repeat=length))
            uniform_pij(words, modulus)
            if previous is not None:
                counts = right_extension_counts(previous, words)
                assert set(counts.values()) == {modulus}
                close(math.log(len(words) / len(previous)), math.log(modulus))
            previous = words

    # A finite group of periodic paths: eventually r_N=1 and entropy zero.
    modulus = 3
    # Constant trajectories are the simplest closed quasigroup PIJ endpoint.
    for length in range(1, 8):
        words = tuple((symbol,) * length for symbol in range(modulus))
        uniform_pij(words, modulus)
        if length >= 2:
            prior = tuple((symbol,) * (length - 1) for symbol in range(modulus))
            assert set(right_extension_counts(prior, words).values()) == {1}


def delta(shape):
    return {left - right for left in shape for right in shape if left != right}


def center_correspondences(left, right, translation, width_left, width_right):
    radius = width_left + width_right
    return {
        (p, q)
        for p in left
        for q in right
        if abs(translation + p - q) <= radius
    }


def check_overlap_and_window_bound() -> None:
    shapes = [
        (0, a, b)
        for a in range(-6, 7)
        for b in range(-6, 7)
        if a != 0 and b != 0 and a != b
    ]
    for left in shapes:
        for right in shapes:
            common_signature = bool(delta(left) & delta(right))
            double = False
            for shift in range(-18, 19):
                if len(set(left) & {q + shift for q in right}) >= 2:
                    double = True
                    break
            assert double == common_signature

    # Every pair of genuinely distinct center correspondences forces two
    # directed differences within 2(W_left+W_right).
    for left in shapes[::9]:
        for right in shapes[::11]:
            for wl in range(4):
                for wr in range(4):
                    bound = 2 * (wl + wr)
                    for shift in range(-16, 17):
                        pairs = center_correspondences(left, right, shift, wl, wr)
                        pairs = tuple(pairs)
                        for first in pairs:
                            for second in pairs:
                                p1, q1 = first
                                p2, q2 = second
                                if p1 == p2 or q1 == q2:
                                    continue
                                assert abs((p1 - p2) - (q1 - q2)) <= bound


def fourier(index, x, size):
    return cmath.exp(2j * math.pi * index * x / size)


def check_fixed_gap_spectral_contractions() -> None:
    # Direct complex finite contraction.  It checks the h signs and the
    # conjugations; dynamical mixing in R-851 is what justifies factorization.
    size = 7
    ranks = (1, 2, 3)
    sigmas = (0.7, 1.1, 1.4)

    def phi(r, x):
        return fourier(ranks[r], x, size)

    def psi(r, x):
        return fourier((2 * ranks[r]) % size, x, size)

    def v(y, z):
        return sum(
            sigmas[r] * phi(r, y).conjugate() * psi(r, z)
            for r in range(len(ranks))
        )

    for h in range(-9, 10):
        # First-parent alignment: conj(v(A,B))*v(A,B-h).
        lhs_psi = sum(
            v(a, b).conjugate() * v(a, (b - h) % size)
            for a in range(size)
            for b in range(size)
        ) / (size * size)
        rhs_psi = sum(
            sigmas[r] ** 2
            * sum(
                psi(r, b).conjugate() * psi(r, (b - h) % size)
                for b in range(size)
            ) / size
            for r in range(len(ranks))
        )
        close(lhs_psi, rhs_psi)

        # Second-parent alignment: conj(v(A,B))*v(A+h,B).
        lhs_phi = sum(
            v(a, b).conjugate() * v((a + h) % size, b)
            for a in range(size)
            for b in range(size)
        ) / (size * size)
        rhs_phi = sum(
            sigmas[r] ** 2
            * sum(
                phi(r, a) * phi(r, (a + h) % size).conjugate()
                for a in range(size)
            ) / size
            for r in range(len(ranks))
        )
        close(lhs_phi, rhs_phi)


SIGN = (1, 1, -1, -1)
B = tuple(tuple(SIGN[(j - i) % 4] for j in range(4)) for i in range(4))


def check_iid_privacy_and_adjacent_phase() -> None:
    for length in range(1, 5):
        selectors = tuple(product(range(4), repeat=length))
        outputs = set(product((-1, 1), repeat=length))
        for iword in selectors:
            counts = Counter(
                tuple(B[iword[n]][jword[n]] for n in range(length))
                for jword in selectors
            )
            assert set(counts) == outputs
            assert set(counts.values()) == {2 ** length}
        for jword in selectors:
            counts = Counter(
                tuple(B[iword[n]][jword[n]] for n in range(length))
                for iword in selectors
            )
            assert set(counts) == outputs
            assert set(counts.values()) == {2 ** length}

    for i in range(4):
        for j in range(4):
            v0 = SIGN[(j - i) % 4]
            v1 = SIGN[(j - i - 1) % 4]
            assert v0 == B[i][j]
            assert v0 * v1 == -((-1) ** i) * ((-1) ** j)


def check_scope_markers() -> None:
    primary = PRIMARY_REPORT.read_text()
    audit = AUDIT_REPORT.read_text()
    primary_markers = (
        "finite rectangular quantization need not have `p_j->0`.",
        "Theorem 2.1 (finite homogeneous PIJ closure)",
        "Lemma 3.1 (double-overlap criterion)",
        "Lemma 3.2 (lacunary signature thinning)",
        "Proposition 4.1 (fixed gap-difference spectral transfer)",
        "nonzero for every `h`; a mixing system may have zeros",
        "not an infinite fixed-`f` graph counterexample",
        "threefold/multiple-mixing theorem;                           OPEN",
    )
    audit_markers = (
        "ACCEPTED UNCHANGED",
        '"window-overlap" means a distinct correspondence',
        "h=lim_N log M_N/N=log r",
        "fixed-gap phi formula and conjugations;                      PASS",
        "mixing zero-entropy graph-origin counterexample;              NONE",
    )
    for marker in primary_markers:
        assert marker in primary, marker
    for marker in audit_markers:
        assert marker in audit, marker


def main() -> None:
    check_frozen_primary()
    check_all_anchor_identity()
    check_quasigroup_entropy_endpoints()
    check_overlap_and_window_bound()
    check_fixed_gap_spectral_contractions()
    check_iid_privacy_and_adjacent_phase()
    check_scope_markers()
    print("R-854 hostile audit of frozen R-851: PASS")
    print(f"primary_manifest_sha256={sha(PRIMARY_MANIFEST)}")
    print(f"audit_report_sha256={sha(AUDIT_REPORT)}")


if __name__ == "__main__":
    main()

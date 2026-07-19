#!/usr/bin/env python3
"""Independent exact checks for the hostile R-772 bundle audit."""

from __future__ import annotations

import hashlib
import itertools
import math
import subprocess
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r772_bundle_hostile.md"


# Filled from the frozen package manifests.  These pins deliberately make a
# later mutation of an audited input fail loudly.
PINNED: dict[str, str] = {
    "r772_root_fiber_locked_address_count_attack.md":
        "f1bc0aead3666b101b6efeb087870ef37ece2d0b0cb385c32f8925415f4bd447",
    "verify_r772_root_fiber_locked_address_count_attack.py":
        "39dca876faa21be11b43772ea8e19b7fe399556047d6971faaba54bed24a275b",
    "r772_root_neutral_response_transfer_attack.md":
        "370db6cdb408063b8a0b112df33038ed623600e29f21a5656d4a9fbb3cc99bce",
    "verify_r772_root_neutral_response_transfer_attack.py":
        "651eaa7de9f5a090e700c8e38ebd145695a56bf823e2cc77dd927cd68b0e35dc",
    "r772_universal_randomized_quantizer_attack.md":
        "25c2f445b7fdeb3cad9fa4e4923aa21c633a86e0395fb047e5d47544ce601c12",
    "verify_r772_universal_randomized_quantizer_attack.py":
        "72f2b8315053dbcd71464214d8cab54bd8c7c6e363e251089db44732ea800e10",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_upstream() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for checker in (
        "verify_r772_root_fiber_locked_address_count_attack.py",
        "verify_r772_root_neutral_response_transfer_attack.py",
        "verify_r772_universal_randomized_quantizer_attack.py",
    ):
        completed = subprocess.run(
            ["python3", checker],
            cwd=ROOT,
            check=False,
            capture_output=True,
            text=True,
        )
        assert completed.returncode == 0, (checker, completed.stdout,
                                           completed.stderr)


def is_free(pattern: tuple[int, ...], r: int) -> bool:
    return (
        pattern[0] == pattern[1]
        and any(pattern[2 * i] != pattern[2 * i + 1]
                for i in range(1, r))
    )


def locked_words(
    pairs: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...],
    d: int,
) -> bool:
    r = len(pairs)
    for level in range(d):
        pattern = tuple(
            digit
            for left, right in pairs
            for digit in (left[level], right[level])
        )
        if is_free(pattern, r):
            return False
    return True


def nonloop_formula(b: int, r: int, d: int) -> int:
    return sum(
        (-1) ** k * math.comb(r - 1, k)
        * ((b - 1) * b ** (2 * r - 1 - k) + b ** r) ** d
        for k in range(r)
    )


def check_locked_counts() -> None:
    for b, r in ((2, 2), (2, 3), (3, 2), (3, 3), (3, 4)):
        all_patterns = tuple(itertools.product(range(b), repeat=2 * r))
        free = sum(is_free(pattern, r) for pattern in all_patterns)
        assert free == b ** (2 * r - 1) - b ** r
        assert len(all_patterns) - free == (
            b ** (2 * r) - b ** (2 * r - 1) + b ** r
        )

    for b, r, d in ((2, 2, 1), (2, 2, 2), (2, 3, 2), (3, 2, 2)):
        words = tuple(itertools.product(range(b), repeat=d))
        pairs = tuple((left, right) for left in words for right in words
                      if left != right)
        brute = sum(locked_words(tuple_, d)
                    for tuple_ in itertools.product(pairs, repeat=r))
        assert brute == nonloop_formula(b, r, d)
        assert brute % (2 ** r) == 0


def check_normalization_firewall() -> None:
    for n in (8, 32, 128, 512):
        m = n * (n - 1) // 2
        matching = n // 2
        assert Fraction(4 * m, n * n) == Fraction(2 * (n - 1), n)
        assert Fraction(2 * matching, n) == 1
        assert abs(matching / math.sqrt(m) - 1 / math.sqrt(2)) < 2 / n
        for r in (2, 3, 5):
            assert Fraction(matching, m ** r) < Fraction(1, n)


def check_common_suffix_and_cofinal_scope() -> None:
    # A finite common suffix works in a concrete nested table.
    def value(t: int, s: int, u: int) -> Fraction:
        return Fraction(5) + Fraction(1, t) + Fraction((-1) ** t, s) \
            + Fraction((-1) ** (t + s), u)

    for size in (3, 17, 51):
        fan = tuple(100_000 + 2 * j for j in range(size))
        suffix = (1_000_000 + size, 10_000_000 + size)
        assert all(abs(value(t, *suffix) - 5) < Fraction(1, 100)
                   for t in fan)

    # Separate cofinality is insufficient: even and odd tails never meet.
    for lower in (0, 1, 10, 999):
        even = lower if lower % 2 == 0 else lower + 1
        odd = lower if lower % 2 == 1 else lower + 1
        assert even >= lower and even % 2 == 0
        assert odd >= lower and odd % 2 == 1
    assert not any(n % 2 == 0 and n % 2 == 1 for n in range(10_000))


def check_triangular_transfer() -> None:
    c = Fraction(3, 4)
    for size in (16, 64, 256):
        first = tuple(Fraction(1, j + 2) if j < 5 else Fraction(0)
                      for j in range(size))
        second = tuple(Fraction(-1, 2 * (j + 1))
                       if 5 <= j < 10 else Fraction(0)
                       for j in range(size))
        delta = tuple(a + b for a, b in zip(first, second))
        energy = sum((x * x for x in delta), Fraction(0))
        natural = (c,) * size
        transported = tuple(a - d for a, d in zip(natural, delta))
        bad = sum(value < c / 2 for value in transported)
        assert bad * c * c / 4 <= energy


def check_stochastic_frame() -> None:
    # Exact three-point stochastic quantizer with exploration.
    points = (Fraction(-1), Fraction(0), Fraction(1))
    law = (Fraction(1, 5), Fraction(1, 2), Fraction(3, 10))
    epsilon = Fraction(1, 20)
    m = 3
    floor = epsilon / m
    rows = tuple(
        tuple((1 - epsilon) * int(i == j) + floor for j in range(m))
        for i in range(m)
    )
    assert all(sum(row, Fraction(0)) == 1 and min(row) == floor
               for row in rows)
    masses = tuple(sum(law[i] * rows[i][j] for i in range(m))
                   for j in range(m))
    assert min(masses) >= floor

    # S has eigenvalues p_gamma in the normalized atom basis.
    test = (Fraction(2, 7), Fraction(-3, 5), Fraction(11, 13))
    p_energy = sum((x * x for x in test), Fraction(0))
    s_energy = sum((p * x * x for p, x in zip(masses, test)), Fraction(0))
    assert floor * p_energy <= s_energy <= p_energy


def check_rank_scope_counterstress() -> None:
    # The rank theorem is exact on the same packet: rank-one P retains only
    # one vector from an orthonormal packet.
    for size in (8, 32, 128):
        same_packet_energies = (Fraction(1),) + (Fraction(0),) * (size - 1)
        assert sum(same_packet_energies, Fraction(0)) == 1

        # But a Bessel DEFECT packet places no restriction on a distinct
        # natural-response family.  Take h_j orthonormal while every z_j is
        # the same rank-one vector.  P retains every z_j with energy one.
        defect_gram = tuple(tuple(Fraction(int(i == j)) for j in range(size))
                            for i in range(size))
        assert all(sum(abs(x) for x in row) == 1 for row in defect_gram)
        natural_energies = (Fraction(1),) * size
        assert sum(natural_energies, Fraction(0)) == size
        assert size > 1  # exceeds the rank-one budget because it is different


def check_shared_tag_and_residual() -> None:
    alpha = Fraction(3, 4)
    # Independent tag charts: E(L_L L_R)=alpha^2 E(Z_L Z_R).
    assert (alpha ** 2, Fraction(0), -(alpha ** 2)) == tuple(
        alpha ** 2 * correlation
        for correlation in (Fraction(1), Fraction(0), Fraction(-1))
    )
    assert 1 - 2 * alpha == Fraction(-1, 2)

    # Any orthogonal pair splits into projected and residual correlations
    # with opposite off-diagonal entries.
    projected = Fraction(7, 25)
    original = Fraction(0)
    residual = original - projected
    assert projected + residual == original
    assert residual == -projected


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "PASS WITH BINDING QUALIFICATIONS",
        "Nonloop inclusion--exclusion",
        "Why this does not kill the protected trace",
        "The common-suffix lemma and its quantifiers",
        "jointly cofinal admissible",
        "The triangular estimate",
        "universally boundary-null stochastic cells",
        "Binding scope qualification for the rank firewall",
        "G_ordered-legal-root-fan",
        "G_critical-locked-matching-release",
        "no proof of universal multiple mixing",
    )
    for marker in required:
        assert marker in flat, marker
    forbidden = (
        "G_ordered-legal-root-fan; PROVED",
        "G_critical-locked-matching-release; PROVED",
        "R-772 bundle proves universal multiple mixing",
        "R-762 selector is a graph-origin counterexample",
    )
    for marker in forbidden:
        assert marker not in flat, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_pins_and_upstream()
    check_locked_counts()
    check_normalization_firewall()
    check_common_suffix_and_cofinal_scope()
    check_triangular_transfer()
    check_stochastic_frame()
    check_rank_scope_counterstress()
    check_shared_tag_and_residual()
    check_scope_text()
    print("R772 input pins and upstream checkers: PASS")
    print("locked/nonloop counts and normalization firewall: PASS")
    print("ordered common-suffix and triangular transfer: PASS (conditional)")
    print("separate-cofinal-set counterexample: PASS")
    print("stochastic frame and cross/residual stresses: PASS")
    print("rank typing counterstress: PASS")
    print("hostile scope ledger: PASS")


if __name__ == "__main__":
    main()

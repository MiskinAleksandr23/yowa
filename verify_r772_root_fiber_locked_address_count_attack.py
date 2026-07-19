#!/usr/bin/env python3
"""Exact checks for R-772 root-fiber locked address counting."""

from __future__ import annotations

import hashlib
import itertools
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r772_root_fiber_locked_address_count_attack.md"

PINNED = {
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "origin_secret_sharing_firewall_r749.md":
        "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "r753_direct_endpoint_energy_dispersion_memo.md":
        "1e0f28b32e26f66325629efc4d062fa32283dd85884ce6d5a6ac4440d6ec86e5",
    "r762_stagewise_pair_entry_split_attack.md":
        "b7e7277177c40b052d8b0a4afb16f99b34ef7589e8b66f3814af87d965dd1f07",
    "r762_stagewise_atom_feature_coupling.md":
        "e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
    "r771_anchored_root_path_frame_attack.md":
        "d5fd680e52683ad5a37f0465c685e8d0d267d66d544eef6a7783790f2ffb5422",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def is_free(pattern: tuple[int, ...], r: int) -> bool:
    """Pairs are (root first), then r-1 remote consecutive pairs."""
    assert len(pattern) == 2 * r
    root_equal = pattern[0] == pattern[1]
    remote_active = any(
        pattern[2 * index] != pattern[2 * index + 1]
        for index in range(1, r)
    )
    return root_equal and remote_active


def check_one_level_counts() -> None:
    for b, r in ((2, 2), (2, 3), (3, 2), (3, 3), (3, 4)):
        patterns = itertools.product(range(b), repeat=2 * r)
        free = sum(is_free(pattern, r) for pattern in patterns)
        expected_free = b ** (2 * r - 1) - b ** r
        locked = b ** (2 * r) - free
        expected_locked = b ** (2 * r) - b ** (2 * r - 1) + b ** r
        assert free == expected_free
        assert locked == expected_locked


def locked_depth(pair_words: tuple[tuple[tuple[int, ...], tuple[int, ...]], ...],
                 d: int) -> bool:
    r = len(pair_words)
    for level in range(d):
        pattern: list[int] = []
        for left, right in pair_words:
            pattern.extend((left[level], right[level]))
        if is_free(tuple(pattern), r):
            return False
    return True


def nonloop_formula(b: int, r: int, d: int) -> int:
    diagonal = b ** r
    answer = 0
    for k in range(r):
        b_k = (b - 1) * b ** (2 * r - 1 - k) + diagonal
        answer += (-1) ** k * math.comb(r - 1, k) * b_k ** d
    return answer


def check_nonloop_inclusion_exclusion() -> None:
    # Brute-force all ordered nonloop word-pair tuples in small cases.
    for b, r, d in ((2, 2, 1), (2, 2, 2), (2, 3, 1), (2, 3, 2),
                    (3, 2, 2)):
        words = tuple(itertools.product(range(b), repeat=d))
        pairs = tuple((left, right) for left in words for right in words
                      if left != right)
        brute = sum(
            locked_depth(pair_tuple, d)
            for pair_tuple in itertools.product(pairs, repeat=r)
        )
        assert brute == nonloop_formula(b, r, d)
        assert brute % (2 ** r) == 0


def check_locked_fraction_bound() -> None:
    for b, r in ((2, 3), (3, 3), (5, 4)):
        previous = Fraction(1)
        for d in range(1, 9):
            n = b ** d
            oriented = nonloop_formula(b, r, d)
            fraction = Fraction(oriented, (n * (n - 1)) ** r)
            theta = Fraction(
                b ** (2 * r) - b ** (2 * r - 1) + b ** r,
                b ** (2 * r),
            )
            upper = theta ** d / Fraction(n - 1, n) ** r
            assert 0 <= fraction <= upper
            if d >= 4:
                assert fraction < previous
            previous = fraction


def check_all_common_is_locked() -> None:
    for b, r, d in ((2, 3, 3), (3, 4, 2)):
        words = tuple(itertools.product(range(b), repeat=d))
        for left in words:
            for right in words:
                if left == right:
                    continue
                pair_tuple = tuple((left, right) for _ in range(r))
                assert locked_depth(pair_tuple, d)


def check_ordered_chart_retention() -> None:
    # Each bad branch spends more than c^2/4 of the Bessel budget.
    c = Fraction(2, 3)
    budget = Fraction(17, 5)
    maximum_bad = int(4 * budget / (c * c))
    defects = (c / 2,) * maximum_bad
    energy = sum((value * value for value in defects), Fraction(0))
    assert energy <= budget

    defects = (c / 2 + Fraction(1, 10_000),) * (maximum_bad + 1)
    energy = sum((value * value for value in defects), Fraction(0))
    assert energy > budget


def check_normalizations() -> None:
    for n in (8, 32, 128, 512):
        m = n * (n - 1) // 2
        matching = n // 2
        c_squared = Fraction(4 * m, n * n)
        assert c_squared == Fraction(2 * (n - 1), n)

        # R-749 off-word scalar with unit matching weights.
        e_value = Fraction(2 * matching, n)
        assert e_value == 1

        q_value = matching / math.sqrt(m)
        assert abs((2 * math.sqrt(m) / n) * q_value - 1.0) < 1e-12
        assert abs(q_value - 1 / math.sqrt(2)) < 2 / n

        for r in (2, 3, 5):
            cartesian_square = Fraction(matching, m ** r)
            assert cartesian_square <= Fraction(
                2 ** (2 * r - 1), n ** (2 * r - 1)
            )


def root_statistics(weights: tuple[Fraction, ...],
                    roots: tuple[int, ...]) -> tuple[Fraction, Fraction,
                                                       Fraction, int]:
    assert len(weights) == len(roots)
    fiber: dict[int, Fraction] = {}
    for weight, root in zip(weights, roots):
        fiber[root] = fiber.get(root, Fraction(0)) + weight
    total = sum(weights, Fraction(0))
    diagonal = sum((weight * weight for weight in weights), Fraction(0))
    square = sum((mass * mass for mass in fiber.values()), Fraction(0))
    collision = square - diagonal
    return total, diagonal, collision, len(fiber)


def check_weighted_trichotomy() -> None:
    families = (
        ((Fraction(1),) * 9, tuple(range(9))),
        ((Fraction(1, 3),) * 18, tuple(index // 3 for index in range(18))),
        ((Fraction(index + 1, 17) for index in range(12)),
         tuple(index % 5 for index in range(12))),
    )
    for raw_weights, roots in families:
        weights = tuple(raw_weights)
        total, diagonal, collision, support = root_statistics(weights, roots)
        fiber_square = diagonal + collision
        assert fiber_square * support >= total * total
        assert collision >= 0

    # Exact matching atomic sector: no repeated root, yet critical diagonal.
    for n in (10, 50, 250):
        m = n * (n - 1) // 2
        size = n // 2
        weights = (Fraction(1),) * size
        roots = tuple(range(size))
        total, diagonal, collision, support = root_statistics(weights, roots)
        assert total == diagonal == support == size
        assert collision == 0
        scale = math.sqrt(m)
        assert abs(float(total) / scale - 1 / math.sqrt(2)) < 2 / n


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "root-fiber locked address count and the protected-normalization firewall",
        "F_(b,r)=b^(2r-1)-b^r",
        "theta_(b,r)=1-1/b+b^(-r)<1",
        "Proposition 2.2 (ordered-chart retention is automatic)",
        "#{j:Re R_j<c/2}<=4C/c^2",
        "Exact nonloop count for the R-519 pair space",
        "Lemma 3.1 (locked Cartesian flat is null)",
        "R-749 and R-753 normalization audit",
        "The locked matching sector survives the protected trace",
        "Proposition 6.1 (critical-scale trichotomy)",
        "critical self-diagonal/atomic matching sector",
        "No nonproduct graph cluster, graph counterexample, or proof",
        "No universal multiple-mixing conclusion is claimed",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "g_root-lock-to-release is proved",
        "g_row-release is proved",
        "locked all-common trace is o(1)",
        "r762 is a graph counterexample",
        "universal multiple mixing follows",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_one_level_counts()
    check_nonloop_inclusion_exclusion()
    check_locked_fraction_bound()
    check_all_common_is_locked()
    check_ordered_chart_retention()
    check_normalizations()
    check_weighted_trichotomy()
    check_scope_text()
    print("verify_r772_root_fiber_locked_address_count_attack.py: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent finite checks for the R-897 final re-audit.

The checker pins R-896 and R-894, tests a positive fixed-height late plateau,
the outer-height epsilon order, one common row for a finite scale chain, a
global-typical/base-conditioning firewall, the local-versus-nested distinction,
the parity law, and signed triple normalization.

It does not prove the open coloured transfer package or Rokhlin's implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_repaired_r884_kalikow_final_r897.md"

PINNED = {
    "kalikow_spraying_transfer_attack_repaired_r896.sha256":
        "570e30cf14791a042ebfe9d830c8cfb03dd63aca21747d183a6fc0e9fc5ae438",
    "audit_kalikow_spraying_quantifiers_r894.sha256":
        "c9d5df685fde0aae8d9f42ebb5ab48f9cdafefef2f7af5a841e7851a7caa0482",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def late_threshold(height: int) -> int:
    return height ** 3 + 7 * height


def local_bound(height: int, row: int) -> F:
    # A different triangular shadow from the primary checker: the transient
    # value is one and the positive fixed-height late plateau is 2/h.
    return F(1) if row < late_threshold(height) else F(2, height)


def check_positive_plateau_and_outer_order() -> None:
    heights = (5, 10, 20, 40, 80)
    plateaux = []
    for height in heights:
        threshold = late_threshold(height)
        assert local_bound(height, threshold - 1) == 1
        assert local_bound(height, threshold) == F(2, height)
        assert local_bound(height, 100 * threshold) == F(2, height)
        assert local_bound(height, 100 * threshold) > 0
        plateaux.append(F(2, height))
    assert all(later < earlier
               for earlier, later in zip(plateaux, plateaux[1:]))

    # Exact epsilon order: first pick a high scale, then a late-row threshold;
    # every row beyond it is good, although the fixed-height plateau is nonzero.
    for epsilon in (F(1, 3), F(1, 7), F(1, 19), F(1, 101)):
        height = 2 * epsilon.denominator + 1
        threshold = late_threshold(height)
        assert F(2, height) < epsilon
        assert all(local_bound(height, row) < epsilon
                   for row in (threshold, threshold + 1, 10 * threshold))


def check_finite_chain_one_common_row() -> None:
    chain = (31, 43, 67, 109)
    common_row = max(late_threshold(height) for height in chain)
    for height in chain:
        assert common_row >= late_threshold(height)
        assert local_bound(height, common_row) == F(2, height)

    # Forward and reverse directions may have different finite thresholds;
    # one maximum still controls both at every selected scale.
    forward = {height: late_threshold(height) for height in chain}
    reverse = {height: late_threshold(height) + height * height
               for height in chain}
    bidirectional_row = max((*forward.values(), *reverse.values()))
    assert all(bidirectional_row >= forward[height]
               and bidirectional_row >= reverse[height]
               for height in chain)


def check_global_typical_does_not_condition_to_base() -> None:
    universe = set(range(20_000))
    exceptional = set(range(200))
    base = set(range(20))
    typical = universe - exceptional
    assert F(len(typical), len(universe)) == F(99, 100)
    assert base <= exceptional
    assert F(len(typical & base), len(base)) == 0


def check_local_release_is_not_nesting() -> None:
    # At every nominal scale there is no adjacent pair of bad blocks, but the
    # same half remains bad.  Compatible multiscale contraction is extra data.
    size = 256
    for _scale in range(10):
        bad = {index for index in range(size) if index % 2}
        assert all(not (index in bad and index + 1 in bad)
                   for index in range(size - 1))
        assert F(len(bad), size) == F(1, 2)


def additive_law(q: int) -> dict[tuple[int, int, int], F]:
    return {(a, b, (a + b) % q): F(1, q * q)
            for a in range(q) for b in range(q)}


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_parity_firewall_scope() -> None:
    for q in (2, 3, 7, 13):
        law = additive_law(q)
        assert sum(law.values(), F(0)) == 1
        for pair in ((0, 1), (0, 2), (1, 2)):
            face = marginal(law, pair)
            assert len(face) == q * q
            assert all(mass == F(1, q * q) for mass in face.values())
        assert all(c == (a + b) % q for a, b, c in law)


def normalize(row: tuple[int, int, int]):
    ordered = tuple(sorted(enumerate(row), key=lambda item: item[1]))
    permutation = tuple(index for index, _ in ordered)
    times = tuple(time for _, time in ordered)
    gaps = (times[1] - times[0], times[2] - times[1])
    translated = (0, gaps[0], gaps[0] + gaps[1])
    return permutation, gaps, translated


def check_signed_triple_equivalence() -> None:
    for order in permutations(range(3)):
        row = [0, 0, 0]
        for rank, original in enumerate(order):
            row[original] = (-50_000, 117, 90_000)[rank]
        permutation, gaps, translated = normalize(tuple(row))
        assert permutation == order
        assert all(gap > 0 for gap in gaps)
        assert translated == (0, gaps[0], gaps[0] + gaps[1])
        pairwise_gap = min(abs(row[i] - row[j])
                           for i in range(3) for j in range(i + 1, 3))
        assert pairwise_gap == min(gaps)


def check_scope() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS",
        "lim_(h->infinity) limsup_(j->infinity)",
        "positive fixed-height late plateau",
        "for every j>=J(h,epsilon)",
        "successor and predecessor",
        "one common graph row",
        "maximum threshold",
        "global typical-name",
        "granting",
        "additive-parity",
        "signed pairwise-separated times",
        "OPEN",
        "NOT DERIVED",
        "universal theorem remains unresolved",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "Rokhlin's theorem is proved",
        "zero entropy implies coloured spraying",
        "fixed-height late plateau is zero",
        "G_2 proves all orders",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_positive_plateau_and_outer_order()
    check_finite_chain_one_common_row()
    check_global_typical_does_not_condition_to_base()
    check_local_release_is_not_nesting()
    check_parity_firewall_scope()
    check_signed_triple_equivalence()
    check_scope()
    print("R-897 final Kalikow re-audit finite checks: PASS")
    print("R-896 limit-order repair: ACCEPTED")
    print("General compatible nested graph-origin transfer: OPEN")


if __name__ == "__main__":
    main()

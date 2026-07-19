#!/usr/bin/env python3
"""Independent finite checks for the R-887 hostile audit of R-884.

The checker pins the frozen R-884 manifest and independently verifies:

* the local bad-value union bound;
* a triangular-array quantifier firewall;
* a global-typical versus shrinking-base conditioning firewall;
* the need for compatible multiscale improvement beyond a local release;
* the additive-parity firewall and its deliberately weak scope;
* sorting/translation equivalence for signed triple rows.

It cannot verify Kalikow's ergodic proof, construct compatible coloured
castles, prove the missing conditional microreturn estimate, or solve G_2.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r884_kalikow_spraying_transfer_hostile.md"

PINNED = {
    "kalikow_spraying_transfer_attack_r884.sha256":
        "1cddd1dc107bfc84b2caad763ef084140f871ea3fb7c68ca6b1a6828fe07ddc2",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_local_union_bound() -> None:
    # Once a conditioning fibre and the set of bad gap values are fixed,
    # cardinality times the largest conditional atom is the exact elementary
    # upper bound.  Nothing here proves nesting or controls Delta.
    laws = (
        (F(1, 10), F(2, 10), F(3, 10), F(4, 10)),
        (F(1, 17), F(2, 17), F(3, 17), F(5, 17), F(6, 17)),
        (F(1, 8),) * 8,
    )
    for law in laws:
        assert sum(law, F(0)) == 1
        delta = max(law)
        for mask in range(1 << len(law)):
            bad = tuple(i for i in range(len(law)) if mask & (1 << i))
            mass = sum((law[i] for i in bad), F(0))
            assert mass <= len(bad) * delta


def check_triangular_order_firewall() -> None:
    # For every fixed scale h the graph row eventually becomes good, but the
    # naive diagonal r=h remains maximally bad.  A row threshold depending on
    # every previously selected scale is essential.
    def delta(height: int, row: int) -> F:
        return F(1) if row <= height * height else F(1, height)

    for height in range(2, 30):
        assert delta(height, height) == 1
        assert delta(height, height * height + 1) == F(1, height)

    scales = (7, 13, 29, 41)
    late_row = max(height * height for height in scales) + 1
    assert all(delta(height, late_row) == F(1, height)
               for height in scales)


def check_typical_base_conditioning_firewall() -> None:
    # Abstract finite shadow: the global atypical set can be much larger than
    # a shrinking tower base and contain it completely.  Thus high global
    # typical mass does not imply high conditional mass on an arbitrary base.
    universe = tuple(range(10_000))
    atypical = set(range(100))                  # global mass 1/100
    base = set(range(10))                       # shrinking mass 1/1000
    typical = set(universe) - atypical
    assert F(len(typical), len(universe)) == F(99, 100)
    assert base <= atypical
    assert F(len(typical & base), len(base)) == 0


def check_local_release_without_nesting_firewall() -> None:
    # Reusing unrelated/non-improving nominal scales can satisfy "no adjacent
    # bad pair" forever while never covering more than half the interval.
    # Kalikow's compatible nested contraction is additional structure.
    size = 200
    for _scale in range(12):
        good = {index for index in range(size) if index % 2 == 0}
        bad = set(range(size)) - good
        assert all(not (index in bad and index + 1 in bad)
                   for index in range(size - 1))
        assert F(len(good), size) == F(1, 2)


def additive_law(q: int) -> dict[tuple[int, int, int], F]:
    return {(a, b, (a + b) % q): F(1, q * q)
            for a in range(q) for b in range(q)}


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_parity_scope_shadow() -> None:
    for q in (2, 3, 5, 11):
        law = additive_law(q)
        assert sum(law.values(), F(0)) == 1
        for pair in ((0, 1), (0, 2), (1, 2)):
            face = marginal(law, pair)
            assert len(face) == q * q
            assert all(mass == F(1, q * q) for mass in face.values())
        assert all(c == (a + b) % q for a, b, c in law)
        # C is a point mass once A and B are revealed.
        for a in range(q):
            for b in range(q):
                support = {c for x, y, c in law if x == a and y == b}
                assert support == {(a + b) % q}


def normalize_signed_row(row: tuple[int, int, int]):
    ordered = tuple(sorted(enumerate(row), key=lambda item: item[1]))
    permutation = tuple(index for index, _ in ordered)
    times = tuple(time for _, time in ordered)
    first_gap = times[1] - times[0]
    second_gap = times[2] - times[1]
    translated = (0, first_gap, first_gap + second_gap)
    return permutation, translated, first_gap, second_gap


def check_signed_triple_equivalence() -> None:
    rows = (
        (-1000, 17, 9021),
        (5000, -7000, 101),
        (41, 10_000, -333),
        (-91, -9000, 700),
    )
    for row in rows:
        permutation, translated, first_gap, second_gap = normalize_signed_row(row)
        assert tuple(sorted(permutation)) == (0, 1, 2)
        assert translated == (0, first_gap, first_gap + second_gap)
        pairwise = min(abs(row[i] - row[j])
                       for i in range(3) for j in range(i + 1, 3))
        assert pairwise == min(first_gap, second_gap)

    # Every reader ordering can occur, so a bad sequence must first be thinned
    # to one of finitely many fixed permutations.
    witnesses = []
    for order in permutations(range(3)):
        row = [0, 0, 0]
        for rank, original_index in enumerate(order):
            row[original_index] = (-10_000, 0, 20_000)[rank]
        permutation, _, _, _ = normalize_signed_row(tuple(row))
        witnesses.append(permutation)
    assert set(witnesses) == set(permutations(range(3)))


def check_required_repair_scope() -> None:
    text = AUDIT.read_text()
    required = (
        "REPAIR REQUIRED",
        "exact local one-scale",
        "full nested transfer package",
        "Delta^(+/-)_(h,r)",
        "successor and predecessor",
        "even granting a compatible coloured castle",
        "global subexponential typical-name catalogue",
        "same-coordinate rung",
        "additive-parity",
        "Signed triple quantifiers pass",
        "OPEN",
        "NOT DERIVED",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "Rokhlin's theorem is proved",
        "zero entropy implies coloured spraying",
        "B_h Delta_h alone proves",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_local_union_bound()
    check_triangular_order_firewall()
    check_typical_base_conditioning_firewall()
    check_local_release_without_nesting_firewall()
    check_parity_scope_shadow()
    check_signed_triple_equivalence()
    check_required_repair_scope()
    print("R-887 hostile audit finite checks: PASS")
    print("R-884 repair status: REQUIRED")
    print("General coloured nested transfer package: OPEN")


if __name__ == "__main__":
    main()

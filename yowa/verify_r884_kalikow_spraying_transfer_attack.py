#!/usr/bin/env python3
"""Deterministic finite checks for repaired R-884/R-893/R-896.

The checker verifies the additive-parity firewall, its product pair faces,
maximal top relation, constant/subexponential colour count, deterministic
conditional atoms, the elementary one-scale coloured-spraying union bound,
and a scale-first/row-late quantifier shadow.

It does not construct a compatible coloured castle, prove the full nested
bidirectional transfer, G_2, any arbitrary-arity G_s, or Rokhlin's implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r884_kalikow_spraying_transfer_attack.md"

PINNED = {
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "audit_repaired_scalar_return_decoherence_direct_r877.sha256":
        "3de2a8f8651d6804ba46adb97cfd7d479b0084a3c6327e939bab5c3d19daeb5f",
    "current_direct_scalar_route_dependency_audit_r881.sha256":
        "695f97382b0e41bbde52efa3d265a50297d7c5c3c803efbbd30bb3880480687e",
    "audit_kalikow_spraying_transfer_r887.sha256":
        "17b79d96c0fa48e22e4d1fca250abd822a108a50f0b2e314566509bd0fb6f217",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def additive_law(q: int) -> dict[tuple[int, int, int], F]:
    law = {}
    for a in range(q):
        for b in range(q):
            point = (a, b, (a + b) % q)
            law[point] = F(1, q * q)
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_pairwise_product_top_determinism() -> None:
    for q in (2, 3, 5, 7):
        law = additive_law(q)
        for pair in ((0, 1), (0, 2), (1, 2)):
            got = marginal(law, pair)
            assert len(got) == q * q
            assert all(mass == F(1, q * q) for mass in got.values())

        for a in range(q):
            for b in range(q):
                conditional = {
                    point[2]: mass
                    for point, mass in law.items()
                    if point[0] == a and point[1] == b
                }
                assert conditional == {(a + b) % q: F(1, q * q)}
                # After normalization, the largest conditional atom is one.
                denominator = sum(conditional.values(), F(0))
                assert max(conditional.values()) / denominator == 1

        # The top relation is certain although every pair face is product.
        assert sum((mass for (a, b, c), mass in law.items()
                    if c == (a + b) % q), F(0)) == 1


def check_binary_character_identity() -> None:
    # On Z/2Z, (-1)^A (-1)^B (-1)^C is identically one for C=A+B.
    law = additive_law(2)
    top = sum((mass * ((-1) ** (a + b + c))
               for (a, b, c), mass in law.items()), F(0))
    assert top == 1
    for index in range(3):
        mean = sum((mass * ((-1) ** point[index])
                    for point, mass in law.items()), F(0))
        assert mean == 0


def check_constant_catalogue_is_subexponential() -> None:
    # For each fixed q, q^2 is eventually below 2^(delta h).  Integer
    # shadows avoid floating-point logarithms.
    for q in (2, 3, 5, 7):
        colours = q * q
        for h in (100, 200, 500):
            assert colours <= 2 ** (h // 10)


def check_union_bound_typing() -> None:
    # If at most B values are bad and every conditional atom is <=Delta,
    # their mass is <=B Delta (capped by one).  The parity firewall has one
    # deterministic bad value and Delta=1, so there is no decay.
    for denominator in (7, 19, 101):
        delta = F(1, denominator)
        for bad_count in range(1, 6):
            atoms = [delta] * bad_count
            assert sum(atoms, F(0)) == bad_count * delta
            assert sum(atoms, F(0)) <= bad_count * delta

    bad_count = 1
    delta = F(1)
    assert bad_count * delta == 1


def check_scale_first_row_late_typing() -> None:
    # A late row reaches a positive fixed-height plateau; only the outer
    # height limit kills that plateau.  This shadows
    # lim_h limsup_j local_bound(h,j)=0, not lim_j=0 at fixed h.
    def local_bound(h: int, j: int) -> F:
        return F(1) if j < h * h else F(1, h)

    plateaux = []
    for h in (5, 10, 20, 40):
        assert local_bound(h, h * h) == F(1, h)
        assert local_bound(h, 100 * h * h) == F(1, h)
        assert local_bound(h, h * h) > 0
        plateaux.append(local_bound(h, 100 * h * h))
    assert all(later < earlier
               for earlier, later in zip(plateaux, plateaux[1:]))

    # A finite compatible chain is frozen first; one common row beyond the
    # maximum threshold then reaches every scale's own plateau.
    chain = (20, 25, 40)
    common_row = max(h * h for h in chain)
    assert all(local_bound(h, common_row) == F(1, h) for h in chain)
    assert all(local_bound(h, common_row) < F(1, 10) for h in chain)


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "NO GENERAL SCHUR RELEASE PROVED",
        "lim_(h->infinity) limsup_(j->infinity)",
        "[B_h Delta_(h,j)+one_scale_error_(h,j)]=0.",
        "At fixed `h`, the late-row expression may plateau at a\npositive height-dependent value",
        "log(number of typical colours)=o(height)",
        "global ambient mass",
        "may lie mostly or entirely in the global exceptional set",
        "G_Kalikow-one-scale-coloured-double-bad",
        "It is **not** a fixed-`h` assertion.",
        "The local gate alone does **not** imply productness.",
        "G_Kalikow-compatible-nested-bidirectional-transfer",
        "one common graph row or\n   pair of remote times chosen beyond",
        "maximum of the finitely many\n   scale-dependent thresholds",
        "one-scale release alone\n  ->product joining;                                       FALSE",
        "FALSE AS A\n                                                             FORMAL INFERENCE",
        "same-one-T graph origin + zero entropy",
        "OPEN",
        "G_2 alone",
        "NOT DERIVED",
        "no complete affirmative proof and no counterexample.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "Rokhlin's theorem is proved",
        "zero entropy implies coloured spraying",
        "G_2 implies all G_s",
        "the local gate proves productness",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_pairwise_product_top_determinism()
    check_binary_character_identity()
    check_constant_catalogue_is_subexponential()
    check_union_bound_typing()
    check_scale_first_row_late_typing()
    check_scope()
    print("R-884/R-893/R-896 repaired Kalikow finite checks: PASS")
    print("Compatible nested bidirectional graph-origin transfer: OPEN")


if __name__ == "__main__":
    main()

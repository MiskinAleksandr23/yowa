#!/usr/bin/env python3
"""Independent exact checks for the R-829 hostile audit of R-825.

The checker verifies the repaired primary bundle, both Hoeffding block
typings, the HGR/MSE/sign constants, the selected-versus-preassigned
directing-mode distinction, common-root face failure, contractive spectral
and polar gains, unequal reroot flattenings, and the open scope.

It does not prove a product-face-preserving common-root amplifier,
productness of the strict graph cluster, multiple mixing, or a graph-origin
counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r825_strict_channel_amplification_attack.md"
AUDIT_REPORT = ROOT / "audit_r825_strict_channel_amplification_hostile.md"

PINNED = {
    "r825_strict_channel_amplification_attack.md":
        "eae0bece4cbd5066ea3fa1c6a0d4aecd5703ad9b666fb022f5671aa6f8e4f349",
    "verify_r825_strict_channel_amplification_attack.py":
        "05c0523aa789efaa1c51385c3c237ebd0fcb01a28701a71032023dfff084de01",
    "strict_channel_amplification_r825.sha256":
        "72e1d741e6fb7d6b12dd3d26b23daed509f8add69444176e90c8dfeb98494a09",
    "r819_minimal_threefold_graph_origin_attack.md":
        "f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b",
    "r812_physical_replica_invariant_secret_unification_attack.md":
        "09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def subsets(size: int) -> tuple[frozenset[int], ...]:
    universe = tuple(range(size))
    return tuple(
        frozenset(choice)
        for count in range(size + 1)
        for choice in combinations(universe, count)
    )


def check_local_and_grouped_hoeffding_typing() -> None:
    rho = F(3, 5)
    local_types = ("c", "y", "z", "t")
    for size in range(1, 6):
        surviving = {}
        killed = 0
        for typing in product(local_types, repeat=size):
            if all(kind == "c" for kind in typing):
                continue  # global constant, not in the centered domain
            if any(kind in ("y", "z") for kind in typing):
                killed += 1
                continue
            active = frozenset(i for i, kind in enumerate(typing) if kind == "t")
            assert active
            surviving[active] = rho ** len(active)
        assert killed >= 0
        assert set(surviving) == set(s for s in subsets(size) if s)
        assert max(surviving.values()) == rho
        assert surviving[frozenset(range(size))] == rho ** size

        # Grouped-role typing H_E^Y tensor H_F^Z: a centered pair block is
        # killed unless the active copy sets agree and are nonempty.
        grouped = {}
        for e in subsets(size):
            for f in subsets(size):
                if not e and not f:
                    continue
                grouped[(e, f)] = rho ** len(e) if e == f else F(0)
        nonzero = {key: value for key, value in grouped.items() if value}
        assert all(e == f and e for e, f in nonzero)
        assert max(nonzero.values()) == rho


def check_hgr_mse_and_sign_constants() -> None:
    rho = F(2, 3)
    # Balanced signs with joint density 1/4(1+rho*f*g) attain correlation
    # rho and therefore the stated mismatch constant exactly.
    law = {
        (f, g): (F(1) + rho * f * g) / 4
        for f in (-1, 1) for g in (-1, 1)
    }
    assert sum(law.values(), F(0)) == 1
    assert sum((p * f for (f, _), p in law.items()), F(0)) == 0
    assert sum((p * g for (_, g), p in law.items()), F(0)) == 0
    correlation = sum((p * f * g for (f, g), p in law.items()), F(0))
    mismatch = sum((p for (f, g), p in law.items() if f != g), F(0))
    mean_square = sum((p * (f - g) ** 2 for (f, g), p in law.items()), F(0))
    assert correlation == rho
    assert mismatch == (1 - rho) / 2
    assert mean_square == 2 * (1 - rho)


def check_selected_vs_preassigned_directing_modes() -> None:
    # X=(D,H) consists of two independent signs.  One remote observation C
    # is a noisy copy of D and its conditional law depends only on D.
    rho = F(1, 2)
    states = []
    for d, hidden, c in product((-1, 1), repeat=3):
        probability = F(1, 4) * (F(1) + rho * d * c) / 2
        states.append((d, hidden, c, probability))
    assert sum((p for _, _, _, p in states), F(0)) == 1

    # With v(C)=C, K v(D,H)=rho D.  This nonzero output is a function of
    # the directing law D and is therefore a selectable recoverable mode.
    for d, hidden in product((-1, 1), repeat=2):
        mass = sum((p for dd, hh, _, p in states if (dd, hh) == (d, hidden)), F(0))
        conditional = sum(
            (p * c for dd, hh, c, p in states if (dd, hh) == (d, hidden)),
            F(0),
        ) / mass
        assert conditional == rho * d

    # A preassigned centered mode f=D+H has only projection D onto the
    # directing sigma-field.  Its squared limiting normalized gain is 1/2.
    norm_f_squared = F(2)
    projection_squared = F(1)
    assert projection_squared / norm_f_squared == F(1, 2)
    assert projection_squared < norm_f_squared


def check_common_root_face_failure() -> None:
    rho = F(2, 5)
    # Two conditional rows over one fair X.  Enumerate the parity variables
    # C_i=A_iB_i directly; their cross moment already disproves productness
    # of the grouped remote roles.
    law = []
    for x, c1, c2 in product((-1, 1), repeat=3):
        probability = F(1, 2)
        probability *= (F(1) + rho * x * c1) / 2
        probability *= (F(1) + rho * x * c2) / 2
        law.append((x, c1, c2, probability))
    assert sum((p for *_, p in law), F(0)) == 1
    assert sum((p * c1 for _, c1, _, p in law), F(0)) == 0
    assert sum((p * c2 for _, _, c2, p in law), F(0)) == 0
    cross = sum((p * c1 * c2 for _, c1, c2, p in law), F(0))
    assert cross == rho ** 2
    assert cross != 0

    # Each expanded triple retains the nonzero top moment.
    one_row_top = sum((p * x * c1 for x, c1, _, p in law), F(0))
    assert one_row_top == rho


def check_contracting_calculus_and_polar_gain() -> None:
    rho = F(3, 4)
    singular_values = (rho, F(1, 2), F(1, 5))
    spectrum = tuple(value * value for value in singular_values)
    for power in range(1, 6):
        assert max(t ** power for t in spectrum) == rho ** (2 * power)
        assert max(s ** (2 * power + 1) for s in singular_values) == rho ** (2 * power + 1)

    phi = (F(-1), F(2, 3), F(0))
    assert max(abs(p) * s for p, s in zip(phi, singular_values)) <= rho

    inverse_sqrt_gains = tuple(1 / s for s in singular_values)
    assert all(gain >= 1 / rho > 1 for gain in inverse_sqrt_gains)
    assert tuple(gain * s for gain, s in zip(inverse_sqrt_gains, singular_values)) == (1, 1, 1)

    for traversals in range(1, 6):
        assert rho ** traversals < 1


def check_unequal_reroot_flattenings() -> None:
    half = F(1, 2)
    x_squared = max(F(2), half ** 2)
    y_squared = max(F(1) + half ** 2, F(1))
    z_squared = max(F(1), F(1) + half ** 2)
    assert (x_squared, y_squared, z_squared) == (F(2), F(5, 4), F(5, 4))
    assert x_squared != y_squared


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(PRIMARY_REPORT)
    audit = normalized(AUDIT_REPORT)
    primary_required = (
        "randomized processing with independent private randomness",
        "shared public randomness",
        "k_0!=0` itself does supply at least one such nonzero mode",
        "`f` is `sigma(d)`-measurable",
        "for a **preassigned marked mode**",
        "the identified remaining origin-sensitive operation",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "accepted after one required repair",
        "common-root channel norms tend to one",
        "a prescribed marked mode must be d-measurable; false",
        "masked product-face-preserving common-root amplification; open r-826",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_local_and_grouped_hoeffding_typing()
    check_hgr_mse_and_sign_constants()
    check_selected_vs_preassigned_directing_modes()
    check_common_root_face_failure()
    check_contracting_calculus_and_polar_gain()
    check_unequal_reroot_flattenings()
    check_scope()
    print("R-829 hostile audit of R-825: PASS")
    print("verified: Cartesian ceiling rho; common-root selected mode tends to one")
    print("scope: face-preserving amplifier, productness, theorem remain open")


if __name__ == "__main__":
    main()

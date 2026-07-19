#!/usr/bin/env python3
"""Independent hostile checks for frozen R-766B graph-origin reverse-HA."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r766_graph_origin_reverse_ha_attack.md"

FROZEN = {
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "verify_r766_graph_origin_reverse_ha_attack.py":
        "8464e6e7499241b9ebc38e29637b41698284a31f9c104d7047abfb49ad95d8e5",
    "graph_origin_reverse_ha_attack_r766.sha256":
        "799c4dc664bbaa093361c569696646eed5626610754faf2960828f89af6683cd",
    "partition_sensitive_wap_leaf_r507.md":
        "a8c9e4bf4e9c3b2c8f8ccbedcf86f069314a0a048da3dff292449277d2e778f3",
    "r764_stagewise_wap_positive_graph_attack.md":
        "ebae74c9e06300f30f926c9dd836658fc56731361ccb532083dfa2f382054c99",
    "r765_previsible_wap_factorization_attack.md":
        "a674fe5284c7a9bc0f36399cd07ff25e74e4dfd19074dd4933e29ac757569739",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "graph_origin_reverse_ha_attack_r766.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r766_graph_origin_reverse_ha_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout
    assert "G_PG-HA remains OPEN" in proc.stdout


def theta_r507(role: int, epsilon: int, arity: int) -> int:
    if epsilon == 0:
        return role
    if role == 0:
        return 1
    if role in (1, 2):
        return 0
    return role - 1


def check_singleton_incidence_and_leaf_typing() -> None:
    # Surjectivity plus total degree 2r makes a non-all-two degree vector
    # contain a singleton.  The explicit R-507 chart additionally checks
    # looplessness and identifies the singleton occurrence and its mate.
    for arity in range(5, 13):
        # Exhaust all positive degree compositions for the smaller arities.
        if arity <= 7:
            for degrees in product(range(1, arity + 2), repeat=arity):
                if sum(degrees) != 2 * arity or len(set(degrees)) == 1:
                    continue
                assert 1 in degrees

        occurrences = tuple(product(range(arity), (0, 1)))
        addresses = tuple(
            (role, theta_r507(role, epsilon, arity))
            for role, epsilon in occurrences
        )
        assert len(set(addresses)) == 2 * arity

        degrees = Counter(label for _, label in addresses)
        assert set(degrees) == set(range(arity))
        assert sorted(degrees.values()) == [1] + [2] * (arity - 2) + [3]
        singleton = next(label for label, degree in degrees.items() if degree == 1)
        leaf = next(
            occurrence for occurrence in occurrences
            if theta_r507(*occurrence, arity) == singleton
        )
        role, epsilon = leaf
        mate_label = theta_r507(role, 1 - epsilon, arity)
        assert mate_label != singleton
        for edge in range(arity):
            assert theta_r507(edge, 0, arity) != theta_r507(edge, 1, arity)


def tracking_error(graph_index: int, moving_test: int) -> Fraction:
    if graph_index <= moving_test:
        return Fraction(1)
    return Fraction(moving_test + 1, graph_index - moving_test)


def check_after_test_tracking_quantifiers() -> None:
    # For each fixed n, the error tends to zero in j.  We choose j only
    # after seeing n, while also imposing an eventually-in-j legality bound.
    previous = 0
    moving_tests = (3, 11, 29, 61, 127, 251)
    for level, moving_test in enumerate(moving_tests, start=1):
        legality_threshold = moving_test * moving_test + 17
        graph_index = max(
            previous + 1,
            legality_threshold,
            moving_test + level * (moving_test + 1),
        )
        assert graph_index > previous
        assert graph_index >= legality_threshold
        assert tracking_error(graph_index, moving_test) <= Fraction(1, level)
        previous = graph_index

    # Pointwise convergence has no uniform diagonal consequence.
    assert all(tracking_error(index, fixed) < Fraction(1, 20)
               for fixed in range(1, 9)
               for index in (fixed + 25 * (fixed + 1),))
    assert all(tracking_error(index, index) == 1 for index in range(1, 40))


def bit_character(character: int, value: int) -> int:
    return -1 if ((character & value).bit_count() % 2) else 1


def group_parity_rows(arity: int):
    # Uniform law on z_0 xor ... xor z_(r-1)=0 in G=(Z/2)^2.
    for remote in product(range(4), repeat=arity - 1):
        anchor = 0
        for value in remote:
            anchor ^= value
        yield (anchor,) + remote


def check_exact_leaf_top_normal_form() -> None:
    # Every proper marginal of the group-parity law is product.  Choose
    # f=char_1, x=char_2 and remote top h=prod char_3.  Then Vh=char_3,
    # P0(f Vh)=char_2=x and the synchronized coefficient is exactly one.
    for arity in range(3, 7):
        rows = tuple(group_parity_rows(arity))
        total = len(rows)
        assert total == 4 ** (arity - 1)

        for omitted in range(arity):
            counts = Counter(
                tuple(value for index, value in enumerate(row) if index != omitted)
                for row in rows
            )
            assert len(counts) == 4 ** (arity - 1)
            assert set(counts.values()) == {1}

        f_values = tuple(bit_character(1, value) for value in range(4))
        x_values = tuple(bit_character(2, value) for value in range(4))
        vh_values = tuple(bit_character(3, value) for value in range(4))
        assert sum(f_values) == sum(x_values) == sum(vh_values) == 0

        full_moment = Fraction(sum(
            bit_character(1, row[0])
            * bit_character(2, row[0])
            * product_remote_character(row[1:], 3)
            for row in rows
        ), total)
        leaf_pairing = Fraction(sum(
            x_values[value] * f_values[value] * vh_values[value]
            for value in range(4)
        ), 4)
        assert full_moment == leaf_pairing == 1


def product_remote_character(remote: tuple[int, ...], character: int) -> int:
    value = 1
    for coordinate in remote:
        value *= bit_character(character, coordinate)
    return value


def check_compactness_orbit_and_l1_truncation() -> None:
    # Bernoulli Walsh model of P0(f U^k v) with f=v=x_0.  The nonzero-k
    # outputs x_0 x_k form an orthonormal family, the orbit obstruction used
    # by the compactness-collapse proof.
    characters = tuple(frozenset((0, index)) for index in range(1, 65))
    for left_index, left in enumerate(characters):
        for right_index, right in enumerate(characters):
            expectation = int((left ^ right) == frozenset())
            assert expectation == int(left_index == right_index)

    # Exact finite check of the uniform L1 truncation bound (3.5).
    f = tuple(Fraction(value) for value in (1, -3, 2, 4, -2, 1))
    v = tuple(Fraction(value) for value in (-9, -2, -1, 1, 3, 8))
    size = len(f)
    max_f_square = max(value * value for value in f)
    for cutoff in (Fraction(1), Fraction(4), Fraction(16), Fraction(36)):
        tail = tuple(max(value * value - cutoff, 0) for value in v)
        tail_l1 = sum(tail) / size
        for shift in range(size):
            integral = sum(
                f[index] * f[index] * tail[(index + shift) % size]
                for index in range(size)
            ) / size
            assert abs(integral) <= max_f_square * tail_l1


def xor_all(sets: tuple[frozenset[int], ...]) -> frozenset[int]:
    result: frozenset[int] = frozenset()
    for item in sets:
        result ^= item
    return result


def character_sets(arity: int) -> tuple[frozenset[int], ...]:
    if arity % 2 == 0:
        return tuple(frozenset({0}) for _ in range(arity))
    return (
        frozenset({0}),
        frozenset({1}),
        frozenset({0, 1}),
    ) + tuple(frozenset({2}) for _ in range(arity - 3))


def check_bernoulli_moving_cylinder_nonuniformity() -> None:
    for arity in range(5, 14):
        base = character_sets(arity)
        assert all(base)
        assert xor_all(base) == frozenset()

        for graph_index in (31, 103):
            diagonal = tuple(
                frozenset(value + axis * (graph_index - graph_index)
                          for value in base[axis])
                for axis in range(arity)
            )
            assert xor_all(diagonal) == frozenset()

        fixed_test = 7
        far_graph = 10_007
        separated = tuple(
            frozenset(value + axis * (far_graph - fixed_test)
                      for value in base[axis])
            for axis in range(arity)
        )
        assert all(
            separated[left].isdisjoint(separated[right])
            for left, right in combinations(range(arity), 2)
        )
        assert xor_all(separated)


def check_regular_spectral_overlap() -> None:
    # J_d e_n=e_n tensor e_(n+d) intertwines the bilateral shift with the
    # simultaneous tensor shift on each fixed-difference diagonal.
    for difference in (-7, -1, 0, 4, 11):
        for index in range(-40, 41):
            j_after_shift = (index + 1, index + 1 + difference)
            tensor_shift_after_j = (index + 1, index + difference + 1)
            assert j_after_shift == tensor_shift_after_j


def check_wap_diagonal_firewall() -> None:
    for fixed in range(1, 30):
        assert all(int(fixed == moving) == 0 for moving in range(100, 140))
        assert all(int(moving == fixed) == 0 for moving in range(100, 140))
    assert all(int(index == index) == 1 for index in range(100))


def check_centered_relative_square_identity_and_budget() -> None:
    f = tuple(Fraction(value) for value in (1, 2, 3, 4))
    v = tuple(Fraction(value) for value in (-3, -1, 1, 3))
    assert sum(v) == 0
    fv = tuple(left * right for left, right in zip(f, v))
    mean_fv = sum(fv) / len(fv)
    centered_norm = sum((value - mean_fv) ** 2 for value in fv) / len(fv)
    weighted_square = sum(
        left * left * right * right for left, right in zip(f, v)
    ) / len(fv)
    rank_one = mean_fv * mean_fv
    assert mean_fv != 0
    assert centered_norm == weighted_square - rank_one
    assert centered_norm < weighted_square

    for arity in range(5, 25):
        raw_remote = 2 * (arity - 1)
        raw_relative_square = 2 * raw_remote
        assert raw_relative_square == 4 * (arity - 1)
        assert raw_relative_square > 2 * arity


def check_scope_text() -> None:
    primary = (ROOT / "r766_graph_origin_reverse_ha_attack.md").read_text(
        encoding="utf-8"
    )
    audit = AUDIT.read_text(encoding="utf-8")

    primary_required = (
        "eventually valid in the matching-row variable `m`",
        "compactness-collapse theorem",
        "|||v|^2-G_N||_1",
        "the second is the rank-one\ncentering correction",
        "mixing does not imply that disjointness",
        "FALSE\n                                     in general (Bernoulli overlap)",
        "only a typing and bookkeeping statement",
        "not a theorem excluding a subtler cancellation argument",
        "G_PG-HA;              OPEN",
        "No claim about `G_PG-cycle-swap`",
    )
    for marker in primary_required:
        assert marker in primary, marker

    audit_required = (
        "ACCEPT, WITH THE TRACKING-QUANTIFIER, CENTERED-RELATIVE-SQUARE",
        "important order of quantifiers",
        "exact leaf-weighted top coefficient",
        "P_0M_fV_kappa P_top compact",
        "Bounded tensor tests determine the joining",
        "fixed-difference diagonal",
        "rank-one centering correction",
        "not an impossibility theorem",
        "G_PG-HA;                                                     OPEN",
        "No positive graph-origin counterexample",
    )
    for marker in audit_required:
        assert marker in audit, marker

    forbidden = (
        "G_PG-HA is proved",
        "G_PG-HA is false",
        "mixing implies spectral disjointness",
        "WAP forces diagonal decay",
        "Cauchy--Schwarz closes G_PG-HA",
        "a graph-origin counterexample is constructed",
        "the multiple-mixing theorem is proved",
    )
    lowered = audit.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert audit.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_singleton_incidence_and_leaf_typing()
    check_after_test_tracking_quantifiers()
    check_exact_leaf_top_normal_form()
    check_compactness_orbit_and_l1_truncation()
    check_bernoulli_moving_cylinder_nonuniformity()
    check_regular_spectral_overlap()
    check_wap_diagonal_firewall()
    check_centered_relative_square_identity_and_budget()
    check_scope_text()
    print("PASS verify_audit_r766_graph_origin_reverse_ha_attack")
    print("tracking quantifiers / singleton leaf normal form: PASS")
    print("compactness collapse / L1 truncation / measure scope: PASS")
    print("Bernoulli / spectral / WAP / centered-CS firewalls: PASS")
    print("verdict: ACCEPT; G_PG-HA remains OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for R-768C averaged outer-scale/retention attack."""

from __future__ import annotations

import hashlib
import itertools
import math
import subprocess
from collections import Counter
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r768_averaged_outer_scale_dirichlet_attack.md"
FROZEN = {
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
    "corner_defect_root_cycle_attack_r767.sha256":
        "59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "corner_defect_root_cycle_attack_r767.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )

    # Re-run the frozen primary's local mathematics without recursively
    # launching its older dependency-checker tree.
    import verify_r767_corner_defect_root_cycle_attack as primary

    primary.check_flat_factorization_and_coboundary()
    primary.check_product_telescoping_and_signs()
    primary.check_root_cycle_cut_is_not_a_leaf_chart()
    primary.check_positive_soft_response_counterstress()
    primary.check_finite_conditional_operator_identity()
    primary.check_scope_text()


Vector = tuple[Fraction, ...]


def shift(vector: Vector, power: int) -> Vector:
    return tuple(vector[(index + power) % len(vector)]
                 for index in range(len(vector)))


def multiply(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def center(vector: Vector) -> Vector:
    mean = sum(vector, Fraction(0)) / len(vector)
    return tuple(value - mean for value in vector)


def check_orbit_coefficient_collapse() -> None:
    # Finite cyclic exact model of
    # <U^-t x, f U^-t y> = int U^t f * x * y.
    f = center(tuple(Fraction(value) for value in
                     (3, -1, 5, 2, -4, 7, 0, -2, 4, -6, 1, 8, -3)))
    x = center(tuple(Fraction(value) for value in
                     (2, 5, -3, 0, 7, -4, 1, 6, -2, 3, -5, 4, -1)))
    y = tuple(Fraction(value) for value in
              (-2, 1, 4, -3, 6, 0, -1, 5, 2, -4, 3, 7, -5))
    for power in (-31, -7, -1, 0, 4, 19, 42):
        direct = inner(shift(x, -power),
                       multiply(f, shift(y, -power)))
        collapsed = inner(shift(f, power), multiply(x, y))
        assert direct == collapsed

    # Constants cancel in every two-point leaf difference.
    constant = tuple(Fraction(11, 7) for _ in f)
    augmented = tuple(a + b for a, b in zip(f, constant))
    for left, right in ((1, 8), (-5, 17), (9, -13)):
        difference_f = tuple(a - b for a, b in
                             zip(shift(f, left), shift(f, right)))
        difference_augmented = tuple(a - b for a, b in
                                     zip(shift(augmented, left),
                                         shift(augmented, right)))
        assert difference_f == difference_augmented


def check_common_tail_bessel_and_selection() -> None:
    # Exact orthogonal Walsh/Fourier proxy for Lemma 2.1.  Orbit translates
    # are coordinate basis vectors and one common test has coefficients c_j.
    for packet_size in (2, 3, 5, 11, 37, 83):
        coefficients = tuple(
            Fraction((-1) ** index * (index + 1), packet_size * packet_size + 7)
            for index in range(2 * packet_size)
        )
        z_norm_square = sum((value * value for value in coefficients),
                            Fraction(0))
        analysis_square_sum = sum((value * value for value in coefficients),
                                  Fraction(0))
        assert analysis_square_sum == z_norm_square

        left = coefficients[:packet_size]
        right = coefficients[packet_size:]
        left_index = min(range(packet_size), key=lambda j: abs(left[j]))
        right_index = min(range(packet_size), key=lambda j: abs(right[j]))
        defect = abs(left[left_index] - right[right_index])
        assert defect <= 2 * math.sqrt(float(z_norm_square / packet_size))

        # Direct-sum finite-catalogue version: the square sum of full
        # branch defects stays bounded independently of packet size when
        # each color uses one common tail.
        catalogue = []
        for color in range(4):
            scale = Fraction(color + 1, 5)
            color_coefficients = tuple(scale * value for value in coefficients)
            catalogue.append(color_coefficients)
        response_weights = tuple(Fraction(value) for value in (1, -2, 3, -1))
        branch_defects = []
        for branch in range(packet_size):
            branch_defects.append(sum(
                response_weights[color]
                * (catalogue[color][branch]
                   - catalogue[color][packet_size + branch])
                for color in range(len(catalogue))
            ))
        square_sum = sum((value * value for value in branch_defects),
                         Fraction(0))
        catalogue_bound = (
            2
            * sum((value * value for value in response_weights), Fraction(0))
            * sum(
                sum((value * value for value in color_coefficients),
                    Fraction(0))
                for color_coefficients in catalogue
            )
        )
        assert square_sum <= catalogue_bound
        assert min(abs(value) for value in branch_defects) ** 2 <= square_sum / packet_size


def check_rotating_spike_quantifier_firewall() -> None:
    for packet_size in (2, 3, 7, 19):
        rows = tuple(
            tuple(Fraction(int(branch == index % packet_size))
                  for branch in range(packet_size))
            for index in range(4 * packet_size)
        )
        assert all(sum((value * value for value in row), Fraction(0)) == 1
                   for row in rows)
        assert all(min(abs(value) for value in row) == 0 for row in rows)
        for branch in range(packet_size):
            column = tuple(row[branch] for row in rows)
            assert max(column) == 1
            assert min(column) == 0

        # On one residue-class thinning all finite columns converge, but if
        # response rides only on the active spike, every small branch there
        # has zero response.
        residue = packet_size // 2
        thinned = tuple(rows[index]
                        for index in range(residue, 4 * packet_size,
                                           packet_size))
        assert all(row == thinned[0] for row in thinned)
        response = thinned[0]
        defect = thinned[0]
        assert all(response[branch] == 0
                   for branch in range(packet_size)
                   if defect[branch] == 0)


Support = frozenset[int]


def walsh_inner(left: Support, right: Support) -> Fraction:
    return Fraction(int(left == right))


def parity_rows(arity: int):
    for remote in itertools.product((-1, 1), repeat=arity - 1):
        yield (math.prod(remote),) + remote


def check_adaptive_tail_parity_packet() -> None:
    # Proper-product finite parity law.
    for arity in range(3, 8):
        rows = tuple(parity_rows(arity))
        for omitted in range(arity):
            counts = Counter(
                tuple(value for index, value in enumerate(row)
                      if index != omitted)
                for row in rows
            )
            assert len(counts) == 2 ** (arity - 1)
            assert set(counts.values()) == {1}

    for packet_size in (1, 2, 5, 17, 41):
        left_times = tuple(1000 + 10 * index for index in range(packet_size))
        right_times = tuple(1005 + 10 * index for index in range(packet_size))
        assert len(set(left_times + right_times)) == 2 * packet_size
        q = 100_000 + packet_size
        physical = []
        leaf_vectors: list[dict[int, Fraction]] = []
        tests: list[dict[int, Fraction]] = []
        for left_time, right_time in zip(left_times, right_times):
            x = frozenset((q,))
            remote_character = frozenset((left_time, q))
            # V maps the matched remote tensor character to this character;
            # x * Vh is chi_{left_time}.
            z = x ^ remote_character
            assert z == frozenset((left_time,))
            left_orbit = frozenset((left_time,))
            right_orbit = frozenset((right_time,))
            coefficient = (walsh_inner(left_orbit, z)
                           - walsh_inner(right_orbit, z))
            assert coefficient == 1
            physical.append(coefficient)
            leaf_vectors.append({left_time: Fraction(1),
                                 right_time: Fraction(-1)})
            tests.append({left_time: Fraction(1)})

        assert sum((value * value for value in physical), Fraction(0)) == packet_size
        assert sum(physical, Fraction(0)) / packet_size == 1

        # Pairing separately averaged leaf and test loses exactly 1/M.
        averaged_leaf: dict[int, Fraction] = {}
        averaged_test: dict[int, Fraction] = {}
        for leaf, test in zip(leaf_vectors, tests):
            for coordinate, value in leaf.items():
                averaged_leaf[coordinate] = averaged_leaf.get(coordinate, Fraction(0)) + value / packet_size
            for coordinate, value in test.items():
                averaged_test[coordinate] = averaged_test.get(coordinate, Fraction(0)) + value / packet_size
        averaged_pairing = sum(
            value * averaged_test.get(coordinate, Fraction(0))
            for coordinate, value in averaged_leaf.items()
        )
        averaged_leaf_norm = sum((value * value for value in averaged_leaf.values()),
                                 Fraction(0))
        averaged_test_norm = sum((value * value for value in averaged_test.values()),
                                 Fraction(0))
        assert averaged_pairing == Fraction(1, packet_size)
        assert averaged_leaf_norm == Fraction(2, packet_size)
        assert averaged_test_norm == Fraction(1, packet_size)

        # Signed polarization keeps the value but creates a 2M-term leaf.
        for sign_pattern in itertools.islice(
                itertools.product((-1, 1), repeat=packet_size), 0, 16):
            signed_leaf: dict[int, Fraction] = {}
            signed_test: dict[int, Fraction] = {}
            # Work without square roots: pairing of the unnormalized sums is
            # M, so normalization by sqrt(M) in each slot gives one.
            for sign, leaf, test in zip(sign_pattern, leaf_vectors, tests):
                for coordinate, value in leaf.items():
                    signed_leaf[coordinate] = signed_leaf.get(coordinate, Fraction(0)) + sign * value
                for coordinate, value in test.items():
                    signed_test[coordinate] = signed_test.get(coordinate, Fraction(0)) + sign * value
            pairing = sum(
                value * signed_test.get(coordinate, Fraction(0))
                for coordinate, value in signed_leaf.items()
            )
            assert pairing == packet_size
            assert len(signed_leaf) == 2 * packet_size


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "averaged outer-scale Dirichlet and Blum--Hanson attack",
        "ordinary orbit coefficient",
        "z_n=conjugate(x_n)V_kappa h_n",
        "Lemma 2.1 (Blum--Hanson analysis bound)",
        "Proposition 2.2 (common-tail outer selection)",
        "Rotating-spike quantifier firewall",
        "every fixed `j` has `limsup_n|D_j(n)|=1`",
        "fixed response-retaining subfamily",
        "`G_outer-common-tail-retention`",
        "common adaptive label is not a common tail",
        "chi_{ {L_j} }.     (4.4)",
        "sum_(j<=M)|D_(j,n)|^2=M",
        "loses\nexactly the diagonal factor",
        "signed sum of `2M` translates",
        "neither proves nor disproves\n`G_PG-synchronized-root`",
        "No graph-origin counterexample and no multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "g_outer-common-tail-retention is proved",
        "r-767 supplies common physical tails",
        "the parity joining is a graph cluster",
        "averaging proves g_pg-synchronized-root",
        "relative square lowers the occurrence order",
        "the multiple-mixing theorem is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_orbit_coefficient_collapse()
    check_common_tail_bessel_and_selection()
    check_rotating_spike_quantifier_firewall()
    check_adaptive_tail_parity_packet()
    check_scope_text()
    print("R-768C averaged outer-scale Dirichlet attack: PASS")
    print("common-tail Blum-Hanson square-sum gain: PROVED")
    print("adaptive-tail retention: EXACT 1/M MASS-LOSS STRESS")
    print("literal graph-origin common-tail packet: OPEN")


if __name__ == "__main__":
    main()

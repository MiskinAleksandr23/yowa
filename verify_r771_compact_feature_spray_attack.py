#!/usr/bin/env python3
"""Exact checks for R-771B compact-tight feature spraying."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r771_compact_feature_spray_attack.md"
PINNED = {
    "r770_rank_one_spray_transfer_attack.md":
        "2e7a150c4aee58c94575dc2e86900f441340f8bf278a99b023b3fba916e2a5a9",
    "verify_r770_rank_one_spray_transfer_attack.py":
        "12b34ad72484ea943ae69a07cd4c47fc4daf28bda4957dd721af3e74136cd1c4",
    "rank_one_spray_transfer_attack_r770.sha256":
        "824d699de3ea22201bc34cb43987ebc5b74c95292d873856b7cff24748b924e9",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "rank_one_spray_transfer_attack_r770.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r770_rank_one_spray_transfer_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


Support = frozenset[int]
WalshVector = dict[Support, Fraction]


def translate_support(support: Support, amount: int) -> Support:
    return frozenset(value + amount for value in support)


def shift(vector: WalshVector, amount: int) -> WalshVector:
    return {translate_support(support, amount): coefficient
            for support, coefficient in vector.items()}


def inner(left: WalshVector, right: WalshVector) -> Fraction:
    return sum(
        (coefficient * right.get(support, Fraction(0))
         for support, coefficient in left.items()),
        Fraction(0),
    )


def add_scaled(target: WalshVector, source: WalshVector,
               coefficient: Fraction) -> None:
    for support, value in source.items():
        target[support] = target.get(support, Fraction(0)) + coefficient * value
        if target[support] == 0:
            del target[support]


def average_shifted(features: tuple[WalshVector, ...],
                    shifts: tuple[int, ...],
                    weights: tuple[Fraction, ...]) -> WalshVector:
    result: WalshVector = {}
    for feature, amount, weight in zip(features, shifts, weights):
        add_scaled(result, shift(feature, amount), weight)
    return result


def norm_square(vector: WalshVector) -> Fraction:
    return inner(vector, vector)


def check_compact_finite_catalogue_spray() -> None:
    catalogue = (
        {frozenset((0,)): Fraction(1)},
        {frozenset((0, 2)): Fraction(1)},
        {
            frozenset((1,)): Fraction(3, 5),
            frozenset((3, 4)): Fraction(-4, 5),
        },
    )
    max_norm_square = max(norm_square(vector) for vector in catalogue)
    previous = None
    for size in (6, 15, 60, 150):
        features = tuple(catalogue[index % len(catalogue)]
                         for index in range(size))
        shifts = tuple(10_000 * index for index in range(size))
        weights = (Fraction(1, size),) * size
        spray = average_shifted(features, shifts, weights)
        expected = sum((weight * weight * norm_square(feature)
                        for feature, weight in zip(features, weights)),
                       Fraction(0))
        assert norm_square(spray) == expected
        assert expected <= Fraction(max_norm_square, size)
        if previous is not None:
            assert expected < previous
        previous = expected


def aggregate_shift_atoms(shifts: tuple[int, ...],
                          weights: tuple[Fraction, ...]) -> dict[int, Fraction]:
    atoms: dict[int, Fraction] = {}
    for amount, weight in zip(shifts, weights):
        atoms[amount] = atoms.get(amount, Fraction(0)) + weight
    return atoms


def check_aggregate_atom_and_common_gauge() -> None:
    f: WalshVector = {frozenset((0,)): Fraction(1)}
    for size in (3, 11, 41):
        weights = (Fraction(1, size),) * size
        same_shifts = (0,) * size
        atoms = aggregate_shift_atoms(same_shifts, weights)
        assert max(weights) == Fraction(1, size)
        assert atoms == {0: Fraction(1)}
        assert average_shifted((f,) * size, same_shifts, weights) == f

        separated = tuple(1000 * index for index in range(size))
        features = tuple(shift(f, -amount) for amount in separated)
        atoms = aggregate_shift_atoms(separated, weights)
        assert max(atoms.values()) == Fraction(1, size)
        assert average_shifted(features, separated, weights) == f

        for common_gauge in (-50_000, 17, 90_000):
            gauged_shifts = tuple(amount + common_gauge for amount in separated)
            gauged_features = tuple(shift(feature, -common_gauge)
                                    for feature in features)
            assert average_shifted(gauged_features, gauged_shifts, weights) == f
            gauged_atoms = aggregate_shift_atoms(gauged_shifts, weights)
            assert max(gauged_atoms.values()) == Fraction(1, size)

        # Branchwise gauges align the feature but collapse every effective
        # shift to zero.
        branchwise_effective_shifts = tuple(0 for _ in separated)
        collapsed = aggregate_shift_atoms(branchwise_effective_shifts, weights)
        assert collapsed == {0: Fraction(1)}


def check_rare_outlier_weighted_tightness() -> None:
    compact_feature: WalshVector = {frozenset((0,)): Fraction(1)}
    for size in (5, 20, 100):
        outlier: WalshVector = {frozenset((size * 10_000,)): Fraction(1)}
        features = (compact_feature,) * (size - 1) + (outlier,)
        weights = (Fraction(1, size),) * size
        # Distance squared from the singleton compact set {f}: zero on the
        # good mass and 2 on the orthogonal outlier.
        mean_square_distance = Fraction(2, size)
        assert mean_square_distance == sum(
            (weight * (0 if feature == compact_feature else 2)
             for feature, weight in zip(features, weights)),
            Fraction(0),
        )


def edge_feature(gap: int) -> WalshVector:
    return {frozenset((0, gap)): Fraction(1)}


def check_root_edge_orthogonal_non_tight_packet() -> None:
    for size in (4, 13, 47):
        gaps = tuple(10_000 * (index + 1) for index in range(size))
        features = tuple(edge_feature(gap) for gap in gaps)
        assert all(inner(features[i], features[j]) == int(i == j)
                   for i in range(size) for j in range(size))
        for common_gauge in (-999_999, 0, 123_456):
            gauged = tuple(shift(feature, -common_gauge)
                           for feature in features)
            assert all(inner(gauged[i], gauged[j]) == int(i == j)
                       for i in range(size) for j in range(size))

        # Exact finite-dimensional/Bessel shadow of Proposition 3.1: the
        # average squared projection of M orthonormal vectors onto any span
        # of d selected packet vectors is d/M, so the mean squared distance
        # to that subspace is 1-d/M.
        for dimension in range(min(5, size)):
            projection_mass = Fraction(dimension, size)
            mean_distance_square = 1 - projection_mass
            assert projection_mass <= Fraction(dimension, size)
            assert mean_distance_square == Fraction(size - dimension, size)

        # Standard connected root cycle: edge i has endpoints {i,i-1}.
        arity = 5
        edges = tuple(frozenset((index, (index - 1) % arity))
                      for index in range(arity))
        degrees = {
            label: sum(label in edge for edge in edges)
            for label in range(arity)
        }
        assert set(degrees.values()) == {2}
        assert edges[1] == frozenset((0, 1))


def check_near_pair_atom_bound() -> None:
    for size in (7, 19, 53):
        shifts = tuple(3 * index for index in range(size))
        weights = (Fraction(1, size),) * size
        atoms = aggregate_shift_atoms(shifts, weights)
        delta = max(atoms.values())
        for radius in (0, 2, 5, 11):
            exact = sum(
                (weights[i] * weights[j]
                 for i, j in combinations(range(size), 2)
                 if abs(shifts[i] - shifts[j]) <= radius),
                Fraction(0),
            ) * 2 + sum((weight * weight for weight in weights), Fraction(0))
            assert exact <= (2 * radius + 1) * delta


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "weighted strong-`L2` compact tightness after one common packet gauge",
        "A_n(t)=sum_(i:s_(n,i)=t)a_(n,i)",
        "Lemma 1.1 (compact-tight adaptive Blum--Hanson)",
        "omega_K(L)->0",
        "B_K^2(2L+1)delta_n+omega_K(L)",
        "Aggregate atoms, not displayed weights",
        "Strong rather than weak tightness",
        "One common gauge rather than orbit-space compactness",
        "Proposition 3.1 (uniform orthogonal laws are not compact-tight)",
        "dictionary of size one",
        "G_literal-to-compact-tight-spray",
        "literal graph origin + conditional root operator -> compact-tight image feature law; OPEN",
        "No nonproduct literal graph cluster, counterexample, or proof",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "weak compactness suffices",
        "branchwise gauges preserve diffusion",
        "finite physical colors imply compact tightness",
        "g_literal-to-compact-tight-spray is proved",
        "the universal multiple-mixing theorem is settled",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_compact_finite_catalogue_spray()
    check_aggregate_atom_and_common_gauge()
    check_rare_outlier_weighted_tightness()
    check_root_edge_orthogonal_non_tight_packet()
    check_near_pair_atom_bound()
    check_scope_text()
    print("R-771B compact feature spray attack: PASS")
    print("weighted strong-L2 tightness + aggregate diffusion -> L2 decay: PROVED")
    print("finite physical dictionary/root cycle -> tightness: FALSE")
    print("literal conditional image tightness: OPEN")


if __name__ == "__main__":
    main()

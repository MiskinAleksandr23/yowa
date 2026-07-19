#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-770/R-771B/S/C bundle."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r770_r771_bundle_hostile.md"

PINNED = {
    "r770_rank_one_spray_transfer_attack.md":
        "2e7a150c4aee58c94575dc2e86900f441340f8bf278a99b023b3fba916e2a5a9",
    "verify_r770_rank_one_spray_transfer_attack.py":
        "12b34ad72484ea943ae69a07cd4c47fc4daf28bda4957dd721af3e74136cd1c4",
    "rank_one_spray_transfer_attack_r770.sha256":
        "824d699de3ea22201bc34cb43987ebc5b74c95292d873856b7cff24748b924e9",
    "r771_compact_feature_spray_attack.md":
        "9580fccb13ab406e2b9a407892cc6987400970eaaab1b89593cc731445fa8822",
    "verify_r771_compact_feature_spray_attack.py":
        "fad9ffba0f628a826d6d1a6af60a2af2dabe8ab0bc2ece19d42d0d634676beda",
    "compact_feature_spray_attack_r771.sha256":
        "dc7c3f7e7a49b2eb15b95d4aad3c9240461af2d2e98c8433832080c5bcd579ac",
    "r771_anchored_incidence_spectral_channel_attack.md":
        "52b1c850ee3de6b99d2ace8d8c8b37ef94e3b2eb366ddecde8ba49f6e8f7756e",
    "verify_r771_anchored_incidence_spectral_channel_attack.py":
        "fe6391a2ef006b46012fe3acf1d2ad81724a5723e1ddf28e24f7d400c823c76a",
    "anchored_incidence_spectral_channel_attack_r771.sha256":
        "2ae985c09d36b052da7f3a0fa1fb03d7d0fb7a4c7f675a2cc241c447415c6bee",
    "r771_common_root_bessel_packet_attack.md":
        "e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0",
    "verify_r771_common_root_bessel_packet_attack.py":
        "991a8c73f10e1b427e790fd07ac65b61ba0e3e73ae94777b61e3df2faddff79d",
    "common_root_bessel_packet_attack_r771.sha256":
        "74e9d68118f01451eaf4bb00a72ff89713b7c1e8a77e79575f65088fef8ebf0a",
}

MANIFESTS = (
    "rank_one_spray_transfer_attack_r770.sha256",
    "compact_feature_spray_attack_r771.sha256",
    "anchored_incidence_spectral_channel_attack_r771.sha256",
    "common_root_bessel_packet_attack_r771.sha256",
)

CHECKERS = (
    "verify_r770_rank_one_spray_transfer_attack.py",
    "verify_r771_compact_feature_spray_attack.py",
    "verify_r771_anchored_incidence_spectral_channel_attack.py",
    "verify_r771_common_root_bessel_packet_attack.py",
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_bundle() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in MANIFESTS:
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in CHECKERS:
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Support = frozenset[int]
Walsh = dict[Support, Fraction]


def translate_support(support: Support, amount: int) -> Support:
    return frozenset(index + amount for index in support)


def shift_walsh(vector: Walsh, amount: int) -> Walsh:
    return {
        translate_support(support, amount): coefficient
        for support, coefficient in vector.items()
    }


def add_scaled(target: Walsh, source: Walsh, scale: Fraction) -> None:
    for support, coefficient in source.items():
        target[support] = target.get(support, Fraction(0)) + scale * coefficient
        if target[support] == 0:
            del target[support]


def multiply_walsh(left: Walsh, right: Walsh) -> Walsh:
    result: Walsh = {}
    for left_support, left_coefficient in left.items():
        for right_support, right_coefficient in right.items():
            support = left_support ^ right_support
            result[support] = (
                result.get(support, Fraction(0))
                + left_coefficient * right_coefficient
            )
            if result[support] == 0:
                del result[support]
    return result


def inner_walsh(left: Walsh, right: Walsh) -> Fraction:
    return sum(
        (coefficient * right.get(support, Fraction(0))
         for support, coefficient in left.items()),
        Fraction(0),
    )


def average_shifted(
    features: tuple[Walsh, ...],
    shifts: tuple[int, ...],
    weights: tuple[Fraction, ...],
) -> Walsh:
    result: Walsh = {}
    for feature, amount, weight in zip(features, shifts, weights):
        add_scaled(result, shift_walsh(feature, amount), weight)
    return result


def check_fixed_and_adaptive_sprays() -> None:
    f: Walsh = {frozenset((0,)): Fraction(1)}
    for size in (3, 17, 71):
        shifts = tuple(10_000 * (index + 1) for index in range(size))
        weights = (Fraction(1, size),) * size

        fixed = average_shifted((f,) * size, shifts, weights)
        assert inner_walsh(fixed, fixed) == Fraction(1, size)

        adaptive_features = tuple(
            shift_walsh(f, -amount) for amount in shifts
        )
        adaptive = average_shifted(adaptive_features, shifts, weights)
        assert adaptive == f
        assert inner_walsh(adaptive, adaptive) == 1

        for common_gauge in (-123_456, 29, 888_888):
            gauged_features = tuple(
                shift_walsh(feature, -common_gauge)
                for feature in adaptive_features
            )
            gauged_shifts = tuple(
                amount + common_gauge for amount in shifts
            )
            assert average_shifted(
                gauged_features, gauged_shifts, weights
            ) == f


def check_aggregate_atoms_and_growing_sum_firewall() -> None:
    for size in (5, 23, 101):
        weights = (Fraction(1, size),) * size
        same_shift_atom = sum(weights, Fraction(0))
        assert same_shift_atom == 1
        assert max(weights) == Fraction(1, size)

        # A row-dependent finite sum cannot be controlled componentwise:
        # n identical components of norm 1/n sum to one fixed unit vector.
        component_norm = Fraction(1, size)
        assert component_norm < Fraction(1, 2) or size == 1
        assert size * component_norm == 1

        separated_shifts = tuple(3 * index for index in range(size))
        delta = Fraction(1, size)
        for radius in (0, 2, 7):
            near_mass = sum(
                (weights[i] * weights[j]
                 for i in range(size) for j in range(size)
                 if abs(separated_shifts[i] - separated_shifts[j]) <= radius),
                Fraction(0),
            )
            assert near_mass <= (2 * radius + 1) * delta


Vector = tuple[Fraction, ...]


def shift_vector(vector: Vector, amount: int) -> Vector:
    return tuple(
        vector[(index + amount) % len(vector)]
        for index in range(len(vector))
    )


def mean_vector(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def center_vector(vector: Vector) -> Vector:
    average = mean_vector(vector)
    return tuple(value - average for value in vector)


def inner_vector(left: Vector, right: Vector) -> Fraction:
    return sum(
        (a * b for a, b in zip(left, right)), Fraction(0)
    ) / len(left)


def multiply_vector(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def subtract_vector(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def check_anchored_spectral_signs() -> None:
    y = center_vector(tuple(Fraction(x) for x in (2, -1, 4, 0, -3, 5, 7)))
    a = center_vector(tuple(Fraction(x) for x in (-2, 3, 0, 5, -4, 1, 6)))
    f = center_vector(tuple(Fraction(x) for x in (1, 5, -3, 2, 0, -4, 7)))
    for k, left_shift, right_shift in ((11, 2, -3), (-13, 4, 8)):
        d = subtract_vector(
            shift_vector(f, left_shift), shift_vector(f, right_shift)
        )
        h = shift_vector(a, k)
        physical = inner_vector(
            shift_vector(y, k),
            center_vector(multiply_vector(d, h)),
        )
        psi = center_vector(multiply_vector(y, a))
        anchored = inner_vector(d, shift_vector(psi, k))
        difference = (
            inner_vector(f, shift_vector(psi, k - left_shift))
            - inner_vector(f, shift_vector(psi, k - right_shift))
        )
        assert physical == anchored == difference


def check_compactness_orbit_floor() -> None:
    # In the Bernoulli Walsh model, d=chi_0 and U^j v=chi_j give
    # P_0(d U^j v)=chi_{0,j} for j!=0, with constant norm one.
    d: Walsh = {frozenset((0,)): Fraction(1)}
    v: Walsh = {frozenset((0,)): Fraction(1)}
    images: list[Walsh] = []
    for amount in (101, 211, 307, 401):
        image = multiply_walsh(d, shift_walsh(v, amount))
        assert frozenset() not in image
        assert inner_walsh(image, image) == 1
        images.append(image)
    assert all(
        inner_walsh(images[i], images[j]) == int(i == j)
        for i in range(len(images)) for j in range(len(images))
    )


def basis(index: int, dimension: int) -> Vector:
    return tuple(
        Fraction(int(position == index)) for position in range(dimension)
    )


def add_vector(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def euclidean_inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def check_gram_floor_and_reader_typing() -> None:
    size = 31
    dimension = size + 1
    common = basis(0, dimension)
    tails = tuple(basis(index + 1, dimension) for index in range(size))
    approximants = tuple(add_vector(common, tail) for tail in tails)
    assert all(
        euclidean_inner(approximants[i], approximants[j]) == 1
        for i in range(size) for j in range(size) if i != j
    )
    assert all(euclidean_inner(common, z) == 1 for z in approximants)

    # One common reader obeys Bessel.
    common_reader = tuple(Fraction((5 * index + 1) % 13 - 6, 13)
                          for index in range(size))
    coefficients = tuple(
        euclidean_inner(common_reader, basis(index, size))
        for index in range(size)
    )
    assert sum((value * value for value in coefficients), Fraction(0)) \
        == euclidean_inner(common_reader, common_reader)

    # Branchwise readers can inverse-track every orthogonal tail.
    assert all(
        euclidean_inner(basis(index, size), basis(index, size)) == 1
        for index in range(size)
    )


def check_bounded_decoration_is_not_decorrelation() -> None:
    # f=chi_0+chi_1 has C(0)=2 and C(1)=1.  Two edge templates whose
    # endpoint decorations are (0,0) and (0,1) have different relative
    # gaps, but their edge covariance remains C(0)C(1)=2.
    f: Walsh = {
        frozenset((0,)): Fraction(1),
        frozenset((1,)): Fraction(1),
    }
    first_left, first_right = 10_000, 30_000
    edge = multiply_walsh(
        shift_walsh(f, first_left), shift_walsh(f, first_right)
    )
    decorated = multiply_walsh(
        shift_walsh(f, first_left), shift_walsh(f, first_right + 1)
    )
    assert frozenset() not in edge
    assert frozenset() not in decorated
    covariance = inner_walsh(edge, decorated)
    assert covariance == 2
    assert (first_right + 1 - first_left) != (first_right - first_left)


def check_finite_atom_pigeonhole_does_not_retain_response() -> None:
    for size in (7, 37, 127):
        atom_names = (0,) * size
        responses = (Fraction(1),) + (Fraction(0),) * (size - 1)
        assert len(set(atom_names)) == 1
        assert sum(responses, Fraction(0)) == 1
        positive = tuple(index for index, value in enumerate(responses) if value)
        assert positive == (0,)
        assert Fraction(len(positive), size) == Fraction(1, size)


def check_audit_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "accepted with binding scope qualifications",
        "no illegal `WOT -> strong` upgrade",
        "finite sum of sprays",
        "complete off-diagonal edge correlation",
        "Mere difference of relative addresses",
        "reader `K_d^*x` must also be common",
        "Physical/spectral typing and signs",
        "Nowhere does the report replace `M_d` by `U^L-U^R`",
        "Finite-fan diagonalization does not prove retention",
        "R-767 finite-family extraction does not prove those physical identifications",
        "does not close response retention",
        "G_root-fiber-release",
        "That statement remains unproved",
        "must not be registered as a proof",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker
    forbidden = (
        "g_pg-synchronized-root is proved",
        "finite-fan pigeonhole proves retention",
        "literal graph origin proves compact tightness",
        "physical multiplication is a spectral polynomial",
        "universal rokhlin implication is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_bundle()
    check_fixed_and_adaptive_sprays()
    check_aggregate_atoms_and_growing_sum_firewall()
    check_anchored_spectral_signs()
    check_compactness_orbit_floor()
    check_gram_floor_and_reader_typing()
    check_bounded_decoration_is_not_decorrelation()
    check_finite_atom_pigeonhole_does_not_retain_response()
    check_audit_scope_text()
    print("Hostile audit R-770/R-771B/S/C: PASS WITH BINDING QUALIFICATIONS")
    print("R-770 fixed-feature spray: PASS; graph spray premise: OPEN")
    print("R-771B compact-tight spray: PASS; fixed/uniform sum required")
    print("R-771S spectral typing/compactness collapse: PASS")
    print("R-771C common-reader Bessel: CONDITIONAL PASS")
    print("finite-fan quantizer/pigeonhole -> response retention: NO ARROW")
    print("G_root-fiber-release and G_PG-synchronized-root: OPEN")


if __name__ == "__main__":
    main()

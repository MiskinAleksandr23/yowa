#!/usr/bin/env python3
"""Independent hostile checks for the corrected R-778 bundle."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
import itertools
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r778_midpoint_origin_release_attack.md"
AUDIT = ROOT / "audit_r778_midpoint_origin_release_hostile.md"

PINNED = {
    "r778_midpoint_origin_release_attack.md":
        "b554f801ce843fb7436be19bcc650e9d1884ba3ce6d9c83d489b5a8747cfcab4",
    "verify_r778_midpoint_origin_release_attack.py":
        "e9748ccb3d684c91af0a7570dc2283bc42d8f6bfb073d85a85143aafae155b17",
    "midpoint_origin_release_attack_r778.sha256":
        "7398c3031c8d533f3e4c8850ecdcb81661f835b7e2bac9aed9a652850a78298b",
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "conditional_square_arity_lift_r425.md":
        "183dcad8f4b12130ae5fb5158a1cf19d7dc08fb1ff7cfc21b4fca92184ba6e30",
    "conditional_square_box_r519.md":
        "1b4e020e424e4808596457dabc3422aa7ca85b3f660563c484235edf618e76bb",
    "r760_joint_tag_root_to_cartesian.md":
        "c64c586b4c461a3ea837fb098a052a1dd4b2c84f5887b0927d57fec400d3c2fb",
    "r771_anchored_root_path_frame_attack.md":
        "d5fd680e52683ad5a37f0465c685e8d0d267d66d544eef6a7783790f2ffb5422",
    "r773_critical_matching_collective_mark_attack.md":
        "aa9c5ef2567c6ad16a73b010e1ff0994bda45284c27242758de57cb93b0c32b9",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**position for position, bit in enumerate(word))


def check_midpoint_matching() -> None:
    for depth in range(1, 11):
        c_depth = sum(3**position for position in range(depth))
        epsilon = c_depth % 2
        midpoint = (c_depth - epsilon) // 2
        n = 2**depth
        starts: set[int] = set()
        ends: set[int] = set()
        gaps: set[int] = set()
        vertices: set[tuple[int, ...]] = set()

        for word in itertools.product((0, 1), repeat=depth):
            if word[-1] != 0:
                continue
            complement = tuple(1 - bit for bit in word)
            s = word_time(word)
            t = word_time(complement)
            g = t - s
            k = midpoint - s
            assert s + t == c_depth
            assert g == c_depth - 2 * s
            assert -s == (g - c_depth) // 2
            assert (g - c_depth) % 2 == 0
            assert s == midpoint - k
            assert t == midpoint + k + epsilon
            assert g == 2 * k + epsilon
            starts.add(s)
            ends.add(t)
            gaps.add(g)
            vertices.update((word, complement))

        assert len(starts) == len(ends) == len(gaps) == n // 2
        assert len(vertices) == n


# Walsh polynomials on independent signs.  A monomial is its parity support.
Variable = tuple[str, int]
Monomial = frozenset[Variable]
Polynomial = dict[Monomial, Fraction]


ONE: Polynomial = {frozenset(): Fraction(1)}


def clean(poly: Polynomial) -> Polynomial:
    return {key: value for key, value in poly.items() if value}


def add(left: Polynomial, right: Polynomial) -> Polynomial:
    result = dict(left)
    for key, value in right.items():
        result[key] = result.get(key, Fraction(0)) + value
    return clean(result)


def scale(value: Fraction, poly: Polynomial) -> Polynomial:
    return clean({key: value * coefficient for key, coefficient in poly.items()})


def multiply(left: Polynomial, right: Polynomial) -> Polynomial:
    result: Polynomial = {}
    for left_key, left_value in left.items():
        for right_key, right_value in right.items():
            key = left_key.symmetric_difference(right_key)
            result[key] = result.get(key, Fraction(0)) + left_value * right_value
    return clean(result)


def coordinate(channel: str, index: int = 0) -> Polynomial:
    return {frozenset({(channel, index)}): Fraction(1)}


def shift(poly: Polynomial, amount: int) -> Polynomial:
    return {
        frozenset((channel, index + amount) for channel, index in key): value
        for key, value in poly.items()
    }


def expectation(poly: Polynomial) -> Fraction:
    return poly.get(frozenset(), Fraction(0))


def make_h(index: int = 0) -> Polynomial:
    return multiply(
        coordinate("xi", index),
        add(
            scale(Fraction(4, 5), ONE),
            scale(Fraction(3, 5), coordinate("m", index)),
        ),
    )


def make_z(a: int, b: int = 0) -> Polynomial:
    return scale(
        Fraction(1, 2),
        multiply(coordinate("F", a), make_h(b)),
    )


def check_private_phase_walsh_table() -> None:
    h = make_h()
    mark = coordinate("m")
    c = Fraction(24, 25)
    rho = Fraction(1, 2)
    assert expectation(h) == 0
    assert multiply(h, h) == add(ONE, scale(c, mark))
    assert expectation(multiply(h, h)) == 1

    starts = (-8, -1, 0, 4, 19)
    physical: list[Polynomial] = []
    for s in starts:
        reader = scale(rho, multiply(coordinate("F"), shift(h, -s)))
        output = shift(reader, s)
        assert output == make_z(s, 0)
        square = multiply(reader, reader)
        expected = scale(
            rho * rho,
            add(ONE, scale(c, shift(mark, -s))),
        )
        assert square == expected
        assert expectation(multiply(shift(mark, -s), square)) == Fraction(6, 25)
        physical.append(output)

    for i, left in enumerate(physical):
        for j, right in enumerate(physical):
            assert expectation(multiply(left, right)) == (
                Fraction(1, 4) if i == j else 0
            )


def check_phase_free_common_output_norm() -> None:
    # The row map (x_e)->sum lambda_e x_e has squared norm J.  The unit
    # equal-phase vector attains this value, independently of phase signs.
    for size in range(1, 101):
        phases = tuple(1 if index % 2 == 0 else -1 for index in range(size))
        unit = tuple(Fraction(phase, size) for phase in phases)
        input_norm_sq = sum(value * value for value in unit)
        output = sum(
            Fraction(phase) * value for phase, value in zip(phases, unit)
        )
        assert input_norm_sq == Fraction(1, size)
        assert output == 1
        assert output * output / input_norm_sq == size


def parity(values: tuple[int, ...]) -> int:
    result = 1
    for value in values:
        result *= value
    return result


def canonical_cycle(r: int) -> tuple[tuple[int, int], ...]:
    return tuple(
        edge
        for p in range(r)
        for edge in ((p, p), (p, (p - 1) % r))
    )


def check_one_conditional_block() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    r = 3
    width = 2 * r

    for f_sign, xi_sign, m_sign in itertools.product((-1, 1), repeat=3):
        h_value = xi_sign * (alpha + beta * m_sign)
        z_value = rho * f_sign * h_value
        assert abs(z_value) <= Fraction(7, 10)
        probabilities: dict[tuple[int, ...], Fraction] = {}
        for remote in itertools.product((-1, 1), repeat=width):
            probability = Fraction(1, 2**width) * (
                1 + z_value * parity(remote)
            )
            assert probability >= 0
            probabilities[remote] = probability
        assert sum(probabilities.values()) == 1
        assert sum(
            probability * parity(remote)
            for remote, probability in probabilities.items()
        ) == z_value

        # Every nonempty Fourier character on a proper coordinate subset
        # vanishes, equivalently every proper marginal is fair product.
        for subset_size in range(1, width):
            for subset in itertools.combinations(range(width), subset_size):
                moment = sum(
                    probability * parity(tuple(remote[index] for index in subset))
                    for remote, probability in probabilities.items()
                )
                assert moment == 0


def check_remote_marginal_and_q_contraction() -> None:
    rho = Fraction(1, 2)
    responses = [make_z(index) for index in range(5)]

    # Vanishing of every nonempty finite response product is precisely the
    # Fourier test giving a fair-product unconditional remote marginal.
    for subset_size in range(1, len(responses) + 1):
        for subset in itertools.combinations(responses, subset_size):
            product = ONE
            for response in subset:
                product = multiply(product, response)
            assert expectation(product) == 0

    for i, left in enumerate(responses):
        for j, right in enumerate(responses):
            assert expectation(multiply(left, right)) == (
                rho * rho if i == j else 0
            )

    for coefficients in (
        (Fraction(1), Fraction(-2), Fraction(3), Fraction(0), Fraction(4)),
        (
            Fraction(2, 3), Fraction(5, 7), Fraction(-1, 4),
            Fraction(9, 11), Fraction(-3, 8),
        ),
    ):
        output: Polynomial = {}
        for coefficient, response in zip(coefficients, responses):
            output = add(output, scale(coefficient, response))
        input_norm_sq = sum(value * value for value in coefficients)
        output_norm_sq = expectation(multiply(output, output))
        assert output_norm_sq == rho * rho * input_norm_sq
        assert output_norm_sq <= input_norm_sq


def check_cycle_top_and_normalization() -> None:
    coefficient = Fraction(6, 25)
    for r in range(3, 10):
        occurrences = canonical_cycle(r)
        assert len(occurrences) == len(set(occurrences)) == 2 * r
        counts = Counter()
        for p, q in occurrences:
            label = (
                "01" if p == 0 and q == 0 else
                "11" if p == 0 else
                "00" if q == 0 else
                "10"
            )
            counts[label] += 1
        assert tuple(counts[key] for key in ("00", "01", "10", "11")) == (
            1, 1, 2 * r - 3, 1
        )

        # The parity support contains every occurrence once.  Deleting any
        # P- or Q-incidence role strictly shortens it, so it is top in both
        # abstract occurrence tensor decompositions.
        support = frozenset(occurrences)
        assert len(support) == 2 * r
        for occurrence in occurrences:
            assert len(support - {occurrence}) == 2 * r - 1

    for depth in range(2, 21):
        n = 2**depth
        matching_size = n // 2
        pair_count = math.comb(n, 2)
        ratio_sq = Fraction(matching_size * matching_size, pair_count)
        assert ratio_sq == Fraction(n, 2 * (n - 1))
        normalized = float(coefficient) * math.sqrt(float(ratio_sq))
        if depth >= 15:
            assert abs(normalized - float(coefficient) / math.sqrt(2)) < 1e-5


def check_equivariance_defect() -> None:
    for a, b in ((0, 0), (3, -2), (-5, 8)):
        assert shift(make_z(a, b), 1) == make_z(a + 1, b + 1)

    # The desired one-index slice crosses diagonal invariant differences.
    for s in (-7, -1, 0, 6):
        source_shift = shift(make_z(s, 0), 1)
        track_relabel = make_z(s + 1, 0)
        assert source_shift != track_relabel
    differences = {s - 0 for s in range(-20, 21)}
    assert len(differences) == 41


def flatten(path: Path) -> str:
    return " ".join(path.read_text(encoding="utf-8").split())


def check_scope_text() -> None:
    primary = flatten(PRIMARY)
    audit = flatten(AUDIT)

    primary_required = (
        "B_d=(C_d-epsilon_d)/2=floor(C_d/2)",
        "mathcal_M_d=binomial(N_d,2)",
        "not proved to intertwine a `Z`-action",
        "distinct coordinate tracks, not an orbit",
        "does not model the special R-767 inserted difference/coboundary",
        "no collision-free R-730 raw-window realization is claimed",
        "proposed **sufficient** release classification",
        "No universal multiple-mixing theorem and no counterexample is claimed.",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    primary_forbidden = (
        "M_d=(C_d-epsilon_d)/2=floor(C_d/2)",
        "fixed centered bounded full-top functions `F,H`",
        "centered root phase and centered full-top tail",
        "Complete occurrence windows may be put in independent Bernoulli channels, so finite collisions are absent.",
        "G_midpoint-origin-release; PROVED",
    )
    for phrase in primary_forbidden:
        assert phrase not in primary, phrase

    audit_required = (
        "PASS WITH BINDING QUALIFICATIONS",
        "The exact equivariance defect",
        "V z_(a,b)=z_(a+1,b+1)",
        "actual fixed-function compiler -> response-retaining release; OPEN",
        "G_midpoint-origin-release exhaustive/minimal; NOT PROVED",
        "Neither universal multiple mixing nor a counterexample is proved.",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    audit_forbidden = (
        "R-778 proves universal multiple mixing",
        "R-778 constructs a counterexample",
        "the static joining is equivariant",
        "independent channels prove collision-free addresses",
    )
    for phrase in audit_forbidden:
        assert phrase not in audit, phrase


def main() -> None:
    check_pins()
    check_midpoint_matching()
    check_private_phase_walsh_table()
    check_phase_free_common_output_norm()
    check_one_conditional_block()
    check_remote_marginal_and_q_contraction()
    check_cycle_top_and_normalization()
    check_equivariance_defect()
    check_scope_text()
    print("R778 hostile midpoint-origin audit: PASS WITH BINDING QUALIFICATIONS")
    print(f"audit_sha256={sha(AUDIT)}")


if __name__ == "__main__":
    main()

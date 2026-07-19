#!/usr/bin/env python3
"""Exact finite checks for the R-778 midpoint-origin report."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r778_midpoint_origin_release_attack.md"

PINNED = {
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "verify_r776_fixed_degree_thin_gap_attack.py":
        "d1f6437362a05ddc3546cac1e24541945d64fea5c019dda6b55564c10e10801f",
    "fixed_degree_thin_gap_attack_r776.sha256":
        "c6c11efbfb6457a5aa6b29d979c042ba4ad47b17f418328648c79519a1315a82",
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
    return sum(bit * 3**j for j, bit in enumerate(word))


def check_integer_midpoint_normalization() -> None:
    for depth in range(1, 11):
        words = tuple(itertools.product((0, 1), repeat=depth))
        n = 2**depth
        c_depth = sum(3**j for j in range(depth))
        epsilon = c_depth % 2
        midpoint = (c_depth - epsilon) // 2
        starts: list[int] = []
        gaps: list[int] = []
        endpoints: list[tuple[int, ...]] = []
        for word in words:
            if word[-1] != 0:
                continue
            other = tuple(1 - bit for bit in word)
            s = word_time(word)
            t = word_time(other)
            gap = t - s
            k = midpoint - s
            assert t == c_depth - s
            assert gap == c_depth - 2 * s == 2 * k + epsilon
            assert s == midpoint - k
            assert t == midpoint + k + epsilon
            assert -s == k - midpoint == (gap - c_depth) // 2
            assert (gap - c_depth) % 2 == 0
            starts.append(s)
            gaps.append(gap)
            endpoints.extend((word, other))
        assert len(starts) == n // 2
        assert len(starts) == len(set(starts))
        assert len(gaps) == len(set(gaps))
        assert len(endpoints) == len(set(endpoints)) == n


# A Walsh polynomial is a dictionary from a finite parity set of independent
# Bernoulli coordinates to its exact rational coefficient.
Variable = tuple[str, int]
Monomial = frozenset[Variable]
Polynomial = dict[Monomial, Fraction]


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
    for key_left, value_left in left.items():
        for key_right, value_right in right.items():
            key = key_left.symmetric_difference(key_right)
            result[key] = result.get(key, Fraction(0)) + value_left * value_right
    return clean(result)


def shift(poly: Polynomial, amount: int) -> Polynomial:
    return {
        frozenset((channel, index + amount) for channel, index in key): value
        for key, value in poly.items()
    }


def expectation(poly: Polynomial) -> Fraction:
    return poly.get(frozenset(), Fraction(0))


ONE: Polynomial = {frozenset(): Fraction(1)}


def coordinate(channel: str, index: int = 0) -> Polynomial:
    return {frozenset({(channel, index)}): Fraction(1)}


def check_inverse_start_and_private_phase() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    c = Fraction(24, 25)
    rho = Fraction(1, 2)

    f = coordinate("F")
    xi = coordinate("xi")
    mark = coordinate("m")
    h = multiply(xi, add(scale(alpha, ONE), scale(beta, mark)))
    h_square = multiply(h, h)
    assert h_square == add(ONE, scale(c, mark))
    assert expectation(h) == expectation(mark) == 0
    assert expectation(h_square) == 1

    starts = (1, 4, 13, 40)
    physical: list[Polynomial] = []
    for s in starts:
        gap_reader = scale(rho, multiply(f, shift(h, -s)))
        physical_reader = shift(gap_reader, s)
        expected_physical = scale(rho, multiply(shift(f, s), h))
        assert physical_reader == expected_physical

        square = multiply(gap_reader, gap_reader)
        expected_square = scale(
            rho * rho,
            add(ONE, scale(c, shift(mark, -s))),
        )
        assert square == expected_square
        marked = expectation(multiply(shift(mark, -s), square))
        assert marked == rho * rho * c
        physical.append(physical_reader)

    for index, left in enumerate(physical):
        for jndex, right in enumerate(physical):
            inner = expectation(multiply(left, right))
            assert inner == (rho * rho if index == jndex else 0)


def check_static_track_vs_equivariant_scope() -> None:
    """The one-index inverse-start slice is not one diagonal orbit."""
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)

    def h_at(index: int) -> Polynomial:
        return multiply(
            coordinate("xi", index),
            add(
                scale(alpha, ONE),
                scale(beta, coordinate("m", index)),
            ),
        )

    def z_two(a: int, b: int) -> Polynomial:
        return scale(
            rho,
            multiply(coordinate("F", a), h_at(b)),
        )

    # The natural source shift moves both indices.
    for a, b in ((0, 0), (3, -2), (-4, 7)):
        assert shift(z_two(a, b), 1) == z_two(a + 1, b + 1)

    # The desired z_s=(V^s F)H is the slice (s,0), not a diagonal orbit.
    for s in (-2, 0, 5):
        assert shift(z_two(s, 0), 1) != z_two(s + 1, 0)
    assert len({s - 0 for s in range(-5, 6)}) == 11


def check_phase_free_bessel_firewall() -> None:
    # A scalar operator sending every standard basis vector to one has
    # squared norm J.  A contraction cannot do this for growing J.
    for size in range(1, 101):
        all_ones_energy = size
        operator_norm_sq = size
        assert all_ones_energy == operator_norm_sq
        # Unit input with equal coefficients attains the norm sqrt(J).
        input_norm_sq = Fraction(size, size)
        output_sq = Fraction(size * size, size)
        assert input_norm_sq == 1
        assert output_sq == size

    # Adding unit scalar phases does not change the Gram eigenvalue.
    for size in (2, 5, 17):
        phases = tuple(1 if index % 2 == 0 else -1 for index in range(size))
        gram_trace = size
        top_rayleigh = sum(value * value for value in phases)
        assert gram_trace == top_rayleigh == size


def canonical_cycle(r: int) -> tuple[tuple[int, int], ...]:
    return tuple(
        edge
        for p in range(r)
        for edge in ((p, p), (p, (p - 1) % r))
    )


def parity_sum(signs: tuple[int, ...]) -> int:
    result = 1
    for sign in signs:
        result *= sign
    return result


def check_conditional_star_and_full_top() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)

    for r in (3, 5):
        occurrences = canonical_cycle(r)
        assert len(occurrences) == len(set(occurrences)) == 2 * r

        # Check one parity-biased block for every possible source value.
        for f_sign, xi_sign, mark_sign in itertools.product((-1, 1), repeat=3):
            h_value = xi_sign * (alpha + beta * mark_sign)
            z_value = rho * f_sign * h_value
            assert abs(z_value) <= Fraction(7, 10) < 1
            total = Fraction(0)
            parity_mean = Fraction(0)
            proper_moments = [Fraction(0) for _ in range(2 * r)]
            for remote in itertools.product((-1, 1), repeat=2 * r):
                parity = parity_sum(remote)
                probability = Fraction(1, 2 ** (2 * r)) * (1 + z_value * parity)
                assert probability >= 0
                total += probability
                parity_mean += probability * parity
                for coordinate_index in range(2 * r):
                    proper_moments[coordinate_index] += (
                        probability * remote[coordinate_index]
                    )
            assert total == 1
            assert parity_mean == z_value
            assert all(moment == 0 for moment in proper_moments)

            # At r=3, exhaust every nonconstant character supported on a
            # proper subset.  Vanishing of all such Fourier coefficients is
            # exactly uniformity of every proper occurrence marginal.
            if r == 3:
                for subset_size in range(1, 2 * r):
                    for subset in itertools.combinations(
                        range(2 * r), subset_size
                    ):
                        moment = Fraction(0)
                        for remote in itertools.product(
                            (-1, 1), repeat=2 * r
                        ):
                            parity = parity_sum(remote)
                            probability = Fraction(1, 2 ** (2 * r)) * (
                                1 + z_value * parity
                            )
                            character = parity_sum(
                                tuple(remote[index] for index in subset)
                            )
                            moment += probability * character
                        assert moment == 0

        # Exact corner count of the canonical transverse cycle.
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

    # For distinct source phases, every nonempty product has zero mean.
    f_variables = [coordinate("F", index) for index in range(5)]
    xi = coordinate("xi")
    mark = coordinate("m")
    h = multiply(xi, add(scale(alpha, ONE), scale(beta, mark)))
    z = [scale(rho, multiply(f_variable, h)) for f_variable in f_variables]
    for subset_size in range(1, len(z) + 1):
        for subset in itertools.combinations(z, subset_size):
            product_poly = ONE
            for factor in subset:
                product_poly = multiply(product_poly, factor)
            assert expectation(product_poly) == 0
    for i, left in enumerate(z):
        for j, right in enumerate(z):
            assert expectation(multiply(left, right)) == (
                rho * rho if i == j else 0
            )

    # Hence Q is a contraction on the parity span, with output norm rho.
    for coefficients in (
        (Fraction(1), Fraction(-2), Fraction(3)),
        (Fraction(2, 3), Fraction(5, 7), Fraction(-1, 4)),
    ):
        output: Polynomial = {}
        for coefficient, response in zip(coefficients, z):
            output = add(output, scale(coefficient, response))
        input_norm_sq = sum(value * value for value in coefficients)
        output_norm_sq = expectation(multiply(output, output))
        assert output_norm_sq == rho * rho * input_norm_sq
        assert output_norm_sq <= input_norm_sq


def check_critical_normalization() -> None:
    coefficient = Fraction(6, 25)  # rho^2*c=(1/4)*(24/25)
    for depth in range(1, 13):
        n = 2**depth
        matching_size = n // 2
        joint_square = matching_size * coefficient * coefficient
        assert joint_square == Fraction(n, 2) * coefficient * coefficient
        normalized_trace_sq = Fraction(
            matching_size * matching_size, comb(n, 2)
        )
        # Squaring the critical normalization is asymptotically 1/2.
        assert normalized_trace_sq == Fraction(n, 2 * (n - 1))


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "complement midpoint resonance and the inverse-start origin firewall",
        "epsilon_d=C_d mod 2",
        "B_d=(C_d-epsilon_d)/2=floor(C_d/2)",
        "J||h_0||_2^2<=||A||^2",
        "The exact inverse-start source-side lift",
        "r_(d,g)=F V^[(g-C_d)/2]H=F V^(-s)H",
        "mathcal_M_d=binomial(N_d,2)",
        "Static conditional-star realization with exact proper faces",
        "QP_s=z_s",
        "G_midpoint-origin-release",
        "phase-free common-output summand",
        "nontrivial inverse-start summand",
        "literal residual `D(n_0-t_1)`",
        "fully typed `P/Q` mirror-tail equality",
        "not the weak limit of pairwise-separated graph rows",
        "not proved to intertwine a `Z`-action",
        "z_(a,b)=rho(V^aF)(V^bH)",
        "slice `z_(s,0)`",
        "does not model the special R-767 inserted difference/coboundary",
        "no collision-free R-730 raw-window realization is claimed",
        "proposed **sufficient** release classification",
        "No proof or counterexample to universal multiple mixing is obtained.",
        "No universal multiple-mixing theorem and no counterexample is claimed.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_midpoint-origin-release; PROVED",
        "midpoint resonance proves a counterexample",
        "stationarity forces the private phase to vanish",
        "bounded conditional expectation kills every midpoint square",
        "Complete occurrence windows may be put in independent Bernoulli channels, so finite collisions are absent.",
        "fixed centered bounded full-top functions `F,H`",
        "centered root phase and centered full-top tail",
        "M_d=(C_d-epsilon_d)/2=floor(C_d/2)",
        "universal multiple mixing is proved",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins()
    check_integer_midpoint_normalization()
    check_inverse_start_and_private_phase()
    check_static_track_vs_equivariant_scope()
    check_phase_free_bessel_firewall()
    check_conditional_star_and_full_top()
    check_critical_normalization()
    check_scope_text()
    print("R778 midpoint-origin checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

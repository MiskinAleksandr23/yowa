#!/usr/bin/env python3
"""Finite exact checks for R-819.

The checker verifies the admissible bounded-tensor scope, the centered top
channel, the S3 reroot exponent ledger, all-separated crossed selectors,
the iid noisy-parity conditional kernel and its strict Gram
defect, an exact finite-group intertwining/spectral-domination shadow, the
attained deterministic-parity boundary, and the synchronized Koopman-cycle
versus crossed-index firewall.

It does not prove that a weakly mixing literal graph cluster is product,
universal weak mixing of graph clusters, threefold or multiple mixing, norm
attainment, a PID impossibility theorem, or a graph-origin counterexample.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product, permutations
from pathlib import Path
import cmath
import hashlib
from math import pi


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r819_minimal_threefold_graph_origin_attack.md"

PINNED = {
    "r813_finite_color_cluster_ergodicity_direct_attack.md":
        "514c42ffc007d4ba8cb5f93ed350b30ff52eb91cf12e8cd4f438c4fc7926b530",
    "r812_physical_replica_invariant_secret_unification_attack.md":
        "09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41",
    "r809_finite_root_graph_origin_spectral_attack.md":
        "b06da9801397978e4270244278fa7acb0dc4f61c8b860658bf627b00bb6212fc",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
    "block_reduction_to_triple_r233.md":
        "f590284cbd7062ef866d24d4f8cde5581a0676e5c51cc616c1fdcfb9395351a0",
    "slow_selector_spectrum.md":
        "2319505ec9ac857f1612a50249e0d8bf90c6eeac4046a71c2ecec0ad93e94b5f",
    "singular_secret_decoder.md":
        "41d7843f5ac56cd39d1d1312c8fef34df090229a010a3175ee6ddc4a87a49aa3",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sub(left: tuple[int, int], right: tuple[int, int]) -> tuple[int, int]:
    return left[0] - right[0], left[1] - right[1]


def check_s3_reroot_ledger() -> None:
    # Coefficient pairs denote m*a+n*b.  Every coordinate permutation,
    # normalized at its first role, preserves the complete signed-difference
    # catalogue of the original row (0,a,b).
    row = ((0, 0), (1, 0), (0, 1))
    signed_differences = {
        sub(row[left], row[right])
        for left in range(3) for right in range(3)
    }
    normalized_rows = set()
    for order in permutations(range(3)):
        permuted = tuple(row[index] for index in order)
        normalized = tuple(sub(value, permuted[0]) for value in permuted)
        normalized_rows.add(normalized)
        assert normalized[0] == (0, 0)
        assert {
            sub(normalized[left], normalized[right])
            for left in range(3) for right in range(3)
        } == signed_differences
    assert len(normalized_rows) == 6

    assert ((0, 0), (-1, 1), (-1, 0)) in normalized_rows
    assert ((0, 0), (0, -1), (1, -1)) in normalized_rows


def graph_times(index: int) -> tuple[int, int]:
    # A concrete separated catalogue used only to check the arithmetic of a
    # same-row/crossed-row diagonal selector.
    scale = 10 ** (2 * index)
    return scale, 2 * scale


def check_all_separated_crossed_selector() -> None:
    for index in range(1, 6):
        late = index + 1
        a_j, b_j = graph_times(index)
        a_k, b_k = graph_times(late)
        times = (a_j, b_j, a_k, b_k)
        assert min(abs(left - right)
                   for left, right in combinations(times, 2)) >= index
        assert min(abs(value) for value in times) >= index


def sign_processes(time_count: int):
    return tuple(product((-1, 1), repeat=time_count))


def noisy_states(time_count: int, rho: Fraction):
    processes = sign_processes(time_count)
    states = []
    for x in processes:
        for a in processes:
            for b in processes:
                weight = Fraction(1)
                for time in range(time_count):
                    weight *= (Fraction(1) + rho * x[time] * a[time] * b[time]) / 8
                if weight:
                    states.append((x, a, b, weight))
    assert sum(weight for _, _, _, weight in states) == 1
    return tuple(states)


def subsets(size: int):
    universe = tuple(range(size))
    return tuple(
        frozenset(choice)
        for count in range(size + 1)
        for choice in combinations(universe, count)
    )


def walsh(process_value: tuple[int, ...], support: frozenset[int]) -> int:
    answer = 1
    for index in support:
        answer *= process_value[index]
    return answer


def conditional_ab_given_x(time_count: int, rho: Fraction, e, f):
    states = noisy_states(time_count, rho)
    numerator = defaultdict(Fraction)
    denominator = defaultdict(Fraction)
    for x, a, b, weight in states:
        numerator[x] += weight * walsh(a, e) * walsh(b, f)
        denominator[x] += weight
    return {
        x: numerator[x] / denominator[x]
        for x in denominator
    }


def check_noisy_parity_kernel_and_faces() -> None:
    time_count = 3
    rho = Fraction(1, 2)
    states = noisy_states(time_count, rho)
    processes = sign_processes(time_count)
    uniform_pair_mass = Fraction(1, 2 ** (2 * time_count))

    for pair_indices in ((0, 1), (0, 2), (1, 2)):
        marginal = defaultdict(Fraction)
        for x, a, b, weight in states:
            coordinates = (x, a, b)
            key = tuple(coordinates[index] for index in pair_indices)
            marginal[key] += weight
        assert len(marginal) == len(processes) ** 2
        assert set(marginal.values()) == {uniform_pair_mass}

    top_moment = sum(weight * x[0] * a[0] * b[0]
                     for x, a, b, weight in states)
    assert top_moment == rho != 0

    all_subsets = subsets(time_count)
    for e in all_subsets:
        for f in all_subsets:
            conditional = conditional_ab_given_x(time_count, rho, e, f)
            for x, value in conditional.items():
                expected = rho ** len(e) * walsh(x, e) if e == f else 0
                assert value == expected, (e, f, x, value, expected)

    # The centered top basis consists of (E,F) with E,F nonempty.  The
    # matched singular values are rho^|E| and all unmatched vectors are
    # killed, so the exact norm is rho and K*K has a strict defect.
    singular_values = []
    for e in all_subsets:
        for f in all_subsets:
            if not e or not f:
                continue
            singular_values.append(rho ** len(e) if e == f else Fraction(0))
    assert max(singular_values) == rho < 1

    coefficients = {
        (frozenset({0}), frozenset({0})): Fraction(2),
        (frozenset({1}), frozenset({1})): Fraction(-1),
        (frozenset({0}), frozenset({2})): Fraction(3),
        (frozenset({0, 1}), frozenset({0, 1})): Fraction(1),
    }
    same_gram = sum(value * value for value in coefficients.values())
    crossed_gram = sum(
        value * value * (rho ** (2 * len(e)) if e == f else 0)
        for (e, f), value in coefficients.items()
    )
    defect = same_gram - crossed_gram
    assert same_gram == 15
    assert crossed_gram == Fraction(21, 16)
    assert defect == Fraction(219, 16) > 0


def shift_set(support: frozenset[int], amount: int, size: int):
    return frozenset((index + amount) % size for index in support)


def shift_single(vector, amount: int, size: int):
    result = defaultdict(complex)
    for support, coefficient in vector.items():
        result[shift_set(support, amount, size)] += coefficient
    return dict(result)


def shift_pair(vector, amount: int, size: int):
    result = defaultdict(complex)
    for (left, right), coefficient in vector.items():
        result[(shift_set(left, amount, size),
                shift_set(right, amount, size))] += coefficient
    return dict(result)


def kernel(vector, rho: float):
    result = defaultdict(complex)
    for (left, right), coefficient in vector.items():
        if left == right:
            result[left] += coefficient * rho ** len(left)
    return dict(result)


def add_scaled(target, source, scale: complex) -> None:
    for key, value in source.items():
        target[key] += scale * value


def fourier_projection(vector, frequency: int, size: int, shift):
    projected = defaultdict(complex)
    for amount in range(size):
        phase = cmath.exp(-2j * pi * frequency * amount / size) / size
        add_scaled(projected, shift(vector, amount, size), phase)
    return dict(projected)


def norm_squared(vector) -> float:
    return sum(abs(value) ** 2 for value in vector.values())


def dictionaries_close(left, right, tolerance: float = 1e-10) -> bool:
    keys = set(left) | set(right)
    return all(abs(left.get(key, 0) - right.get(key, 0)) < tolerance
               for key in keys)


def check_intertwining_and_spectral_domination_shadow() -> None:
    size = 5
    rho = 0.5
    pair_vector = {
        (frozenset({0}), frozenset({0})): 2.0,
        (frozenset({1}), frozenset({1})): -0.75,
        (frozenset({0}), frozenset({2})): 1.25,
        (frozenset({0, 2}), frozenset({0, 2})): 0.5j,
    }

    for amount in range(size):
        left = kernel(shift_pair(pair_vector, amount, size), rho)
        right = shift_single(kernel(pair_vector, rho), amount, size)
        assert dictionaries_close(left, right)

    output = kernel(pair_vector, rho)
    input_total = 0.0
    output_total = 0.0
    strict_somewhere = False
    for frequency in range(size):
        input_projection = fourier_projection(
            pair_vector, frequency, size,
            lambda vector, amount, modulus: shift_pair(vector, amount, modulus),
        )
        output_projection = fourier_projection(
            output, frequency, size,
            lambda vector, amount, modulus: shift_single(vector, amount, modulus),
        )
        input_energy = norm_squared(input_projection)
        output_energy = norm_squared(output_projection)
        assert output_energy <= input_energy + 1e-10
        strict_somewhere |= output_energy + 1e-8 < input_energy
        input_total += input_energy
        output_total += output_energy
    assert strict_somewhere
    assert abs(input_total - norm_squared(pair_vector)) < 1e-9
    assert abs(output_total - norm_squared(output)) < 1e-9

    # For a simple tensor, tensor spectral mass is the cyclic convolution of
    # the two factor spectral masses.
    g = {frozenset({0}): 1.0, frozenset({0, 1}): -0.4j}
    h = {frozenset({2}): 0.7, frozenset({1, 3}): 1.1}
    tensor = {
        (left, right): left_coefficient * right_coefficient
        for left, left_coefficient in g.items()
        for right, right_coefficient in h.items()
    }
    spectrum_g = []
    spectrum_h = []
    spectrum_tensor = []
    for frequency in range(size):
        spectrum_g.append(norm_squared(fourier_projection(
            g, frequency, size,
            lambda vector, amount, modulus: shift_single(vector, amount, modulus))))
        spectrum_h.append(norm_squared(fourier_projection(
            h, frequency, size,
            lambda vector, amount, modulus: shift_single(vector, amount, modulus))))
        spectrum_tensor.append(norm_squared(fourier_projection(
            tensor, frequency, size,
            lambda vector, amount, modulus: shift_pair(vector, amount, modulus))))
    convolution = [
        sum(spectrum_g[index] * spectrum_h[(frequency - index) % size]
            for index in range(size))
        for frequency in range(size)
    ]
    assert all(abs(left - right) < 1e-9
               for left, right in zip(spectrum_tensor, convolution))


def check_attained_deterministic_boundary() -> None:
    # rho=1 is the equality boundary: x*a*b=1 almost surely, so A_0 B_0
    # is recovered exactly as X_0 while every pair marginal stays uniform.
    time_count = 2
    states = noisy_states(time_count, Fraction(1))
    for x, a, b, weight in states:
        if weight:
            assert a[0] * b[0] == x[0]

    pair_marginal = defaultdict(Fraction)
    for x, a, _b, weight in states:
        pair_marginal[(x, a)] += weight
    assert len(set(pair_marginal.values())) == 1
    assert len(pair_marginal) == 2 ** (2 * time_count)

    input_norm = sum(weight * (a[0] * b[0]) ** 2
                     for _x, a, b, weight in states)
    output_norm = sum(weight * x[0] ** 2 for x, _a, _b, weight in states)
    decoder_error = sum(weight * (a[0] * b[0] - x[0]) ** 2
                        for x, a, b, weight in states)
    assert input_norm == output_norm == 1
    assert decoder_error == 0


def shift_vector(vector: dict[int, complex], amount: int):
    return {index + amount: coefficient for index, coefficient in vector.items()}


def inner(left: dict[int, complex], right: dict[int, complex]) -> complex:
    return sum(coefficient.conjugate() * right.get(index, 0)
               for index, coefficient in left.items())


def check_synchronized_cycle_firewall() -> None:
    test_vectors = (
        ({0: 1.0, 2: -0.5}, {1: 0.7, 3: 1j}),
        ({-1: 2.0, 4: 0.25}, {-1: -1.0, 4: 3.0}),
    )
    for index in (10, 20, 40):
        a = index
        b = 3 * index
        exponents = (a, b - a, -b)
        assert sum(exponents) == 0
        for left, right in test_vectors:
            # Each individual large shift has zero matrix coefficient on
            # these fixed finite supports, while the synchronized product is
            # the identity and retains the original coefficient.
            assert all(abs(inner(left, shift_vector(right, exponent))) < 1e-12
                       for exponent in exponents)
            synchronized = shift_vector(right, sum(exponents))
            assert inner(left, synchronized) == inner(left, right)

        # Cross indices j,k,l=(n,2n,4n) give total exponent -7n, which
        # escapes and hence has zero fixed-support coefficient.
        crossed_exponent = index + 2 * (2 * index) - 3 * (4 * index)
        assert crossed_exponent == -7 * index
        for left, right in test_vectors:
            assert abs(inner(left, shift_vector(right, crossed_exponent))) < 1e-12


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "**EXACT REDUCTION / OPEN.**",
        "This report does **not** prove that",
        "A=L-infinity(mu) intersect L2(mu)",
        "K_0=K|_(H tensor H):H tensor H ->H",
        "A_0=K_0 K_0*",
        "G_minimal-threefold-same-sequence-relative-square-release",
        "same-row relative square is the identity",
        "triangular crossed Gram limit is",
        "sigma_(K v) <= sigma_v^(U tensor U)",
        "v(y,z)=K v(x)",
        "ambient-joining firewall, **not** a graph-origin counterexample",
        "weakly-mixing cluster:      same-sequence release",
        "**Not proved here**",
        "A graph-origin counterexample.",
    )
    for needle in required:
        assert needle in text, needle


def main() -> None:
    check_pins()
    check_s3_reroot_ledger()
    check_all_separated_crossed_selector()
    check_noisy_parity_kernel_and_faces()
    check_intertwining_and_spectral_domination_shadow()
    check_attained_deterministic_boundary()
    check_synchronized_cycle_firewall()
    check_report_scope()
    print("R-819 minimal threefold graph-origin checks: PASS")


if __name__ == "__main__":
    main()

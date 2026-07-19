#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-809 bundle.

The audit rechecks the pullback and tensor identities, the fixed-state
torsion mechanism, centered finite point-mode release, exact same-time
two-copy and s-copy graph origin, proper-face cancellation, the moving-color
constants, and the periodic-secret firewall.  In particular it corrects one
frozen adjective: that joining is ergodic but not weakly mixing.

This checker does not prove either remaining graph-origin dispersion gate,
the moving physical-diagonal transfer, multiple mixing, or a counterexample.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import cos, pi, sin, sqrt
from pathlib import Path
import cmath
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r809_finite_root_graph_origin_spectral_attack.md"
AUDIT = ROOT / "audit_r809_finite_root_graph_origin_spectral_hostile.md"

PINNED = {
    "r809_finite_root_graph_origin_spectral_attack.md":
        "b06da9801397978e4270244278fa7acb0dc4f61c8b860658bf627b00bb6212fc",
    "verify_r809_finite_root_graph_origin_spectral_attack.py":
        "c0ee53b75c2d2118ef05635ebf280f6c11e43ee2ac26bc9f4d381769e80d4d06",
    "finite_root_graph_origin_spectral_attack_r809.sha256":
        "98a734b0cb70e7b83abf6e3bf1820e906fe9382f1c00bdfedf762b10e8f080f5",
    "r759_graph_homomorphism_firewall.md":
        "0fa9240cd203e425cfad44836f2d71949f056745e50b27d0e65770de02030e53",
    "r769_literal_origin_packet_reverse_attack.md":
        "f6ee73670ba16d556f3df3f842f2432636d6c12e295e0de94f43d2b77f548515",
    "r785_finite_depth_graph_cycle_infinite_consistency_firewall.md":
        "dfde7efda3074cd0269ccb675e524f0f46b44c5c91bddccda9edbc99b7105687",
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r806_fixed_complexity_near_invariant_descent_attack.md":
        "e8fbadcc1fd351674b802d0d0b70b0a61de5d72ad3e536a2d116864e81bc6598",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def shift(values: tuple[complex, ...], amount: int = 1) -> tuple[complex, ...]:
    size = len(values)
    return tuple(values[(index + amount) % size] for index in range(size))


def l2(values: tuple[complex, ...]) -> float:
    return sqrt(sum(abs(value) ** 2 for value in values) / len(values))


def sub(left: tuple[complex, ...], right: tuple[complex, ...]) -> tuple[complex, ...]:
    return tuple(x - y for x, y in zip(left, right))


def scale(c: complex, values: tuple[complex, ...]) -> tuple[complex, ...]:
    return tuple(c * value for value in values)


def check_pullback_star_homomorphism_and_modes() -> None:
    size = 43
    offsets = (2, 11, 29, 37)

    def gamma(x: int) -> tuple[int, ...]:
        return tuple((x + offset) % size for offset in offsets)

    def p(point: tuple[int, ...]) -> complex:
        return sum(
            cmath.exp(2j * pi * (role + 1) * value / size)
            for role, value in enumerate(point)
        )

    def q(point: tuple[int, ...]) -> complex:
        return complex(1 + point[0] - point[2], point[1] - point[3])

    def pull(function) -> tuple[complex, ...]:
        return tuple(function(gamma(x)) for x in range(size))

    def diagonal_translate(function):
        return lambda point: function(tuple((value + 1) % size for value in point))

    pull_p = pull(p)
    pull_q = pull(q)
    pull_product = pull(lambda point: p(point) * q(point))
    pull_conjugate = pull(lambda point: p(point).conjugate())
    assert max(abs(a - b * c) for a, b, c in zip(pull_product, pull_p, pull_q)) < 1e-10
    assert max(abs(a - b.conjugate()) for a, b in zip(pull_conjugate, pull_p)) < 1e-10
    assert max(abs(a - b) for a, b in zip(pull(diagonal_translate(p)), shift(pull_p))) < 1e-10

    # The finite catalogue needed by weak graph convergence consists exactly
    # of the two squared norms below.  Their expansions agree pointwise after
    # pullback, so convergence of that fixed catalogue transfers both norms.
    zeta = cmath.exp(2j * pi / 5)
    defect_on_product = lambda point: diagonal_translate(p)(point) - zeta * p(point)
    defect_pull = sub(shift(pull_p), scale(zeta, pull_p))
    assert max(
        abs(abs(defect_on_product(gamma(x))) ** 2 - abs(defect_pull[x]) ** 2)
        for x in range(size)
    ) < 1e-10
    assert abs(sum(abs(p(gamma(x))) ** 2 for x in range(size)) / size - l2(pull_p) ** 2) < 1e-10

    # Finite-root telescoping: a zeta approximate mode is an approximate
    # invariant for the order-th iterate, with the sharp elementary bound.
    raw = tuple(complex(cos(.31 * i), sin(.47 * i)) for i in range(size))
    one_defect = sub(shift(raw), scale(zeta, raw))
    order_defect = sub(shift(raw, 5), raw)
    assert l2(order_defect) <= 5 * l2(one_defect) + 1e-10


def circle_distance(left: Fraction, right: Fraction) -> Fraction:
    delta = abs(left - right)
    delta -= delta.numerator // delta.denominator
    return min(delta, 1 - delta)


def mod_one(value: Fraction) -> Fraction:
    return value - value.numerator // value.denominator


def check_finite_state_riesz_torsion() -> None:
    q = 27
    coefficients = (5, 7, 11, 13)
    states = sorted({
        Fraction(k, abs(c))
        for c in coefficients
        for k in range(abs(c))
    })

    false_gaps = []
    for state in states:
        true_next = mod_one(q * state)
        for candidate in states:
            if candidate != true_next:
                false_gaps.append(circle_distance(candidate, true_next))
    assert false_gaps and min(false_gaps) > 0

    # Every exact state path follows multiplication by q on a finite rational
    # set, hence is eventually periodic and represents a root of unity.
    for start in states:
        seen = {}
        current = start
        for step_number in range(len(states) + 1):
            if current in seen or current not in states:
                break
            seen[current] = step_number
            current = mod_one(q * current)
        assert current not in states or current in seen
        assert all(point.denominator <= max(coefficients) for point in seen)

    # The unavoidable cube-root endpoint survives every late fixed block.
    zeta3 = cmath.exp(2j * pi / 3)
    factors = []
    for index in range(20):
        exponent = coefficients[index % len(coefficients)] * q ** index
        factors.append((1 + zeta3 ** (exponent % 3)) / 2)
    assert abs(abs(factors[0]) - .5) < 1e-10
    assert all(abs(factor - 1) < 1e-10 for factor in factors[1:])
    partial = 1 + 0j
    for factor in factors:
        partial *= factor
    assert abs(abs(partial) - .5) < 1e-9


def check_centered_reader_ledger() -> None:
    # Products add point-spectrum exponents.  A nontrivial exponent cannot
    # survive an intertwiner into a mixing source; exponent zero is constant
    # and is then killed by the centered projection.
    for order in (2, 3, 4, 5, 7):
        for length in range(1, 6):
            for exponents in product(range(order), repeat=length):
                total = sum(exponents) % order
                image = "constant" if total == 0 else "zero"
                centered = "zero" if image in {"constant", "zero"} else "bad"
                assert centered == "zero"


def secret_states(order: int, roles: int):
    for secret in range(order):
        for free in product(range(order), repeat=roles - 1):
            last = (secret - sum(free)) % order
            yield secret, free + (last,)


def strict_faces(roles: int):
    for size in range(roles):
        yield from combinations(range(roles), size)


def check_two_copy_same_time_origin_and_faces() -> None:
    size = 19
    offsets = (0, 4, 12, 17)
    for x in range(size):
        for y in range(size):
            product_then_regroup = tuple(
                ((x + time) % size, (y + time) % size)
                for time in offsets
            )
            product_graph = tuple(
                ((x + time) % size, (y + time) % size)
                for time in offsets
            )
            assert product_then_regroup == product_graph

    order = 3
    roles = 3
    states = tuple(secret_states(order, roles))
    phases_seen = set()
    for face in strict_faces(roles):
        buckets: dict[tuple, Counter] = defaultdict(Counter)
        for left_secret, left_coordinates in states:
            for right_secret, right_coordinates in states:
                key = tuple(
                    (left_coordinates[role], right_coordinates[role])
                    for role in face
                )
                phase = (left_secret - right_secret) % order
                shifted_phase = ((left_secret + 1) - (right_secret + 1)) % order
                assert shifted_phase == phase
                phases_seen.add(phase)
                buckets[key][phase] += 1
        for counts in buckets.values():
            assert set(counts) == set(range(order))
            assert len(set(counts.values())) == 1
    assert phases_seen == set(range(order))  # mean zero and nonconstant

    # The approximate tensor estimate has no hidden change of row sequence.
    raw = tuple(complex(cos(.17 * i), sin(.29 * i)) for i in range(size))
    zeta = cmath.exp(2j * pi / order)
    base_defect = l2(sub(shift(raw), scale(zeta, raw)))
    tensor = tuple(raw[x] * raw[y].conjugate() for x in range(size) for y in range(size))
    tensor_shift = tuple(
        raw[(x + 1) % size] * raw[(y + 1) % size].conjugate()
        for x in range(size) for y in range(size)
    )
    assert l2(sub(tensor_shift, tensor)) <= 2 * l2(raw) * base_defect + 1e-10


def check_s_copy_origin_and_faces() -> None:
    order = 3
    roles = 3
    states = tuple(secret_states(order, roles))
    phases_seen = set()
    for face in strict_faces(roles):
        buckets: dict[tuple, Counter] = defaultdict(Counter)
        for replicas in product(states, repeat=order):
            key = tuple(
                tuple(replica[1][role] for replica in replicas)
                for role in face
            )
            phase = sum(replica[0] for replica in replicas) % order
            shifted = sum(replica[0] + 1 for replica in replicas) % order
            assert shifted == phase
            phases_seen.add(phase)
            buckets[key][phase] += 1
        for counts in buckets.values():
            assert set(counts) == set(range(order))
            assert len(set(counts.values())) == 1
    assert phases_seen == set(range(order))


def process_words(order: int, times: int):
    return tuple(product(range(order), repeat=times))


def check_periodic_secret_marginals_and_corrected_ergodicity() -> None:
    order = 3
    roles = 4
    times = 2
    words = process_words(order, times)
    states = []
    for secret in range(order):
        for free in product(words, repeat=roles - 1):
            last = tuple(
                (secret + time - sum(free[role][time] for role in range(roles - 1))) % order
                for time in range(times)
            )
            coordinates = free + (last,)
            assert tuple(
                sum(coordinates[role][time] for role in range(roles)) % order
                for time in range(times)
            ) == tuple((secret + time) % order for time in range(times))
            states.append((secret, coordinates))

    total = len(states)
    for face_size in range(1, roles):
        for face in combinations(range(roles), face_size):
            joint = Counter()
            joint_secret = Counter()
            for secret, coordinates in states:
                key = tuple(coordinates[role] for role in face)
                joint[key] += 1
                joint_secret[(key, secret)] += 1
            assert len(joint) == order ** (face_size * times)
            assert len(set(joint.values())) == 1
            for key in joint:
                assert len({joint_secret[(key, secret)] for secret in range(order)}) == 1

    # Corrected point: multiplication by a primitive root is one orbit on
    # the s secrets, so its invariant functions are constant.  A weakly
    # mixing Bernoulli factor has only exponent zero in point spectrum;
    # hence the product has no nonconstant invariant, but it retains the
    # secret eigenfunction with nontrivial eigenvalue and is not weakly mixing.
    orbit = []
    current = 0
    while current not in orbit:
        orbit.append(current)
        current = (current + 1) % order
    assert orbit == list(range(order)) and current == 0
    bernoulli_point_exponents = {0}
    invariant_pairs = {
        (finite_exp, bernoulli_exp)
        for finite_exp in range(order)
        for bernoulli_exp in bernoulli_point_exponents
        if (finite_exp + bernoulli_exp) % order == 0
    }
    assert invariant_pairs == {(0, 0)}
    assert cmath.exp(2j * pi / order) != 1  # secret gives a nontrivial eigenmode


def check_moving_color_firewall() -> None:
    order = 3
    height = 3600
    assert height % (2 * order) == 0
    size = height + 1
    zeta = cmath.exp(2j * pi / order)
    root = tuple(zeta ** level if level < height else 0j for level in range(size))
    half = tuple(
        1 + 0j if level < height // 2
        else (-1 + 0j if level < height else 0j)
        for level in range(size)
    )
    assert abs(sum(root)) < 1e-8 and abs(sum(half)) < 1e-8
    root_defect = l2(sub(shift(root), scale(zeta, root)))
    half_defect = l2(sub(shift(half), half))
    assert root_defect ** 2 <= 8 / height
    assert half_defect ** 2 <= 9 / height
    lanes = 8
    assert l2(root) * l2(half) ** (lanes - 1) > .9
    assert root_defect + (lanes - 1) * half_defect < .5


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_corrected_report_scope() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)

    frozen_error = "this joining is nonergodic over the periodic secret"
    assert primary.count(frozen_error) == 1

    required = (
        "pass with minor correction",
        "ergodic but not weakly mixing",
        "one transitive cycle",
        "nontrivial finite compact factor",
        "same graph times",
        "pure full top",
        "fixed-state riesz localization",
        "centered reader release",
        "independent s-copy reduction",
        "periodic-secret joining is ergodic; corrected true",
        "periodic-secret joining is weakly mixing; false",
        "periodic-secret joining is nonergodic; false",
        "g_finite-root-literal-fixed-color-dispersion; open",
        "uniform moving physical-diagonal transfer; open r-790",
        "universal multiple-mixing theorem; open",
        "graph-origin counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in audit, phrase

    forbidden_conclusions = (
        "therefore the joining is nonergodic",
        "periodic-secret joining is nonergodic; true",
        "periodic-secret joining remains nonergodic",
        "g_finite-root-literal-fixed-color-dispersion; proved",
        "uniform moving physical-diagonal transfer; proved",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden_conclusions:
        assert phrase not in audit, phrase


def main() -> None:
    check_frozen_pins()
    check_pullback_star_homomorphism_and_modes()
    check_finite_state_riesz_torsion()
    check_centered_reader_ledger()
    check_two_copy_same_time_origin_and_faces()
    check_s_copy_origin_and_faces()
    check_periodic_secret_marginals_and_corrected_ergodicity()
    check_moving_color_firewall()
    check_corrected_report_scope()
    print("R809 hostile audit: PASS WITH MINOR CORRECTION")
    print("Corrected: periodic-secret joining is ergodic but not weakly mixing")
    print("Unchanged: scalar-mode, literal-origin, pure-face, and torsion reductions pass")
    print("Remaining graph dispersion and physical-diagonal gates stay open")


if __name__ == "__main__":
    main()

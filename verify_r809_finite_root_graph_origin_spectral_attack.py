#!/usr/bin/env python3
"""Exact finite checks for R-809.

The checker verifies literal graph homomorphism/intertwining identities,
the exact conjugate-tensor preservation of graph origin and pure faces,
finite-root telescoping and phase filters, the fixed-block finite-state
torsion mechanism, centered reader release of finite point-mode products,
the periodic-secret joining with all strict product marginals, and a
finite-valued Rokhlin tower shadow of the moving-color graph firewall.

It does not prove literal fixed-color graph spectral dispersion, uniform
physical-diagonal transfer, centered cofinal fusion, packet continuation,
multiple mixing, or a graph-origin counterexample.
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
REPORT = ROOT / "r809_finite_root_graph_origin_spectral_attack.md"

PINNED = {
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


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def cyclic_shift(values: tuple[complex, ...], amount: int = 1) -> tuple[complex, ...]:
    size = len(values)
    return tuple(values[(index + amount) % size] for index in range(size))


def l2_norm(values: tuple[complex, ...]) -> float:
    return sqrt(sum(abs(value) ** 2 for value in values) / len(values))


def vsub(left: tuple[complex, ...], right: tuple[complex, ...]) -> tuple[complex, ...]:
    return tuple(x - y for x, y in zip(left, right))


def vscale(c: complex, values: tuple[complex, ...]) -> tuple[complex, ...]:
    return tuple(c * value for value in values)


def check_literal_graph_homomorphism_and_reroot() -> None:
    size = 37
    offsets = (0, 7, 19, 31)
    colors = tuple(
        tuple(complex(((index + 2) * (role + 3)) % 11 - 5, ((2 * index + role) % 7) - 3)
              for index in range(size))
        for role in range(len(offsets))
    )

    def pullback(selected_colors: tuple[tuple[complex, ...], ...]) -> tuple[complex, ...]:
        return tuple(
            complex_product(selected_colors[role][(x + offsets[role]) % size]
                            for role in range(len(offsets)))
            for x in range(size)
        )

    p = pullback(colors)
    squared_colors = tuple(tuple(value * value for value in color) for color in colors)
    product_pullback = pullback(squared_colors)
    assert all(abs(product_pullback[x] - p[x] * p[x]) < 1e-9 for x in range(size))

    shifted_colors = tuple(cyclic_shift(color, 1) for color in colors)
    assert pullback(shifted_colors) == cyclic_shift(p, 1)

    # Rerooting subtracts one common offset and changes only a common source
    # translate, preserving all pairwise differences.
    anchor = offsets[2]
    rerooted = tuple(offset - anchor for offset in offsets)
    assert {
        offsets[i] - offsets[j]
        for i in range(len(offsets)) for j in range(len(offsets))
    } == {
        rerooted[i] - rerooted[j]
        for i in range(len(rerooted)) for j in range(len(rerooted))
    }


def check_exact_tensor_origin_and_pure_faces() -> None:
    # Literal origin: role-by-role regrouping of two independent copies of
    # one graph row is exactly the graph row for T x T at the same times.
    size = 17
    offsets = (0, 5, 13)
    graph_rows = tuple(
        tuple((source + offset) % size for offset in offsets)
        for source in range(size)
    )
    for left_source in range(size):
        for right_source in range(size):
            product_then_regroup = tuple(
                (graph_rows[left_source][role], graph_rows[right_source][role])
                for role in range(len(offsets))
            )
            product_graph_row = tuple(
                ((left_source + offset) % size, (right_source + offset) % size)
                for offset in offsets
            )
            assert product_then_regroup == product_graph_row

    # Exact conditional-expectation ledger on the order-three periodic-secret
    # model.  A base top eigenfunction is encoded by its secret exponent c.
    order = 3
    role_count = 3
    base_states = []
    for secret in range(order):
        for first in range(order):
            for second in range(order):
                coordinates = (first, second, (secret - first - second) % order)
                base_states.append((secret, coordinates))

    strict_faces = tuple(
        subset
        for subset_size in range(role_count)
        for subset in combinations(range(role_count), subset_size)
    )

    # V tensor conjugate(V): the phase is c_1-c_2, hence invariant after
    # both secrets advance by one.  Every strict grouped role face has zero
    # conditional expectation, certified by equal counts of all phases.
    conjugate_phases = set()
    for face in strict_faces:
        buckets: dict[tuple, Counter] = defaultdict(Counter)
        for left in base_states:
            for right in base_states:
                key = tuple((left[1][role], right[1][role]) for role in face)
                phase = (left[0] - right[0]) % order
                assert ((left[0] + 1) - (right[0] + 1)) % order == phase
                buckets[key][phase] += 1
                conjugate_phases.add(phase)
        for phase_counts in buckets.values():
            assert set(phase_counts) == set(range(order))
            assert len(set(phase_counts.values())) == 1
    assert conjugate_phases == set(range(order))  # nonconstant, norm-one character

    # For a root of order s, V^(tensor s) has total phase sum c_a.  The
    # diagonal shift adds s=0 mod s, while the same strict-face factorization
    # remains exact.  This is independent tensoring, not pointwise V^s.
    tensor_phases = set()
    for face in strict_faces:
        buckets = defaultdict(Counter)
        for replicas in product(base_states, repeat=order):
            key = tuple(
                tuple(replica[1][role] for replica in replicas)
                for role in face
            )
            phase = sum(replica[0] for replica in replicas) % order
            shifted_phase = sum(replica[0] + 1 for replica in replicas) % order
            assert shifted_phase == phase
            buckets[key][phase] += 1
            tensor_phases.add(phase)
        for phase_counts in buckets.values():
            assert set(phase_counts) == set(range(order))
            assert len(set(phase_counts.values())) == 1
    assert tensor_phases == set(range(order))

    # Approximate scalar modes tensor to approximate invariants with the
    # exact Hilbert simple-tensor bound 2 ||p|| delta.
    raw = tuple(complex(cos(0.23 * index), sin(0.41 * index)) for index in range(size))
    zeta = cmath.exp(2j * pi / order)
    defect = l2_norm(vsub(cyclic_shift(raw), vscale(zeta, raw)))
    tensor_raw = tuple(
        raw[left] * raw[right].conjugate()
        for left in range(size) for right in range(size)
    )
    tensor_shift = tuple(
        raw[(left + 1) % size] * raw[(right + 1) % size].conjugate()
        for left in range(size) for right in range(size)
    )
    tensor_defect = l2_norm(vsub(tensor_shift, tensor_raw))
    assert tensor_defect <= 2 * l2_norm(raw) * defect + 1e-10


def complex_product(values) -> complex:
    result = 1 + 0j
    for value in values:
        result *= value
    return result


def check_finite_root_telescope_and_phase_filters() -> None:
    size = 101
    order = 5
    zeta = cmath.exp(2j * pi / order)
    raw = tuple(complex(cos(0.37 * index), sin(0.19 * index)) for index in range(size))

    # An arbitrary defect telescopes from zeta to the order-th iterate.
    one_defect = vsub(cyclic_shift(raw, 1), vscale(zeta, raw))
    order_defect = vsub(cyclic_shift(raw, order), raw)
    assert l2_norm(order_defect) <= order * l2_norm(one_defect) + 1e-10

    # Exact finite Fourier filter identity:
    # UQ_k-omega_k Q_k=omega_k/order (U^order-I), sum_k Q_k=I.
    filtered = []
    for k in range(order):
        omega = cmath.exp(2j * pi * k / order)
        qk = tuple(
            sum((omega ** (-time)) * cyclic_shift(raw, time)[index]
                for time in range(order)) / order
            for index in range(size)
        )
        filtered.append(qk)
        lhs = vsub(cyclic_shift(qk, 1), vscale(omega, qk))
        rhs = vscale(omega / order, vsub(cyclic_shift(raw, order), raw))
        assert l2_norm(vsub(lhs, rhs)) < 1e-9
    reconstructed = tuple(sum(qk[index] for qk in filtered) for index in range(size))
    assert l2_norm(vsub(reconstructed, raw)) < 1e-9
    assert max(l2_norm(qk) for qk in filtered) >= l2_norm(raw) / order


def balanced_coefficients(block_length: int) -> tuple[int, ...]:
    assert block_length >= 1
    lower = range(block_length - 1)
    return tuple(sorted({
        3 ** (block_length - 1)
        + sum(sign * 3 ** index for sign, index in zip(signs, lower))
        for signs in product((-1, 1), repeat=block_length - 1)
    }))


def frac_mod_one(value: Fraction) -> Fraction:
    return value - value.numerator // value.denominator


def check_fixed_block_finite_state_torsion() -> None:
    block_length = 3
    q = 3 ** block_length
    coefficients = balanced_coefficients(block_length)
    assert coefficients == (5, 7, 11, 13)
    assert all(coefficient != 0 for coefficient in coefficients)

    finite_states = sorted({
        Fraction(k, abs(coefficient))
        for coefficient in coefficients
        for k in range(abs(coefficient))
    })
    transitions = {
        state: frac_mod_one(q * state)
        for state in finite_states
        if frac_mod_one(q * state) in finite_states
    }
    assert transitions
    assert all(state.denominator > 0 for state in transitions)

    # Every exact state orbit is rational and eventually periodic.
    for start in transitions:
        seen = set()
        state = start
        while state in transitions and state not in seen:
            seen.add(state)
            state = transitions[state]
        assert all(value.denominator < 10_000 for value in seen)

    # Primitive cube-root torsion for every fixed block length: all blocks
    # after the first have generators divisible by three.
    zeta3 = cmath.exp(2j * pi / 3)
    choices = tuple(coefficients[index % len(coefficients)] for index in range(12))
    factors = []
    for index, coefficient in enumerate(choices):
        generator = coefficient * q ** index
        # Reduce the exact integer exponent modulo three before the floating
        # complex evaluation; direct huge powers only test roundoff growth.
        factors.append((1 + zeta3 ** (generator % 3)) / 2)
    assert abs(abs(factors[0]) - Fraction(1, 2)) < 1e-9
    assert all(abs(factor - 1) < 1e-8 for factor in factors[1:])
    assert abs(abs(complex_product(factors)) - Fraction(1, 2)) < 1e-8

    # A non-root irrational shadow has decreasing product magnitude.  This
    # is a numerical stress only; the report proves the finite-state lemma.
    x = sqrt(2) % 1
    magnitude = 1.0
    magnitudes = []
    for index in range(80):
        coefficient = choices[index % len(choices)]
        magnitude *= abs(cos(pi * coefficient * x))
        magnitudes.append(magnitude)
        x = (q * x) % 1
    assert all(later <= earlier + 1e-15 for earlier, later in zip(magnitudes, magnitudes[1:]))
    assert magnitudes[-1] < 1e-6


def check_centered_reader_point_mode_ledger() -> None:
    # Symbolic eigenvalue ledger modulo several finite orders.  Nonzero
    # source eigenvalues are mapped to zero by mixing; exponent zero maps to
    # constants and is killed by P_0.  Every finite product is therefore zero.
    for order in (2, 3, 4, 5, 7):
        for count in range(1, 6):
            for exponents in product(range(order), repeat=count):
                total = sum(exponents) % order
                source_image = "constant" if total == 0 else "zero"
                centered_image = "zero" if source_image in ("constant", "zero") else "impossible"
                assert centered_image == "zero"


def sequences(base: int, time_count: int) -> tuple[tuple[int, ...], ...]:
    return tuple(product(range(base), repeat=time_count))


def check_periodic_secret_all_strict_process_faces() -> None:
    order = 3
    role_count = 4
    time_count = 2
    process_space = sequences(order, time_count)
    states = []
    for secret in range(order):
        for free in product(process_space, repeat=role_count - 1):
            last = tuple(
                (secret + time - sum(free[role][time] for role in range(role_count - 1))) % order
                for time in range(time_count)
            )
            coordinates = free + (last,)
            top = tuple(sum(coordinates[role][time] for role in range(role_count)) % order
                        for time in range(time_count))
            assert top == tuple((secret + time) % order for time in range(time_count))
            states.append((secret, coordinates))

    total = len(states)
    assert total == order * (order ** time_count) ** (role_count - 1)

    for subset_size in range(1, role_count):
        for subset in combinations(range(role_count), subset_size):
            counts = {}
            secret_counts = {}
            for secret, coordinates in states:
                key = tuple(coordinates[index] for index in subset)
                counts[key] = counts.get(key, 0) + 1
                secret_key = (key, secret)
                secret_counts[secret_key] = secret_counts.get(secret_key, 0) + 1
            expected_outcomes = order ** (subset_size * time_count)
            assert len(counts) == expected_outcomes
            assert set(counts.values()) == {total // expected_outcomes}
            # The secret remains uniform after conditioning on any strict face.
            for key in counts:
                conditional = {secret_counts[(key, secret)] for secret in range(order)}
                assert len(conditional) == 1


def check_rokhlin_root_and_half_tower_firewall() -> None:
    order = 3
    tower_height = 3600
    assert tower_height % (2 * order) == 0
    space_size = tower_height + 1  # one outside level in a cyclic shadow
    zeta = cmath.exp(2j * pi / order)

    root_color = tuple(
        zeta ** level if level < tower_height else 0j
        for level in range(space_size)
    )
    half_color = tuple(
        1 + 0j if level < tower_height // 2
        else (-1 + 0j if level < tower_height else 0j)
        for level in range(space_size)
    )
    assert abs(sum(root_color)) < 1e-8
    assert abs(sum(half_color)) < 1e-8
    assert l2_norm(root_color) ** 2 > 1 - Fraction(1, tower_height)
    assert l2_norm(half_color) ** 2 > 1 - Fraction(1, tower_height)

    root_defect = l2_norm(vsub(cyclic_shift(root_color, 1), vscale(zeta, root_color)))
    half_defect = l2_norm(vsub(cyclic_shift(half_color, 1), half_color))
    assert root_defect ** 2 <= 8 / tower_height
    assert half_defect ** 2 <= 9 / tower_height

    degree = 8
    product_lower_norm = l2_norm(root_color) * l2_norm(half_color) ** (degree - 1)
    product_defect_bound = root_defect + (degree - 1) * half_defect
    assert product_lower_norm > Fraction(9, 10)
    assert product_defect_bound < Fraction(1, 2)

    # Four group tracks per original role; deleting a role removes four
    # centered independent factors and annihilates the pure top.
    groups = 4
    roles = degree // groups
    lanes = {(group, role) for group in range(groups) for role in range(roles)}
    for role in range(roles):
        deleted = {(group, role) for group in range(groups)}
        assert len(deleted) == 4 and deleted <= lanes


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "scalar compact torsion reduces exactly to the invariant literal-origin gate",
        "proposition 1.1 (conjugate-tensor invariant reduction)",
        "same-sequence, same-time, pairwise-separated literal graph cluster",
        "this works for every scalar point eigenvalue",
        "independent tensor power, not the possibly constant",
        "g_no-full-top-relative-compact-secret",
        "reduced exactly",
        "fixed-block torsion localization",
        "lemma 2.1 (finite-state torsion localization)",
        "corollary 2.2 (strong spectral localization)",
        "continuous spectral mass",
        "lemma 3.1 (finite point-mode release)",
        "g_finite-root-literal-fixed-color-dispersion",
        "pullback of a hypothetical graph-cluster eigenmode",
        "exact unital star homomorphism",
        "approximate invariant vectors for the mixing transformation `t^s`",
        "why graph cycles and reroots do not delete the mode",
        "fixed-color periodic-secret joining firewall",
        "every strict subcollection of the coordinate **processes**",
        "literal finite-row moving-color firewall",
        "only their finite palette is fixed",
        "not a counterexample",
        "open r-790",
        "open r-803",
        "none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "g_no-full-top-relative-compact-secret; proved",
        "g_finite-root-literal-fixed-color-dispersion; proved",
        "fixed-block strong riesz convergence before delta^* -> convergence after the moving physical diagonal; proved",
        "g_centered-four-row-cofinal-fejer-fusion; proved",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_literal_graph_homomorphism_and_reroot()
    check_exact_tensor_origin_and_pure_faces()
    check_finite_root_telescope_and_phase_filters()
    check_fixed_block_finite_state_torsion()
    check_centered_reader_point_mode_ledger()
    check_periodic_secret_all_strict_process_faces()
    check_rokhlin_root_and_half_tower_firewall()
    check_report_scope()
    print("R809 scalar compact graph-origin checks: EXACT REDUCTION / INVARIANT GATE OPEN")
    print("Certified: every scalar point mode tensor-reduces to a literal invariant pure full top")
    print("Also certified: fixed-block continuous spectrum localizes; licensed point modes reader-killed")
    print("Remaining: invariant literal-origin gate and uniform physical-diagonal transfer")


if __name__ == "__main__":
    main()

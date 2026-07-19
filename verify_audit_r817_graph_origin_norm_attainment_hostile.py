#!/usr/bin/env python3
"""Independent hostile checks for frozen R-817.

This checker reconstructs the nonattained diagonal contraction, the rational
pure-top square lift, marked low-defect leaf selection, nonuniform hard-core
proper-face law, majority boundary, finite-cylinder permutation rigidity,
and the independent noisy marked lane.

It does not prove the missing average-Gamma saturation, realize the firewall
as a scalar-power graph cluster, solve the PID frontier, or prove multiple
mixing.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r817_graph_origin_norm_attainment_attack.md"
AUDIT = ROOT / "audit_r817_graph_origin_norm_attainment_hostile.md"

PINNED = {
    "r817_graph_origin_norm_attainment_attack.md":
        "fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d",
    "verify_r817_graph_origin_norm_attainment_attack.py":
        "273d29969fecc3be8dd9ce812b7075db9889e542282febe5ade3f206d82328b0",
    "graph_origin_norm_attainment_r817.sha256":
        "2d05fc74758ba54e80a29f40c186f88c3caaf5fe2a74e92bbf46f71c44ca71c9",
    "r791_carre_du_champ_multiplicative_domain_attack.md":
        "d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e",
    "r798_uniform_spectral_exclusion_graph_origin_attack.md":
        "694685203326f62d4e4f3c924fb4d1e286187f14231b84f562d19cb0063ea8ff",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "r813_finite_color_cluster_ergodicity_direct_attack.md":
        "514c42ffc007d4ba8cb5f93ed350b30ff52eb91cf12e8cd4f438c4fc7926b530",
    "r815_hard_response_equality_pid_frontier_attack.md":
        "cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    result = 1
    for value in values:
        result *= value
    return result


def check_diagonal_nonattainment_and_weak_escape() -> None:
    # Qe_n=(n/(n+1))e_n has norm one but no equality vector.  Its standard
    # basis extremizers escape every fixed square-summable mark; the finite
    # geometric mark below makes that explicit.
    defects = []
    fixed_mark_coefficients = []
    for n in range(1, 30):
        q = F(n, n + 1)
        defects.append(F(1) - q * q)
        fixed_mark_coefficients.append(F(1, 2 ** n))
        assert q < 1
    assert all(defects[index + 1] < defects[index]
               for index in range(len(defects) - 1))
    assert defects[-1] < F(1, 10)
    assert fixed_mark_coefficients[-1] < F(1, 10 ** 8)

    # On every finite support, equality forces every coefficient to vanish.
    for cutoff in range(1, 12):
        diagonal_defects = tuple(
            F(1) - F(n, n + 1) ** 2 for n in range(1, cutoff + 1)
        )
        assert all(value > 0 for value in diagonal_defects)


def noisy_parity_block(role_count: int, time_count: int, rho: F):
    states = []
    remote_processes = tuple(product(
        tuple(product((-1, 1), repeat=time_count)), repeat=role_count
    ))
    for remotes in remote_processes:
        parity = tuple(
            sign_product(remotes[role][time] for role in range(role_count))
            for time in range(time_count)
        )
        for source in product((-1, 1), repeat=time_count):
            probability = F(1, 2 ** (role_count * time_count))
            for time in range(time_count):
                probability *= (F(1) + rho * source[time] * parity[time]) / 2
            states.append((source, remotes, probability))
    assert sum((entry[2] for entry in states), F(0)) == 1
    return tuple(states)


def check_quantitative_square_top_lift() -> None:
    role_count = 2
    time_count = 2
    rho = F(3, 4)
    law = noisy_parity_block(role_count, time_count, rho)

    def parity(remotes, time):
        return sign_product(remotes[role][time] for role in range(role_count))

    def h(remotes):
        return parity(remotes, 0) + parity(remotes, 1)

    def k(remotes):
        return 2 * parity(remotes, 0) * parity(remotes, 1)

    # k is pure top across the two role processes: conditioning on either
    # one role leaves its mean zero.  Enumerate the remote product exactly.
    remote_states = tuple(product(
        tuple(product((-1, 1), repeat=time_count)), repeat=role_count
    ))
    assert sum((F(k(remotes)) for remotes in remote_states), F(0)) == 0
    for fixed_role in range(role_count):
        grouped = defaultdict(list)
        for remotes in remote_states:
            grouped[remotes[fixed_role]].append(F(k(remotes)))
        assert all(sum(values, F(0)) == 0 for values in grouped.values())

    d_h = F(0)
    lift_error = F(0)
    for source, remotes, probability in law:
        h_value = F(h(remotes))
        r_value = rho * (source[0] + source[1])
        centered_square = 2 * rho * rho * source[0] * source[1]
        d_h += probability * (h_value - r_value) ** 2
        lift_error += probability * (F(k(remotes)) - centered_square) ** 2

    # Conditional-variance identity and the primary constants.
    assert d_h == 2 * (1 - rho * rho)
    c_bound = F(2)  # ||h||_infinity
    claimed_l2_squared = (2 ** (role_count + 1) * c_bound) ** 2 * d_h
    assert lift_error <= claimed_l2_squared

    # Qk=2 rho^2 U_0U_1.  Its exact Gamma is norm difference.
    norm_k_squared = F(4)
    norm_qk_squared = 4 * rho ** 4
    gamma_k = norm_k_squared - norm_qk_squared
    claimed_gamma = 2 ** (2 * role_count + 2) * c_bound ** 2 * d_h
    assert gamma_k <= claimed_gamma


def check_marked_leaf_selection() -> None:
    delta = F(1, 4)
    m_bound = F(1)
    defect_values = (F(0), F(1, 400), F(1, 100))
    response_values = tuple(F(value, 4) for value in range(-4, 5))

    # Exhaust uniform three-leaf tables in the small-average regime.  The
    # good condition d<=sqrt(bar d) is checked as d^2<=bar d.
    for ds in product(defect_values, repeat=3):
        bar_d = sum(ds, F(0)) / 3
        if bar_d and not (m_bound * m_bound * bar_d < (delta / 2) ** 2):
            continue
        for ys in product(response_values, repeat=3):
            average_y = sum(ys, F(0)) / 3
            if average_y < delta:
                continue
            if bar_d == 0:
                assert any(d == 0 and y >= delta / 2
                           for d, y in zip(ds, ys))
            else:
                assert any(d * d <= bar_d and y >= delta / 2
                           for d, y in zip(ds, ys)), (ds, ys, bar_d)


def linear_hard_core_patterns(edge_count: int):
    return tuple(
        bits for bits in product((0, 1), repeat=edge_count)
        if all(not (bits[index] and bits[index + 1])
               for index in range(edge_count - 1))
    )


def linear_swap_permutation(bits: tuple[int, ...]) -> tuple[int, ...]:
    # edge t joins sites t,t+1; there are len(bits)+1 sites.
    answer = []
    for site in range(len(bits) + 1):
        if site < len(bits) and bits[site]:
            answer.append(site + 1)
        elif site > 0 and bits[site - 1]:
            answer.append(site - 1)
        else:
            answer.append(site)
    return tuple(answer)


def check_hard_core_local_permutations() -> None:
    for edge_count in range(2, 8):
        patterns = linear_hard_core_patterns(edge_count)
        for bits in patterns:
            pi = linear_swap_permutation(bits)
            assert sorted(pi) == list(range(edge_count + 1))
            assert all(pi[pi[site]] == site for site in range(edge_count + 1))
            assert all(abs(pi[site] - site) <= 1 for site in range(edge_count + 1))
        for edge in range(edge_count):
            singleton = tuple(int(index == edge) for index in range(edge_count))
            assert singleton in patterns


def check_nonuniform_swap_proper_faces() -> None:
    role_count = 3
    time_count = 3
    # Cyclic hard-core patterns at length three, with deliberately
    # nonuniform positive weights.  Masking works independently of weights.
    patterns = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    pattern_weights = (F(1, 2), F(1, 6), F(1, 6), F(1, 6))
    role_processes = tuple(product((-1, 1), repeat=time_count))
    law = defaultdict(F)

    def cyclic_pi(bits):
        answer = []
        for site in range(time_count):
            if bits[site]:
                answer.append((site + 1) % time_count)
            elif bits[(site - 1) % time_count]:
                answer.append((site - 1) % time_count)
            else:
                answer.append(site)
        return tuple(answer)

    for bits, environment_weight in zip(patterns, pattern_weights):
        pi = cyclic_pi(bits)
        for remotes in product(role_processes, repeat=role_count):
            parity = tuple(
                sign_product(remotes[role][time] for role in range(role_count))
                for time in range(time_count)
            )
            source = tuple(parity[pi[time]] for time in range(time_count))
            probability = environment_weight / 2 ** (role_count * time_count)
            law[(source,) + remotes] += probability
    assert sum(law.values(), F(0)) == 1

    process_count = role_count + 1
    for subset_size in range(process_count):
        for subset in combinations(range(process_count), subset_size):
            marginal = defaultdict(F)
            for processes, probability in law.items():
                marginal[tuple(processes[index] for index in subset)] += probability
            expected_atoms = 2 ** (time_count * subset_size)
            assert len(marginal) == expected_atoms
            assert set(marginal.values()) == {F(1, expected_atoms)}


def interval_image(bits: tuple[int, ...], interval: set[int]) -> set[int]:
    pi = linear_swap_permutation(bits)
    return {pi[site] for site in interval}


def central_probability(length: int, radius: int) -> F:
    numerator = sum(
        comb(length, plus)
        for plus in range(length + 1)
        if abs(2 * plus - length) <= radius
    )
    return F(numerator, 2 ** length)


def check_majority_boundary_and_escape_scale() -> None:
    for length in (3, 5, 7, 9):
        # Sites 0,...,L+1 and interval 1,...,L; boundary edges included.
        interval = set(range(1, length + 1))
        for bits in linear_hard_core_patterns(length + 1):
            image = interval_image(bits, interval)
            assert len(interval.symmetric_difference(image)) <= 4

    probabilities = [central_probability(length, 4)
                     for length in (9, 25, 49, 99, 199)]
    assert probabilities[-1] < probabilities[0]
    for length, probability in zip((9, 25, 49, 99, 199), probabilities):
        assert float(probability) <= 5 / (length ** 0.5)


class UnionFind:
    def __init__(self, size: int):
        self.parent = list(range(size))

    def find(self, value: int) -> int:
        while self.parent[value] != value:
            self.parent[value] = self.parent[self.parent[value]]
            value = self.parent[value]
        return value

    def union(self, left: int, right: int) -> None:
        left_root = self.find(left)
        right_root = self.find(right)
        if left_root != right_root:
            self.parent[right_root] = left_root


def bits_to_index(bits: tuple[int, ...]) -> int:
    answer = 0
    for bit in bits:
        answer = 2 * answer + bit
    return answer


def check_finite_cylinder_swap_rigidity() -> None:
    # A function of k coordinates which is invariant when any used
    # coordinate is swapped with one fresh outside iid coordinate must be
    # constant.  This is the finite-cylinder core of the infinite proof.
    for coordinate_count in range(1, 7):
        uf = UnionFind(2 ** coordinate_count)
        for state in product((0, 1), repeat=coordinate_count):
            state_index = bits_to_index(state)
            for coordinate in range(coordinate_count):
                for outside_bit in (0, 1):
                    changed = list(state)
                    changed[coordinate] = outside_bit
                    uf.union(state_index, bits_to_index(tuple(changed)))
        roots = {uf.find(index) for index in range(2 ** coordinate_count)}
        assert len(roots) == 1


def noisy_letter_law(role_count: int, rho: F):
    denominator = 2 ** (role_count + 1)
    law = []
    for source in (-1, 1):
        for remotes in product((-1, 1), repeat=role_count):
            probability = (F(1) + rho * source * sign_product(remotes)) / denominator
            law.append((source, remotes, probability))
    assert sum((entry[2] for entry in law), F(0)) == 1
    return tuple(law)


def check_independent_noisy_mark() -> None:
    role_count = 4
    rho = F(3, 5)
    selected = (0, 2)
    complement = tuple(index for index in range(role_count)
                       if index not in selected)
    law = noisy_letter_law(role_count, rho)

    def conditional(observable):
        fibers = defaultdict(lambda: [F(0), F(0)])
        for source, remotes, probability in law:
            fibers[source][0] += probability
            fibers[source][1] += probability * observable(remotes)
        return {source: total / mass
                for source, (mass, total) in fibers.items()}

    qf = conditional(lambda remotes: sign_product(remotes[i] for i in selected))
    qg = conditional(lambda remotes: sign_product(remotes[i] for i in complement))
    qfg = conditional(sign_product)
    assert set(qf.values()) == {F(0)}
    assert set(qg.values()) == {F(0)}
    assert all(qfg[source] == rho * source for source in (-1, 1))
    marked_scalar = sum((F(source) * qfg[source] for source in (-1, 1)), F(0)) / 2
    energy = sum((qfg[source] ** 2 for source in (-1, 1)), F(0)) / 2
    assert marked_scalar == rho
    assert energy == rho * rho


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(PRIMARY)
    audit = normalized(AUDIT)
    primary_required = (
        "theorem 3.1 (marked average saturation implies attainment)",
        "average_x int gamma_q(h_(d,x)) ->0",
        "not a separated scalar-power graph cluster",
        "e(qp_top)={0}",
        "md(q)=c1",
        "r-487/pid frontier",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "**pass. no primary repair is required.**",
        "2^(s+1)c sqrt(d)",
        "the zero-average-defect edge case",
        "finite cyclic block alone would not prove equality-space triviality",
        "every strict role face is product",
        "mark is orthogonal",
        "current r-804/r-810 marked response -> marked average saturation; open",
        "random-swap firewall -> separated scalar-power graph cluster; rejected",
        "universal multiple mixing theorem; open",
        "graph-origin counterexample; none claimed",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_diagonal_nonattainment_and_weak_escape()
    check_quantitative_square_top_lift()
    check_marked_leaf_selection()
    check_hard_core_local_permutations()
    check_nonuniform_swap_proper_faces()
    check_majority_boundary_and_escape_scale()
    check_finite_cylinder_swap_rigidity()
    check_independent_noisy_mark()
    check_scope()
    print("Hostile audit R-817 graph-origin norm-attainment checks: PASS")
    print("Verdict: primary accepted; saturation/PID/graph-theorem remain open")


if __name__ == "__main__":
    main()

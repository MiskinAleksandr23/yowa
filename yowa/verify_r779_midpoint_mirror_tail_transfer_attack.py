#!/usr/bin/env python3
"""Exact finite checks for the R-779 midpoint mirror-tail report."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r779_midpoint_mirror_tail_transfer_attack.md"

# R-778 is being edited concurrently and is intentionally not hash-pinned
# here.  It is a conceptual frozen input; the stable antecedent ledgers are
# pinned exactly.
PINNED = {
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    assert (ROOT / "r778_midpoint_origin_release_attack.md").is_file()


def product(values: tuple[Fraction, ...] | list[Fraction]) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def check_two_factor_signed_telescope() -> None:
    values = tuple(Fraction(value, 3) for value in range(-4, 5))
    for d_value, h_q, h_p in itertools.product(values, repeat=3):
        n_0 = h_q
        t_0 = h_q + d_value
        t_1 = h_p
        n_1 = h_p + d_value

        assert n_0 - t_0 == -d_value
        assert n_1 - t_1 == d_value

        endpoint = n_0 * n_1 - t_0 * t_1
        path_a = (n_0 - t_0) * t_1 + n_0 * (n_1 - t_1)
        path_b = t_0 * (n_1 - t_1) + (n_0 - t_0) * n_1
        residual = d_value * (n_0 - t_1)
        assert endpoint == path_a == path_b == residual

        # The two complete paths form an exact zero loop.  This does not
        # assert that either complete endpoint difference is zero.
        assert path_a - path_b == 0

    # One explicit nonzero residual rules out a sign-only cancellation.
    d_value, h_q, h_p = Fraction(2), Fraction(5), Fraction(-3)
    assert d_value * (h_q - h_p) == 16


def check_full_nonadjacent_telescope() -> None:
    d_value = Fraction(5, 7)
    transported = [
        Fraction(2, 3), Fraction(4, 5), Fraction(-3, 2),
        Fraction(7, 4), Fraction(5, 6), Fraction(-2, 5),
    ]
    natural = [
        Fraction(-1, 3), transported[1] - d_value, Fraction(11, 7),
        Fraction(-5, 9), transported[4] + d_value, Fraction(8, 5),
    ]
    a, b = 1, 4

    terms: list[Fraction] = []
    for index in range(len(natural)):
        terms.append(
            product(natural[:index])
            * (natural[index] - transported[index])
            * product(transported[index + 1:])
        )
    assert sum(terms, Fraction(0)) == (
        product(natural) - product(transported)
    )

    a_weight = product(natural[:a])
    c_weight = product(transported[b + 1:])
    b_natural = product(natural[a + 1:b])
    b_transported = product(transported[a + 1:b])
    expected_pair = (
        a_weight * d_value * c_weight
        * (natural[a] * b_natural - transported[b] * b_transported)
    )
    assert terms[a] + terms[b] == expected_pair

    # If there are no intervening factors, the formula reduces exactly to
    # D(n_0-t_1), up to the common outer weight A*C.
    transported_adjacent = [Fraction(3), Fraction(7), Fraction(11)]
    natural_adjacent = list(transported_adjacent)
    natural_adjacent[0] -= d_value
    natural_adjacent[1] += d_value
    adjacent_terms = [
        product(natural_adjacent[:index])
        * (natural_adjacent[index] - transported_adjacent[index])
        * product(transported_adjacent[index + 1:])
        for index in range(3)
    ]
    assert adjacent_terms[0] + adjacent_terms[1] == (
        d_value
        * (natural_adjacent[0] - transported_adjacent[1])
        * transported_adjacent[2]
    )


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**index for index, bit in enumerate(word))


def check_complement_midpoint() -> None:
    for depth in range(1, 11):
        c_depth = sum(3**index for index in range(depth))
        epsilon = c_depth % 2
        midpoint = (c_depth - epsilon) // 2
        words = tuple(itertools.product((0, 1), repeat=depth))
        starts: set[int] = set()
        gaps: set[int] = set()
        endpoints: set[tuple[int, ...]] = set()
        for word in words:
            if word[-1] != 0:
                continue
            complement = tuple(1 - bit for bit in word)
            start = word_time(word)
            end = word_time(complement)
            gap = end - start
            k_value = midpoint - start
            assert end == c_depth - start
            assert gap == c_depth - 2 * start
            assert gap == 2 * k_value + epsilon
            assert start == midpoint - k_value
            assert end == midpoint + k_value + epsilon
            assert 2 * (-start) == gap - c_depth
            starts.add(start)
            gaps.add(gap)
            endpoints.update((word, complement))
        assert len(starts) == len(gaps) == 2 ** (depth - 1)
        assert len(endpoints) == 2**depth


def canonical_cycle(r_value: int) -> tuple[tuple[int, int], ...]:
    return tuple(
        edge
        for p_value in range(r_value)
        for edge in ((p_value, p_value), (p_value, (p_value - 1) % r_value))
    )


def corner_label(edge: tuple[int, int]) -> str:
    p_value, q_value = edge
    if p_value == 0 and q_value == 0:
        return "01"
    if p_value == 0:
        return "11"
    if q_value == 0:
        return "00"
    return "10"


def check_corner_and_mirror_ledgers() -> None:
    completed_complement = {"00": "11", "11": "00", "10": "01", "01": "10"}
    active_transpose = {"00": "11", "11": "00", "10": "10", "01": "01"}
    for mapping in (completed_complement, active_transpose):
        for corner, image in mapping.items():
            assert mapping[image] == corner
    assert completed_complement != active_transpose

    for r_value in range(3, 10):
        occurrences = canonical_cycle(r_value)
        counts = Counter(corner_label(edge) for edge in occurrences)
        assert tuple(counts[key] for key in ("00", "01", "10", "11")) == (
            1, 1, 2 * r_value - 3, 1
        )

    # In the canonical same-role 00/11 pair the occurrence offsets are
    # opposite, but a single common source translation is not two separate
    # occurrence translations.
    for left, right in ((0, 1), (3, 17), (-9, 22)):
        delta_00 = left - right
        delta_11 = right - left
        assert delta_00 == -delta_11


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def matvec(
    matrix: tuple[tuple[Fraction, ...], ...],
    vector: tuple[Fraction, ...],
) -> tuple[Fraction, ...]:
    return tuple(inner(row, vector) for row in matrix)


def check_weighted_pq_formula() -> None:
    # The inserted multiplier is literally common.  Distinct contractive
    # mirror readers still give a nonzero signed residual.
    multiplier = (Fraction(1), Fraction(-1))
    kappa_p = (
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0)),
    )
    kappa_q = (
        (Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1)),
    )
    u_p = u_q = (Fraction(1), Fraction(1))
    h_q = h_p = (Fraction(1), Fraction(1))

    def chart_value(
        u_value: tuple[Fraction, ...],
        kappa: tuple[tuple[Fraction, ...], ...],
        tail: tuple[Fraction, ...],
    ) -> Fraction:
        read = matvec(kappa, tail)
        inserted = tuple(d * value for d, value in zip(multiplier, read))
        return inner(u_value, inserted)

    p_value = chart_value(u_p, kappa_p, h_q)
    q_value = chart_value(u_q, kappa_q, h_p)
    omega_00 = omega_11 = Fraction(1)
    residual = omega_11 * q_value - omega_00 * p_value
    assert (p_value, q_value, residual) == (1, -1, -2)

    # Once every item really is transported to one common chart, equal
    # weights do cancel.  Common D alone was insufficient above.
    assert chart_value(u_p, kappa_p, h_q) - chart_value(u_p, kappa_p, h_q) == 0


def parity(signs: tuple[int, ...]) -> int:
    answer = 1
    for sign in signs:
        answer *= sign
    return answer


def block_distribution(
    z_value: Fraction,
    role_count: int,
) -> dict[tuple[int, ...], Fraction]:
    base = Fraction(1, 2**role_count)
    return {
        remote: base * (1 + z_value * parity(remote))
        for remote in itertools.product((-1, 1), repeat=role_count)
    }


def walsh_moment(
    distribution: dict[tuple[int, ...], Fraction],
    subset: tuple[int, ...],
) -> Fraction:
    return sum(
        (
            probability
            * product([Fraction(remote[index]) for index in subset])
        )
        for remote, probability in distribution.items()
    )


def check_single_block_markov_and_proper_faces() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    role_count = 6  # canonical r=3 cycle

    for m_sign, xi_sign, f_sign, g_sign, eta_sign in itertools.product(
        (-1, 1), repeat=5
    ):
        h_value = xi_sign * (alpha + beta * m_sign)
        z_p = rho * f_sign * h_value
        z_q = rho * g_sign * eta_sign
        assert abs(z_p) <= Fraction(7, 10) < 1
        assert abs(z_q) == Fraction(1, 2) < 1

        for z_value in (z_p, z_q):
            distribution = block_distribution(z_value, role_count)
            assert all(probability >= 0 for probability in distribution.values())
            assert sum(distribution.values(), Fraction(0)) == 1
            assert walsh_moment(distribution, tuple(range(role_count))) == z_value
            for subset_size in range(1, role_count):
                for subset in itertools.combinations(range(role_count), subset_size):
                    assert walsh_moment(distribution, subset) == 0


def averaged_double_distribution(
    chart: str,
    m_sign: int,
    role_count: int,
) -> dict[tuple[int, ...], Fraction]:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    result: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)

    if chart == "P":
        phases = tuple(itertools.product((-1, 1), repeat=2))  # xi,F
        z_values = tuple(
            rho * f_sign * xi_sign * (alpha + beta * m_sign)
            for xi_sign, f_sign in phases
        )
    elif chart == "Q":
        phases = tuple(itertools.product((-1, 1), repeat=2))  # G,eta
        z_values = tuple(
            rho * g_sign * eta_sign
            for g_sign, eta_sign in phases
        )
    else:
        raise AssertionError(chart)

    remote_words = tuple(itertools.product((-1, 1), repeat=role_count))
    for z_value in z_values:
        one = block_distribution(z_value, role_count)
        for remote_0 in remote_words:
            for remote_1 in remote_words:
                result[remote_0 + remote_1] += (
                    Fraction(1, len(z_values))
                    * one[remote_0]
                    * one[remote_1]
                )
    return dict(result)


def check_double_top_proper_faces_and_mark() -> None:
    rho = Fraction(1, 2)
    c_value = Fraction(24, 25)
    role_count = 6
    full_count = 2 * role_count
    full_subset = tuple(range(full_count))
    coefficients: dict[tuple[str, int], Fraction] = {}

    for chart, m_sign in itertools.product(("P", "Q"), (-1, 1)):
        distribution = averaged_double_distribution(chart, m_sign, role_count)
        assert all(probability >= 0 for probability in distribution.values())
        assert sum(distribution.values(), Fraction(0)) == 1
        full_coefficient = walsh_moment(distribution, full_subset)
        expected = (
            rho * rho * (1 + c_value * m_sign)
            if chart == "P"
            else rho * rho
        )
        assert full_coefficient == expected
        coefficients[(chart, m_sign)] = full_coefficient

        # Every codimension-one marginal is uniform.  Every other proper
        # marginal is a further marginal of one of these, so this verifies
        # the full proper-face assertion without enumerating 2^(2r) masks.
        for missing in range(full_count):
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for remote, probability in distribution.items():
                reduced = remote[:missing] + remote[missing + 1:]
                marginal[reduced] += probability
            assert len(marginal) == 2 ** (full_count - 1)
            assert set(marginal.values()) == {Fraction(1, 2 ** (full_count - 1))}

        # A single replica has zero full parity after its private phase is
        # integrated; only top x top survives.
        first_replica = tuple(range(role_count))
        second_replica = tuple(range(role_count, full_count))
        assert walsh_moment(distribution, first_replica) == 0
        assert walsh_moment(distribution, second_replica) == 0

    marked_p = sum(
        Fraction(m_sign, 2) * coefficients[("P", m_sign)]
        for m_sign in (-1, 1)
    )
    marked_q = sum(
        Fraction(m_sign, 2) * coefficients[("Q", m_sign)]
        for m_sign in (-1, 1)
    )
    assert marked_p == rho * rho * c_value == Fraction(6, 25)
    assert marked_q == 0
    assert marked_q - marked_p == -Fraction(6, 25)


def check_bessel_and_exact_anchor_residual() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    count = 5
    states = tuple(
        (m_sign, xi_sign, f_signs)
        for m_sign, xi_sign in itertools.product((-1, 1), repeat=2)
        for f_signs in itertools.product((-1, 1), repeat=count)
    )
    gram = [[Fraction(0) for _ in range(count)] for _ in range(count)]
    anchor_sums: dict[Fraction, list[Fraction]] = {}
    anchor_counts: Counter[Fraction] = Counter()

    for m_sign, xi_sign, f_signs in states:
        h_value = Fraction(xi_sign) * (alpha + beta * m_sign)
        z_values = tuple(rho * f_sign * h_value for f_sign in f_signs)
        anchor_counts[h_value] += 1
        anchor_sums.setdefault(h_value, [Fraction(0) for _ in range(count)])
        for index, z_value in enumerate(z_values):
            anchor_sums[h_value][index] += z_value
        for i_value in range(count):
            for j_value in range(count):
                gram[i_value][j_value] += z_values[i_value] * z_values[j_value]

    state_count = Fraction(len(states))
    for i_value in range(count):
        for j_value in range(count):
            gram[i_value][j_value] /= state_count
            assert gram[i_value][j_value] == (
                rho * rho if i_value == j_value else 0
            )
    for h_value, sums in anchor_sums.items():
        assert anchor_counts[h_value] > 0
        assert all(total / anchor_counts[h_value] == 0 for total in sums)


# Exact Walsh-polynomial check of the inverse-start gauge and marked square.
Variable = tuple[str, int]
Monomial = frozenset[Variable]
Polynomial = dict[Monomial, Fraction]


def poly_clean(poly: Polynomial) -> Polynomial:
    return {key: value for key, value in poly.items() if value}


def poly_add(left: Polynomial, right: Polynomial) -> Polynomial:
    result = dict(left)
    for key, value in right.items():
        result[key] = result.get(key, Fraction(0)) + value
    return poly_clean(result)


def poly_scale(value: Fraction, poly: Polynomial) -> Polynomial:
    return poly_clean({key: value * coefficient for key, coefficient in poly.items()})


def poly_multiply(left: Polynomial, right: Polynomial) -> Polynomial:
    result: Polynomial = {}
    for key_left, value_left in left.items():
        for key_right, value_right in right.items():
            key = key_left.symmetric_difference(key_right)
            result[key] = result.get(key, Fraction(0)) + value_left * value_right
    return poly_clean(result)


def poly_shift(poly: Polynomial, amount: int) -> Polynomial:
    return {
        frozenset((channel, index + amount) for channel, index in key): value
        for key, value in poly.items()
    }


def poly_expectation(poly: Polynomial) -> Fraction:
    return poly.get(frozenset(), Fraction(0))


POLY_ONE: Polynomial = {frozenset(): Fraction(1)}


def coordinate(channel: str, index: int = 0) -> Polynomial:
    return {frozenset({(channel, index)}): Fraction(1)}


def check_inverse_start_static_residual() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    c_value = Fraction(24, 25)
    rho = Fraction(1, 2)
    f_value = coordinate("F")
    g_value = coordinate("G")
    xi = coordinate("xi")
    eta = coordinate("eta")
    mark = coordinate("m")
    h_value = poly_multiply(
        xi,
        poly_add(poly_scale(alpha, POLY_ONE), poly_scale(beta, mark)),
    )
    assert poly_multiply(h_value, h_value) == poly_add(
        POLY_ONE, poly_scale(c_value, mark)
    )

    for start in (1, 4, 13, 40):
        r_p = poly_scale(rho, poly_multiply(f_value, poly_shift(h_value, -start)))
        r_q = poly_scale(rho, poly_multiply(g_value, poly_shift(eta, -start)))
        z_p = poly_shift(r_p, start)
        z_q = poly_shift(r_q, start)
        assert z_p == poly_scale(rho, poly_multiply(poly_shift(f_value, start), h_value))
        assert z_q == poly_scale(rho, poly_multiply(poly_shift(g_value, start), eta))

        mark_gap = poly_shift(mark, -start)
        square_difference = poly_add(
            poly_multiply(r_q, r_q),
            poly_scale(-1, poly_multiply(r_p, r_p)),
        )
        marked = poly_expectation(poly_multiply(mark_gap, square_difference))
        assert marked == -rho * rho * c_value == -Fraction(6, 25)


def check_critical_normalization() -> None:
    coefficient = -Fraction(6, 25)
    for depth in range(1, 14):
        n_value = 2**depth
        matching_size = n_value // 2
        normalized_square = Fraction(
            matching_size * matching_size,
            comb(n_value, 2),
        ) * coefficient * coefficient
        assert normalized_square == (
            Fraction(n_value, 2 * (n_value - 1)) * coefficient * coefficient
        )


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "midpoint resonance in the full signed mirror telescope",
        "n_0n_1-t_0t_1",
        "=D(n_0-t_1)",
        "=A D C(n_0B_N-t_1B_T)",
        "The fully weighted `P/Q` residual",
        "omega_(11,e)D^Q_(11,e)-omega_(00,e)D^P_(00,e)",
        "Mirror sorting paths give a zero loop, not termwise cancellation",
        "A two-chart static full-top stress",
        "E[m(H_Q-H_P)]",
        "=-rho^2 c=-6/25",
        "P_H z^P_s=rho H E[V^sF | H]=0",
        "G_midpoint-mirror-tail-transfer",
        "all actual weights and charts carried",
        "not a single diagonally invariant cofinal graph joining",
        "No universal multiple-mixing theorem and no counterexample is claimed.",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_midpoint-mirror-tail-transfer; PROVED",
        "midpoint symmetry proves cancellation",
        "the static stress is a graph joining",
        "universal multiple mixing is proved",
        "This is a counterexample to universal multiple mixing.",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins()
    check_two_factor_signed_telescope()
    check_full_nonadjacent_telescope()
    check_complement_midpoint()
    check_corner_and_mirror_ledgers()
    check_weighted_pq_formula()
    check_single_block_markov_and_proper_faces()
    check_double_top_proper_faces_and_mark()
    check_bessel_and_exact_anchor_residual()
    check_inverse_start_static_residual()
    check_critical_normalization()
    check_scope_text()
    print("R779 midpoint mirror-tail checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

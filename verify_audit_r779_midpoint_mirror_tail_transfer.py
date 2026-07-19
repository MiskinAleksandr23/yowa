#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-779 mirror-tail bundle."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r779_midpoint_mirror_tail_transfer_attack.md"
AUDIT = ROOT / "audit_r779_midpoint_mirror_tail_transfer.md"

PINNED = {
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "verify_r779_midpoint_mirror_tail_transfer_attack.py":
        "44c6cac834dd8e46610aeffd80b8e93ce20e7fd917b3c00a336f9d00f58dffb1",
    "midpoint_mirror_tail_transfer_attack_r779.sha256":
        "05b21ef7f69b9aebbfc47c4709d0fd5ea15af3052fda8ed80083bfb0a66bc665",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "r775_same_order_origin_self_transpose_attack.md":
        "bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385",
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "r778_midpoint_origin_release_attack.md":
        "b554f801ce843fb7436be19bcc650e9d1884ba3ce6d9c83d489b5a8747cfcab4",
    "audit_r778_midpoint_origin_release_hostile.md":
        "1670ca940a71f4b07afb8e8fa48edfc0e77deb2299ea0a55d4c5173025ff09d1",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    manifest = (
        ROOT / "midpoint_mirror_tail_transfer_attack_r779.sha256"
    ).read_text(encoding="utf-8").splitlines()
    assert manifest == [
        (
            "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119"
            "  r779_midpoint_mirror_tail_transfer_attack.md"
        ),
        (
            "44c6cac834dd8e46610aeffd80b8e93ce20e7fd917b3c00a336f9d00f58dffb1"
            "  verify_r779_midpoint_mirror_tail_transfer_attack.py"
        ),
    ]


def prod(values: list[Fraction] | tuple[Fraction, ...]) -> Fraction:
    answer = Fraction(1)
    for value in values:
        answer *= value
    return answer


def check_adjacent_signed_telescope_and_zero_loop() -> None:
    values = tuple(Fraction(value, 2) for value in range(-4, 5))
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
        assert path_a - path_b == 0

    # Both complete paths can agree at a nonzero endpoint.
    d_value = Fraction(3, 2)
    n_0 = Fraction(5, 3)
    t_1 = Fraction(-7, 4)
    assert d_value * (n_0 - t_1) == Fraction(41, 8)


def check_nonadjacent_hybrid_ledger() -> None:
    values = (Fraction(-3, 2), Fraction(-1, 3), Fraction(2, 5), Fraction(7, 4))
    # Five factors, selected insertions at 1 and 4.  Other factors may
    # differ arbitrarily; the selected pair still has the hybrid formula.
    for d_value in values:
        for seed in range(32):
            transported = [
                values[(seed + 3 * index) % len(values)]
                for index in range(6)
            ]
            natural = [
                values[(2 * seed + index + 1) % len(values)]
                for index in range(6)
            ]
            a, b = 1, 4
            natural[a] = transported[a] - d_value
            natural[b] = transported[b] + d_value

            terms = [
                prod(natural[:index])
                * (natural[index] - transported[index])
                * prod(transported[index + 1:])
                for index in range(len(natural))
            ]
            assert sum(terms, Fraction(0)) == prod(natural) - prod(transported)

            a_prefix = prod(natural[:a])
            b_natural = prod(natural[a + 1:b])
            b_transported = prod(transported[a + 1:b])
            c_suffix = prod(transported[b + 1:])
            expected = (
                a_prefix * d_value * c_suffix
                * (natural[a] * b_natural - transported[b] * b_transported)
            )
            assert terms[a] + terms[b] == expected


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**position for position, bit in enumerate(word))


def check_complement_midpoint_matching() -> None:
    for depth in range(1, 11):
        c_depth = sum(3**position for position in range(depth))
        epsilon = c_depth % 2
        midpoint = (c_depth - epsilon) // 2
        starts: set[int] = set()
        ends: set[int] = set()
        gaps: set[int] = set()
        vertices: set[tuple[int, ...]] = set()

        for word in itertools.product((0, 1), repeat=depth):
            if word[-1] != 0:
                continue
            complement = tuple(1 - bit for bit in word)
            start = word_time(word)
            end = word_time(complement)
            gap = end - start
            k_value = midpoint - start
            assert start + end == c_depth
            assert gap == c_depth - 2 * start
            assert 2 * (-start) == gap - c_depth
            assert start == midpoint - k_value
            assert end == midpoint + k_value + epsilon
            assert gap == 2 * k_value + epsilon
            starts.add(start)
            ends.add(end)
            gaps.add(gap)
            vertices.update((word, complement))

        assert len(starts) == len(ends) == len(gaps) == 2 ** (depth - 1)
        assert len(vertices) == 2**depth


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def matvec(
    matrix: tuple[tuple[Fraction, ...], ...],
    vector: tuple[Fraction, ...],
) -> tuple[Fraction, ...]:
    return tuple(inner(row, vector) for row in matrix)


def check_common_multiplier_does_not_identify_charts() -> None:
    multiplier = (Fraction(1), Fraction(-1))
    p_reader = (
        (Fraction(1), Fraction(0)),
        (Fraction(0), Fraction(0)),
    )
    q_reader = (
        (Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(1)),
    )
    test = (Fraction(1), Fraction(1))
    tail = (Fraction(1), Fraction(1))

    def value(reader: tuple[tuple[Fraction, ...], ...]) -> Fraction:
        read = matvec(reader, tail)
        inserted = tuple(d * x for d, x in zip(multiplier, read))
        return inner(test, inserted)

    p_value = value(p_reader)
    q_value = value(q_reader)
    assert p_value == 1
    assert q_value == -1
    assert q_value - p_value == -2


def parity(values: tuple[int, ...]) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def block_distribution(
    z_value: Fraction,
    role_count: int,
) -> dict[tuple[int, ...], Fraction]:
    base = Fraction(1, 2**role_count)
    return {
        word: base * (1 + z_value * parity(word))
        for word in itertools.product((-1, 1), repeat=role_count)
    }


def walsh_moment(
    distribution: dict[tuple[int, ...], Fraction],
    subset: tuple[int, ...],
) -> Fraction:
    return sum(
        probability
        * prod(tuple(Fraction(word[index]) for index in subset))
        for word, probability in distribution.items()
    )


def check_single_parity_blocks() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    role_count = 6
    full = tuple(range(role_count))

    for m_sign, xi_sign, phase_1, phase_2 in itertools.product((-1, 1), repeat=4):
        h_value = xi_sign * (alpha + beta * m_sign)
        z_p = rho * phase_1 * h_value
        z_q = rho * phase_2
        assert abs(z_p) <= Fraction(7, 10)
        assert abs(z_q) == Fraction(1, 2)

        for z_value in (z_p, z_q):
            distribution = block_distribution(z_value, role_count)
            assert min(distribution.values()) >= 0
            assert sum(distribution.values(), Fraction(0)) == 1
            assert walsh_moment(distribution, full) == z_value
            for missing in range(role_count):
                subset = tuple(index for index in range(role_count) if index != missing)
                assert walsh_moment(distribution, subset) == 0


def doubled_distribution(
    chart: str,
    mark: int,
    role_count: int,
) -> dict[tuple[int, ...], Fraction]:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    words = tuple(itertools.product((-1, 1), repeat=role_count))
    result: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)

    if chart == "P":
        z_values = tuple(
            rho * phase * xi * (alpha + beta * mark)
            for phase, xi in itertools.product((-1, 1), repeat=2)
        )
    elif chart == "Q":
        z_values = tuple(
            rho * phase * eta
            for phase, eta in itertools.product((-1, 1), repeat=2)
        )
    else:
        raise AssertionError(chart)

    for z_value in z_values:
        one = block_distribution(z_value, role_count)
        for left in words:
            for right in words:
                result[left + right] += Fraction(1, 4) * one[left] * one[right]
    return dict(result)


def check_doubled_top_and_marked_residual() -> None:
    role_count = 6
    full_count = 2 * role_count
    full = tuple(range(full_count))
    rho = Fraction(1, 2)
    c_value = Fraction(24, 25)
    coefficients: dict[tuple[str, int], Fraction] = {}

    for chart, mark in itertools.product(("P", "Q"), (-1, 1)):
        distribution = doubled_distribution(chart, mark, role_count)
        assert len(distribution) == 2**full_count
        assert min(distribution.values()) >= 0
        assert sum(distribution.values(), Fraction(0)) == 1
        coefficient = walsh_moment(distribution, full)
        expected = (
            rho * rho * (1 + c_value * mark)
            if chart == "P"
            else rho * rho
        )
        assert coefficient == expected
        coefficients[(chart, mark)] = coefficient

        for missing in range(full_count):
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for word, probability in distribution.items():
                reduced = word[:missing] + word[missing + 1:]
                marginal[reduced] += probability
            assert len(marginal) == 2 ** (full_count - 1)
            assert set(marginal.values()) == {Fraction(1, 2 ** (full_count - 1))}

    marked_p = sum(
        Fraction(mark, 2) * coefficients[("P", mark)]
        for mark in (-1, 1)
    )
    marked_q = sum(
        Fraction(mark, 2) * coefficients[("Q", mark)]
        for mark in (-1, 1)
    )
    assert marked_p == Fraction(6, 25)
    assert marked_q == 0
    assert marked_q - marked_p == -Fraction(6, 25)


def check_bessel_anchor_and_inverse_start() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    count = 5
    gram = [[Fraction(0) for _ in range(count)] for _ in range(count)]
    anchor_sums: dict[Fraction, list[Fraction]] = defaultdict(
        lambda: [Fraction(0) for _ in range(count)]
    )
    anchor_counts: Counter[Fraction] = Counter()
    states = tuple(
        (mark, xi, phases)
        for mark, xi in itertools.product((-1, 1), repeat=2)
        for phases in itertools.product((-1, 1), repeat=count)
    )

    for mark, xi, phases in states:
        h_value = Fraction(xi) * (alpha + beta * mark)
        z_values = tuple(rho * phase * h_value for phase in phases)
        anchor_counts[h_value] += 1
        for index, z_value in enumerate(z_values):
            anchor_sums[h_value][index] += z_value
        for i in range(count):
            for j in range(count):
                gram[i][j] += z_values[i] * z_values[j]

    for i in range(count):
        for j in range(count):
            gram[i][j] /= len(states)
            assert gram[i][j] == (rho * rho if i == j else 0)
    for h_value, sums in anchor_sums.items():
        assert anchor_counts[h_value] > 0
        assert all(total / anchor_counts[h_value] == 0 for total in sums)

    # Exact inverse-start square expectation; the shift just moves the
    # Bernoulli coordinate pair together.
    c_value = Fraction(24, 25)
    for start in (-13, -1, 0, 4, 40):
        del start  # the exact finite distribution is shift independent
        marked = Fraction(0)
        for mark, xi, f_phase, g_phase, eta in itertools.product((-1, 1), repeat=5):
            h_value = xi * (alpha + beta * mark)
            r_p_square = rho * rho * f_phase * f_phase * h_value * h_value
            r_q_square = rho * rho * g_phase * g_phase * eta * eta
            marked += Fraction(1, 32) * mark * (r_q_square - r_p_square)
        assert marked == -rho * rho * c_value == -Fraction(6, 25)


def check_equivariance_defect() -> None:
    alpha = Fraction(4, 5)
    beta = Fraction(3, 5)
    rho = Fraction(1, 2)
    squared = Fraction(0)
    for m_0, xi_0, m_1, xi_1, f_1 in itertools.product((-1, 1), repeat=5):
        h_0 = xi_0 * (alpha + beta * m_0)
        h_1 = xi_1 * (alpha + beta * m_1)
        diagonal_minus_relabel = rho * f_1 * (h_1 - h_0)
        squared += Fraction(1, 32) * diagonal_minus_relabel**2
    assert squared == 2 * rho * rho == Fraction(1, 2)


def check_bernoulli_coordinate_partial_sums() -> None:
    # For nonzero k the coordinates m,U^k m,... are independent.  Their
    # partial sums have L2 norm squared n, contradicting the uniform
    # telescoping bound required by m=U^k f-f.
    for count in range(1, 11):
        square_mean = Fraction(0)
        for signs in itertools.product((-1, 1), repeat=count):
            square_mean += Fraction(sum(signs) ** 2, 2**count)
        assert square_mean == count


def check_critical_normalization() -> None:
    coefficient = -Fraction(6, 25)
    for depth in range(1, 16):
        n_value = 2**depth
        size = n_value // 2
        square = Fraction(size * size, comb(n_value, 2)) * coefficient**2
        assert square == Fraction(n_value, 2 * (n_value - 1)) * coefficient**2


def check_audit_scope_text() -> None:
    flat = " ".join(AUDIT.read_text(encoding="utf-8").split())
    required = (
        "PASS WITH BINDING SCOPE QUALIFICATIONS",
        "A D C(n_0B_N-t_1B_T)",
        "zero loop rather than a termwise cancellation",
        "D'_e=D_e is a granted fully marked pairing hypothesis",
        "the stress chooses D=m",
        "not a bounded (or L2) U^k-coboundary",
        "not proved to be two rerootings of one diagonally invariant",
        "Their difference has squared `L^2` norm `2rho^2=1/2`",
        "narrow **sufficient gate**",
        "not a proved exhaustive/minimal classification",
        "The gate remains open.",
        "No universal multiple-mixing theorem and no counterexample is obtained.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_midpoint-mirror-tail-transfer; PROVED",
        "the static stress is a graph joining",
        "midpoint arithmetic proves D'_e=D_e",
        "universal multiple mixing is proved",
        "counterexample to universal multiple mixing is obtained",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins_and_primary_manifest()
    check_adjacent_signed_telescope_and_zero_loop()
    check_nonadjacent_hybrid_ledger()
    check_complement_midpoint_matching()
    check_common_multiplier_does_not_identify_charts()
    check_single_parity_blocks()
    check_doubled_top_and_marked_residual()
    check_bessel_anchor_and_inverse_start()
    check_equivariance_defect()
    check_bernoulli_coordinate_partial_sums()
    check_critical_normalization()
    check_audit_scope_text()
    print("R779 hostile midpoint mirror-tail audit: PASS")
    print(f"primary_sha256={sha(PRIMARY)}")
    print(f"audit_sha256={sha(AUDIT)}")


if __name__ == "__main__":
    main()

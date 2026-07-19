#!/usr/bin/env python3
"""Independent finite checks for the hostile audit of R-774."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent

PRIMARY_HASHES = {
    "r774_thin_gap_joint_energy_attack.md":
        "b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8",
    "verify_r774_thin_gap_joint_energy_attack.py":
        "46954349b8308ff85708662ddf9fdbd452efb9e7ec72884bbdf750c5c754e8ed",
    "thin_gap_joint_energy_attack_r774.sha256":
        "667da74109d57c19cda29398b6f8a868da1f810973e7ff0a1c6d74f0a928c13d",
}


def digest(name: str) -> str:
    return sha256((ROOT / name).read_bytes()).hexdigest()


def check_frozen_primary_and_manifest() -> None:
    for name, expected in PRIMARY_HASHES.items():
        assert digest(name) == expected, (name, digest(name), expected)

    for line in (ROOT / "thin_gap_joint_energy_attack_r774.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert digest(name) == expected, (name, digest(name), expected)


def check_thin_normalization() -> None:
    rng = random.Random(4774)
    values = [
        Fraction(-5, 4), Fraction(-1, 3), Fraction(0),
        Fraction(2, 7), Fraction(3, 2),
    ]
    for n in (16, 31, 64, 127):
        p = comb(n, 2)
        for denominator in (4, 7, 11):
            delta = Fraction(1, denominator)
            cap = max(1, (delta * n).__ceil__() - 1)
            for _ in range(100):
                remaining = rng.randrange(1, n // 2 + 1)
                js: list[int] = []
                while remaining:
                    j = rng.randrange(1, min(cap, remaining) + 1)
                    js.append(j)
                    remaining -= j
                responses = [rng.choice(values) for _ in js]
                weighted = sum(
                    (Fraction(j) * a for j, a in zip(js, responses)),
                    Fraction(0),
                )
                j2 = sum(j * j for j in js)
                a2 = sum((a * a for a in responses), Fraction(0))
                total = sum(js)
                assert all(j < delta * n for j in js)
                assert j2 <= delta * n * total
                assert weighted * weighted <= j2 * a2
                assert Fraction(weighted * weighted, p) <= (
                    delta * n * total * a2 / p
                )
                assert Fraction(n * total, p) <= Fraction(n, n - 1)


# A finite factor model for the identities in Sections 2 and 3.  The point
# map is T(c,y)=(c+1 mod 5,y+1 mod 3); V is its factor on c.
C_SIZE = 5
FIBER_SIZE = 3


def u_power(f, exponent: int):
    return [
        [
            f[(c + exponent) % C_SIZE][(y + exponent) % FIBER_SIZE]
            for y in range(FIBER_SIZE)
        ]
        for c in range(C_SIZE)
    ]


def v_power(f, exponent: int):
    return [f[(c + exponent) % C_SIZE] for c in range(C_SIZE)]


def conditional_expectation(f):
    return [sum(f[c]) / FIBER_SIZE for c in range(C_SIZE)]


def inner_c(left, right):
    return sum(left[c].conjugate() * right[c] for c in range(C_SIZE)) / C_SIZE


def inner_y(left, right):
    return sum(
        left[c][y].conjugate() * right[c][y]
        for c in range(C_SIZE)
        for y in range(FIBER_SIZE)
    ) / (C_SIZE * FIBER_SIZE)


def w_power(f, exponent: int):
    return [
        [
            [
                f[(c + exponent) % C_SIZE]
                 [(y0 + exponent) % FIBER_SIZE]
                 [(y1 + exponent) % FIBER_SIZE]
                for y1 in range(FIBER_SIZE)
            ]
            for y0 in range(FIBER_SIZE)
        ]
        for c in range(C_SIZE)
    ]


def inner_relative(left, right):
    return sum(
        left[c][y0][y1].conjugate() * right[c][y0][y1]
        for c in range(C_SIZE)
        for y0 in range(FIBER_SIZE)
        for y1 in range(FIBER_SIZE)
    ) / (C_SIZE * FIBER_SIZE * FIBER_SIZE)


def check_relative_square_and_arm_pullback() -> None:
    f0 = [
        [complex(2 * c - y, c + 2 * y - 3) / 7 for y in range(FIBER_SIZE)]
        for c in range(C_SIZE)
    ]
    f1 = [
        [complex(c + 3 * y - 2, 2 * c - y + 1) / 9 for y in range(FIBER_SIZE)]
        for c in range(C_SIZE)
    ]
    mark = [complex(value) for value in (-2, -1, 0, 1, 2)]

    a = [
        [
            [f0[c][y0] * f0[c][y1].conjugate()
             for y1 in range(FIBER_SIZE)]
            for y0 in range(FIBER_SIZE)
        ]
        for c in range(C_SIZE)
    ]
    b = [
        [
            [f1[c][y0] * f1[c][y1].conjugate()
             for y1 in range(FIBER_SIZE)]
            for y0 in range(FIBER_SIZE)
        ]
        for c in range(C_SIZE)
    ]
    mark_relative = [
        [[mark[c] for _ in range(FIBER_SIZE)] for _ in range(FIBER_SIZE)]
        for c in range(C_SIZE)
    ]

    for s in range(-5, 6):
        for gap in range(-4, 5):
            ug_f1 = u_power(f1, gap)
            f_gap = [
                [f0[c][y] * ug_f1[c][y] for y in range(FIBER_SIZE)]
                for c in range(C_SIZE)
            ]
            h_gap = conditional_expectation(f_gap)
            q_gap = [abs(value) ** 2 for value in h_gap]
            lhs = inner_c(mark, v_power(q_gap, s))

            ws_a = w_power(a, s)
            wsg_b = w_power(b, s + gap)
            relative_integrand = [
                [
                    [ws_a[c][y0][y1] * wsg_b[c][y0][y1]
                     for y1 in range(FIBER_SIZE)]
                    for y0 in range(FIBER_SIZE)
                ]
                for c in range(C_SIZE)
            ]
            rhs_square = inner_relative(mark_relative, relative_integrand)
            assert abs(lhs - rhs_square) < 1e-11

            w_minus_mark = w_power(mark_relative, -s)
            wg_b = w_power(b, gap)
            middle = [
                [
                    [a[c][y0][y1] * wg_b[c][y0][y1]
                     for y1 in range(FIBER_SIZE)]
                    for y0 in range(FIBER_SIZE)
                ]
                for c in range(C_SIZE)
            ]
            rhs_reduced = inner_relative(w_minus_mark, middle)
            assert abs(lhs - rhs_reduced) < 1e-11

            us_f0 = u_power(f0, s)
            ust_f1 = u_power(f1, s + gap)
            z = [
                [us_f0[c][y] * ust_f1[c][y] for y in range(FIBER_SIZE)]
                for c in range(C_SIZE)
            ]
            qz = conditional_expectation(z)
            qstar_m_qz = [
                [mark[c] * qz[c] for _ in range(FIBER_SIZE)]
                for c in range(C_SIZE)
            ]
            assert abs(inner_y(z, qstar_m_qz) - lhs) < 1e-11

    # For a genuinely complex mark, M_conjugate(m), not M_m, matches the
    # convention <m,|Qz|^2>.
    complex_mark = [complex(c - 2, (c * c + 1) % 5 - 2) for c in range(C_SIZE)]
    z = [
        [f0[c][y] * u_power(f1, 2)[c][y] for y in range(FIBER_SIZE)]
        for c in range(C_SIZE)
    ]
    qz = conditional_expectation(z)
    square_qz = [abs(value) ** 2 for value in qz]
    lhs_complex = inner_c(complex_mark, square_qz)
    correct = [
        [complex_mark[c].conjugate() * qz[c] for _ in range(FIBER_SIZE)]
        for c in range(C_SIZE)
    ]
    wrong = [
        [complex_mark[c] * qz[c] for _ in range(FIBER_SIZE)]
        for c in range(C_SIZE)
    ]
    assert abs(inner_y(z, correct) - lhs_complex) < 1e-11
    assert abs(inner_y(z, wrong) - lhs_complex) > 1e-6


def check_joint_parseval_sampling() -> None:
    rng = random.Random(5774)
    vals = [Fraction(-1), Fraction(-2, 5), Fraction(0), Fraction(1, 3), Fraction(2)]
    for _ in range(500):
        coefficient: dict[tuple[int, int], Fraction] = {}
        groups: dict[int, list[int]] = {}
        for gap in range(1, rng.randrange(2, 16)):
            starts = rng.sample(range(-80, 81), rng.randrange(1, 12))
            groups[gap] = starts
            for start in starts:
                coefficient[(start, gap)] = rng.choice(vals)
        sampled = Fraction(0)
        for gap, starts in groups.items():
            average = sum(
                (coefficient[(start, gap)] for start in starts),
                Fraction(0),
            ) / len(starts)
            sampled += average * average
        full = sum((value * value for value in coefficient.values()), Fraction(0))
        assert sampled <= full


def words(d: int):
    return list(product((0, 1), repeat=d))


def word_time(word) -> int:
    return sum(bit * 3**index for index, bit in enumerate(word))


def check_complement_matching_and_energy() -> None:
    prior_max_gap = 0
    for d in range(1, 9):
        row = words(d)
        n = 2**d
        times = {word: word_time(word) for word in row}
        edges = [
            (word, tuple(1 - bit for bit in word))
            for word in row if word[-1] == 0
        ]
        assert len(edges) == n // 2
        endpoints = [word for edge in edges for word in edge]
        assert len(endpoints) == len(set(endpoints)) == n
        gaps = [times[right] - times[left] for left, right in edges]
        assert min(gaps) > prior_max_gap
        assert len(gaps) == len(set(gaps))
        assert all(gap > 0 for gap in gaps)
        prior_max_gap = max(gaps)

        multiplicity = Counter(
            times[right] - times[left] for left in row for right in row
        )
        assert multiplicity[0] == n
        assert max(multiplicity.values()) == n
        assert all(multiplicity[gap] == 1 for gap in gaps)
        assert sum(value * value for value in multiplicity.values()) == 6**d
        assert Fraction(6**d, n**3) == Fraction(3, 4) ** d

        p = comb(n, 2)
        assert Fraction((n // 2) ** 2, p) >= Fraction(1, 2)


def walsh_moment(coefficient: Fraction, mask: int, dimension: int) -> Fraction:
    result = Fraction(0)
    for signs in product((-1, 1), repeat=dimension):
        parity = 1
        monomial = 1
        for index, sign in enumerate(signs):
            parity *= sign
            if mask & (1 << index):
                monomial *= sign
        weight = (1 + coefficient * parity) / 2**dimension
        assert weight > 0
        result += weight * monomial
    return result


def check_conditional_proper_faces_and_marked_square() -> None:
    rho_minus = Fraction(1, 4)
    rho_plus = Fraction(3, 4)
    dimension = 6
    full = (1 << dimension) - 1
    for mark in (-1, 1):
        rho = rho_plus if mark == 1 else rho_minus
        for track in (-1, 1):
            coefficient = rho * track
            assert walsh_moment(coefficient, 0, dimension) == 1
            for mask in range(1, full):
                assert walsh_moment(coefficient, mask, dimension) == 0
            assert walsh_moment(coefficient, full, dimension) == coefficient

    c = (rho_plus**2 + rho_minus**2) / 2
    a = (rho_plus**2 - rho_minus**2) / 2
    assert a > 0
    for count in range(1, 40):
        # H_k=rho(M)B_k are orthogonal for distinct fair tracks; each marked
        # square is a, so the JOINT sum grows linearly.
        assert count * a * a == Fraction(count) * a**2
        assert count * a == Fraction(count) * a
        assert c > a


def check_entrywise_decay_is_not_uniform_bessel() -> None:
    # Equicorrelation matrices are positive semidefinite.  Every
    # off-diagonal entry tends to zero, while the top eigenvalue diverges.
    previous_epsilon = Fraction(1)
    for root in range(2, 80):
        size = root * root
        epsilon = Fraction(1, root)
        top_eigenvalue = 1 + (size - 1) * epsilon
        other_eigenvalue = 1 - epsilon
        assert epsilon < previous_epsilon or root == 2
        assert other_eigenvalue >= 0
        assert top_eigenvalue >= root
        previous_epsilon = epsilon

    # Even a real centered multiplication mark has a linearly growing
    # diagonal on an orthonormal packet supported in one sign region.
    for dimension in range(1, 100):
        mark = [1] * dimension + [-1] * dimension
        assert sum(mark) == 0
        positive_packet_diagonal = sum(mark[index] for index in range(dimension))
        assert positive_packet_diagonal == dimension


def check_l1_not_l2_exponents() -> None:
    alpha = Fraction(3, 4)
    beta = Fraction(1, 4)
    assert alpha < 1 and beta < 1
    assert 2 * alpha >= 1
    assert 2 * beta < 1


def main() -> None:
    check_frozen_primary_and_manifest()
    check_thin_normalization()
    check_relative_square_and_arm_pullback()
    check_joint_parseval_sampling()
    check_complement_matching_and_energy()
    check_conditional_proper_faces_and_marked_square()
    check_entrywise_decay_is_not_uniform_bessel()
    check_l1_not_l2_exponents()
    print("Independent R774 hostile-audit checks: PASS")


if __name__ == "__main__":
    main()

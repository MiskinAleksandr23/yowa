#!/usr/bin/env python3
"""Independent exact checks for the hostile R-810 audit.

The checker pins the primary bundle, verifies the identical normalization
with a multi-payload complex-rational polarization (including all cross
terms), checks B=P0[Diag S0+c] and the exact signed energy difference,
rechecks both diagonal signs and the parity covariance, and enforces the
R-799/R-803 scope firewall.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r810_current_energy_crossed_variance_hostile.md"

PINNED = {
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "verify_r810_current_energy_crossed_variance_comparison_attack.py":
        "ee517429189367ca04c4f978456872858a0ffd53bd96ed93fc64f5af059b4401",
    "current_energy_crossed_variance_comparison_r810.sha256":
        "cd4f056121f204faaf1ab9b36deb14e62c2d9e6fe053b918946c90fa8077412c",
}


@dataclass(frozen=True)
class Q:
    re: F = F(0)
    im: F = F(0)

    @staticmethod
    def make(value: Q | F | int) -> Q:
        return value if isinstance(value, Q) else Q(F(value))

    def __add__(self, other: Q | F | int) -> Q:
        other = Q.make(other)
        return Q(self.re + other.re, self.im + other.im)

    __radd__ = __add__

    def __neg__(self) -> Q:
        return Q(-self.re, -self.im)

    def __sub__(self, other: Q | F | int) -> Q:
        return self + (-Q.make(other))

    def __rsub__(self, other: Q | F | int) -> Q:
        return Q.make(other) - self

    def __mul__(self, other: Q | F | int) -> Q:
        other = Q.make(other)
        return Q(self.re * other.re - self.im * other.im,
                 self.re * other.im + self.im * other.re)

    __rmul__ = __mul__

    def __truediv__(self, other: F | int) -> Q:
        other = F(other)
        return Q(self.re / other, self.im / other)

    def conjugate(self) -> Q:
        return Q(self.re, -self.im)

    def abs_sq(self) -> F:
        return self.re * self.re + self.im * self.im


ZERO = Q()


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def qaverage(values) -> Q:
    values = tuple(values)
    return sum(values, ZERO) / len(values)


def qcenter(values: list[Q]) -> list[Q]:
    mean = qaverage(values)
    return [value - mean for value in values]


def source_inner(left: list[Q], right: list[Q]) -> Q:
    return qaverage(a * b.conjugate() for a, b in zip(left, right))


def source_norm(left: list[Q]) -> F:
    answer = source_inner(left, left)
    assert answer.im == 0
    return answer.re


def matrix_inner(left: list[list[Q]], right: list[list[Q]]) -> Q:
    return qaverage(
        left[row][column] * right[row][column].conjugate()
        for row in range(len(left)) for column in range(len(left[row]))
    )


def matrix_norm(left: list[list[Q]]) -> F:
    answer = matrix_inner(left, left)
    assert answer.im == 0
    return answer.re


def center_matrix(matrix: list[list[Q]]) -> list[list[Q]]:
    mean = qaverage(value for row in matrix for value in row)
    return [[value - mean for value in row] for row in matrix]


def check_complete_polarized_decomposition() -> None:
    source_size = 5
    packet_size = 4
    payload_count = 3
    gamma = (Q(F(1), F(1, 2)), Q(F(-2), F(1, 3)),
             Q(F(1, 4), F(-1)))

    a = [[[
        Q(F((alpha + 2) * (x + 1) - 2 * z),
          F((x - z) * (alpha + 1), 5))
        for z in range(source_size)]
        for x in range(packet_size)]
        for alpha in range(payload_count)]
    b = [[[
        Q(F((z + 1) * (3 - x) + alpha),
          F((alpha - z) * (x + 2), 7))
        for z in range(source_size)]
        for x in range(packet_size)]
        for alpha in range(payload_count)]
    covariance = [[[
        Q(F((-1) ** (alpha + x + z), 3),
          F((alpha + 1) * (z - x), 11))
        for z in range(source_size)]
        for x in range(packet_size)]
        for alpha in range(payload_count)]

    components: list[list[list[Q]]] = []
    for alpha in range(payload_count):
        component = [[
            sum((gamma[alpha] * (
                a[alpha][x][z] * b[alpha][x][w]
                + b[alpha][x][z] * a[alpha][x][w]
            ) for x in range(packet_size)), ZERO) / (2 * packet_size)
            for w in range(source_size)] for z in range(source_size)
        ]
        components.append(component)

    tensor = [[
        sum((components[alpha][z][w] for alpha in range(payload_count)), ZERO)
        for w in range(source_size)] for z in range(source_size)
    ]

    # The 2N symmetrized diagonal is exactly the N physical factor sum,
    # payload by payload and after their complete linear combination.
    for z in range(source_size):
        diagonal = tensor[z][z]
        physical_factors = sum((
            gamma[alpha] * a[alpha][x][z] * b[alpha][x][z]
            for alpha in range(payload_count) for x in range(packet_size)
        ), ZERO) / packet_size
        assert diagonal == physical_factors

    tensor0 = center_matrix(tensor)
    component0 = [center_matrix(component) for component in components]

    # Full polarization: the norm of the sum equals the complete
    # alpha,beta Gram expansion, and the off-diagonal cross terms are
    # genuinely present.
    gram = sum((
        matrix_inner(component0[alpha], component0[beta])
        for alpha in range(payload_count) for beta in range(payload_count)
    ), ZERO)
    assert gram == Q(matrix_norm(tensor0))
    off_diagonal_gram = sum((
        matrix_inner(component0[alpha], component0[beta])
        for alpha in range(payload_count) for beta in range(payload_count)
        if alpha != beta
    ), ZERO)
    assert off_diagonal_gram != ZERO

    c_bar = [
        sum((gamma[alpha] * covariance[alpha][x][z]
             for alpha in range(payload_count) for x in range(packet_size)), ZERO)
        / packet_size
        for z in range(source_size)
    ]
    r_bar = [
        sum((gamma[alpha] * (
            a[alpha][x][z] * b[alpha][x][z]
            + covariance[alpha][x][z]
        ) for alpha in range(payload_count) for x in range(packet_size)), ZERO)
        / packet_size
        for z in range(source_size)
    ]

    current = qcenter(r_bar)
    diag0 = qcenter([tensor0[z][z] for z in range(source_size)])
    c0 = qcenter(c_bar)
    assert current == [left + right for left, right in zip(diag0, c0)]

    current_energy = source_norm(current)
    crossed_variance = matrix_norm(tensor0)
    difference = current_energy - crossed_variance
    mixed = source_inner(diag0, c0)
    expanded = (source_norm(diag0) - crossed_variance
                + 2 * mixed.re + source_norm(c0))
    assert difference == expanded


def faverage(values) -> F:
    values = tuple(values)
    return sum(values, F(0)) / len(values)


def check_both_diagonal_signs() -> None:
    for size in (2, 6, 18, 54):
        h = tuple(F(1 if index % 2 == 0 else -1)
                  for index in range(size))
        matrix = tuple(tuple(F(int(row == column)) * h[row]
                             for column in range(size))
                       for row in range(size))
        tensor_energy = faverage(value * value for row in matrix for value in row)
        diagonal_energy = faverage(matrix[index][index] ** 2
                                   for index in range(size))
        assert tensor_energy == F(1, size)
        assert diagonal_energy == 1
        assert diagonal_energy - tensor_energy == 1 - F(1, size) > 0

    negative = (
        (F(0), F(1), F(-1)),
        (F(1), F(0), F(0)),
        (F(-1), F(0), F(0)),
    )
    assert faverage(value for row in negative for value in row) == 0
    assert faverage(value * value for row in negative for value in row) == F(4, 9)
    assert all(negative[index][index] == 0 for index in range(3))


def check_parity_fiber_covariance() -> None:
    atoms = tuple((z, a, z * a) for z, a in product((-1, 1), repeat=2))
    for left, right in ((0, 1), (0, 2), (1, 2)):
        counts = {pair: 0 for pair in product((-1, 1), repeat=2)}
        for atom in atoms:
            counts[(atom[left], atom[right])] += 1
        assert set(counts.values()) == {1}

    ja, jb, jab = [], [], []
    for source in (-1, 1):
        fiber = tuple((endpoint, source * endpoint) for endpoint in (-1, 1))
        ja.append(faverage(a for a, _b in fiber))
        jb.append(faverage(b for _a, b in fiber))
        jab.append(faverage(a * b for a, b in fiber))
    assert ja == jb == [F(0), F(0)]
    assert jab == [F(-1), F(1)]
    assert faverage(value * value for value in jab) == 1


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "**pass / open gate.**",
        "there is no lost factor two",
        "every `(alpha,beta)` cross term",
        "b_x=p_0[diag s_x^0+c_x]",
        "the complete difference has no fixed sign",
        "defect is `1-1/n>0`",
        "defect is therefore `-4/9`",
        "`r_x^fac=0` while `||b_x||_2^2=1`",
        "r-799 controls the source tensor before both operations",
        "r-803's open centered cofinal gate",
        "g_current-diagonal-covariance-release",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "g_current-diagonal-covariance-release; proved",
        "r-803 controls the already selected current packet",
        "parity stress is a separated same-sequence off-diagonal graph cluster",
        "material flaw requiring primary repair; found",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_complete_polarized_decomposition()
    check_both_diagonal_signs()
    check_parity_fiber_covariance()
    check_report_scope()
    print("Hostile audit R-810: PASS / OPEN G_current-diagonal-covariance-release")


if __name__ == "__main__":
    main()

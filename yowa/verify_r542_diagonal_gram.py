#!/usr/bin/env python3
"""Exact diagonal-Gram obstruction and injective-prefix checks for R-542.

The certificate is deliberately independent of floating point.  It checks

* the characteristic polynomial and a rational isolating interval for the
  Perron root of the recurrent C/D/E quotient;
* the Collatz row-sum obstruction at the pair-target squared normalization;
* the three R-536 periodic exact-partition examples;
* an all-small finite inner prefix which makes every complete occurrence
  address injective, including occurrences which stay together throughout
  the periodic suffix; and
* all target-alignment claims on both members of each two-cycle.

No enumeration of off-diagonal physical Gram states is needed for the
negative certificate: equal left/right histories form a principal diagonal
subsystem, and every load below six has identity diagonal Gram block.
"""

from fractions import Fraction


R = 6
N = 15
THRESHOLD = R ** (N - 2)

M15_SMALL = (
    (910_972_806, 8_787_744_000, 8_337_600_000),
    (1_044_610_560, 9_911_687_046, 9_318_205_440),
    (1_172_931_840, 11_067_114_240, 10_358_072_646),
)

# chi_M(x)=x^3+C1*x^2+C2*x+C3.
CHARPOLY = (
    1,
    -21_180_732_498,
    -953_676_475_978_026_132,
    -2_043_704_422_765_778_054_273_496,
)


def matrix_multiply(left, right):
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def matrix_add(*matrices):
    return tuple(
        tuple(sum(matrix[i][j] for matrix in matrices) for j in range(3))
        for i in range(3)
    )


def scalar_matrix(scalar, matrix):
    return tuple(tuple(scalar * entry for entry in row) for row in matrix)


IDENTITY = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
ZERO = tuple((0, 0, 0) for _ in range(3))


def polynomial_value(coefficients, argument):
    answer = Fraction(0)
    for coefficient in coefficients:
        answer = answer * argument + coefficient
    return answer


def scaled_polynomial_value(numerator, denominator=10**9):
    """Return denominator^3 chi_M(numerator*THRESHOLD/denominator)."""
    x = numerator * THRESHOLD
    _, c1, c2, c3 = CHARPOLY
    return (
        x**3
        + c1 * x**2 * denominator
        + c2 * x * denominator**2
        + c3 * denominator**3
    )


def profile(partition):
    return tuple(sorted((len(block) for block in partition), reverse=True))


def block_index(partition):
    answer = {}
    for index, block in enumerate(partition):
        for point in block:
            assert point not in answer
            answer[point] = index
    assert set(answer) == set(range(N))
    return answer


def nonconstant_on(source, successor):
    """Whether the successor digit splits every source-digit block."""
    index = block_index(successor)
    return all(len({index[point] for point in block}) >= 2 for block in source)


def common_kernel_classes(*partitions):
    indices = tuple(block_index(partition) for partition in partitions)
    classes = {}
    for point in range(N):
        key = tuple(index[point] for index in indices)
        classes.setdefault(key, []).append(point)
    return tuple(sorted((tuple(points) for points in classes.values()), key=lambda x: x[0]))


def alignment(partition, target):
    index = block_index(partition)
    first, second = target
    first_block = index[first]
    second_block = index[second]
    first_size = len(partition[first_block])
    second_size = len(partition[second_block])
    if first_block == second_block:
        return f"same-{first_size}"
    if first_size == second_size:
        return f"distinct-{first_size}"
    return "+".join(str(size) for size in sorted((first_size, second_size), reverse=True))


PHYSICAL_C = {
    "pairs": ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9)),
    "p": ((0, 2), (1, 4), (6, 8), (3, 5, 10), (7, 11, 12), (9, 13, 14)),
    "q": ((0, 3), (1, 5), (7, 9), (2, 6, 10), (4, 8, 11), (12, 13, 14)),
    # An E-profile inner digit.  Together with p and q it has discrete meet.
    "s": ((0, 1, 14), (3, 8, 10), (4, 9, 11), (5, 12), (7, 13), (2, 6)),
    "wanted": ("distinct-2", "3+2", "3+2", "3+2", "3+2"),
    "cycle_profile": (3, 3, 3, 2, 2, 2),
}

PHYSICAL_D = {
    "pairs": ((0, 1), (2, 3), (4, 5), (6, 7)),
    "p": ((0, 2), (1, 4), (3, 6), (5, 7), (8, 9, 10, 11), (12, 13, 14)),
    "q": ((0, 4), (1, 6), (2, 5), (3, 7), (8, 9, 12, 13), (10, 11, 14)),
    "s": ((2, 12, 14), (0, 7, 10), (3, 8, 11), (5, 6), (1, 9), (4, 13)),
    "wanted": ("distinct-2",) * 4,
    "cycle_profile": (4, 3, 2, 2, 2, 2),
}

PHYSICAL_E = {
    "pairs": ((0, 1), (2, 3), (4, 5)),
    "p": ((0, 2), (1, 4), (3, 5), (6, 7, 8), (9, 10, 11), (12, 13, 14)),
    "q": ((0, 4), (1, 3), (2, 5), (6, 9, 12), (7, 10, 13), (8, 11, 14)),
    "s": ((5, 9, 13), (4, 11, 12), (1, 2, 6), (8, 14), (0, 3), (7, 10)),
    "wanted": ("distinct-2",) * 3,
    "cycle_profile": (3, 3, 3, 2, 2, 2),
}


def check_matrix_certificate():
    m2 = matrix_multiply(M15_SMALL, M15_SMALL)
    m3 = matrix_multiply(m2, M15_SMALL)
    cayley_hamilton = matrix_add(
        m3,
        scalar_matrix(CHARPOLY[1], m2),
        scalar_matrix(CHARPOLY[2], M15_SMALL),
        scalar_matrix(CHARPOLY[3], IDENTITY),
    )
    assert cayley_hamilton == ZERO

    row_sums = tuple(sum(row) for row in M15_SMALL)
    assert row_sums == (18_036_316_806, 20_274_503_046, 22_598_118_726)
    assert min(row_sums) > THRESHOLD

    lower = 1_625_156_163
    upper = 1_625_156_164
    lower_value = scaled_polynomial_value(lower)
    upper_value = scaled_polynomial_value(upper)
    assert lower_value < 0 < upper_value
    # Descartes' rule: +,-,-,- has exactly one positive root, so this is the
    # Perron root rather than another eigenvalue.
    assert sum(
        CHARPOLY[index] * CHARPOLY[index + 1] < 0
        for index in range(len(CHARPOLY) - 1)
    ) == 1

    print("threshold", THRESHOLD)
    print("row sums", row_sums)
    print("characteristic polynomial", CHARPOLY)
    print("scaled endpoint signs", lower_value, upper_value)
    print(
        "normalized Perron bracket",
        f"{lower}/10^9 < rho/6^13 < {upper}/10^9",
    )


def check_cycle(name, data):
    p = tuple(tuple(block) for block in data["p"])
    q = tuple(tuple(block) for block in data["q"])
    s = tuple(tuple(block) for block in data["s"])

    assert profile(p) == data["cycle_profile"]
    assert profile(q) == data["cycle_profile"]
    assert profile(s) == (3, 3, 3, 2, 2, 2)
    assert nonconstant_on(s, p)
    assert nonconstant_on(p, q)
    assert nonconstant_on(q, p)

    pq_classes = common_kernel_classes(p, q)
    spq_classes = common_kernel_classes(s, p, q)
    assert all(len(block) == 1 for block in spq_classes)

    p_alignments = tuple(alignment(p, target) for target in data["pairs"])
    q_alignments = tuple(alignment(q, target) for target in data["pairs"])
    assert p_alignments == data["wanted"]
    assert q_alignments == data["wanted"]

    persistent = tuple(block for block in pq_classes if len(block) > 1)
    print(name)
    print("  p/q common classes of size >1", persistent)
    print("  s,p,q meet is discrete", len(spq_classes) == N)
    print("  target alignments", p_alignments)


def main():
    check_matrix_certificate()
    for name, data in (
        ("physical C", PHYSICAL_C),
        ("physical D", PHYSICAL_D),
        ("physical E", PHYSICAL_E),
    ):
        check_cycle(name, data)
    print("R-542 diagonal-Gram and injective-prefix checks passed")


if __name__ == "__main__":
    main()

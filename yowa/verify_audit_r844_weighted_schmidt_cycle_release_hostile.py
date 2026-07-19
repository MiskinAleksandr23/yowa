#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-844 bundle.

The checker pins the primary bundle and verifies the Koopman adjoint/product
conventions on a complex cyclic model, rational purity bounds, both exact
balanced replica arms, pointwise half/half defects, the exact Cesaro rate,
finite-window privacy, horizontal-shift entropy growth, and scope wording.

It does not prove the four-time trace release, scalar-power graph origin, or
multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r844_weighted_schmidt_cycle_release_hostile.md"

PINNED = {
    "r844_weighted_schmidt_cycle_release_attack.md":
        "24dd922264732b47f3137c0cb1eccaba2997f5b6ffcdb5263e6fb3943ffa8b73",
    "verify_r844_weighted_schmidt_cycle_release_attack.py":
        "48128da1dafbb313ded6e804ee566ebbef0c8b4fb7646bb52d0ad537c4abeb0d",
    "weighted_schmidt_cycle_release_r844.sha256":
        "4cce6097b7ee8ebb7bdce316811cfe5dafbc073f2f6305c6f255680599344627",
    "r838_graph_origin_protected_feature_elimination_attack.md":
        "56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59",
    "audit_r838_graph_origin_protected_feature_elimination_hostile.md":
        "b0f8013426b6154b04b1f16ebb92e33897a6c344f3d4794704ccc8ac247d47ff",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)

    for line in (ROOT / "weighted_schmidt_cycle_release_r844.sha256").read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        assert sha(ROOT / name) == expected, (name, sha(ROOT / name), expected)


def positive_compositions(total: int, parts: int, prefix=()):
    if parts == 1:
        yield prefix + (total,)
        return
    for first in range(1, total - parts + 2):
        yield from positive_compositions(total - first, parts - 1,
                                         prefix + (first,))


def check_purity_and_defect_nonnegativity() -> None:
    for rank in range(2, 8):
        for denominator in range(rank, 16):
            for numerators in positive_compositions(denominator, rank):
                theta = tuple(F(value, denominator) for value in numerators)
                purity = sum((value * value for value in theta), F(0))
                assert sum(theta, F(0)) == 1
                assert F(1, rank) <= purity < 1
                assert 0 < 1 - purity <= F(rank - 1, rank)

                # Normalize arbitrary pointwise squares to the spherical frame.
                raw = tuple(F((index + 1) ** 2 + denominator, denominator + 1)
                            for index in range(rank))
                normalization = sum((theta[r] * raw[r] for r in range(rank)), F(0))
                psi_square = tuple(value / normalization for value in raw)
                assert sum((theta[r] * psi_square[r] for r in range(rank)), F(0)) == 1
                common_density = sum((theta[r] ** 2 * psi_square[r]
                                      for r in range(rank)), F(0))
                assert 0 <= 1 - common_density


def shift_function(values, exponent: int):
    size = len(values)
    return tuple(values[(row + exponent) % size] for row in range(size))


def unitary_matrix(size: int, exponent: int):
    return tuple(tuple(1 if column == (row + exponent) % size else 0
                       for column in range(size)) for row in range(size))


def diagonal(values):
    size = len(values)
    return tuple(tuple(values[row] if row == column else 0
                       for column in range(size)) for row in range(size))


def matmul(left, right):
    return tuple(tuple(sum((left[row][middle] * right[middle][column]
                           for middle in range(len(right))), 0)
                       for column in range(len(right[0])))
                 for row in range(len(left)))


def adjoint(matrix):
    return tuple(tuple(matrix[column][row].conjugate()
                       for column in range(len(matrix)))
                 for row in range(len(matrix[0])))


def check_complex_packet_operator_conventions() -> None:
    size = 7
    f = (1 + 2j, -2 + 1j, 3 - 1j, -1 - 2j, 2 + 3j, -3 + 2j, 1 - 4j)
    a, b = 2, 5
    d = b - a

    z = matmul(diagonal(shift_function(f, -b)), unitary_matrix(size, -d))
    y = matmul(
        diagonal(shift_function(tuple(value.conjugate() for value in f), -a)),
        unitary_matrix(size, d),
    )
    abs_square = tuple(int(value.real ** 2 + value.imag ** 2) for value in f)

    assert adjoint(z) == y
    assert matmul(y, z) == diagonal(shift_function(abs_square, -a))
    assert matmul(z, y) == diagonal(shift_function(abs_square, -b))

    # Balanced spherical frames in the same pointwise packet convention.
    g = ((1, 0), (0, 1), (-1, 0), (0, -1))
    h = ((1, -1), (1, 1), (-1, 1), (-1, -1))
    f4 = f[:4]
    for row in range(4):
        phi_point = g[(row - d) % 4]  # phi/sqrt(2)
        lhs_z = abs(f4[(row - b) % 4]) ** 2 * sum(value * value for value in phi_point)
        rhs_z = abs(f4[(row - b) % 4]) ** 2
        assert lhs_z == rhs_z

        psi_point = h[(row + d) % 4]
        lhs_y = abs(f4[(row - a) % 4]) ** 2 * F(
            sum(value * value for value in psi_point), 2
        )
        rhs_y = abs(f4[(row - a) % 4]) ** 2
        assert lhs_y == rhs_y


G = (
    (1, 0),
    (0, 1),
    (-1, 0),
    (0, -1),
)

H = (
    (1, -1),
    (1, 1),
    (-1, 1),
    (-1, -1),
)

B = tuple(tuple(sum(G[y][r] * H[z][r] for r in range(2))
                for z in range(4)) for y in range(4))


def expectation(values):
    return sum(values, F(0)) / len(values)


def matrix_expectation(samples):
    return tuple(tuple(expectation(tuple(sample[row] * sample[column]
                                         for sample in samples))
                       for column in range(2)) for row in range(2))


def check_balanced_frames_readers_and_replica_grams() -> None:
    assert matrix_expectation(G) == ((F(1, 2), F(0)), (F(0), F(1, 2)))
    assert matrix_expectation(H) == ((F(1), F(0)), (F(0), F(1)))
    assert all(entry in (-1, 1) for row in B for entry in row)
    assert all(sum(row) == 0 for row in B)
    assert all(sum(B[y][z] for y in range(4)) == 0 for z in range(4))

    # Conditional readers, with A represented after division by sqrt(2).
    for z in range(4):
        for r in range(2):
            assert expectation(tuple(F(B[y][z] * G[y][r]) for y in range(4))) \
                == F(H[z][r], 2)
    for y in range(4):
        for r in range(2):
            assert expectation(tuple(F(B[y][z] * H[z][r]) for z in range(4))) \
                == F(G[y][r])

    for r in range(2):
        for t in range(2):
            same_a = 2 * expectation(tuple(
                F(B[y][z] ** 2 * G[y][r] * G[y][t])
                for y in range(4) for z in range(4)
            ))
            cross_a = 2 * expectation(tuple(
                F(B[y][z] * G[y][r] * B[yp][z] * G[yp][t])
                for y in range(4) for yp in range(4) for z in range(4)
            ))
            same_b = expectation(tuple(
                F(B[y][z] ** 2 * H[z][r] * H[z][t])
                for y in range(4) for z in range(4)
            ))
            cross_b = expectation(tuple(
                F(B[y][z] * H[z][r] * B[y][zp] * H[zp][t])
                for y in range(4) for z in range(4) for zp in range(4)
            ))
            target_same = F(int(r == t))
            target_cross = F(int(r == t), 2)
            assert same_a == same_b == target_same
            assert cross_a == cross_b == target_cross


def check_pointwise_defects_and_cesaro_rate() -> None:
    # On the A arm divide packet and common reader by sqrt(2).  This scaling
    # exactly cancels the Schmidt weight 1/2 in the weighted energy.
    for y in range(4):
        for z in range(4):
            packet_a = tuple(F(B[y][z] * G[y][r]) for r in range(2))
            common_a = tuple(F(H[z][r], 2) for r in range(2))
            defect_a = tuple(packet_a[r] - common_a[r] for r in range(2))
            assert sum((value * value for value in common_a), F(0)) == F(1, 2)
            assert sum((value * value for value in defect_a), F(0)) == F(1, 2)

            packet_b = tuple(F(B[y][z] * H[z][r]) for r in range(2))
            common_b = tuple(F(G[y][r]) for r in range(2))
            defect_b = tuple(packet_b[r] - common_b[r] for r in range(2))
            assert F(1, 2) * sum((value * value for value in common_b), F(0)) == F(1, 2)
            assert F(1, 2) * sum((value * value for value in defect_b), F(0)) == F(1, 2)

    # Conditional A-defect inner products: same row 1/2, distinct rows zero.
    same = expectation(tuple(
        sum((F(B[y][z] * G[y][r]) - F(H[z][r], 2)) ** 2
            for r in range(2))
        for y in range(4) for z in range(4)
    ))
    cross = expectation(tuple(
        sum((F(B[y][z] * G[y][r]) - F(H[z][r], 2))
            * (F(B[yp][z] * G[yp][r]) - F(H[z][r], 2))
            for r in range(2))
        for y in range(4) for yp in range(4) for z in range(4)
    ))
    assert same == F(1, 2)
    assert cross == 0

    for count in range(1, 65):
        average_defect_energy = F(count, count * count) * same
        assert average_defect_energy == F(1, 2 * count)
        average_packet_energy = F(1, 2) + average_defect_energy
        assert average_packet_energy == F(count + 1, 2 * count)


def check_process_privacy_and_horizontal_entropy() -> None:
    outputs = (-1, 1)
    for length in range(1, 5):
        selector_words = tuple(product(range(4), repeat=length))
        output_words = tuple(product(outputs, repeat=length))
        for fixed in selector_words:
            left_counts = {word: 0 for word in output_words}
            right_counts = {word: 0 for word in output_words}
            for other in selector_words:
                left_counts[tuple(B[fixed[n]][other[n]] for n in range(length))] += 1
                right_counts[tuple(B[other[n]][fixed[n]] for n in range(length))] += 1
            assert set(left_counts.values()) == {2 ** length}
            assert set(right_counts.values()) == {2 ** length}

        # A two-atom partition of iid row labels has all 2^length words.
        parity_names = {tuple(letter % 2 for letter in word)
                        for word in selector_words}
        assert len(parity_names) == 2 ** length


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope_wording() -> None:
    primary = normalized(ROOT / "r844_weighted_schmidt_cycle_release_attack.md")
    audit = normalized(REPORT)
    for phrase in (
        "first `k` and then `j`",
        "weakly in `l^1` against `l^infinity`",
        "a countable product of a mixing probability transformation is mixing",
        "conversion of independent replica labels into powers destroys zero entropy",
        "it is a firewall, not a counterexample to the graph theorem",
        "g_graph-origin-schmidt-cycle-release",
        "multiple mixing theorem; open",
        "same-one-t graph-origin counterexample; none",
    ):
        assert phrase in primary, phrase

    for phrase in (
        "accepted unchanged",
        "weak l1 defect expansion and pointwise nonnegativity: pass",
        "orthogonal-defect van-der-corput rate 1/n: pass",
        "countable diagonal product mixing and zero entropy: pass",
        "horizontal iid row shift has positive entropy: pass",
        "balanced rank-two common/defect energies pointwise 1/2: pass",
        "ordinary twofold mixing releases the four-time purity core: open",
        "multiple mixing theorem: open",
        "same-one-t graph-origin counterexample: none",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins_and_primary_manifest()
    check_purity_and_defect_nonnegativity()
    check_complex_packet_operator_conventions()
    check_balanced_frames_readers_and_replica_grams()
    check_pointwise_defects_and_cesaro_rate()
    check_process_privacy_and_horizontal_entropy()
    check_scope_wording()
    print("R-849 frozen R-844 provenance/operator/purity ledger: PASS")
    print("R-849 defect density/replica Grams/VdC rate: PASS")
    print("R-849 entropy and balanced rank-two firewall scope: PASS")
    print("R-849 scalar-power graph-origin trace release: OPEN")


if __name__ == "__main__":
    main()

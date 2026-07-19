#!/usr/bin/env python3
"""Independent hostile checks for R-842 auditing R-838.

The checker adds a genuinely complex reroot adjoint ledger, exact nested
all-six-separation arithmetic, a broad rational exterior-constant sweep, and
a two-time complete-process test of the balanced rank-two firewall.

It does not prove the Schmidt-cycle trace release, fourfold or multiple
mixing, exclusion of the lacunary decoder, or a graph-origin counterexample.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r838_graph_origin_protected_feature_elimination_hostile.md"

PINNED = {
    "r838_graph_origin_protected_feature_elimination_attack.md":
        "56187bcf6bff32f18916664d4580ba0530ac97af78cf4afec79007d47999fb59",
    "verify_r838_graph_origin_protected_feature_elimination_attack.py":
        "a93af4ae1bf3247de2aeccc62fbb29f4dfd1a78b6969db84cfd2e1b4da4a24dd",
    "graph_origin_protected_feature_elimination_r838.sha256":
        "57610d4404319623e36e85ee0aa641144da95dca3f58ab7fd1b0edad49f1515f",
    "r835_finite_rank_moving_graph_identifiability_attack.md":
        "729b24819f5192e608b0e846956b88109d3894b7319e61447af9163126060c7d",
    "r830_finite_rank_section_law_rigidity_attack.md":
        "0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def transpose_conjugate(matrix):
    return tuple(tuple(matrix[row][column].conjugate()
                       for row in range(len(matrix)))
                 for column in range(len(matrix[0])))


def matmul(left, right):
    right_star = tuple(tuple(right[row][column]
                             for row in range(len(right)))
                       for column in range(len(right[0])))
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in right_star)
                 for row in left)


def diagonal(values):
    size = len(values)
    return tuple(tuple(values[row] if row == column else 0j
                       for column in range(size))
                 for row in range(size))


def shift_vector(vector, amount):
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def shift_matrix(size, amount):
    return tuple(tuple(complex(int(column == (row + amount) % size))
                       for column in range(size))
                 for row in range(size))


def check_complex_adjoint_and_both_products() -> None:
    size = 17
    a, b = 4, 11
    d = b - a
    f = tuple(complex((5 * x + 2) % 13 - 6,
                      (7 * x * x + 3) % 11 - 5)
              for x in range(size))
    z_packet = matmul(
        diagonal(shift_vector(f, -b)),
        shift_matrix(size, -d),
    )
    y_packet = matmul(
        diagonal(shift_vector(tuple(value.conjugate() for value in f), -a)),
        shift_matrix(size, d),
    )
    assert transpose_conjugate(z_packet) == y_packet

    # Keep the finite model exact: abs(z) ** 2 takes an avoidable floating
    # square-root round trip and can differ from an integer by one ulp.
    modulus_squared = tuple(complex(value.real * value.real
                                    + value.imag * value.imag)
                           for value in f)
    assert matmul(y_packet, z_packet) \
           == diagonal(shift_vector(modulus_squared, -a))
    assert matmul(z_packet, y_packet) \
           == diagonal(shift_vector(modulus_squared, -b))


def check_nested_limit_and_all_six_differences() -> None:
    # An exact arithmetic shadow of the legal triangular selection.  The
    # scalar error is outer_error(j)+inner_error(j,k); k=j^3 realizes the
    # iterated limit without identifying the two indices.
    theta = F(2, 5)
    errors = []
    for outer in range(10, 80, 10):
        inner = outer ** 3
        crossed = theta + F(1, outer) + F(outer, inner)
        errors.append(abs(crossed - theta))
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))

    minima = []
    for outer in range(1, 7):
        # a_j,b_j,d_j all escape; choose a much later inner row.
        a_j = 10 ** (2 * outer)
        b_j = 3 * a_j
        inner_index = 2 * outer + 1
        a_k = 10 ** (2 * inner_index)
        b_k = 3 * a_k
        times = (-b_j, a_j - b_j, -b_k, a_k - b_k)
        differences = tuple(abs(left - right)
                            for left, right in combinations(times, 2))
        assert len(differences) == 6
        assert all(value > 0 for value in differences)
        assert abs(times[0] - times[1]) == abs(a_j)
        assert abs(times[2] - times[3]) == abs(a_k)
        minima.append(min(differences))
    assert all(later > earlier for earlier, later in zip(minima, minima[1:]))


def elementary_symmetric(values, order):
    return sum((product_values(tuple(values[index] for index in indices))
                for indices in combinations(range(len(values)), order)), F(0))


def product_values(values):
    answer = F(1)
    for value in values:
        answer *= value
    return answer


def positive_compositions(total, parts, prefix=()):
    if parts == 1:
        yield prefix + (total,)
        return
    for first in range(1, total - parts + 2):
        yield from positive_compositions(total - first, parts - 1,
                                         prefix + (first,))


def check_exterior_constants_broadly() -> None:
    for rank in range(2, 6):
        for denominator in range(rank, 11):
            for numerators in positive_compositions(denominator, rank):
                theta = tuple(F(value, denominator) for value in numerators)
                assert sum(theta, F(0)) == 1
                assert max(theta) < 1
                for order in range(1, rank + 1):
                    exterior_trace = elementary_symmetric(theta, order)
                    bound = F(comb(rank, order), rank ** order)
                    same_trace = F(comb(rank, order))
                    assert 0 < exterior_trace <= bound
                    assert exterior_trace < same_trace
                determinant = product_values(theta)
                assert determinant <= F(1, rank ** rank)
                # The full exterior half-gain squared equals determinant and
                # is strictly below one; no square roots are needed.
                assert 0 < determinant < 1


B_MATRIX = (
    (1, 1, -1, -1),
    (-1, 1, 1, -1),
    (-1, -1, 1, 1),
    (1, -1, -1, 1),
)


def check_two_time_complete_process_firewall() -> None:
    selector_words = tuple(product(range(4), repeat=2))
    triples = []
    for left in selector_words:
        for right in selector_words:
            output = tuple(B_MATRIX[left[time]][right[time]]
                           for time in range(2))
            triples.append((left, right, output))

    total = len(triples)
    assert total == 256
    for selector_index in (0, 1):
        pair_law = Counter((triple[selector_index], triple[2])
                           for triple in triples)
        selector_law = Counter(triple[selector_index] for triple in triples)
        output_law = Counter(triple[2] for triple in triples)
        for selector in selector_law:
            for output in output_law:
                assert pair_law[(selector, output)] * total \
                       == selector_law[selector] * output_law[output]
    assert Counter(triple[2] for triple in triples) \
           == Counter({word: 64 for word in product((-1, 1), repeat=2)})


def check_four_time_release_scope() -> None:
    # One crossed packet entry contains four fixed centered functions at
    # four labels.  Pair separation supplies six differences, but reducing
    # the expectation to the product of four means is a fourfold release.
    labels = ("-b_j", "-d_j", "-b_k", "-d_k")
    functions = ("conjugate(f)", "conjugate(phi_r)", "f", "phi_t")
    assert len(labels) == len(functions) == 4
    assert len(tuple(combinations(labels, 2))) == 6
    centered = {function: True for function in functions}
    assert all(centered.values())


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "**pass. no primary repair required.**",
        "g_graph-origin-schmidt-cycle-release",
        "the order in (5.2) is essential",
        "all six pairwise differences escaping",
        "its gain is at most `r^(-r/2)<1`",
        "complete **second-order** time-window ledger",
        "not a consequence of pairwise mixing",
        "trace release is silently assumed fourfold mixing; false",
        "multiple mixing proved; no",
        "graph-origin counterexample constructed; no",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_complex_adjoint_and_both_products()
    check_nested_limit_and_all_six_differences()
    check_exterior_constants_broadly()
    check_two_time_complete_process_firewall()
    check_four_time_release_scope()
    check_report_scope()
    print("R-842 hostile audit of R-838: PASS")


if __name__ == "__main__":
    main()

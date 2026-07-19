#!/usr/bin/env python3
"""Independent exact checks for the R-831 hostile audit of R-826.

The checker verifies the repaired primary pins, endpoint factoring and
projective bounds, finite graph-catalogue interpolation with transpose
symmetrization, P0 covariance, strict loss, the Cantor endpoint gap, exact
outer-mask proper faces, and the finite-versus-growing decoder ledger.

It does not prove infinite fixed-payload interpolation, uniform projective
control, a zero-entropy one-system realization of the outer mask, response
saturation, multiple mixing, or a graph-origin counterexample.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r826_response_minimal_masked_common_root_attack.md"
AUDIT_REPORT = ROOT / "audit_r826_response_minimal_masked_common_root_hostile.md"

PINNED = {
    "r826_response_minimal_masked_common_root_attack.md":
        "da50990516dbadbc77d718977b5a081fec6bc62ae3d26592451bec0631a73ff5",
    "verify_r826_response_minimal_masked_common_root.py":
        "419860286e7ebd50aa7fbb4316f1771356884d65e0aa729b954618e701ac7bb9",
    "response_minimal_masked_common_root_r826.sha256":
        "6433b995a5b411741c082a442d3f79c2b31026301599e05869fc75b97c82518f",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "r824_marked_average_gamma_saturation_attack.md":
        "4ede947307a1ec5073ae8861740c0748c813bd28f6922bcd9f93e3310c4c870e",
    "r825_strict_channel_amplification_attack.md":
        "eae0bece4cbd5066ea3fa1c6a0d4aecd5703ad9b666fb022f5671aa6f8e4f349",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vec = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def shift(vector: Vec, amount: int) -> Vec:
    size = len(vector)
    return tuple(vector[(index + amount) % size] for index in range(size))


def add(left: Vec, right: Vec) -> Vec:
    return tuple(a + b for a, b in zip(left, right))


def scale(value: F, vector: Vec) -> Vec:
    return tuple(value * entry for entry in vector)


def pointwise(left: Vec, right: Vec) -> Vec:
    return tuple(a * b for a, b in zip(left, right))


def endpoint_from_terms(terms: tuple[tuple[Vec, Vec], ...], n: int) -> Vec:
    answer = tuple(F(0) for _ in terms[0][0])
    for left, right in terms:
        answer = add(answer, pointwise(left, shift(right, n)))
    return answer


def check_endpoint_factoring_and_projective_bound() -> None:
    terms = (
        ((F(2), F(-1), F(0), F(3), F(1)),
         (F(1), F(0), F(-2), F(2), F(3))),
        ((F(0), F(1), F(1), F(-1), F(2)),
         (F(2), F(-2), F(1), F(0), F(1))),
    )
    projective_upper = sum(
        max(abs(x) for x in left) * max(abs(x) for x in right)
        for left, right in terms
    )
    for total in range(-7, 8):
        for x in range(-7, 8):
            lhs = tuple(F(0) for _ in range(5))
            for left, right in terms:
                lhs = add(lhs, pointwise(shift(left, x), shift(right, total - x)))
            rhs = shift(endpoint_from_terms(terms, total - 2 * x), x)
            assert lhs == rhs
            assert max(abs(value) for value in rhs) <= projective_upper

    # The tensor defines a matrix, and graph restriction of that matrix is
    # exactly B_n.  Hence the value is representation-independent.
    matrix = tuple(
        tuple(sum((left[a] * right[b] for left, right in terms), F(0))
              for b in range(5))
        for a in range(5)
    )
    for n in range(-7, 8):
        restriction = tuple(matrix[a][(a + n) % 5] for a in range(5))
        assert restriction == endpoint_from_terms(terms, n)


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix)))


def matrix_average(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple((a + b) / 2 for a, b in zip(row_a, row_b))
                 for row_a, row_b in zip(left, right))


def graph_restriction(matrix: Matrix, n: int) -> Vec:
    size = len(matrix)
    return tuple(matrix[a][(a + n) % size] for a in range(size))


def check_finite_graph_catalogue_and_symmetrization() -> None:
    # A finite cyclic model tests the exact disjoint-graph and transpose
    # algebra.  The report's aperiodicity argument supplies disjointness
    # modulo null sets in the genuine system.
    size = 13
    positive = (1, 3, 5)
    signed = positive + tuple(-n for n in positive)
    assert len({n % size for n in signed}) == len(signed)

    targets: dict[int, Vec] = {}
    for n in positive:
        target = tuple(F((7 * a + 3 * n) % 17 - 8, 5) for a in range(size))
        targets[n] = target
        targets[-n] = shift(target, -n)
        assert targets[n] == shift(targets[-n], n)

    # Put each target directly on its disjoint graph.  A finite matrix is a
    # finite sum of bounded rectangle delta tensors.
    raw = [[F(0) for _ in range(size)] for _ in range(size)]
    occupied = set()
    for n in signed:
        for a in range(size):
            location = (a, (a + n) % size)
            assert location not in occupied
            occupied.add(location)
            raw[location[0]][location[1]] = targets[n][a]
    raw_matrix = tuple(tuple(row) for row in raw)
    for n in signed:
        assert graph_restriction(raw_matrix, n) == targets[n]

    # Transpose relation and legal symmetrization preserve every compatible
    # graph target exactly.
    raw_transpose = transpose(raw_matrix)
    for n in signed:
        assert graph_restriction(raw_transpose, n) == shift(
            graph_restriction(raw_matrix, -n), n
        )
    symmetric = matrix_average(raw_matrix, raw_transpose)
    assert symmetric == transpose(symmetric)
    for n in signed:
        assert graph_restriction(symmetric, n) == targets[n]


def q_map(vector: Vec) -> Vec:
    return ((vector[0] + vector[2]) / 2, (vector[1] + vector[3]) / 2)


def ur_map(vector: Vec) -> Vec:
    return (vector[1], vector[0], vector[3], vector[2])


def u_map(vector: Vec) -> Vec:
    return (vector[1], vector[0])


def p0_map(vector: Vec) -> Vec:
    first = (vector[0] + vector[2]) / 2
    second = (vector[1] + vector[3]) / 2
    return (first, second, first, second)


def norm_squared(vector: Vec) -> F:
    return sum((value * value for value in vector), F(0))


def check_p0_covariance_and_minimality() -> None:
    for values in product(range(-2, 3), repeat=4):
        vector = tuple(map(F, values))
        assert q_map(ur_map(vector)) == u_map(q_map(vector))
        assert p0_map(ur_map(vector)) == ur_map(p0_map(vector))
        assert q_map(p0_map(vector)) == q_map(vector)

        residual = add(vector, scale(F(-1), p0_map(vector)))
        assert q_map(residual) == (0, 0)
        assert norm_squared(vector) == norm_squared(p0_map(vector)) + norm_squared(residual)

    # Adding any kernel vector to P0h can only increase its norm.
    h = (F(4), F(-1), F(2), F(3))
    minimal = p0_map(h)
    for a, b in product(range(-5, 6), repeat=2):
        kernel = (F(a), F(b), F(-a), F(-b))
        candidate = add(minimal, kernel)
        assert q_map(candidate) == q_map(h)
        assert norm_squared(candidate) >= norm_squared(minimal)


def check_strict_loss() -> None:
    rho = F(3, 5)
    output = F(7, 3)
    minimal_input = output / rho
    defect = minimal_input ** 2 - output ** 2
    lower_bound = (rho ** -2 - 1) * output ** 2
    assert defect == lower_bound > 0

    # Kernel energy changes the input norm but not the output and is removed
    # by P0; the strict residual loss remains.
    with_kernel = minimal_input ** 2 + F(25)
    assert with_kernel - output ** 2 > defect


def cantor_packet(depth: int) -> tuple[int, tuple[int, ...]]:
    c = sum(3 ** j for j in range(depth))
    packet = tuple(
        sum(bit * 3 ** j for j, bit in enumerate(bits))
        for bits in product((0, 1), repeat=depth - 1)
    )
    return c, packet


def check_zero_entropy_endpoint_gap_arithmetic() -> None:
    for depth in range(2, 9):
        c, packet = cantor_packet(depth)
        differences = tuple(c - 2 * x for x in packet)
        expected = (3 ** (depth - 1) + 1) // 2
        assert min(differences) == expected
        assert all(value > 0 for value in differences)
    assert (3 ** 8 + 1) // 2 > (3 ** 4 + 1) // 2


def outer_mask_law(k: int, observations: int, rho: F):
    law = defaultdict(F)
    p_plus = (1 + rho) / 2
    for shares in product((-1, 1), repeat=k):
        parity = 1
        for share in shares:
            parity *= share
        for noise in product((-1, 1), repeat=observations):
            probability = F(1, 2 ** k)
            for value in noise:
                probability *= p_plus if value == 1 else 1 - p_plus
            grouped = tuple(parity * value for value in noise)
            law[tuple(shares) + (grouped,)] += probability
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices: tuple[int, ...]):
    answer = defaultdict(F)
    for roles, probability in law.items():
        answer[tuple(roles[index] for index in indices)] += probability
    return answer


def check_outer_mask_faces_and_finite_error() -> None:
    rho = F(1, 2)
    for k, observations in ((2, 3), (3, 3), (3, 5)):
        law = outer_mask_law(k, observations, rho)
        role_count = k + 1
        singles = [marginal(law, (index,)) for index in range(role_count)]

        for mask in range(1, (1 << role_count) - 1):
            indices = tuple(i for i in range(role_count) if mask & (1 << i))
            actual = marginal(law, indices)
            supports = [tuple(key[0] for key in singles[i]) for i in indices]
            expected = defaultdict(F)
            for values in product(*supports):
                probability = F(1)
                for index, value in zip(indices, values):
                    probability *= singles[index][(value,)]
                expected[values] = probability
            assert dict(actual) == dict(expected), (k, observations, indices)

        error = F(0)
        full_correlation = F(0)
        for roles, probability in law.items():
            shares, grouped = roles[:k], roles[k]
            parity = 1
            for share in shares:
                parity *= share
            decoder = 1 if sum(grouped) > 0 else -1
            if decoder != parity:
                error += probability
            full_correlation += probability * parity * grouped[0]
        assert F(0) < error < F(1, 2)  # finite M is not a hard decoder
        assert full_correlation == rho  # full joining is nonproduct

    errors = []
    for observations in (1, 3, 5, 7, 9):
        law = outer_mask_law(2, observations, rho)
        error = F(0)
        for roles, probability in law.items():
            parity = roles[0] * roles[1]
            decoder = 1 if sum(roles[2]) > 0 else -1
            if decoder != parity:
                error += probability
        errors.append(error)
    assert all(left > right for left, right in zip(errors, errors[1:]))
    assert all(error > 0 for error in errors)


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(PRIMARY_REPORT)
    audit = normalized(AUDIT_REPORT)
    primary_required = (
        "canonical payload-independent sufficient quotient",
        "bounded rectangle functions are dense in `l2(tau_f)`",
        "symmetrizing `zeta` preserves the simultaneous approximation",
        "its projective norm need not remain bounded as `f` grows",
        "mixing rank-one zero-entropy transformation",
        "deterministic perfect-secret factor only if the asymptotically hard",
        "static probability-space isomorphism is insufficient",
        "universal multiple mixing theorem; open",
        "graph-origin counterexample; none claimed",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "accepted after one scope repair",
        "minimality of that quotient among every response equivalence; not claimed",
        "finite masked joining automatically has a deterministic secret; false",
        "zero-entropy one-t graph realization of the mask; open",
        "universal multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_endpoint_factoring_and_projective_bound()
    check_finite_graph_catalogue_and_symmetrization()
    check_p0_covariance_and_minimality()
    check_strict_loss()
    check_zero_entropy_endpoint_gap_arithmetic()
    check_outer_mask_faces_and_finite_error()
    check_scope()
    print("R-831 hostile audit of R-826: PASS")
    print("verified: finite symmetric interpolation, P0/strict loss, outer faces")
    print("scope: infinite payload and one-system graph mask remain open")


if __name__ == "__main__":
    main()

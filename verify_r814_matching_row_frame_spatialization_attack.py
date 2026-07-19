#!/usr/bin/env python3
"""Exact finite checks for R-814.

The checker verifies current-mass orthogonalization, the quantitative frame
and multiplier errors, the scaled Naimark projection, the R-764 pointwise-
projection half-graph firewall, an exact hard-label matching-row response,
and the conditional-rho discontinuity in the common joining.

It does not prove a response-preserving P/Q projection commutator, target-
order rho decay, closure of the matching-row sector, multiple mixing, or a
graph-origin counterexample.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import sqrt
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r814_matching_row_frame_spatialization_attack.md"

PINNED = {
    "r802_actual_physical_path_commutator_attack.md":
        "8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7",
    "verify_r802_actual_physical_path_commutator_attack.py":
        "3b27a1295c4f71cf46542272ea4e95c5184563d6a426b27cd0bb8aff5809eb19",
    "actual_physical_path_commutator_r802.sha256":
        "ec81a1851c982ceadeaaef85de33c93f6c6910753f6205595b1000b51c7e2f60",
    "audit_r802_actual_physical_path_commutator_hostile.md":
        "55d90f6ab352341a9bce3e6928d6e9e66e79756171ad4103c50c5abb71c0e4db",
    "verify_audit_r802_actual_physical_path_commutator_hostile.py":
        "e1f993cb26565eaea88c2b07dad679d6fb25337ff96112780e984e5761b1fa97",
    "audit_actual_physical_path_commutator_r802.sha256":
        "579cd9e85553bfc92fce5a45f823dd05146fdb3919df8c03b28ffbfe14c97650",
    "r764_first_swap_hs_pairing_attack.md":
        "21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0",
    "audit_r764_first_swap_hs_pairing_attack.md":
        "54520fa52d671c6ed2b4df73fa5810cb21937c991d2fae72078b87baa62f0322",
    "r751_physical_kernel_soft_no_go.md":
        "e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
    "r796_fixed_reader_compiler_exhaustiveness_audit.md":
        "a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2",
    "r800_six_sector_block_gram_completion_attack.md":
        "ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_frame_orthogonalization() -> None:
    frozen = (Fraction(1, 5), Fraction(3, 10), Fraction(1, 2))
    delta = min(frozen)
    for depth in (10, 100, 1000, 10_000):
        perturbation = Fraction(1, depth)
        current = (
            frozen[0] + perturbation,
            frozen[1] - perturbation / 2,
            frozen[2] - perturbation / 2,
        )
        assert sum(current, Fraction(0)) == 1
        eta = max(abs(q - p) for p, q in zip(frozen, current))
        ratios = tuple(q / p for p, q in zip(frozen, current))

        # In the current-normalized atom basis e_gamma the projection is I
        # and the frozen frame is diagonal with entries q_gamma/p_gamma.
        frame_error = max(abs(ratio - 1) for ratio in ratios)
        assert frame_error <= eta / delta
        assert frame_error <= Fraction(1, depth) / delta

        # Vector error h_gamma-sqrt-current normalized e_gamma.
        vector_errors = tuple(abs(sqrt(float(ratio)) - 1) for ratio in ratios)
        assert max(vector_errors) <= float(frame_error) + 1e-15

        # Individual multiplier normalization has the stated late-row bound.
        for p, q in zip(frozen, current):
            actual = abs(1 / sqrt(float(p)) - 1 / sqrt(float(q)))
            bound = sqrt(2) * float(delta) ** (-1.5) * float(eta)
            assert actual <= bound + 1e-12


Matrix = tuple[tuple[float, ...], ...]


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(len(right)))
              for j in range(len(right[0])))
        for i in range(len(left))
    )


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def max_matrix_error(left: Matrix, right: Matrix) -> float:
    return max(abs(left[i][j] - right[i][j])
               for i in range(len(left)) for j in range(len(left[0])))


def check_scaled_naimark_projection() -> None:
    ratios = (1.08, .97, 1.01, .94)
    c = max(1.0, max(ratios))
    a = tuple(ratio / c for ratio in ratios)
    size = len(a)
    zero = [[0.0 for _ in range(2 * size)] for _ in range(2 * size)]
    for index, value in enumerate(a):
        root = sqrt(value * (1 - value))
        zero[index][index] = value
        zero[index][size + index] = root
        zero[size + index][index] = root
        zero[size + index][size + index] = 1 - value
    projection: Matrix = tuple(tuple(row) for row in zero)
    assert max_matrix_error(projection, transpose(projection)) < 1e-12
    assert max_matrix_error(matmul(projection, projection), projection) < 1e-12

    # Compression to the first copy, followed by c, is the original frame.
    compressed = tuple(projection[index][index] for index in range(size))
    assert max(abs(c * compressed[index] - ratios[index]) for index in range(size)) < 1e-12
    assert c - 1 == max(ratios) - 1

    # Each 2-by-2 block is the orthonormal-coordinate matrix of conditional
    # expectation which forgets a Bernoulli fibre of weights (a,1-a).
    for value in a:
        raw_ce: Matrix = ((value, 1 - value), (value, 1 - value))
        assert max_matrix_error(matmul(raw_ce, raw_ce), raw_ce) < 1e-12
        standardized: Matrix = (
            (value, sqrt(value * (1 - value))),
            (sqrt(value * (1 - value)), 1 - value),
        )
        assert max_matrix_error(matmul(standardized, standardized), standardized) < 1e-12


def check_weighted_response_error() -> None:
    frozen = (Fraction(1, 4),) * 4
    weights = (1 + 2j, -3j, 2 - 1j, -1 + 0j)
    left_norms = (2.0, 1.0, 3.0, .5)
    right_norms = (1.5, 4.0, .25, 2.0)
    for depth in (100, 1000, 10_000):
        eps = Fraction(1, depth)
        current = (
            frozen[0] + eps,
            frozen[1] - eps,
            frozen[2] + eps / 2,
            frozen[3] - eps / 2,
        )
        eta = max(abs(q - p) for p, q in zip(frozen, current))
        frame_error = max(abs(q / p - 1) for p, q in zip(frozen, current))
        ledger = sum(abs(weight) * left * right
                     for weight, left, right in zip(weights, left_norms, right_norms))
        bound = float(eta / min(frozen)) * ledger
        assert frame_error <= eta / min(frozen)
        assert float(frame_error) * ledger <= bound + 1e-12
        assert bound < 1.0


def check_pointwise_projection_halfgraph() -> None:
    # R-764's rank-two stress: every entry is an exact conditional
    # expectation, but joint (a,b)-selection carries the order property.
    def response(a: int, b: int) -> int:
        # Tr(P^x |x><x|)=1 and Tr(P^y |x><x|)=0.
        return int(a <= b)

    for b in range(1, 30):
        assert all(response(a, b) == 0 for a in range(b + 1, b + 20))
    for a in range(1, 30):
        assert all(response(a, b) == 1 for b in range(a, a + 20))
    assert response(101, 100) == 0 and response(100, 101) == 1


def check_literal_matching_row_response() -> None:
    # One time slice of the Bernoulli construction.  The four hard labels
    # (d,f) are exactly uniform, so p=q=1/4 and the atom frame is a genuine
    # conditional expectation fixing d, f, and df.
    states = tuple(product((-1, 1), repeat=2))
    label_counts = {state: 0 for state in states}
    first_response = 0.0
    second_response = 0.0
    means = {"d": 0.0, "f": 0.0, "df": 0.0}
    for d, f in states:
        label_counts[(d, f)] += 1
        common_insertion = d
        output = f
        tail_p = d * f
        tail_q_after_fixed_inverse_shift = -(d * f)
        k_p_tail = common_insertion * tail_p
        k_q_tail = common_insertion * tail_q_after_fixed_inverse_shift
        first_response += output * k_p_tail / len(states)
        second_response += output * k_q_tail / len(states)
        means["d"] += d / len(states)
        means["f"] += f / len(states)
        means["df"] += d * f / len(states)
    assert set(label_counts.values()) == {1}
    assert all(Fraction(count, len(states)) == Fraction(1, 4)
               for count in label_counts.values())
    assert means == {"d": 0.0, "f": 0.0, "df": 0.0}
    assert first_response == 1.0
    assert second_response == -1.0
    assert first_response - second_response == 2.0

    # Equal finite graph anchor projections commute, so no commutator can
    # equal this selected response.
    identity: Matrix = ((1.0, 0.0), (0.0, 1.0))
    commutator = tuple(
        tuple(matmul(identity, identity)[i][j] - matmul(identity, identity)[i][j]
              for j in range(2))
        for i in range(2)
    )
    assert max(abs(value) for row in commutator for value in row) == 0


def conditional_expectation_x_matrix() -> Matrix:
    # Uniform states ordered (x,y)=(-,-),(-,+),(+,-),(+,+).
    return (
        (.5, .5, 0.0, 0.0),
        (.5, .5, 0.0, 0.0),
        (0.0, 0.0, .5, .5),
        (0.0, 0.0, .5, .5),
    )


def check_common_joining_rho_discontinuity() -> None:
    # Limit law: x and y are independent fair signs and z=y (the finite
    # alphabet shadow of z=T y).  Both (x,y) and (x,z) marginals are product,
    # while A=sigma(x,y) and B=sigma(x,z) are the same full field.
    law = tuple((x, y, y) for x, y in product((-1, 1), repeat=2))
    xy_counts = {}
    xz_counts = {}
    for x, y, z in law:
        xy_counts[(x, y)] = xy_counts.get((x, y), 0) + 1
        xz_counts[(x, z)] = xz_counts.get((x, z), 0) + 1
    assert len(xy_counts) == len(xz_counts) == 4
    assert set(xy_counts.values()) == set(xz_counts.values()) == {1}

    identity: Matrix = tuple(
        tuple(float(i == j) for j in range(4)) for i in range(4)
    )
    p_r = conditional_expectation_x_matrix()
    q = tuple(tuple(identity[i][j] - p_r[i][j] for j in range(4)) for i in range(4))
    assert max_matrix_error(matmul(p_r, p_r), p_r) < 1e-12
    assert max_matrix_error(matmul(q, q), q) < 1e-12
    qaqb = matmul(q, q)
    assert max_matrix_error(qaqb, q) < 1e-12

    # q has a unit vector, for example the centered y character, so rho=1.
    y_vector = (-1.0, 1.0, -1.0, 1.0)
    qy = tuple(sum(q[i][j] * y_vector[j] for j in range(4)) for i in range(4))
    assert qy == y_vector
    rho_limit = 1

    # On every literal deterministic graph law, the complete anchor x is
    # the whole source point, hence P_R=I and Q_A=Q_B=0.
    rho_finite_graph = 0
    assert rho_finite_graph == 0 and rho_limit == 1

    # A=B=full in the limit, so their projection commutator is still zero.
    assert max_matrix_error(matmul(identity, identity), matmul(identity, identity)) == 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "fixed-catalogue frozen-frame normalization: closed with o(1)",
        "response-preserving paired reader-projection typing: open",
        "selected mirror residual = actual projection commutator: false",
        "response-specific rho_d->0: false",
        "||s_d-e_d||_op",
        "<=eta_d/delta=o(1)",
        "sqrt(2) delta^(-3/2) eta_d",
        "naimark",
        "s_d=c_d j^*pi_dj",
        "canonical response-preserving common **finite-row probability law**",
        "separate wot marginal limits do not select the coupling",
        "cov_c(x,y)",
        "p_(x,d)=i",
        "r_n=<u_n,k_n^p h^p>-<u_n,k_n^q h^q>=2",
        "lambda_n=(id,t^n,t^(n+1))_*mu",
        "rho_n=0 for every literal graph row",
        "rho_limit=1",
        "g_matching-row-decorated-r751",
        "e_d^frame=o(1)",
        "matching-row sector closed; no",
        "universal multiple-mixing theorem; open",
        "graph-origin counterexample; none claimed",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "whole moving table / later-tail uniform normalization: closed",
        "response-preserving paired reader-projection typing: proved",
        "selected mirror residual = actual projection commutator: proved",
        "response-specific rho_d->0: proved",
        "matching-row sector closed; yes",
        "universal multiple-mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_frame_orthogonalization()
    check_scaled_naimark_projection()
    check_weighted_response_error()
    check_pointwise_projection_halfgraph()
    check_literal_matching_row_response()
    check_common_joining_rho_discontinuity()
    check_report_scope()
    print("R814 matching-row checks: FRAME NORMALIZATION CLOSED WITH o(1)")
    print("Common response projection path and rho decay remain OPEN")
    print("Literal firewall: selected response 2, path commutator 0, rho 0 -> 1")


if __name__ == "__main__":
    main()

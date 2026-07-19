#!/usr/bin/env python3
"""Exact finite checks for R-824.

The checker verifies the empirical-covariance trace identity, the
conditional two-replica difference-kernel identity, the diagonal/offdiagonal
Gram firewall, randomized-row interpolation, the N versus N^2 diagonal
washing, preservation of expected defect under a random block subcube, the
literal orthogonal-endpoint leaf firewall, and the response-invisible
direct-sum augmentation.

It does not prove response-minimal graph-payload compression, average-Gamma
saturation for the canonical compiler family, an attained decoder/PID
contradiction, the universal multiple-mixing theorem, or a counterexample.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r824_marked_average_gamma_saturation_attack.md"

PINNED = {
    "r817_graph_origin_norm_attainment_attack.md":
        "fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d",
    "audit_r817_graph_origin_norm_attainment_hostile.md":
        "e4ab25e8a98ead0393edaacf9f7ccc867b8b58bd9e75787717826c6a1731db2d",
    "r791_carre_du_champ_multiplicative_domain_attack.md":
        "d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r810_current_energy_crossed_variance_comparison_attack.md":
        "59dabafe6c3545f7492216ccd191e8bb7fec82affd9b29943de1bdb4d9135ae2",
    "r812_physical_replica_invariant_secret_unification_attack.md":
        "09ce1e9869d10a5230cc7580690aaef2694468800607c6686b45bca225356a41",
    "r789_same_sequence_full_top_equivalence_audit.md":
        "134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005",
    "r788_strict_cofinal_two_leaf_product_gate.md":
        "a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061",
    "r815_hard_response_equality_pid_frontier_attack.md":
        "cea149184237f4ee7beb4c7a7cdc548690385c38e57564c63e1abac3ccf80726",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Vec = tuple[F, ...]


def dot(a: Vec, b: Vec) -> F:
    return sum((x * y for x, y in zip(a, b)), F(0))


def norm2(a: Vec) -> F:
    return dot(a, a)


def scale(c: F, a: Vec) -> Vec:
    return tuple(c * x for x in a)


def add(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))


def diagonal_map(q: Vec, a: Vec) -> Vec:
    return tuple(x * y for x, y in zip(q, a))


def check_trace_identity() -> None:
    weights = (F(1, 6), F(1, 3), F(1, 2))
    leaves = (
        (F(2), F(-1), F(3)),
        (F(0), F(4), F(-2)),
        (F(1), F(2), F(1)),
    )
    q = (F(1), F(1, 2), F(0))

    trace_k = sum((w * norm2(h) for w, h in zip(weights, leaves)), F(0))
    trace_qkq = sum(
        (w * norm2(diagonal_map(q, h)) for w, h in zip(weights, leaves)),
        F(0),
    )
    average_defect = sum(
        (w * (norm2(h) - norm2(diagonal_map(q, h)))
         for w, h in zip(weights, leaves)),
        F(0),
    )
    assert sum(weights, F(0)) == 1
    assert average_defect == trace_k - trace_qkq
    assert average_defect > 0

    # The Hilbert--Schmidt square ||(I-Q*Q)^(1/2)V||_HS^2 is the
    # same weighted coordinate sum, without introducing square roots.
    hs_square = sum(
        (w * sum(((1 - qi * qi) * hi * hi for qi, hi in zip(q, h)), F(0))
         for w, h in zip(weights, leaves)),
        F(0),
    )
    assert hs_square == average_defect


def conditional_mean(h: Vec, labels: tuple[int, ...]) -> Vec:
    sums: dict[int, F] = {}
    counts: dict[int, int] = {}
    for value, label in zip(h, labels):
        sums[label] = sums.get(label, F(0)) + value
        counts[label] = counts.get(label, 0) + 1
    means = {label: sums[label] / counts[label] for label in sums}
    return tuple(means[label] for label in labels)


def mean_square(h: Vec) -> F:
    return norm2(h) / len(h)


def check_conditional_two_replica_kernel() -> None:
    labels = (0, 0, 1, 1)
    leaves = (
        (F(3), F(-1), F(2), F(4)),
        (F(0), F(2), F(-3), F(1)),
        (F(5), F(1), F(0), F(-2)),
    )
    weights = (F(1, 4), F(1, 4), F(1, 2))

    average_defect = sum(
        (w * (mean_square(h) - mean_square(conditional_mean(h, labels)))
         for w, h in zip(weights, leaves)),
        F(0),
    )

    # Each of two fibers has source mass 1/2; its four ordered replica
    # pairs have conditional mass 1/4.  Thus every within-fiber ordered
    # pair has mass 1/8.
    relative_square = F(0)
    diagonal_values = []
    for a in range(4):
        c_aa = sum(
            (w * (h[a] - h[a]) ** 2 / 2 for w, h in zip(weights, leaves)),
            F(0),
        )
        diagonal_values.append(c_aa)
        for ap in range(4):
            if labels[a] != labels[ap]:
                continue
            kernel = sum(
                (w * (h[a] - h[ap]) ** 2 / 2
                 for w, h in zip(weights, leaves)),
                F(0),
            )
            relative_square += kernel / 8

    assert diagonal_values == [0, 0, 0, 0]
    assert relative_square == average_defect
    assert relative_square > 0


def check_gram_fejer_firewall() -> None:
    for size in (2, 3, 8):
        gram = tuple(
            tuple(F(int(i == j)) for j in range(size))
            for i in range(size)
        )
        assert all(gram[i][i] == 1 for i in range(size))
        assert all(gram[i][j] == 0
                   for i in range(size) for j in range(size) if i != j)
        fejer = sum((gram[i][j] for i in range(size) for j in range(size)),
                    F(0)) / (size * size)
        assert fejer == F(1, size)


def check_finite_pullback_is_multiplicative_not_product_isometric() -> None:
    # The fixed remote Hilbert law is uniform product on Z/3 x Z/3.
    # The finite graph row a -> (a,a) is singular.  Literal substitution is
    # multiplicative, but its L2 norm need not be the product-space norm.
    h = tuple(
        tuple(F(int(a == b)) - F(1, 3) for b in range(3))
        for a in range(3)
    )
    assert all(sum(row, F(0)) == 0 for row in h)
    assert all(sum((h[a][b] for a in range(3)), F(0)) == 0
               for b in range(3))
    product_norm = sum((h[a][b] ** 2 for a in range(3) for b in range(3)),
                       F(0)) / 9
    graph_pullback = tuple(h[a][a] for a in range(3))
    graph_norm = norm2(graph_pullback) / 3
    pullback_square = tuple(h[a][a] ** 2 for a in range(3))
    square_pullback = tuple((h[a][a] ** 2) for a in range(3))
    assert pullback_square == square_pullback
    assert product_norm == F(2, 9)
    assert graph_norm == F(4, 9)
    assert graph_norm != product_norm


def check_random_selector_interpolation() -> None:
    trace_k = F(11, 3)
    trace_qkq = F(7, 5)
    for theta in (F(0), F(1, 7), F(2, 3), F(1)):
        expected = theta * trace_k + (1 - theta) * trace_qkq
        assert expected - trace_qkq == theta * (trace_k - trace_qkq)
    assert trace_k != trace_qkq


def check_n_vs_n_squared_diagonal_washing() -> None:
    for n in (2, 5, 13):
        leaves = tuple(
            tuple(F(int(i == j)) for i in range(n))
            for j in range(n)
        )
        average_individual_defect = sum((norm2(h) for h in leaves), F(0)) / n
        barycenter = tuple(
            sum((h[i] for h in leaves), F(0)) / n
            for i in range(n)
        )
        crossed_barycenter_square = norm2(barycenter)
        assert average_individual_defect == 1
        assert crossed_barycenter_square == F(1, n)


def bits_to_int(bits: tuple[int, ...]) -> int:
    return sum(bit << i for i, bit in enumerate(bits))


def check_random_subcube_preserves_expected_defect() -> None:
    dimension = 4
    blocks = ((0, 1), (2, 3))
    cube = tuple(product((0, 1), repeat=dimension))

    # Any nonnegative nonconstant defect table will do.
    defect = {
        omega: F(1 + bits_to_int(omega) ** 2, 17)
        for omega in cube
    }
    full_average = sum(defect.values(), F(0)) / len(cube)

    # In each block choose a word a uniformly and pair it with its
    # complement.  A subcube vertex chooses a or its complement per block.
    subcube_average_sum = F(0)
    selector_count = 0
    for anchor in cube:
        selector_count += 1
        vertex_sum = F(0)
        for eps in product((0, 1), repeat=len(blocks)):
            out = list(anchor)
            for block_index, block in enumerate(blocks):
                if eps[block_index]:
                    for coordinate in block:
                        out[coordinate] = 1 - out[coordinate]
            vertex_sum += defect[tuple(out)]
        subcube_average_sum += vertex_sum / (2 ** len(blocks))

    expected_subcube_average = subcube_average_sum / selector_count
    assert expected_subcube_average == full_average


def standard_basis(n: int, index: int) -> Vec:
    return tuple(F(int(i == index)) for i in range(n))


def check_literal_endpoint_leaf_firewall() -> None:
    for depth in (2, 3, 4, 5, 6):
        c = sum(3 ** j for j in range(depth))
        packet = tuple(
            sum(bit * 3 ** j for j, bit in enumerate(omega))
            for omega in product((0, 1), repeat=depth - 1)
        )
        defects = []
        for x in packet:
            assert 2 * x < c
            leaf = scale(
                F(1, 2),
                add(standard_basis(c + 1, x), standard_basis(c + 1, c - x)),
            )
            # Product cluster top channel Q=0, so the norm square is Gamma.
            defects.append(norm2(leaf))
            assert norm2(add(leaf, scale(-1, leaf))) == 0  # diagonal C(a,a)
        assert len(packet) == 2 ** (depth - 1)
        assert all(defect == F(1, 2) for defect in defects)
        assert sum(defects, F(0)) / len(packet) == F(1, 2)


def check_response_invisible_augmentation() -> None:
    rho = F(3, 5)
    old_amplitude = F(7, 4)
    epsilon = F(2, 7)
    old = (old_amplitude, F(0))
    new = (old_amplitude, epsilon)

    def q(h: Vec) -> Vec:
        return (rho * h[0], F(0))

    assert q(new) == q(old)
    old_defect = norm2(old) - norm2(q(old))
    new_defect = norm2(new) - norm2(q(new))
    assert new_defect == old_defect + epsilon * epsilon

    # Both the linear term and centered output square depend only on c and
    # Qh.  Keeping c fixed therefore keeps every marked pairing of the
    # limiting R-791 response, although raw prelimit squares can change.
    scalar = F(-4, 9)
    mark = (F(2), F(-3))
    linear_old = dot(mark, scale(2 * scalar, q(old)))
    linear_new = dot(mark, scale(2 * scalar, q(new)))
    output_square_old = tuple(value * value for value in q(old))
    output_square_new = tuple(value * value for value in q(new))
    assert linear_old == linear_new
    assert output_square_old == output_square_new


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "G_response-minimal-relative-square-saturation",
        "G_same-sequence-diagonal/offdiagonal-average-Gamma-saturation",
        "Tr[(I-Q^*Q)K_d]",
        "C_d(a,a')",
        "lim_j G_(j,j;d)=Tr K_d",
        "W_d=span{1,h_x,conjugate(h_x),h_x conjugate(h_y):x,y in X_d}",
        "not a globally",
        "displayed finite column",
        "There is no midpoint exception",
        "no isometry from the fixed product Hilbert space is asserted",
        "Raw finite-row squares do change",
        "It does not prove that the canonical unaugmented compiler",
        "No saturation theorem, universal multiple-mixing theorem, or graph-origin",
        "response-minimal compression;                                  OPEN",
        "universal multiple mixing theorem;                              OPEN",
        "graph-origin counterexample;                                    NONE CLAIMED.",
    )
    for phrase in required:
        assert phrase in text, phrase


def main() -> None:
    check_pins()
    check_trace_identity()
    check_conditional_two_replica_kernel()
    check_gram_fejer_firewall()
    check_finite_pullback_is_multiplicative_not_product_isometric()
    check_random_selector_interpolation()
    check_n_vs_n_squared_diagonal_washing()
    check_random_subcube_preserves_expected_defect()
    check_literal_endpoint_leaf_firewall()
    check_response_invisible_augmentation()
    check_report_scope()
    print("R-824 exact finite checks: PASS")
    print("checked: trace = conditional-replica kernel = diagonal/offdiagonal gap")
    print("checked: Gram/Fejer, selector, N-vs-N^2, subcube, endpoint firewall")
    print("scope: response-minimal saturation, theorem and counterexample remain open")


if __name__ == "__main__":
    main()

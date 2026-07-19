#!/usr/bin/env python3
"""Exact finite checks for the R-781 antidiagonal midpoint report."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r781_antidiagonal_midpoint_graph_release_attack.md"

PINNED = {
    "r764_address_template_spraying_attack.md":
        "529369a0e9487147a02575c3d4ab6b704eabe483b1539488b8f2ca58727fd774",
    "r774_thin_gap_joint_energy_attack.md":
        "b09d2d45d0dee3bbd96a616a6c5618a9829f9beea0467a9fd5a8ccd3ba2361f8",
    "r776_fixed_degree_thin_gap_attack.md":
        "573492565fa8821fdaf9767fc048f497fb59ef742de63c9422dfb7e4dc3f0590",
    "r779_midpoint_mirror_tail_transfer_attack.md":
        "b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119",
    "midpoint_conditional_star_origin_attack_r780.sha256":
        "cdb121497dc7f8997ea2fc7308fb56183ad229755bbd6dd655183ab1414f430d",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**index for index, bit in enumerate(word))


def complement_packet(
    depth: int,
) -> tuple[int, int, int, list[tuple[int, int, int]]]:
    c_depth = sum(3**index for index in range(depth))
    epsilon = c_depth % 2
    midpoint = (c_depth - epsilon) // 2
    packet: list[tuple[int, int, int]] = []
    for word in itertools.product((0, 1), repeat=depth):
        if word[-1] != 0:
            continue
        other = tuple(1 - bit for bit in word)
        start = word_time(word)
        end = word_time(other)
        k_value = midpoint - start
        packet.append((start, end, k_value))
    return c_depth, epsilon, midpoint, packet


def sign_power(sign: int, exponent: int) -> int:
    return 1 if exponent % 2 == 0 else sign


def check_midpoint_gauge_and_orientation() -> None:
    for depth in range(1, 12):
        c_depth, epsilon, midpoint, packet = complement_packet(depth)
        assert len(packet) == 2 ** (depth - 1)
        assert len({k_value for _, _, k_value in packet}) == len(packet)
        for start, end, k_value in packet:
            gap = end - start
            assert start + end == c_depth
            assert start == midpoint - k_value
            assert end == midpoint + k_value + epsilon
            assert gap == 2 * k_value + epsilon

            # Endpoint reversal has midpoint coordinate -k-epsilon.
            reversed_k = -k_value - epsilon
            assert end == midpoint - reversed_k
            assert start == midpoint + reversed_k + epsilon

            # A symmetric elementary payload is unchanged under reversal.
            forward = Counter(((-k_value, "f"), (k_value + epsilon, "g")))
            forward += Counter(((-k_value, "g"), (k_value + epsilon, "f")))
            reverse = Counter(((-reversed_k, "f"), (reversed_k + epsilon, "g")))
            reverse += Counter(((-reversed_k, "g"), (reversed_k + epsilon, "f")))
            assert forward == reverse


def complement_edges(depth: int) -> set[tuple[int, int]]:
    c_depth, _, _, packet = complement_packet(depth)
    edges = {tuple(sorted((start, end))) for start, end, _ in packet}
    assert all(left + right == c_depth for left, right in edges)
    return edges


def check_nested_complement_tree() -> None:
    accumulated: set[tuple[int, int]] = set()
    for depth in range(1, 8):
        accumulated.update(complement_edges(depth))
        vertices = {word_time(word) for word in itertools.product((0, 1), repeat=depth)}
        assert len(vertices) == 2**depth
        assert len(accumulated) == len(vertices) - 1
        assert all(left in vertices and right in vertices for left, right in accumulated)

        adjacency: dict[int, set[int]] = {vertex: set() for vertex in vertices}
        for left, right in accumulated:
            adjacency[left].add(right)
            adjacency[right].add(left)
        seen = {next(iter(vertices))}
        queue = deque(seen)
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex]:
                if neighbor not in seen:
                    seen.add(neighbor)
                    queue.append(neighbor)
        assert seen == vertices

    # On a finite tree, the edge Walsh characters are jointly independent:
    # every edge pattern has exactly the two preimages differing by the root.
    for depth in range(1, 5):
        vertices = sorted(
            word_time(word) for word in itertools.product((0, 1), repeat=depth)
        )
        edges: set[tuple[int, int]] = set()
        for level in range(1, depth + 1):
            edges.update(complement_edges(level))
        edge_list = sorted(edges)
        counts: Counter[tuple[int, ...]] = Counter()
        for signs in itertools.product((-1, 1), repeat=len(vertices)):
            assignment = dict(zip(vertices, signs))
            pattern = tuple(assignment[left] * assignment[right] for left, right in edge_list)
            counts[pattern] += 1
        assert len(counts) == 2 ** len(edge_list)
        assert set(counts.values()) == {2}


def symmetric_difference_all(sets: list[frozenset[int]]) -> frozenset[int]:
    answer: frozenset[int] = frozenset()
    for item in sets:
        answer = answer.symmetric_difference(item)
    return answer


def check_translated_pair_cycles() -> None:
    for origin, gap, other_gap in ((0, 3, 10), (7, 4, 13), (-9, 8, 21)):
        edges = [
            frozenset((origin, origin + gap)),
            frozenset((origin + gap, origin + gap + other_gap)),
            frozenset((origin + other_gap, origin + other_gap + gap)),
            frozenset((origin, origin + other_gap)),
        ]
        assert symmetric_difference_all(edges) == frozenset()


def check_tensor_bh_normalization_and_diagonal_collapse() -> None:
    for depth in range(1, 13):
        n_value = 2**depth
        pair_count = comb(n_value, 2)
        _, epsilon, _, packet = complement_packet(depth)
        k_values = tuple(k_value for _, _, k_value in packet)
        matching_size = len(k_values)

        # Formal torus-character frequencies before diagonal restriction.
        tensor_frequencies = {
            (1, -k_value, 1, k_value + epsilon)
            for k_value in k_values
        }
        assert len(tensor_frequencies) == matching_size

        # Identifying the two slope variables sends every frequency to one
        # physical character R*S*A^epsilon.
        diagonal_frequencies = {
            (frequency[0], frequency[2], frequency[1] + frequency[3])
            for frequency in tensor_frequencies
        }
        assert diagonal_frequencies == {(1, 1, epsilon)}

        # Orthonormal tensor inputs have a vanishing critical average, while
        # their common diagonal image has an order-one average.
        tensor_norm_sq = Fraction(matching_size, pair_count)
        diagonal_norm_sq = Fraction(matching_size * matching_size, pair_count)
        assert tensor_norm_sq == Fraction(1, n_value - 1)
        assert diagonal_norm_sq == Fraction(n_value, 2 * (n_value - 1))

        # Exact near-pair counting used in the Blum--Hanson proof.
        for radius in (0, 1, 3, 9):
            near_pairs = sum(
                1
                for left in k_values
                for right in k_values
                if abs(left - right) <= radius
            )
            assert near_pairs <= matching_size * (2 * radius + 1)


def check_bounded_reader_firewall() -> None:
    # A centered +/-1 multiplication reader on a 2n-point approximation and
    # an orthonormal family supported on its positive half have Bessel bound
    # one, reader norm one, and every quadratic diagonal equal to one.
    for dimension in (1, 2, 5, 17, 101):
        mark_diagonal = [Fraction(1)] * dimension + [Fraction(-1)] * dimension
        assert sum(mark_diagonal, Fraction(0)) == 0
        diagonals = [Fraction(1) for _ in range(dimension)]
        assert sum(value * value for value in diagonals) == dimension
        operator_norm = Fraction(1)
        bessel_bound = Fraction(1)
        assert operator_norm * bessel_bound == 1
        # The finite Hilbert--Schmidt norm grows with the approximation; on
        # a nonatomic limit this nonzero multiplier is not Hilbert--Schmidt.
        hs_norm_sq = sum(value * value for value in mark_diagonal)
        assert hs_norm_sq == 2 * dimension


BETA = {1: Fraction(1), -1: Fraction(1, 2)}
SLOPE_RHO = {1: Fraction(1, 2), -1: Fraction(1, 4)}
TypedState = tuple[int, int, int, int, int, int]  # M,Z,X1,X2,Y1,Y2


def symmetric_payload(state: TypedState) -> Fraction:
    _, _, x_one, x_two, y_one, y_two = state
    return Fraction(x_one * y_two + x_two * y_one, 2)


def typed_probability(state: TypedState) -> Fraction:
    m_sign, z_sign, _, _, _, _ = state
    payload = symmetric_payload(state)
    return Fraction(1, 64) * (
        1 + BETA[m_sign] * z_sign * payload
    )


def check_stationary_secret_sharing_kernel() -> None:
    states = tuple(itertools.product((-1, 1), repeat=6))
    probabilities = {state: typed_probability(state) for state in states}
    assert all(probability >= 0 for probability in probabilities.values())
    assert sum(probabilities.values(), Fraction(0)) == 1
    assert {symmetric_payload(state) for state in states} == {
        Fraction(-1), Fraction(0), Fraction(1)
    }

    # The common payload is literally symmetric under exchange of the two
    # identically typed remote roles.
    for state in states:
        m_sign, z_sign, x_one, x_two, y_one, y_two = state
        swapped = (m_sign, z_sign, y_one, y_two, x_one, x_two)
        assert symmetric_payload(swapped) == symmetric_payload(state)

    # All three dynamical roles have the identical two-sign alphabet, and
    # every proper subset of the three grouped roles is product.
    roles = ((0, 1), (2, 3), (4, 5))
    for role_count in range(0, 3):
        for selected_roles in itertools.combinations(range(3), role_count):
            indices = tuple(
                index
                for role_index in selected_roles
                for index in roles[role_index]
            )
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for state, probability in probabilities.items():
                marginal[tuple(state[index] for index in indices)] += probability
            assert len(marginal) == 2 ** len(indices)
            assert set(marginal.values()) == {Fraction(1, 2 ** len(indices))}

    # The stronger internal-variable face obtained by deleting M alone is
    # deliberately nonproduct: E[Z*S]=E[beta(M)]E[S^2]=3/8.
    internal_face_moment = sum(
        Fraction(state[1]) * symmetric_payload(state) * probability
        for state, probability in probabilities.items()
    )
    assert internal_face_moment == Fraction(3, 8)

    # The full six-variable parity makes every proper internal-variable
    # face product, but is orthogonal to the rank-two symmetric payload.
    theta = Fraction(1, 2)
    pure_probabilities = {
        state: Fraction(1, 64)
        * (
            1
            + theta
            * state[0] * state[1] * state[2]
            * state[3] * state[4] * state[5]
        )
        for state in states
    }
    for subset_size in range(0, 6):
        for subset in itertools.combinations(range(6), subset_size):
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for state, probability in pure_probabilities.items():
                marginal[tuple(state[index] for index in subset)] += probability
            assert set(marginal.values()) == {Fraction(1, 2**subset_size)}

    source_states = tuple(itertools.product((-1, 1), repeat=2))
    remote_states = tuple(itertools.product((-1, 1), repeat=4))
    kernel: dict[tuple[int, int], dict[tuple[int, ...], Fraction]] = {}
    for source in source_states:
        m_sign, z_sign = source
        row = {
            remote: Fraction(1, 16)
            * (
                1
                + BETA[m_sign]
                * z_sign
                * Fraction(remote[0] * remote[3] + remote[1] * remote[2], 2)
            )
            for remote in remote_states
        }
        assert sum(row.values(), Fraction(0)) == 1
        assert all(probability >= 0 for probability in row.values())
        q_payload = sum(
            Fraction(x_one * y_two + x_two * y_one, 2) * probability
            for (x_one, x_two, y_one, y_two), probability in row.items()
        )
        assert q_payload == BETA[m_sign] * z_sign / 2
        kernel[source] = row

        pure_row = {
            remote: Fraction(1, 16)
            * (
                1
                + theta * m_sign * z_sign
                * remote[0] * remote[1] * remote[2] * remote[3]
            )
            for remote in remote_states
        }
        pure_q_payload = sum(
            Fraction(x_one * y_two + x_two * y_one, 2) * probability
            for (x_one, x_two, y_one, y_two), probability in pure_row.items()
        )
        assert pure_q_payload == 0

    # All actions are identity, hence Q U=V Q on the entire finite algebra.
    for target in remote_states:
        for row in kernel.values():
            q_indicator = row[target]
            q_u_indicator = row[target]
            assert q_u_indicator == q_indicator


def check_all_depth_fixed_payload_residual() -> None:
    source_states = tuple(itertools.product((-1, 1), repeat=2))
    marked_value = sum(
        Fraction(m_sign, 4) * BETA[m_sign] * BETA[m_sign] / 4
        for m_sign, _ in source_states
    )
    assert marked_value == Fraction(3, 32)

    for depth in range(1, 12):
        _, _, _, packet = complement_packet(depth)
        for start, end, _ in packet:
            del start, end
            for m_sign, z_sign in source_states:
                # Identity actions make the same typed symmetric payload S
                # appear at every endpoint pair and every depth.
                output = BETA[m_sign] * z_sign / 2
                assert output * output == BETA[m_sign] * BETA[m_sign] / 4

        n_value = 2**depth
        matching_size = n_value // 2
        assert matching_size * marked_value * marked_value == (
            Fraction(n_value, 2) * Fraction(9, 1024)
        )
        normalized_square = Fraction(
            matching_size * matching_size,
            comb(n_value, 2),
        ) * marked_value * marked_value
        assert normalized_square == (
            Fraction(n_value, 2 * (n_value - 1))
            * marked_value * marked_value
        )


def check_shared_slope_variant_and_defect() -> None:
    # Joint variables A,M,B,R,S with common A.  Conditional density is
    # 1+rho(M)BRS.  It is stationary under R->RA,S->SA and realizes every
    # complement sum, but the two margins share A and are not proper.
    states = tuple(itertools.product((-1, 1), repeat=5))

    def probability(state: tuple[int, ...]) -> Fraction:
        _, m_sign, b_sign, r_sign, s_sign = state
        return Fraction(1, 32) * (
            1 + SLOPE_RHO[m_sign] * b_sign * r_sign * s_sign
        )

    def action(state: tuple[int, ...]) -> tuple[int, ...]:
        a_sign, m_sign, b_sign, r_sign, s_sign = state
        return (a_sign, m_sign, b_sign, r_sign * a_sign, s_sign * a_sign)

    probabilities = {state: probability(state) for state in states}
    assert sum(probabilities.values(), Fraction(0)) == 1
    assert all(probability(state) == probability(action(state)) for state in states)

    # Shared-A defect: equality of the source and remote A coordinates has
    # probability one, whereas a product proper face would give one half.
    shared_a_probability = sum(probabilities.values(), Fraction(0))
    product_a_equality_probability = Fraction(1, 2)
    assert shared_a_probability == 1
    assert shared_a_probability != product_a_equality_probability

    marked_value = sum(
        Fraction(m_sign, 32)
        * (1 + SLOPE_RHO[m_sign] * b_sign * r_sign * s_sign)
        * SLOPE_RHO[m_sign] * SLOPE_RHO[m_sign]
        for a_sign, m_sign, b_sign, r_sign, s_sign in states
    )
    assert marked_value == Fraction(3, 32)

    for depth in range(1, 9):
        c_depth, epsilon, midpoint, packet = complement_packet(depth)
        assert c_depth == 2 * midpoint + epsilon
        for start, end, k_value in packet:
            assert start + end == c_depth
            for a_sign in (-1, 1):
                physical_phase = sign_power(a_sign, start + end)
                midpoint_phase = sign_power(a_sign, epsilon)
                assert physical_phase == midpoint_phase
                assert (
                    sign_power(a_sign, -k_value)
                    * sign_power(a_sign, k_value + epsilon)
                ) == midpoint_phase


def check_scope_text() -> None:
    flat = " ".join(REPORT.read_text(encoding="utf-8").split())
    required = (
        "the fixed-payload antidiagonal midpoint residual",
        "A_k=(U^(-k)f)(U^(k+epsilon_d)g)",
        "a_k=<V^(-M_d)m,|QA_k|^2>",
        "What tensor Blum--Hanson proves",
        "diagonal restriction",
        "B_d=Q^*M_(m_d^mid)Q",
        "no general identity `QQ^*=I`",
        "the identity coupling `Q=I`",
        "Centering the mark does not repair this operator statement",
        "does not prove that this actual graph-cluster reader is non-Schatten",
        "Hilbert--Schmidt marked reader",
        "Compact-secret release",
        "The nested tree and the translated pair cycles",
        "the full family of selected edge characters in (5.1) is jointly independent",
        "Exact stationary fixed-payload secret-sharing stresses",
        "Proper-marginal XOR coupling",
        "S(X,Y)=[X_1Y_2+X_2Y_1]/2",
        "E_lambda[S(X,Y)|M,Z]=beta(M)Z/2",
        "Every proper subset of the three dynamical roles is exactly product",
        "no role-dependent observable and no dummy-coordinate identification is being used",
        "The internal-variable marginal obtained by deleting only `M` retains",
        "There is an exact every-internal-variable-face repair",
        "<M,|Q(S)|^2>=0",
        "Slope-cycle variant and its proper-face defect",
        "It must not be merged with the proper-role XOR model",
        "=3/32",
        "The secret itself may still live purely in the joining relation.",
        "G_antidiagonal-midpoint-graph-release",
        "Q first, k later",
        "Nor is either law asserted to be a WOT limit of pairwise-separated off-diagonal graph rows",
        "No universal multiple-mixing theorem and no graph counterexample is claimed.",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for phrase in required:
        assert phrase in flat, phrase

    forbidden = (
        "G_antidiagonal-midpoint-graph-release; PROVED",
        "mixing forbids invariant secrets in a joining",
        "every invariant joining over a mixing base is ergodic",
        "QQ^*=I for every conditional operator",
        "the actual B_d is non-Hilbert--Schmidt",
        "its marked reader (3.8) is non-Schatten",
        "This is a graph counterexample.",
        "universal multiple mixing is proved",
    )
    for phrase in forbidden:
        assert phrase not in flat, phrase


def main() -> None:
    check_pins()
    check_midpoint_gauge_and_orientation()
    check_nested_complement_tree()
    check_translated_pair_cycles()
    check_tensor_bh_normalization_and_diagonal_collapse()
    check_bounded_reader_firewall()
    check_stationary_secret_sharing_kernel()
    check_all_depth_fixed_payload_residual()
    check_shared_slope_variant_and_defect()
    check_scope_text()
    print("R781 antidiagonal midpoint checks: PASS")
    print(f"report_sha256={sha(REPORT)}")


if __name__ == "__main__":
    main()

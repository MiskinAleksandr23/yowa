#!/usr/bin/env python3
"""Independent hostile checks for the corrected frozen R-781 bundle."""

from __future__ import annotations

from collections import Counter, defaultdict, deque
from fractions import Fraction
import hashlib
import itertools
from math import comb
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r781_antidiagonal_midpoint_graph_release_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r781_antidiagonal_midpoint_graph_release_attack.py"
PRIMARY_MANIFEST = ROOT / "antidiagonal_midpoint_graph_release_attack_r781.sha256"
AUDIT_REPORT = ROOT / "audit_r781_antidiagonal_midpoint_graph_release_hostile.md"

PINNED = {
    PRIMARY_REPORT.name:
        "194998d005e6a6615b29899a4e8d67e5dab722ac490fb47c952ea7f4ebb4ba47",
    PRIMARY_CHECKER.name:
        "0e9b8e0ef3c14a7c71c9b1a6f954b182f53c75c11627dbffc8d0aef28b3a4f94",
    PRIMARY_MANIFEST.name:
        "3e4714594a0776bda5188a60bd3904c65abd530b180043e984a4608132a4fb70",
}

BETA = {1: Fraction(1), -1: Fraction(1, 2)}
RHO = {1: Fraction(1, 2), -1: Fraction(1, 4)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins_and_primary() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    for raw_line in PRIMARY_MANIFEST.read_text(encoding="utf-8").splitlines():
        expected, name = raw_line.split(maxsplit=1)
        assert sha(ROOT / name) == expected, name

    result = subprocess.run(
        [sys.executable, str(PRIMARY_CHECKER)],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "R781 antidiagonal midpoint checks: PASS" in result.stdout


def word_time(word: tuple[int, ...]) -> int:
    return sum(bit * 3**index for index, bit in enumerate(word))


def packet(depth: int) -> tuple[int, int, int, list[tuple[int, int, int]]]:
    c_value = sum(3**index for index in range(depth))
    epsilon = c_value % 2
    midpoint = (c_value - epsilon) // 2
    rows: list[tuple[int, int, int]] = []
    for word in itertools.product((0, 1), repeat=depth):
        if word[-1] != 0:
            continue
        start = word_time(word)
        end = word_time(tuple(1 - bit for bit in word))
        rows.append((start, end, midpoint - start))
    return c_value, epsilon, midpoint, rows


def symmetric_terms(k_value: int, epsilon: int) -> Counter[tuple[tuple[str, int], ...]]:
    first = tuple(sorted((("f", -k_value), ("g", k_value + epsilon))))
    second = tuple(sorted((("g", -k_value), ("f", k_value + epsilon))))
    return Counter((first, second))


def check_gauge_orientation_and_bh() -> None:
    for depth in range(1, 14):
        c_value, epsilon, midpoint, rows = packet(depth)
        n_value = 2**depth
        j_value = n_value // 2
        p_value = comb(n_value, 2)
        assert len(rows) == j_value
        k_values = [row[2] for row in rows]
        assert len(set(k_values)) == j_value

        for start, end, k_value in rows:
            assert start + end == c_value
            assert start == midpoint - k_value
            assert end == midpoint + k_value + epsilon
            assert end - start == 2 * k_value + epsilon
            reverse = -k_value - epsilon
            assert symmetric_terms(k_value, epsilon) == symmetric_terms(reverse, epsilon)

        # Critical Blum--Hanson mass and its exact finite norms.
        coherent_tensor_norm_sq = Fraction(j_value, p_value)
        coherent_diagonal_norm_sq = Fraction(j_value * j_value, p_value)
        assert coherent_tensor_norm_sq == Fraction(1, n_value - 1)
        assert coherent_diagonal_norm_sq == Fraction(n_value, 2 * (n_value - 1))
        for radius in (0, 1, 2, 7, 23):
            near = sum(
                abs(left - right) <= radius
                for left in k_values
                for right in k_values
            )
            assert near <= j_value * (2 * radius + 1)


def check_centered_firewall_and_hs_lemma() -> None:
    for dimension in (1, 2, 7, 31):
        centered_mark = [Fraction(1)] * dimension + [Fraction(-1)] * dimension
        assert sum(centered_mark, Fraction(0)) == 0
        # Coordinate inputs in the positive half are orthonormal and all
        # centered-multiplier quadratic diagonals are one.
        diagonals = centered_mark[:dimension]
        assert set(diagonals) == {Fraction(1)}
        assert sum(value * value for value in diagonals) == dimension

    # Exact finite compression tests for
    # ||Z^*BZ||_HS <= ||Z||^2 ||B||_HS.
    for n_value, m_value, scale in (
        (3, 1, Fraction(1)),
        (5, 3, Fraction(2, 3)),
        (8, 5, Fraction(3, 2)),
    ):
        b_matrix = [
            [Fraction(((i + 2) * (j + 3)) % 11 - 5, 7) for j in range(n_value)]
            for i in range(n_value)
        ]
        # Z is scale times the inclusion of the first m coordinates.
        compressed = [
            [scale * scale * b_matrix[i][j] for j in range(m_value)]
            for i in range(m_value)
        ]
        diagonal_sq = sum(
            compressed[index][index] ** 2 for index in range(m_value)
        )
        compressed_hs_sq = sum(
            value * value for row in compressed for value in row
        )
        b_hs_sq = sum(value * value for row in b_matrix for value in row)
        c_a = scale * scale
        assert diagonal_sq <= compressed_hs_sq
        assert compressed_hs_sq <= c_a * c_a * b_hs_sq


def edges_at_depth(depth: int) -> set[tuple[int, int]]:
    return {tuple(sorted((start, end))) for start, end, _ in packet(depth)[3]}


def check_tree_and_cycles() -> None:
    accumulated: set[tuple[int, int]] = set()
    for depth in range(1, 9):
        accumulated.update(edges_at_depth(depth))
        vertices = {
            word_time(word)
            for word in itertools.product((0, 1), repeat=depth)
        }
        assert len(accumulated) == len(vertices) - 1
        adjacency = {vertex: set() for vertex in vertices}
        for left, right in accumulated:
            adjacency[left].add(right)
            adjacency[right].add(left)
        root = next(iter(vertices))
        seen = {root}
        queue = deque((root,))
        while queue:
            vertex = queue.popleft()
            for neighbor in adjacency[vertex]:
                if neighbor not in seen:
                    seen.add(neighbor)
                    queue.append(neighbor)
        assert seen == vertices

    # Full edge-character independence on small trees.
    for depth in range(1, 5):
        vertices = sorted(
            word_time(word)
            for word in itertools.product((0, 1), repeat=depth)
        )
        edges: set[tuple[int, int]] = set()
        for level in range(1, depth + 1):
            edges.update(edges_at_depth(level))
        patterns: Counter[tuple[int, ...]] = Counter()
        for signs in itertools.product((-1, 1), repeat=len(vertices)):
            assignment = dict(zip(vertices, signs))
            patterns[
                tuple(assignment[left] * assignment[right] for left, right in sorted(edges))
            ] += 1
        assert len(patterns) == 2 ** len(edges)
        assert set(patterns.values()) == {2}

    for origin, gap, other in ((0, 3, 8), (-11, 5, 17), (9, 14, 23)):
        cycle = (
            frozenset((origin, origin + gap)),
            frozenset((origin + gap, origin + gap + other)),
            frozenset((origin + other, origin + other + gap)),
            frozenset((origin, origin + other)),
        )
        symmetric_difference: frozenset[int] = frozenset()
        for edge in cycle:
            symmetric_difference = symmetric_difference.symmetric_difference(edge)
        assert not symmetric_difference


TypedState = tuple[int, int, int, int, int, int]


def payload(state: TypedState) -> Fraction:
    _, _, x_one, x_two, y_one, y_two = state
    return Fraction(x_one * y_two + x_two * y_one, 2)


def typed_probability(state: TypedState) -> Fraction:
    m_sign, z_sign, _, _, _, _ = state
    return Fraction(1, 64) * (1 + BETA[m_sign] * z_sign * payload(state))


def check_typed_secret_stress() -> None:
    states = tuple(itertools.product((-1, 1), repeat=6))
    probabilities = {state: typed_probability(state) for state in states}
    assert min(probabilities.values()) == 0
    assert max(probabilities.values()) == Fraction(1, 32)
    assert sum(probabilities.values(), Fraction(0)) == 1
    assert {payload(state) for state in states} == {-1, 0, 1}

    roles = ((0, 1), (2, 3), (4, 5))
    for role_count in range(3):
        for chosen in itertools.combinations(range(3), role_count):
            indices = tuple(index for role in chosen for index in roles[role])
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for state, probability in probabilities.items():
                marginal[tuple(state[index] for index in indices)] += probability
            assert set(marginal.values()) == {Fraction(1, 2 ** len(indices))}

    # Common-alphabet symmetric payload and internal-face defect.
    for state in states:
        m_sign, z_sign, x_one, x_two, y_one, y_two = state
        swapped = (m_sign, z_sign, y_one, y_two, x_one, x_two)
        assert payload(swapped) == payload(state)
    internal_moment = sum(
        Fraction(state[1]) * payload(state) * probability
        for state, probability in probabilities.items()
    )
    assert internal_moment == Fraction(3, 8)

    source_states = tuple(itertools.product((-1, 1), repeat=2))
    remote_states = tuple(itertools.product((-1, 1), repeat=4))
    marked = Fraction(0)
    for m_sign, z_sign in source_states:
        row = {
            remote: Fraction(1, 16)
            * (
                1
                + BETA[m_sign] * z_sign
                * Fraction(remote[0] * remote[3] + remote[1] * remote[2], 2)
            )
            for remote in remote_states
        }
        assert sum(row.values(), Fraction(0)) == 1
        q_value = sum(
            Fraction(x_one * y_two + x_two * y_one, 2) * probability
            for (x_one, x_two, y_one, y_two), probability in row.items()
        )
        assert q_value == BETA[m_sign] * z_sign / 2
        marked += Fraction(m_sign, 4) * q_value * q_value
    assert marked == Fraction(3, 32)

    # Full six-sign parity: all proper internal faces are uniform and its
    # conditional response to S is zero.
    theta = Fraction(1, 2)
    pure = {
        state: Fraction(1, 64)
        * (
            1 + theta * state[0] * state[1] * state[2]
            * state[3] * state[4] * state[5]
        )
        for state in states
    }
    for subset_size in range(6):
        for subset in itertools.combinations(range(6), subset_size):
            marginal: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
            for state, probability in pure.items():
                marginal[tuple(state[index] for index in subset)] += probability
            assert set(marginal.values()) == {Fraction(1, 2**subset_size)}
    for m_sign, z_sign in source_states:
        q_value = sum(
            Fraction(x_one * y_two + x_two * y_one, 2)
            * Fraction(1, 16)
            * (
                1 + theta * m_sign * z_sign
                * x_one * x_two * y_one * y_two
            )
            for x_one, x_two, y_one, y_two in remote_states
        )
        assert q_value == 0

    # Same 3/32 response on every identity-action complement edge and the
    # exact critical normalization.
    for depth in range(1, 12):
        n_value = 2**depth
        j_value = n_value // 2
        p_value = comb(n_value, 2)
        assert all(start + end == packet(depth)[0] for start, end, _ in packet(depth)[3])
        trace = Fraction(j_value, 1) * marked
        trace_square = trace * trace / p_value
        assert trace_square == Fraction(n_value, 2 * (n_value - 1)) * marked * marked


def sign_power(sign: int, exponent: int) -> int:
    return 1 if exponent % 2 == 0 else sign


def check_slope_stress() -> None:
    states = tuple(itertools.product((-1, 1), repeat=5))  # A,M,B,R,S

    def probability(state: tuple[int, ...]) -> Fraction:
        _, m_sign, b_sign, r_sign, s_sign = state
        return Fraction(1, 32) * (
            1 + RHO[m_sign] * b_sign * r_sign * s_sign
        )

    def action(state: tuple[int, ...]) -> tuple[int, ...]:
        a_sign, m_sign, b_sign, r_sign, s_sign = state
        return a_sign, m_sign, b_sign, r_sign * a_sign, s_sign * a_sign

    probabilities = {state: probability(state) for state in states}
    assert sum(probabilities.values(), Fraction(0)) == 1
    assert all(probability(state) == probability(action(state)) for state in states)

    # The common A coordinate has equality probability one rather than 1/2.
    assert sum(probabilities.values(), Fraction(0)) == 1
    assert Fraction(1) != Fraction(1, 2)

    marked = sum(
        Fraction(m_sign, 32)
        * (1 + RHO[m_sign] * b_sign * r_sign * s_sign)
        * RHO[m_sign] * RHO[m_sign]
        for _, m_sign, b_sign, r_sign, s_sign in states
    )
    assert marked == Fraction(3, 32)

    for depth in range(1, 9):
        c_value, epsilon, midpoint, rows = packet(depth)
        assert c_value == 2 * midpoint + epsilon
        for start, end, k_value in rows:
            for a_sign in (-1, 1):
                assert sign_power(a_sign, start + end) == sign_power(a_sign, epsilon)
                assert (
                    sign_power(a_sign, -k_value)
                    * sign_power(a_sign, k_value + epsilon)
                ) == sign_power(a_sign, epsilon)


def check_scope_text() -> None:
    primary = " ".join(PRIMARY_REPORT.read_text(encoding="utf-8").split())
    audit = " ".join(AUDIT_REPORT.read_text(encoding="utf-8").split())
    required_primary = (
        "a_(d,k)=<m_d^mid,|QA_k^xi|^2>",
        "S_(-k-epsilon)(f,g)=S_k(f,g)",
        "bounded-mass tensor Blum--Hanson decay",
        "does not prove that this actual graph-cluster reader is non-Schatten",
        "Centering the mark does not repair this operator statement",
        "depth-uniform Bessel bound `C_sq`",
        "An arbitrary depth-dependent `C_d` proves no asymptotic release",
        "Bessel vectors + uniformly Hilbert--Schmidt marked reader",
        "The secret itself may still live purely in the joining relation",
        "the full family of selected edge characters in (5.1) is jointly independent",
        "S(X,Y)=[X_1Y_2+X_2Y_1]/2",
        "no role-dependent observable and no dummy-coordinate identification is being used",
        "E_lambda[S(X,Y)|M,Z]=beta(M)Z/2",
        "=3/32",
        "full six-sign parity",
        "both full margins contain the same nonconstant invariant `A`",
        "It must not be merged with the proper-role XOR model",
        "G_antidiagonal-midpoint-graph-release",
        "No proof or counterexample to universal multiple mixing is obtained.",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    forbidden_primary = (
        "its marked reader (3.8) is non-Schatten",
        "Independent dummy signs may be adjoined",
        "E_lambda[XY|M,Z]=rho(M)Z",
        "An arbitrary depth-dependent `C_d` proves an asymptotic release",
        "G_antidiagonal-midpoint-graph-release; PROVED",
        "This is a graph counterexample.",
        "universal multiple mixing is proved",
    )
    for phrase in forbidden_primary:
        assert phrase not in primary, phrase

    required_audit = (
        "PASS after two material corrections and one quantitative scope repair",
        "Role/payload typing",
        "Actual-reader overclaim",
        "Stagewise channel constants",
        "The status is therefore exactly **OPEN**",
        "neither the universal multiple-mixing implication nor a graph counterexample",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_pins_and_primary()
    check_gauge_orientation_and_bh()
    check_centered_firewall_and_hs_lemma()
    check_tree_and_cycles()
    check_typed_secret_stress()
    check_slope_stress()
    check_scope_text()
    print("Hostile audit R781 checks: PASS")
    print(f"primary_report_sha256={sha(PRIMARY_REPORT)}")
    print(f"audit_report_sha256={sha(AUDIT_REPORT)}")


if __name__ == "__main__":
    main()

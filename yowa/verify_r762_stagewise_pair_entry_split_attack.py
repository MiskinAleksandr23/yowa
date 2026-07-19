#!/usr/bin/env python3
"""Exact checks for R-762 fixed-mark pair-entry/split obstruction."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from typing import Callable, Iterable, Sequence


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r762_stagewise_pair_entry_split_attack.md"

FROZEN = {
    "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    "two_arm_flat_energy_retention_r750.md":
        "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
    "r753_der_effective_diagonal_split_gate.md":
        "6e6c3cae37a89abf4b78e42f33a9b4a2100a3cb6bb8beec980f6d748bdadd57e",
    "r754_same_row_rematching_coherence.md":
        "0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71",
    "r755_marked_pair_entry_coherence.md":
        "7c5ed9709729c7fd91e088f4fc3de7ca3aebab6abf60711edebeb736accd1ef6",
    "r756_psd_identification.md":
        "5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133",
    "r757_covariance_transfer.md":
        "b8669de04cd6f58733c1d1cdb8c415a3fea88738c370f2a9dbd2510063960e1c",
    "r758_diagonal_spread.md":
        "49d890aa8395cab9ce210559df1d2ce36c9eb005081513cf8722591ed58980ab",
    "r760_joint_tag_root_to_cartesian.md":
        "c64c586b4c461a3ea837fb098a052a1dd4b2c84f5887b0927d57fec400d3c2fb",
    "r761_stagewise_der_simplification.md":
        "4cf55970f3cf6cca88db55ac4579955677262edd3041adae623d2515e3e7c3f5",
}

RHO_MINUS = Fraction(1, 4)
RHO_PLUS = Fraction(3, 4)
SIGNS = (-1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_sources() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name

    for manifest in (
        "two_arm_flat_energy_retention_r750.sha256",
        "same_row_rematching_coherence_r754.sha256",
        "marked_pair_and_endpoint_fusion_r755.sha256",
        "covariance_transfer_r757.sha256",
        "diagonal_spread_r758.sha256",
        "joint_tag_root_to_cartesian_r760.sha256",
        "stagewise_der_simplification_r761.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )

    for checker in (
        "verify_r754_same_row_rematching_coherence.py",
        "verify_r755_marked_pair_entry_coherence.py",
        "verify_r757_covariance_transfer.py",
        "verify_r758_diagonal_spread.py",
        "verify_r760_joint_tag_root_to_cartesian.py",
        "verify_r761_stagewise_der_simplification.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


def rho(mark: int) -> Fraction:
    assert mark in SIGNS
    return RHO_PLUS if mark == 1 else RHO_MINUS


def parity(values: Iterable[int]) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def block_probability(state: tuple[int, ...], mark: int,
                      source_sign: int) -> Fraction:
    return Fraction(1, 2 ** len(state)) * (
        1 + rho(mark) * source_sign * parity(state)
    )


def check_block_probability_and_faces() -> None:
    # Exact conditional law, all Walsh coefficients, all proper coordinate
    # faces, and the source-averaged product marginal.
    for t in (2, 3):
        width = 2 * t
        states = tuple(product(SIGNS, repeat=width))
        full_mask = (1 << width) - 1
        for mark, source_sign in product(SIGNS, repeat=2):
            probabilities = {
                state: block_probability(state, mark, source_sign)
                for state in states
            }
            assert all(probability > 0
                       for probability in probabilities.values())
            assert sum(probabilities.values(), Fraction(0)) == 1

            for mask in range(1 << width):
                indices = tuple(index for index in range(width)
                                if mask & (1 << index))
                coefficient = sum(
                    probability * parity(state[index] for index in indices)
                    for state, probability in probabilities.items()
                )
                expected = (
                    Fraction(1) if mask == 0 else
                    rho(mark) * source_sign if mask == full_mask else
                    Fraction(0)
                )
                assert coefficient == expected

                if mask != full_mask:
                    marginal: dict[tuple[int, ...], Fraction] = {}
                    for state, probability in probabilities.items():
                        key = tuple(state[index] for index in indices)
                        marginal[key] = marginal.get(key, Fraction(0)) + probability
                    assert len(marginal) == 2 ** len(indices)
                    assert set(marginal.values()) == {
                        Fraction(1, 2 ** len(indices))
                    }

        for mark in SIGNS:
            for state in states:
                averaged = sum(
                    block_probability(state, mark, source_sign)
                    for source_sign in SIGNS
                ) / 2
                assert averaged == Fraction(1, 2 ** width)


Edge = tuple[int, int]
SourceState = tuple[int, tuple[int, ...]]
Vector = tuple[Fraction, ...]


def edge_catalogue(L: int) -> tuple[tuple[Edge, ...], tuple[Edge, ...]]:
    all_edges = tuple(combinations(range(2 * L), 2))
    matching = tuple((2 * index, 2 * index + 1) for index in range(L))
    return all_edges, matching


def source_states(L: int) -> tuple[SourceState, ...]:
    return tuple((mark, signs)
                 for mark in SIGNS
                 for signs in product(SIGNS, repeat=L))


def simple_source_value(edge_tuple: tuple[Edge, ...],
                        state: SourceState,
                        matching: tuple[Edge, ...]) -> Fraction:
    mark, signs = state
    if all(edge == edge_tuple[0] for edge in edge_tuple):
        try:
            index = matching.index(edge_tuple[0])
        except ValueError:
            return Fraction(0)
        return rho(mark) * signs[index]
    return Fraction(0)


def walsh_source_value(edge_tuple: tuple[Edge, ...],
                       state: SourceState,
                       matching: tuple[Edge, ...]) -> Fraction:
    """Independent block-Fourier evaluation, without the simple criterion."""
    mark, signs = state
    character = {
        (role, endpoint)
        for role, edge in enumerate(edge_tuple)
        for endpoint in edge
    }
    answer = Fraction(1)
    for index, edge in enumerate(matching):
        full_block = {
            (role, endpoint)
            for role in range(len(edge_tuple))
            for endpoint in edge
        }
        intersection = character & full_block
        if not intersection:
            continue
        if intersection != full_block:
            return Fraction(0)
        character -= full_block
        answer *= rho(mark) * signs[index]
    if character:
        return Fraction(0)
    return answer


def source_vector(edge_tuple: tuple[Edge, ...], states: Sequence[SourceState],
                  matching: tuple[Edge, ...]) -> Vector:
    return tuple(simple_source_value(edge_tuple, state, matching)
                 for state in states)


def add_vectors(vectors: Iterable[Vector], dimension: int) -> Vector:
    answer = [Fraction(0) for _ in range(dimension)]
    for vector in vectors:
        for index, value in enumerate(vector):
            answer[index] += value
    return tuple(answer)


def inner(left: Vector, right: Vector) -> Fraction:
    assert len(left) == len(right) > 0
    return sum((x * y for x, y in zip(left, right)), Fraction(0)) / len(left)


def norm2(vector: Vector) -> Fraction:
    return inner(vector, vector)


def marked_energy(vector: Vector, states: Sequence[SourceState]) -> Fraction:
    assert len(vector) == len(states)
    return sum(
        (state[0] * value * value for state, value in zip(states, vector)),
        Fraction(0),
    ) / len(states)


def expected_constants() -> tuple[Fraction, Fraction]:
    c = (RHO_PLUS * RHO_PLUS + RHO_MINUS * RHO_MINUS) / 2
    a = (RHO_PLUS * RHO_PLUS - RHO_MINUS * RHO_MINUS) / 2
    assert c > a > 0
    return c, a


def check_conditional_source_classification() -> None:
    for t, L in ((2, 3), (3, 2)):
        edges, matching = edge_catalogue(L)
        states = source_states(L)
        for edge_tuple in product(edges, repeat=t):
            for state in states:
                direct = walsh_source_value(edge_tuple, state, matching)
                simple = simple_source_value(edge_tuple, state, matching)
                assert direct == simple

            vector = source_vector(edge_tuple, states, matching)
            survives = any(value != 0 for value in vector)
            expected = (
                all(edge == edge_tuple[0] for edge in edge_tuple)
                and edge_tuple[0] in matching
            )
            assert survives == expected


def check_marked_entrance_and_asymptotics() -> None:
    c, a = expected_constants()
    previous_marked_square = None
    previous_trace_square = None
    for L in range(1, 30):
        t = 3
        edges, matching = edge_catalogue(L)
        states = source_states(L) if L <= 7 else ()
        M = len(edges)
        assert M == L * (2 * L - 1)

        if states:
            common_vectors = (
                source_vector((edge,) * t, states, matching)
                for edge in edges
            )
            vectors = tuple(common_vectors)
            raw_trace = sum((norm2(vector) for vector in vectors), Fraction(0))
            raw_marked = sum(
                (marked_energy(vector, states) for vector in vectors),
                Fraction(0),
            )
            assert raw_trace == L * c
            assert raw_marked == L * a

        # Squared normalized quantities avoid introducing irrational roots.
        marked_square = a * a * L * L / M
        trace_square = c * c * L * L / M
        assert marked_square == a * a * L / (2 * L - 1)
        assert trace_square == c * c * L / (2 * L - 1)
        assert marked_square > 0 and trace_square > 0
        assert marked_square > a * a / 2
        assert trace_square > c * c / 2
        if previous_marked_square is not None:
            assert marked_square < previous_marked_square
            assert trace_square < previous_trace_square
        previous_marked_square = marked_square
        previous_trace_square = trace_square


def check_diagonal_and_pair_release_ledgers() -> None:
    c, _ = expected_constants()
    for t, L in ((2, 2), (3, 2)):
        edges, matching = edge_catalogue(L)
        states = source_states(L)
        dimension = len(states)
        cache = {
            edge_tuple: source_vector(edge_tuple, states, matching)
            for edge_tuple in product(edges, repeat=t)
        }

        diagonal_masses = []
        for released in range(t):
            mass = Fraction(0)
            for prefix in product(edges, repeat=released):
                for common_edge in edges:
                    edge_tuple = prefix + (common_edge,) * (t - released)
                    mass += norm2(cache[edge_tuple])
            diagonal_masses.append(mass)
        assert diagonal_masses == [L * c] * t
        assert all(
            diagonal_masses[index + 1] / diagonal_masses[index] == 1
            for index in range(t - 1)
        )

        for split in range(t):
            A = Fraction(0)
            C = Fraction(0)
            for tail in product(edges, repeat=t - split - 1):
                z_vectors = []
                for edge in edges:
                    z = add_vectors(
                        (
                            cache[prefix + (edge,) + tail]
                            for prefix in product(edges, repeat=split)
                        ),
                        dimension,
                    )
                    z_vectors.append(z)
                    A += norm2(z)
                total = add_vectors(z_vectors, dimension)
                C += norm2(total)
            assert A == L * c
            assert C == L * c
            assert C / A == 1

            # The diagonal choice y_alpha=Z_alpha makes the R-755 reader
            # inequality exactly sharp: R^2/(A Y)=kappa before the common
            # normalization by sqrt(M).
            R_reader = C
            Y_reader = C
            assert R_reader * R_reader / (A * Y_reader) == C / A == 1

        flat_sum = add_vectors(cache.values(), dimension)
        full_flat_norm = norm2(flat_sum) / (len(edges) ** t)
        assert full_flat_norm == L * c / (len(edges) ** t)

        # Every nonzero source vector repeats the same two endpoints in all
        # roles, so no internally injective tuple survives.
        for edge_tuple, vector in cache.items():
            if norm2(vector) == 0:
                continue
            used_role_endpoints = {
                (role, endpoint)
                for role, edge in enumerate(edge_tuple)
                for endpoint in edge
            }
            uncoloured_endpoints = {
                endpoint for _, endpoint in used_role_endpoints
            }
            assert len(used_role_endpoints) == 2 * t
            assert len(uncoloured_endpoints) == 2 < 2 * t


def project(vector: Vector, states: Sequence[SourceState],
            label: Callable[[SourceState], object]) -> Vector:
    groups: dict[object, list[int]] = {}
    for index, state in enumerate(states):
        groups.setdefault(label(state), []).append(index)
    answer = [Fraction(0)] * len(states)
    for indices in groups.values():
        mean = sum((vector[index] for index in indices), Fraction(0)) / len(indices)
        for index in indices:
            answer[index] = mean
    return tuple(answer)


def scale_vector(scalar: Fraction, vector: Vector) -> Vector:
    return tuple(scalar * value for value in vector)


def check_atom_projection_and_mark_reader() -> None:
    t, L = 3, 3
    edges, matching = edge_catalogue(L)
    states = source_states(L)
    dimension = len(states)
    vectors = tuple(
        source_vector((edge,) * t, states, matching)
        for edge in matching
    )

    # Projection onto the fixed mark atom field annihilates every linear
    # edge direction, while its marked quadratic energy is positive.
    for vector in vectors:
        projected = project(vector, states, lambda state: state[0])
        assert projected == (Fraction(0),) * dimension
        assert inner(tuple(Fraction(state[0]) for state in states), vector) == 0
        assert marked_energy(vector, states) > 0

    # Projection is linear on the exact z sums and is a contraction.
    coefficients = (Fraction(2), Fraction(-1), Fraction(3, 2))
    combined = add_vectors(
        (scale_vector(coefficient, vector)
         for coefficient, vector in zip(coefficients, vectors)),
        dimension,
    )
    label = lambda state: (state[0], state[1][0])
    projected_combined = project(combined, states, label)
    sum_projected = add_vectors(
        (scale_vector(coefficient, project(vector, states, label))
         for coefficient, vector in zip(coefficients, vectors)),
        dimension,
    )
    assert projected_combined == sum_projected
    assert norm2(projected_combined) <= norm2(combined)

    # Atom-feature squared norm is exactly the projection squared norm.
    groups: dict[object, list[int]] = {}
    for index, state in enumerate(states):
        groups.setdefault(label(state), []).append(index)
    feature_norm = Fraction(0)
    for indices in groups.values():
        probability = Fraction(len(indices), len(states))
        conditional_mean = sum(
            (combined[index] for index in indices), Fraction(0)
        ) / len(indices)
        feature_norm += probability * conditional_mean * conditional_mean
    assert feature_norm == norm2(projected_combined)


def check_stagewise_selection_does_not_select_release() -> None:
    # A scalar maximum principle alone can choose a row with positive
    # response but losing release.  A uniform implication or joint
    # selection is necessary.
    rows = (
        {"response": Fraction(1), "release": Fraction(0)},
        {"response": Fraction(0), "release": Fraction(1)},
    )
    assert max(row["response"] for row in rows) == 1
    assert max(row["response"] * row["release"] for row in rows) == 0

    # Under a uniform same-row release implication, selection preserves the
    # joint lower bound independently at every rebuilt depth.
    for depth in range(1, 50):
        c0 = Fraction(2, 3)
        phi = Fraction(1, 5)
        legal_rows = (
            {"response": c0 - Fraction(1, depth + 10), "release": Fraction(0)},
            {"response": c0 + Fraction(1, depth + 10), "release": phi},
        )
        selected = max(legal_rows, key=lambda row: row["response"])
        assert selected["response"] >= c0
        assert selected["release"] >= phi


def check_scope_text() -> None:
    report = REPORT.read_text(encoding="utf-8")
    sources = {
        name: (ROOT / name).read_text(encoding="utf-8")
        for name in FROZEN
    }

    source_markers = {
        "r749_filtration_adapted_label_memo.md": (
            "P_d=E(.|sigma(L_d))",
            "For the atoms `A_gamma={L_d=gamma}`",
        ),
        "two_arm_flat_energy_retention_r750.md": (
            "A_N=CJ_N",
            "C^*C=P_Gamma",
            "Atom features factor through a bounded analysis operator",
        ),
        "r753_der_effective_diagonal_split_gate.md": (
            "DER gives the common-edge node without G_feat",
            "G_split",
        ),
        "r754_same_row_rematching_coherence.md": (
            "z_(alpha,e)",
            "Q_new/Q_old=kappa/sqrt(M)",
            "cumulative marked-coherence closure",
        ),
        "r755_marked_pair_entry_coherence.md": (
            "G_pair-entry = G_PSD-identification + G_diagonal-spread",
            "marked reader lower frame",
            "Q_disc/Q_pair",
        ),
        "r756_psd_identification.md": (
            "G_PSD-identification",
            "protected Gram",
        ),
        "r757_covariance_transfer.md": (
            "marked infinitely extendible",
            "positive marked all-common scalar",
            "direct-sum polarization gives a normalized",
        ),
        "r758_diagonal_spread.md": (
            "diagonal-spread",
            "lambda_k",
        ),
        "r760_joint_tag_root_to_cartesian.md": (
            "positive normalized marked all-common **scalar** + JOINT source adaptation",
            "fixed-mark, fixed-payload exact selector",
            "normalized marked all-common response ->0",
        ),
        "r761_stagewise_der_simplification.md": (
            "stagewise legal selection versus branch fusion",
            "DER_branch -> DER_row",
            "G_split",
        ),
    }
    for name, markers in source_markers.items():
        for marker in markers:
            assert marker in sources[name], (name, marker)

    for marker in (
        "stagewise marked entrance does not force Cartesian release",
        "positive normalized marked all-common scalar",
        "P_L z_(alpha,e)",
        "rho_m B_j",
        "lambda_k=1",
        "kappa_j=1",
        "G_row-release",
        "maximum selections cannot be combined after the fact",
        "not an actual separated graph hierarchy",
        "No proof or counterexample for the Rokhlin multiple-mixing problem",
    ):
        assert marker in report, marker

    forbidden_claims = (
        "we prove the Rokhlin theorem",
        "counterexample to Rokhlin",
        "multiple mixing is false",
        "G_row-release is proved",
    )
    lowered = report.lower()
    for forbidden in forbidden_claims:
        assert forbidden.lower() not in lowered, forbidden


def main() -> None:
    check_frozen_sources()
    check_block_probability_and_faces()
    check_conditional_source_classification()
    check_marked_entrance_and_asymptotics()
    check_diagonal_and_pair_release_ledgers()
    check_atom_projection_and_mark_reader()
    check_stagewise_selection_does_not_select_release()
    check_scope_text()
    print("PASS verify_r762_stagewise_pair_entry_split_attack")


if __name__ == "__main__":
    main()

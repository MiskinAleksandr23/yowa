#!/usr/bin/env python3
"""Executable checks for R-768 synchronized-root/equivariant-frame attack."""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r768_synchronized_root_equivariant_frame_attack.md"

FROZEN = {
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "r766_exact_response_cycle_transpose_attack.md":
        "c6983c82df8d408ccd50ebe41a2279349426b8b9be5525b5c1eebd1f2d4230a0",
    "two_arm_flat_energy_retention_r750.md":
        "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
    "r762_stagewise_atom_feature_coupling.md":
        "e0dcd0cbfc343adb9d63365ea3f94f0e8d3fabb106777eb4e424b1fa2e29fc77",
    "r767_adaptive_quantizer_chronology_attack.md":
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_sources() -> None:
    for name, expected in FROZEN.items():
        got = digest(ROOT / name)
        assert got == expected, (name, expected, got)


def shift_set(items: frozenset[int], amount: int) -> frozenset[int]:
    return frozenset(value + amount for value in items)


def walsh_inner(left: frozenset[int], right: frozenset[int]) -> int:
    return int((left ^ right) == frozenset())


def check_coboundary_norm_and_conjugation_identity() -> None:
    # In the Bernoulli Walsh basis, U^L chi_{0}=chi_{L}.  Distinct
    # characters are orthonormal, so the squared coboundary norm is two.
    for left, right in ((0, 1), (-7, 12), (101, -203)):
        chi_left = frozenset({left})
        chi_right = frozenset({right})
        norm_square = (
            walsh_inner(chi_left, chi_left)
            + walsh_inner(chi_right, chi_right)
            - 2 * walsh_inner(chi_left, chi_right)
        )
        assert norm_square == 2

    # Symbolic time bookkeeping for
    # K_(U^t f)=U^t K_f R^(-t): applying R^(-t), K_f, U^t gives the same
    # anchor character as first shifting the multiplier by t.
    for t in (-19, -1, 0, 7, 31):
        multiplier = frozenset({t})
        remote_character = frozenset({t, 101})
        direct = multiplier ^ remote_character
        normalized_remote = shift_set(remote_character, -t)
        normalized_output = frozenset(value + t for value in normalized_remote)
        conjugated = frozenset({t}) ^ normalized_output
        assert direct == conjugated


def check_exact_parity_synchronized_stress() -> None:
    # V(tensor chi_A)=chi_A for the parity joining.  Multiplication is
    # symmetric difference of Walsh supports.
    for left, right, moving in ((0, 3, 101), (-7, 4, 1009), (21, -18, 10_007)):
        assert len({left, right, moving}) == 3
        f_left = frozenset({left})
        f_right = frozenset({right})
        x = frozenset({moving})
        vh = frozenset({left, moving})

        first = f_left ^ vh
        second = f_right ^ vh
        coefficient = walsh_inner(x, first) - walsh_inner(x, second)
        assert first == x
        assert coefficient == 1

    # Every proper marginal of the finite parity law is uniform.
    for arity in range(3, 8):
        rows = []
        for remote in product((0, 1), repeat=arity - 1):
            anchor = 0
            for bit in remote:
                anchor ^= bit
            rows.append((anchor,) + remote)
        for omitted in range(arity):
            projected = {
                tuple(value for index, value in enumerate(row) if index != omitted)
                for row in rows
            }
            assert len(projected) == 2 ** (arity - 1)


def check_two_branch_tracking_proxy() -> None:
    # Pointwise graph-law errors for each fixed branch go to zero.  Selecting
    # the graph row after both branch tests makes their difference accurate.
    previous = 0
    for level, (moving, left, right) in enumerate(
        ((3, 5, 11), (17, 29, 43), (71, 101, 151), (251, 401, 601)),
        start=1,
    ):
        graph_index = max(previous + 1, level * 4 * (moving + left + right))
        error_left = Fraction(moving + left + 1, graph_index)
        error_right = Fraction(moving + right + 1, graph_index)
        assert error_left + error_right <= Fraction(1, level)
        previous = graph_index


def check_symmetric_max_weights() -> None:
    # Four swap orbits with exact rational grouped masses.
    probabilities = (
        Fraction(3, 10), Fraction(1, 100),
        Fraction(1, 5), Fraction(9, 100),
        Fraction(3, 20), Fraction(1, 20),
        Fraction(1, 10), Fraction(1, 10),
    )
    assert sum(probabilities) == 1
    sigma = tuple(index ^ 1 for index in range(len(probabilities)))
    delta = Fraction(2, 25)  # 0.08
    amplitudes = tuple(Fraction((index + 2) * (-1) ** index, 17)
                       for index in range(len(probabilities)))

    weights: list[Fraction] = []
    for index, probability in enumerate(probabilities):
        orbit_mass = max(probability, probabilities[sigma[index]])
        if orbit_mass >= delta:
            weights.append(1 / orbit_mass)
        else:
            weights.append(Fraction(0))

    for index, weight in enumerate(weights):
        assert weight == weights[sigma[index]]
        assert Fraction(0) <= weight <= 1 / delta
        assert weight * probabilities[index] <= 1

    retained_total = sum(
        amplitudes[index] ** 2 / probability
        for index, probability in enumerate(probabilities)
        if probability >= delta
    )
    symmetric_total = sum(
        weights[index] * amplitudes[index] ** 2
        for index in range(len(probabilities))
    )
    assert symmetric_total >= delta * retained_total

    # Rank/trace proxy: eigenvalues omega_gamma p_gamma lie in [0,1], so
    # their trace is at most the number of atoms.
    eigenvalues = tuple(
        weights[index] * probabilities[index]
        for index in range(len(probabilities))
    )
    assert all(Fraction(0) <= value <= 1 for value in eigenvalues)
    assert sum(eigenvalues) <= len(probabilities)


def check_cross_chart_plus_zero_minus() -> None:
    # Uniform sign labels.  The centered response is E[L R].
    rows_same = ((1, 1), (-1, -1))
    rows_independent = tuple(product((1, -1), repeat=2))
    rows_opposite = ((1, -1), (-1, 1))

    def response(rows: tuple[tuple[int, int], ...]) -> Fraction:
        return Fraction(sum(left * right for left, right in rows), len(rows))

    assert response(rows_same) == 1
    assert response(rows_independent) == 0
    assert response(rows_opposite) == -1

    # One-arm marginals and rare floors are identical.
    for rows in (rows_same, rows_independent, rows_opposite):
        left = sorted(value[0] for value in rows)
        right = sorted(value[1] for value in rows)
        assert left.count(-1) == left.count(1)
        assert right.count(-1) == right.count(1)


def check_z3_support_stress() -> None:
    support = {(value, (value + 1) % 3) for value in range(3)}
    transposed = {(right, left) for left, right in support}
    assert support.isdisjoint(transposed)
    invariant_dominated_support = support & transposed
    assert not invariant_dominated_support

    payload = (1, -1, 0)
    mean = Fraction(sum(payload), 3)
    energy = Fraction(sum((value - mean) ** 2 for value in payload), 3)
    assert mean == 0
    assert energy == Fraction(2, 3)


def check_symmetrized_scalar_tautology() -> None:
    # E(a,b)=+1 above the diagonal and -1 below it has ordered limits +1,-1.
    # E+E^T vanishes pointwise off the diagonal and carries no component.
    def scalar(a: int, b: int) -> int:
        if b > a:
            return 1
        if b < a:
            return -1
        return 0

    for a in range(1, 30):
        assert all(scalar(a, b) == 1 for b in range(a + 1, a + 20))
    for b in range(1, 30):
        assert all(scalar(a, b) == -1 for a in range(b + 1, b + 20))
    for a in range(1, 30):
        for b in range(1, 30):
            assert scalar(a, b) + scalar(b, a) == 0


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "synchronized-root coboundary and equivariant-frame attack",
        "K_(U^t f_*)=U^tK_(f_*)mathcal R^(-t)",
        "difference of two **separately synchronized",
        "Scope inherited from R-767",
        "hard-boundary chronology problem from R-749 is **CLOSED**",
        "ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80",
        "d6c3a9d6f79792b19ea8c5c60db12ff539679a62973d1395bd5cbc1f8379589a",
        "72d6d8e321ad7dbd2561b4564723d5a8c9f1ec112847e167e264e49f5cdacf48",
        "two-branch tracking",
        "G_PG-synchronized-root",
        "Exact parity stress for the synchronized coboundary",
        "omega_gamma=1/max(p_gamma,p_(sigma gamma))",
        "at least a factor `delta`",
        "Why the paired frame is not the physical cross response",
        "right label = left label:       <z,S_cross z>= 1",
        "right label independent:        <z,S_cross z>= 0",
        "right label = sigma(left):      <z,S_cross z>=-1",
        "largest transpose-invariant submeasure dominated by this paired law is zero",
        "ordered values of `H` are merely",
        "E(a,b)= 1  if b>a",
        "G_PG-HA",
        "remain open",
        "No graph-origin counterexample and no proof of multiple mixing",
    )
    for marker in required:
        assert marker in text, marker

    forbidden = (
        "G_PG-synchronized-root` is proved",
        "paired quantization proves the physical cross response",
        "E+E^transpose transports positivity",
        "a graph-origin counterexample is obtained",
        "multiple mixing is proved",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_sources()
    check_coboundary_norm_and_conjugation_identity()
    check_exact_parity_synchronized_stress()
    check_two_branch_tracking_proxy()
    check_symmetric_max_weights()
    check_cross_chart_plus_zero_minus()
    check_z3_support_stress()
    check_symmetrized_scalar_tautology()
    check_report_scope()
    print("R-768 synchronized-root/equivariant-frame attack: PASS")
    print("coboundary intertwiner / tracking equivalence / parity barrier: PASS")
    print("max-orbit grouped frame / rare-floor retention: PASS")
    print("cross-chart and E+E^T implication stresses: PASS")
    print("verdict: G_PG-synchronized-root remains OPEN")


if __name__ == "__main__":
    main()

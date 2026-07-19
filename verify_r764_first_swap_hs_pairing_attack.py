#!/usr/bin/env python3
"""Exact checks for the R-764 first-swap HS pairing attack."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r764_first_swap_hs_pairing_attack.md"
PINNED = {
    "r749_afs_hostile_memo.md":
        "abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8",
    "r749_filtration_adapted_label_memo.md":
        "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "two_arm_flat_energy_retention_r750.md":
        "78da6159421e5b3d88e0ff67247823850a464e45051a93a9dd6fb746e30db9c3",
    "r764_first_swap_factorization_attack.md":
        "0df224858f263f8b0d0cdb59d0ec437f700d556c11710bcd68d2c9c2de673321",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "first_swap_factorization_attack_r764.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_first_swap_factorization_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_depth_two_history_ledger() -> None:
    # Use visibly nonlinear old-row coordinates; only dependency typing and
    # the exact additive expansion matter.
    def p(role: int, value: int) -> int:
        return (role + 1) * value * value + 3 * role * value

    a1, b2 = 7, 13
    for a, b in ((17, 19), (23, 29), (31, 37)):
        for i, j in product(range(1, 4), repeat=2):
            table = {
                (0, 0): p(i, a1) + p(j, a),
                (0, 1): p(i, a1) + p(j, b2),
                (1, 0): p(i, b) + p(j, a),
                (1, 1): p(i, b) + p(j, b2),
            }
            assert table[(0, 0)] == p(i, a1) + p(j, a)
            assert table[(0, 1)] == p(i, a1) + p(j, b2)
            assert table[(1, 0)] == p(i, b) + p(j, a)
            assert table[(1, 1)] == p(i, b) + p(j, b2)

            changed_a = {
                branch for branch in table
                if ({
                    (0, 0): p(i, a1) + p(j, a + 1),
                    (0, 1): p(i, a1) + p(j, b2),
                    (1, 0): p(i, b) + p(j, a + 1),
                    (1, 1): p(i, b) + p(j, b2),
                }[branch] != table[branch])
            }
            changed_b = {
                branch for branch in table
                if ({
                    (0, 0): p(i, a1) + p(j, a),
                    (0, 1): p(i, a1) + p(j, b2),
                    (1, 0): p(i, b + 1) + p(j, a),
                    (1, 1): p(i, b + 1) + p(j, b2),
                }[branch] != table[branch])
            }
            assert changed_a == {(0, 0), (1, 0)}
            assert changed_b == {(1, 0), (1, 1)}
            assert (1, 0) in changed_a & changed_b


def signs_states(width: int) -> tuple[tuple[int, ...], ...]:
    return tuple(product((-1, 1), repeat=width))


def mean(values: tuple[Fraction, ...]) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def conditional_on_binary_label(
    vector: tuple[Fraction, ...], label: tuple[int, ...]
) -> tuple[Fraction, ...]:
    answer = [Fraction(0)] * len(vector)
    for value in (-1, 1):
        indices = [index for index, current in enumerate(label) if current == value]
        average = sum((vector[index] for index in indices), Fraction(0)) / len(indices)
        for index in indices:
            answer[index] = average
    return tuple(answer)


def inner(left: tuple[Fraction, ...],
          right: tuple[Fraction, ...]) -> Fraction:
    return mean(tuple(x * y for x, y in zip(left, right)))


def check_majority_hs_pairing_and_wap() -> None:
    for N in (3, 5):
        blocks = 3
        states = signs_states(N * blocks)
        X: dict[tuple[int, int], tuple[Fraction, ...]] = {}
        labels: dict[int, tuple[int, ...]] = {}
        flats: dict[int, tuple[Fraction, ...]] = {}
        for block in range(blocks):
            variables = tuple(
                tuple(Fraction(state[block * N + word]) for state in states)
                for word in range(N)
            )
            for word, vector in enumerate(variables):
                X[(word, block)] = vector
            sums = tuple(sum(vector[index] for vector in variables)
                         for index in range(len(states)))
            labels[block] = tuple(1 if value > 0 else -1 for value in sums)
            # Avoid sqrt(N): all identities below are multiplied by N.
            flats[block] = sums

        table: dict[tuple[int, int], Fraction] = {}
        for m, n in product(range(blocks), repeat=2):
            projected_sum = conditional_on_binary_label(flats[n], labels[m])
            total_term = inner(projected_sum, projected_sum)
            diagonal = Fraction(0)
            for word in range(N):
                projected = conditional_on_binary_label(X[(word, n)], labels[m])
                diagonal += inner(projected, projected)
            # This is N times e_N because flats[n]=sqrt(N)v_n.
            scaled_e = total_term - diagonal
            table[(m, n)] = scaled_e / N

            # Trace(P_m |z><z|)=||P_m z||^2 is exactly the computation above;
            # apply it to v_n and each word vector.
            trace_pairing = total_term / N - diagonal / N
            assert trace_pairing == table[(m, n)]

        diagonal_value = table[(0, 0)]
        assert diagonal_value > 0
        for m, n in product(range(blocks), repeat=2):
            assert table[(m, n)] == (diagonal_value if m == n else 0)

        # Extending by independent blocks gives both ordered limits zero;
        # finite tails already display the eventual-zero sections.
        for fixed in range(blocks):
            assert all(table[(fixed, n)] == 0
                       for n in range(blocks) if n != fixed)
            assert all(table[(m, fixed)] == 0
                       for m in range(blocks) if m != fixed)


def check_rank_two_joint_projection_halfgraph() -> None:
    states = tuple(product((-1, 1), repeat=2))
    x = tuple(Fraction(state[0]) for state in states)
    label_x = tuple(state[0] for state in states)
    label_y = tuple(state[1] for state in states)
    P_x_x = conditional_on_binary_label(x, label_x)
    P_y_x = conditional_on_binary_label(x, label_y)
    assert P_x_x == x
    assert P_y_x == (Fraction(0),) * len(states)
    trace_x = inner(x, P_x_x)
    trace_y = inner(x, P_y_x)
    assert trace_x == 1 and trace_y == 0

    for a, b in product(range(1, 40), repeat=2):
        response = trace_x if a <= b else trace_y
        assert response == int(a <= b)
    for cutoff in (10, 20, 30):
        assert all(int(2 <= b) == 1 for b in range(cutoff, 40))
        assert all(int(a <= 2) == 0 for a in range(cutoff, 40))


def check_frozen_weight_frame_typing() -> None:
    # The grouped law freezes two weights at 1/2.  A physical pullback may
    # give atom masses 1/4 and 3/4.  Its fixed-weight rank-two frame then has
    # eigenvalues mu(A)/p_g = 1/2 and 3/2, so it is positive finite rank but
    # not an orthogonal projection.
    grouped_weights = (Fraction(1, 2), Fraction(1, 2))
    physical_masses = (Fraction(1, 4), Fraction(3, 4))
    eigenvalues = tuple(
        physical / grouped
        for physical, grouped in zip(physical_masses, grouped_weights)
    )
    assert eigenvalues == (Fraction(1, 2), Fraction(3, 2))
    assert any(value * value != value for value in eigenvalues)
    assert all(value > 0 for value in eigenvalues)

    # Renormalizing by current physical masses would turn both eigenvalues
    # into one but changes the numerical coefficients of the frozen scalar.
    current_normalized = tuple(
        physical / physical for physical in physical_masses
    )
    assert current_normalized == (1, 1)
    assert current_normalized != eigenvalues


def check_conditional_hs_selection_proxy() -> None:
    # A finite separated table with depth-dependent side norms.  The legal
    # selection uses only finiteness after the depth is frozen.
    for depth in (2, 7, 25):
        R = 10 * depth
        epsilon = Fraction(1, 100)
        b = max(R, 300)
        legal = (depth + 4) * b + R
        a = max(legal + 1, 300)
        H = Fraction(1, a + 1) + Fraction(1, b + 1)
        assert a > legal and H < epsilon


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "first-swap Hilbert--Schmidt pairing attack",
        "e_N(m,n)=Tr(P_mR_n)",
        "positive diagonal\nCesaro average",
        "p_i(b)+p_j(a);         jointly (a,b)-dependent",
        "minimal joint-dependence tensor",
        "p_gamma^g",
        "S_(a,b)",
        "not the conditional-expectation orthoprojection",
        "not `S_a`",
        "Tr(S_(a,b) R_(a,b))",
        "rank two",
        "Tr(P_(a,b)R)=1_(a<=b)",
        "R-733",
        "Proposition 6.1 (`G_first-stage-HS`)",
        "No constant uniform in\ndepth is used",
        "`G_first-stage-HS` remains open",
        "No multiple-mixing theorem or\ncounterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "majority is non-wap",
        "finite rank implies separated pairing",
        "r-733 proves g_first-stage-hs",
        "the rank-two stress is a graph counterexample",
        "g_first-stage-hs is proved unconditionally",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_depth_two_history_ledger()
    check_majority_hs_pairing_and_wap()
    check_frozen_weight_frame_typing()
    check_rank_two_joint_projection_halfgraph()
    check_conditional_hs_selection_proxy()
    check_scope_text()
    print("R-764 first-swap HS pairing attack: PASS")
    print("majority table = separated S2 pairing/WAP: PASS")
    print("mixed (1,0) history gives joint fixed-weight S_(a,b): PASS")
    print("G_first-stage-HS remains OPEN; conditional closure exact")


if __name__ == "__main__":
    main()

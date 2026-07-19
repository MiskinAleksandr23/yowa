#!/usr/bin/env python3
"""Independent hostile checks for the R-764 first-swap HS audit."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r764_first_swap_hs_pairing_attack.md"
FROZEN = {
    "r764_first_swap_hs_pairing_attack.md":
        "21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0",
    "verify_r764_first_swap_hs_pairing_attack.py":
        "fd9d20e4528d1cf97c3ae631b3163e5b2423720ebbfa0f34a5e7549028b16d68",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    subprocess.run(
        ["sha256sum", "-c", "first_swap_hs_pairing_attack_r764.sha256"],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_first_swap_hs_pairing_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


def check_frozen_weight_frame() -> None:
    p = (Fraction(1, 2), Fraction(1, 2))
    q = (Fraction(1, 4), Fraction(3, 4))
    eigenvalues = tuple(q_gamma / p_gamma for p_gamma, q_gamma in zip(p, q))
    assert eigenvalues == (Fraction(1, 2), Fraction(3, 2))
    assert any(value * value != value for value in eigenvalues)

    # Active renormalization would manufacture eigenvalue one, but uses q
    # rather than the frozen completed-law coefficient p.
    conditional_projection_eigenvalues = tuple(
        q_gamma / q_gamma for q_gamma in q
    )
    assert conditional_projection_eigenvalues == (1, 1)
    assert conditional_projection_eigenvalues != eigenvalues

    delta = min(p)
    hs_square = sum((value * value for value in eigenvalues), Fraction(0))
    assert hs_square <= Fraction(len(p), 1) / (delta * delta)


def check_depth_two_history() -> None:
    def p(role: int, value: int) -> int:
        return (role + 2) * value**2 + role * value

    a1, b2 = 7, 11
    for a, b in ((13, 17), (19, 23), (29, 31)):
        for i, j in product(range(1, 5), repeat=2):
            histories = {
                (0, 0): p(i, a1) + p(j, a),
                (0, 1): p(i, a1) + p(j, b2),
                (1, 0): p(i, b) + p(j, a),
                (1, 1): p(i, b) + p(j, b2),
            }
            change_a = {
                key for key, value in histories.items()
                if value != {
                    (0, 0): p(i, a1) + p(j, a + 1),
                    (0, 1): p(i, a1) + p(j, b2),
                    (1, 0): p(i, b) + p(j, a + 1),
                    (1, 1): p(i, b) + p(j, b2),
                }[key]
            }
            change_b = {
                key for key, value in histories.items()
                if value != {
                    (0, 0): p(i, a1) + p(j, a),
                    (0, 1): p(i, a1) + p(j, b2),
                    (1, 0): p(i, b + 1) + p(j, a),
                    (1, 1): p(i, b + 1) + p(j, b2),
                }[key]
            }
            assert change_a == {(0, 0), (1, 0)}
            assert change_b == {(1, 0), (1, 1)}
            assert change_a & change_b == {(1, 0)}


def conditional_binary(
    vector: tuple[Fraction, ...], label: tuple[int, ...]
) -> tuple[Fraction, ...]:
    result = [Fraction(0)] * len(vector)
    for label_value in (-1, 1):
        indices = [i for i, value in enumerate(label) if value == label_value]
        average = sum((vector[i] for i in indices), Fraction(0)) / len(indices)
        for i in indices:
            result[i] = average
    return tuple(result)


def inner(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0)) / len(left)


def check_rank_two_special_case_halfgraph() -> None:
    states = tuple(product((-1, 1), repeat=2))
    x = tuple(Fraction(state[0]) for state in states)
    label_x = tuple(state[0] for state in states)
    label_y = tuple(state[1] for state in states)
    trace_x = inner(x, conditional_binary(x, label_x))
    trace_y = inner(x, conditional_binary(x, label_y))
    assert trace_x == 1 and trace_y == 0
    for a, b in product(range(1, 50), repeat=2):
        value = trace_x if a <= b else trace_y
        assert value == int(a <= b)


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT.  THE REVISED PRIMARY CORRECTLY USES A FROZEN-WEIGHT ATOM FRAME",
        "q_(gamma,a,b)=mu(A_(gamma,a,b))",
        "htilde_(gamma,a,b)=1_(A_(gamma,a,b))/sqrt(p_gamma)",
        "S_(a,b)=sum_gamma",
        "q_(gamma,a,b)/p_gamma",
        "It is an orthogonal projection only when",
        "Renormalizing by `q_(gamma,a,b)`",
        "rank at most `|Gamma|`",
        "p_i(b_1)+p_j(a_2);        joint",
        "Finite rank is not separation rank",
        "G_first-stage-HS",
        "No graph counterexample and no multiple-mixing theorem",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "the actual active reader is P_(a,b)",
        "q_(gamma,a,b)=p_gamma for every active row",
        "finite atom rank proves separation rank",
        "the rank-two stress is a graph counterexample",
        "mixing of all orders is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_frozen_weight_frame()
    check_depth_two_history()
    check_rank_two_special_case_halfgraph()
    check_scope_text()
    print("Independent R-764 first-swap HS audit: ACCEPT / PASS")
    print("depth-two mixed history and rank-vs-separation ledger: PASS")
    print("typing verified: active projection -> frozen-weight atom frame")


if __name__ == "__main__":
    main()

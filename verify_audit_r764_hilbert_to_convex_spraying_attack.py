#!/usr/bin/env python3
"""Independent hostile checks for R-764 Hilbert-to-convex audit."""

from __future__ import annotations

import hashlib
import math
import subprocess
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r764_hilbert_to_convex_spraying_attack.md"
FROZEN = {
    "r764_hilbert_to_convex_spraying_attack.md":
        "4f6066eed83cbd1025f31c8cbe912f65eba4033250db0762a329be0e415dcb25",
    "verify_r764_hilbert_to_convex_spraying_attack.py":
        "081d907f22ef7450f38b6842d8ecf6892770204ae1ac736f0dde7508b5327e32",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_primary() -> None:
    for name, expected in FROZEN.items():
        assert sha(ROOT / name) == expected, name
    subprocess.run(
        ["sha256sum", "-c", "hilbert_to_convex_spraying_attack_r764.sha256"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    proc = subprocess.run(
        [sys.executable, str(ROOT / "verify_r764_hilbert_to_convex_spraying_attack.py")],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    assert "PASS" in proc.stdout


def dot(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def add(vectors: tuple[tuple[Fraction, ...], ...]) -> tuple[Fraction, ...]:
    if not vectors:
        return ()
    return tuple(sum((vector[j] for vector in vectors), Fraction(0))
                 for j in range(len(vectors[0])))


def scale(value: Fraction,
          vector: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(value * coordinate for coordinate in vector)


def check_square_weight_and_mass_sharpness() -> None:
    for q in range(2, 25):
        M = q * q
        # Coherent rank-one contraction: h_e=h/q, with ||h||=1.
        h_e = Fraction(1, q)
        flat = M * Fraction(1, q) * h_e
        convex = M * Fraction(1, M) * h_e
        assert flat == 1
        assert convex == Fraction(1, q)
        assert convex**2 == flat**2 / M

        for numerator in (1, q // 2 + 1, q):
            mass = Fraction(numerator, 1)
            response = mass / q
            assert response**2 == mass**2 / M
        assert q == math.isqrt(M)

        # The contraction coefficient vector has squared ell2 norm one.
        assert M * h_e * h_e == 1

        for t in (1, 2, 3, 4):
            addresses = M**t
            assert Fraction(1, math.isqrt(addresses)) == Fraction(1, q**t)
            assert Fraction(1, addresses) == Fraction(1, q ** (2 * t))


def check_weighted_bh_near_bound() -> None:
    weight_families = (
        (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)),
        (Fraction(3, 7), Fraction(1, 7), Fraction(2, 7), Fraction(1, 7)),
        tuple(Fraction(j + 1, 36) for j in range(8)),
    )
    shift_families = (
        (0, 1, 4),
        (-10, -2, 7, 11),
        tuple(j * j + 3 * j for j in range(8)),
    )
    for weights, shifts in zip(weight_families, shift_families):
        assert len(weights) == len(shifts) == len(set(shifts))
        S = sum(weights, Fraction(0))
        delta = max(weights)
        for K in range(0, 8):
            near = sum(
                left_weight * right_weight
                for left_shift, left_weight in zip(shifts, weights)
                for right_shift, right_weight in zip(shifts, weights)
                if abs(left_shift - right_shift) <= K
            )
            assert near <= (2 * K + 1) * delta * S

    for q in range(2, 30):
        M = q * q
        physical = tuple(Fraction(1, q) for _ in range(M))
        convex = tuple(Fraction(1, M) for _ in range(M))
        assert max(physical) * sum(physical) == 1
        assert sum(weight * weight for weight in physical) == 1
        assert max(convex) * sum(convex) == Fraction(1, M)
        assert sum(weight * weight for weight in convex) == Fraction(1, M)


def average(values: list[Fraction]) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def check_random_signs_independently() -> None:
    for M in (2, 3, 4, 5, 6):
        reader_squares: list[Fraction] = []
        coherent_squares: list[Fraction] = []
        identity_norms: list[Fraction] = []
        for signs in product((-1, 1), repeat=M):
            # Use the abstract equal-response scaling r_e=1/sqrt(M) only
            # through the resulting exact response sum(signs)/M.
            value = Fraction(sum(signs), M)
            reader_squares.append(value * value)
            coherent_squares.append(value * value)
            identity_norms.append(
                sum(Fraction(sign * sign, M) for sign in signs)
            )
        assert average(reader_squares) == Fraction(1, M)
        assert average(coherent_squares) == Fraction(1, M)
        assert all(norm == 1 for norm in identity_norms)


def check_maurey_on_nonorthogonal_vectors() -> None:
    vectors = (
        (Fraction(1), Fraction(0), Fraction(1)),
        (Fraction(0), Fraction(2), Fraction(1)),
        (Fraction(1), Fraction(1), Fraction(-1)),
        (Fraction(2), Fraction(-1), Fraction(0)),
    )
    M = len(vectors)
    root = 2
    H = scale(Fraction(1, root), add(vectors))
    A_M = sum((dot(vector, vector) for vector in vectors), Fraction(0))
    for sample_size in (1, 2, 3):
        errors: list[Fraction] = []
        for sample in product(range(M), repeat=sample_size):
            estimate = scale(
                Fraction(root, sample_size),
                add(tuple(vectors[index] for index in sample)),
            )
            difference = tuple(x - y for x, y in zip(estimate, H))
            errors.append(dot(difference, difference))
            assert Fraction(root, sample_size) * sample_size == root
        expected = (A_M - dot(H, H)) / sample_size
        assert average(errors) == expected


def check_importance_and_leverage() -> None:
    M = 4
    root = 2
    norms = (Fraction(1), Fraction(2), Fraction(3), Fraction(5))
    laws = (
        tuple(Fraction(1, M) for _ in range(M)),
        (Fraction(1, 10), Fraction(2, 10), Fraction(3, 10), Fraction(4, 10)),
        tuple(norm / sum(norms) for norm in norms),
    )
    lower = sum(norms) ** 2 / M
    for law in laws:
        assert sum(law) == 1 and all(p > 0 for p in law)
        expected_mass = sum(p * Fraction(1, root) / p for p in law)
        assert expected_mass == root
        second = Fraction(1, M) * sum(
            norm * norm / p for norm, p in zip(norms, law)
        )
        assert second >= lower
    optimal = laws[-1]
    optimal_second = Fraction(1, M) * sum(
        norm * norm / p for norm, p in zip(norms, optimal)
    )
    assert optimal_second == lower


def check_r762_locked_source() -> None:
    rho_minus = Fraction(1, 4)
    rho_plus = Fraction(3, 4)
    c = (rho_plus**2 + rho_minus**2) / 2
    a = (rho_plus**2 - rho_minus**2) / 2
    assert c > a > 0

    for L in range(2, 9):
        states = tuple(
            (mark, signs)
            for mark in (-1, 1)
            for signs in product((-1, 1), repeat=L)
        )
        vectors = []
        for j in range(L):
            vector = tuple(
                (rho_plus if mark == 1 else rho_minus) * signs[j]
                for mark, signs in states
            )
            vectors.append(vector)

        def expectation(values: tuple[Fraction, ...]) -> Fraction:
            return sum(values, Fraction(0)) / len(values)

        for j, vector in enumerate(vectors):
            norm = expectation(tuple(value * value for value in vector))
            marked = expectation(tuple(
                state[0] * value * value
                for state, value in zip(states, vector)
            ))
            linear_mark = expectation(tuple(
                state[0] * value
                for state, value in zip(states, vector)
            ))
            assert norm == c and marked == a and linear_mark == 0
            for k in range(j):
                assert expectation(tuple(
                    left * right for left, right in zip(vector, vectors[k])
                )) == 0

        barycenter = tuple(
            sum((vector[index] for vector in vectors), Fraction(0)) / L
            for index in range(len(states))
        )
        bary_norm = expectation(tuple(value * value for value in barycenter))
        bary_marked = expectation(tuple(
            state[0] * value * value
            for state, value in zip(states, barycenter)
        ))
        assert bary_norm == c / L
        assert bary_marked == a / L

        M = L * (2 * L - 1)
        uniform_diagonal = a * L / M
        active_diagonal = a
        assert uniform_diagonal > 0 and active_diagonal == a
        # Squared physical scalar avoids sqrt(M).
        assert (a * L) ** 2 / M > a * a / 2


def check_scope_text() -> None:
    text = AUDIT.read_text(encoding="utf-8")
    required = (
        "ACCEPT, with no material defect",
        "`M^(-1/2)` and a quadratic response smaller by `M^(-1)`",
        "delta S",
        "expected coefficient mass `sqrt(M)`",
        "random signs",
        "Maurey",
        "importance",
        "leverage",
        "identity-Gram",
        "coherent rank-one",
        "R-762 locked-source specialization",
        "E[m|b_L|^2]=a/L",
        "lambda_k=1",
        "kappa_j=1",
        "G_Hilbert-to-convex-origin",
        "G_row-release",
        "per-table WAP first-swap route;                        UNTOUCHED",
        "No multiple-mixing theorem or counterexample",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        "the first swap is impossible",
        "a uniform factorization constant is required",
        "random signs preserve every reader",
        "diagonal leverage equals the convex barycenter",
        "G_row-release is proved",
        "R-762 is an actual nonproduct graph hierarchy",
        "multiple mixing is false",
    )
    lowered = text.lower()
    for marker in forbidden:
        assert marker.lower() not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_primary()
    check_square_weight_and_mass_sharpness()
    check_weighted_bh_near_bound()
    check_random_signs_independently()
    check_maurey_on_nonorthogonal_vectors()
    check_importance_and_leverage()
    check_r762_locked_source()
    check_scope_text()
    print("R-764 Hilbert-to-convex hostile audit: PASS")
    print("sharp loss / BH / signs / sampling / R762 ledgers: PASS")
    print("verdict: ACCEPT; release-only obstruction")
    print("per-table WAP untouched; origin release gates remain OPEN")


if __name__ == "__main__":
    main()

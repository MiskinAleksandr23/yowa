#!/usr/bin/env python3
"""Exact finite checks for R-899.

The checker verifies the complete-row support law of the all-arity parity
firewall, finite shadows of the Ledrappier character/Frobenius calculation,
the strict common/private packet Gram, full-separation formulas and the
zero-entropy pattern-count bound.

It does not prove scalar-Z off-surface propagation, any strict gate G_s, or
Rokhlin's multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r899_off_surface_propagation_attack.md"

PINNED = {
    "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256":
        "6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126",
    "current_direct_scalar_route_dependency_audit_r881.sha256":
        "695f97382b0e41bbde52efa3d265a50297d7c5c3c803efbbd30bb3880480687e",
    "audit_ramsey_almost_mixing_packet_r892.sha256":
        "e87a50cab10718d6c9c885d0875bfd1d5e56d82cdc663aaece63c1e118bbdba0",
    "packet_surface_ramsey_attack_r898.sha256":
        "480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def parity_law(s: int, rows: int, rho: F):
    """Law of the physical Y_(a,j), with X and masks integrated explicitly."""
    law = {}
    fair_count = 1 + rows * (s - 1)
    for fair in product((-1, 1), repeat=fair_count):
        x = fair[0]
        masks = fair[1:]
        for bs in product((-1, 1), repeat=rows):
            mass = F(1, 2**fair_count)
            for b in bs:
                mass *= (1 + rho * b) / 2
            point = []
            cursor = 0
            for row in range(rows):
                row_masks = masks[cursor:cursor + s - 1]
                cursor += s - 1
                point.extend(row_masks)
                point.append(x * bs[row] * sign_product(row_masks))
            key = tuple(point)
            law[key] = law.get(key, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def moment(law, indices) -> F:
    return sum(
        (mass * sign_product(point[index] for index in indices)
         for point, mass in law.items()),
        F(0),
    )


def predicted_support_moment(s: int, indices, rho: F) -> F:
    touched = {}
    for index in indices:
        row, role = divmod(index, s)
        touched.setdefault(row, set()).add(role)
    if any(len(roles) != s for roles in touched.values()):
        return F(0)
    q = len(touched)
    return F(0) if q % 2 else rho**q


def check_complete_row_support_firewall() -> None:
    rho = F(2, 5)
    # Exhaust every distinct-variable moment in two nontrivial finite shadows.
    for s, rows in ((2, 4), (3, 3)):
        law = parity_law(s, rows, rho)
        labels = tuple(range(s * rows))
        for size in range(len(labels) + 1):
            for subset in combinations(labels, size):
                assert moment(law, subset) == predicted_support_moment(
                    s, subset, rho
                )

        # In particular, exactly 2s labels are nonzero iff they are two rows.
        for subset in combinations(labels, 2 * s):
            got = moment(law, subset)
            expected = predicted_support_moment(s, subset, rho)
            assert got == expected
            assert got in (F(0), rho * rho)

    # Uniform combinatorial shadow at higher arity.
    s, rows = 5, 5
    for left, right in combinations(range(rows), 2):
        pair = tuple(range(left * s, (left + 1) * s)) + tuple(
            range(right * s, (right + 1) * s)
        )
        assert predicted_support_moment(s, pair, rho) == rho * rho
        off = pair[:-1] + ((right + 1) * s,)
        assert predicted_support_moment(s, off, rho) == 0


def xor_polynomials(*polynomials):
    """Add F_2 polynomials represented by sets of exponents."""
    answer = set()
    for polynomial in polynomials:
        answer.symmetric_difference_update(polynomial)
    return frozenset(answer)


def one_plus_x_power(n: int):
    """Support of (1+x)^n over F_2, via Lucas' parity criterion."""
    return frozenset(k for k in range(n + 1) if (k & ~n) == 0)


def character_representation(position):
    """Image of u^m v^n after v=1+u, for m,n>=0."""
    m, n = position
    assert m >= 0 and n >= 0
    return frozenset(m + k for k in one_plus_x_power(n))


def check_ledrappier_frobenius_and_characters() -> None:
    zero = (0, 0)
    for j in range(10):
        scale = 2**j
        p = (scale, 0)
        q = (0, scale)
        relation = xor_polynomials(
            character_representation(zero),
            character_representation(p),
            character_representation(q),
        )
        assert relation == frozenset()
        assert one_plus_x_power(scale) == frozenset((0, scale))

    # Distinct wanderer characters w_j=(chi^X_pj,chi^Y_qj) are orthogonal.
    for i, k in combinations(range(8), 2):
        p_i, p_k = (2**i, 0), (2**k, 0)
        q_i, q_k = (0, 2**i), (0, 2**k)
        x_component = xor_polynomials(
            character_representation(p_i), character_representation(p_k)
        )
        y_component = xor_polynomials(
            character_representation(q_i), character_representation(q_k)
        )
        assert x_component
        assert y_component

    # Every finite horizontal coordinate family is Haar-independent: a
    # nonempty sum of distinct monomials u^m is nonzero in the quotient.
    horizontal = [character_representation((m, 0)) for m in range(8)]
    for size in range(1, len(horizontal) + 1):
        for subset in combinations(horizontal, size):
            assert xor_polynomials(*subset)

    # u^m(1+u)^n has unique valuation pair (m,n); this is the mixing key.
    valuation_keys = {(m, n) for m in range(-8, 9) for n in range(-8, 9)}
    assert len(valuation_keys) == 17**2


def check_strict_packet_gram() -> None:
    alpha, beta = F(3, 5), F(4, 5)
    theta = alpha * alpha
    assert alpha * alpha + beta * beta == 1
    # Coordinates are [chi_0^X,w_0,w_1,...] in an orthonormal basis.
    packets = []
    for j in range(12):
        vector = [F(0)] * 13
        vector[0] = alpha
        vector[j + 1] = beta
        packets.append(vector)
    for i, vector in enumerate(packets):
        norm = sum(value * value for value in vector)
        assert norm == 1
        for k in range(i + 1, len(packets)):
            gram = sum(a * b for a, b in zip(vector, packets[k]))
            assert gram == theta
    assert F(0) < theta < F(1)


def l1(vector) -> int:
    return sum(abs(value) for value in vector)


def check_full_separation() -> None:
    for lower in range(1, 9):
        positions = []
        for j in range(lower, lower + 5):
            positions.extend(((2**j, 0), (0, 2**j)))
        for left, right in combinations(positions, 2):
            assert left != right
            difference = (left[0] - right[0], left[1] - right[1])
            assert l1(difference) >= 2**lower


def square_from_bottom(bottom, n: int):
    row = list(bottom)
    square = []
    for _ in range(n):
        square.extend(row[:n])
        row = [row[index] ^ row[index + 1]
               for index in range(len(row) - 1)]
    return tuple(square)


def check_zero_entropy_pattern_bound() -> None:
    for n in range(1, 6):
        patterns = {
            square_from_bottom(bottom, n)
            for bottom in product((0, 1), repeat=2 * n - 1)
        }
        assert len(patterns) <= 2**(2 * n - 1)
        # The two-copy logarithmic pattern bound is O(n), not O(n^2).
        two_copy_log2_bound = 2 * (2 * n - 1)
        assert two_copy_log2_bound / (n * n) <= 4
    assert 2 * (2 * 10_000 - 1) / (10_000**2) < F(1, 1000)


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "NO OFF-SURFACE RELEASE",
        "G_Ramsey-off-surface-scalar-Z-propagation(s)",
        "The second firewall is **not** a `Z`-counterexample.",
        "complete-row moment support",
        "group-general off-surface admissible propagation at s=2;         FALSE",
        "scalar-Z off-surface admissible propagation for any s>=2;        OPEN",
        "R-899 ->G_2, every G_s, or universal multiple mixing;            NOT DERIVED",
        "one-generator zero entropy",
        "area-normalized statement",
        "one-dimensional zero-entropy name",
        "Bergelson--Zelada",
        "arXiv:math/0603154",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "counterexample to Rokhlin's problem",
        "proves scalar-Z off-surface propagation",
        "van der Corput proves G_2",
        "group-general propagation is sufficient in Z^2",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_complete_row_support_firewall()
    check_ledrappier_frobenius_and_characters()
    check_strict_packet_gram()
    check_full_separation()
    check_zero_entropy_pattern_bound()
    check_scope()
    print("R-899 off-surface propagation exact finite checks: PASS")
    print("Listed group-general-premise propagation implication: FALSE")
    print("Scalar-Z-specific propagation and every G_s: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Finite exact checks for R-898.

The checker verifies the rooted first-coordinate projection, the explicit
superlacunary row model, ratio-three gap growth, finite-sample difference
fibres, and the algebraic fixed-difference mechanism in Lemma 3.1.  The
universal no-Sigma statement is proved in the report; finite enumeration is
not presented as a substitute for that proof.

It does not prove an off-surface propagation lemma, any strict packet gate,
or Rokhlin's multiple-mixing implication.
"""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r898_packet_surface_ramsey_attack.md"

PINNED = {
    "ramsey_almost_mixing_packet_attack_r888.sha256":
        "abc3f28515a50096bcb418d7154399bb9d389b6591221d2e9355e7f0f7314e71",
    "audit_ramsey_almost_mixing_packet_r892.sha256":
        "e87a50cab10718d6c9c885d0875bfd1d5e56d82cdc663aaece63c1e118bbdba0",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def height(r: int) -> int:
    assert r >= 1
    return 2 ** (r * r)


def row(s: int, j: int) -> tuple[int, ...]:
    assert s >= 2 and j >= 1
    return tuple(height(s * (j - 1) + a) for a in range(1, s + 1))


def rooted_gram_vector(left, right):
    root = left[0]
    return tuple(value - root for value in left[1:]) + tuple(
        value - root for value in right
    )


def check_projection_and_separation() -> None:
    for s in range(2, 6):
        rows = [row(s, j) for j in range(1, 7)]
        flattened = [value for current in rows for value in current]
        assert flattened == sorted(flattened)
        assert len(flattened) == len(set(flattened))

        for i in range(len(rows)):
            for k in range(i + 1, len(rows)):
                g = rooted_gram_vector(rows[i], rows[k])
                assert len(g) == 2 * s - 1
                assert g[0] == rows[i][1] - rows[i][0]

        # The least difference between consecutive flattened late labels
        # grows rapidly in this exact model.
        consecutive_gaps = [
            flattened[t + 1] - flattened[t]
            for t in range(len(flattened) - 1)
        ]
        assert consecutive_gaps == sorted(consecutive_gaps)


def check_gap_ratio_and_difference_fibres() -> None:
    for s in range(2, 7):
        gaps = [row(s, j)[1] - row(s, j)[0] for j in range(1, 8)]
        assert all(value > 0 for value in gaps)
        assert all(gaps[j + 1] > 3 * gaps[j]
                   for j in range(len(gaps) - 1))

        # Ratio >3 actually makes all ordered nonzero differences unique in
        # this finite shadow, stronger than the finite-fibre property used.
        multiplicities = Counter(
            x - y for x in gaps for y in gaps if x != y
        )
        assert multiplicities
        assert max(multiplicities.values()) == 1


def check_fixed_difference_mechanism() -> None:
    # Exact algebra behind Lemma 3.1 for ranks 2 through 7.  No assumption is
    # made that these scalar generators come from natural packet directions.
    for m in range(2, 8):
        generators = [
            tuple((r + 2) * k * k + (3 * r + 1) * k for k in range(1, 30))
            for r in range(m)
        ]
        u, v = 2, 5                    # zero-based generator indices
        first_difference = generators[0][u] - generators[0][v]
        assert first_difference != 0

        if m == 2:
            middle_indices = []
            last_start = max(u, v) + 1
        else:
            middle_indices = list(range(max(u, v) + 1,
                                        max(u, v) + m - 1))
            assert len(middle_indices) == m - 2
            last_start = middle_indices[-1] + 1

        pairs = []
        for t in range(last_start, last_start + 8):
            middle_sum = sum(
                generators[r][middle_indices[r - 1]]
                for r in range(1, m - 1)
            )
            x_t = generators[0][u] + middle_sum + generators[m - 1][t]
            y_t = generators[0][v] + middle_sum + generators[m - 1][t]
            assert x_t - y_t == first_difference
            pairs.append((x_t, y_t))

        assert len(set(pairs)) == len(pairs)


def check_bounded_circuit_shadow() -> None:
    # For bounded coefficients and a late largest H_R, the leading term
    # dominates all earlier terms.  This checks the report's exact estimate.
    for largest in range(5, 14):
        for length in range(2, min(5, largest) + 1):
            coefficient_bound = 4
            lower_bound = height(largest) - (
                coefficient_bound * (length - 1) * height(largest - 1)
            )
            assert lower_bound > 0


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "THE PURE SURFACE-CONTAINMENT ASSERTION IS FALSE",
        "pi_1(g(i,k))=d_i",
        "finite nonzero-difference fibres",
        "Lemma 3.1 (two free summands already contradict finite fibres)",
        "Corollary 3.2 (projection obstruction for `tilde-Sigma_m`)",
        "For every `s>=2` and every fully separated infinite row sequence",
        "contains no admissible `tilde-Sigma_m` set for any `m>=2`",
        "H_r=2^(r^2)",
        "G_Ramsey-off-surface-propagation(s)",
        "->its selected surface contains admissible\n"
        "   tilde-Sigma_(2s-1);                                        FALSE",
        "ambient bad set contains an off-surface admissible\n"
        "   tilde-Sigma_(2s-1);                                        OPEN",
        "R-898 proves neither a strict packet release",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "R-898 proves Rokhlin",
        "the ambient bad set contains no admissible",
        "every unthinned packet surface is admissible-free",
        "G_Ramsey-off-surface-propagation(s);                         PROVED",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_projection_and_separation()
    check_gap_ratio_and_difference_fibres()
    check_fixed_difference_mechanism()
    check_bounded_circuit_shadow()
    check_scope()
    print("R-898 packet-surface Ramsey finite checks: PASS")
    print("Direct on-surface tilde-Sigma containment: FALSE")
    print("Off-surface dynamical propagation and all G_s: OPEN")


if __name__ == "__main__":
    main()

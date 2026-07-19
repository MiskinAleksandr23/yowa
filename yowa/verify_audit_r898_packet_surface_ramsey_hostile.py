#!/usr/bin/env python3
"""Independent finite checks for the R-901 hostile audit of R-898.

The checker pins and validates the frozen R-898/R-888/R-892 manifests and
independently checks the exact rooted projection, signed ratio-three shadows,
finite difference fibres, ordered-index fixed-difference algebra for every
tested rank, arbitrary-vector projection, subsequence stability, and the
explicit H_r=2^(r^2) row/circuit formulas.

Finite checks do not replace the report's universal proofs.  This checker
cannot realize a strict bad packet tail, prove off-surface propagation, prove
any G_s, or solve Rokhlin's problem.
"""

from __future__ import annotations

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r898_packet_surface_ramsey_hostile.md"

PINNED = {
    "packet_surface_ramsey_attack_r898.sha256":
        "480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb",
    "ramsey_almost_mixing_packet_attack_r888.sha256":
        "abc3f28515a50096bcb418d7154399bb9d389b6591221d2e9355e7f0f7314e71",
    "audit_ramsey_almost_mixing_packet_r892.sha256":
        "e87a50cab10718d6c9c885d0875bfd1d5e56d82cdc663aaece63c1e118bbdba0",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def validate_manifest(path: Path) -> None:
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        expected, name = line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, (path.name, name)


def check_provenance() -> None:
    for name, expected in PINNED.items():
        path = ROOT / name
        assert digest(path) == expected, (name, digest(path), expected)
        validate_manifest(path)


def height(r: int) -> int:
    assert r >= 1
    return 2 ** (r * r)


def row(s: int, j: int) -> tuple[int, ...]:
    return tuple(height(s * (j - 1) + a) for a in range(1, s + 1))


def rooted(left: tuple[int, ...], right: tuple[int, ...]) -> tuple[int, ...]:
    root = left[0]
    return tuple(x - root for x in left[1:]) + tuple(x - root for x in right)


def check_exact_projection() -> None:
    for s in range(2, 8):
        rows = [row(s, j) for j in range(1, 8)]
        projection = set()
        expected = set()
        for i in range(len(rows)):
            expected.add(rows[i][1] - rows[i][0])
            for k in range(i + 1, len(rows)):
                vector = rooted(rows[i], rows[k])
                assert len(vector) == 2 * s - 1
                assert vector[0] == rows[i][1] - rows[i][0]
                projection.add(vector[0])
        # The last finite row has no right partner in this finite shadow.
        assert projection == expected - {rows[-1][1] - rows[-1][0]}

        selected = (0, 2, 4, 6)
        selected_projection = {
            rooted(rows[i], rows[k])[0]
            for pos, i in enumerate(selected)
            for k in selected[pos + 1:]
        }
        selected_expected = {
            rows[i][1] - rows[i][0] for i in selected[:-1]
        }
        assert selected_projection == selected_expected


def greedy_same_sign_ratio_three(values, sign: int) -> tuple[int, ...]:
    assert sign in (-1, 1)
    chosen = []
    for value in values:
        if sign * value <= 0:
            continue
        if not chosen or abs(value) > 3 * abs(chosen[-1]):
            chosen.append(value)
    return tuple(chosen)


def check_signed_thinning_and_duplicates() -> None:
    positive_shadow = (
        0, 5, 5, -8, 9, -90, 20, 20, 400, -9_000, 20_000,
        -2_000_000, 2_000_000,
    )
    positive = greedy_same_sign_ratio_three(positive_shadow, +1)
    assert len(positive) >= 5
    assert all(x > 0 for x in positive)
    assert all(positive[j + 1] > 3 * positive[j]
               for j in range(len(positive) - 1))

    negative_shadow = tuple(-x for x in positive_shadow)
    negative = greedy_same_sign_ratio_three(negative_shadow, -1)
    assert negative == tuple(-x for x in positive)
    assert all(abs(negative[j + 1]) > 3 * abs(negative[j])
               for j in range(len(negative) - 1))


def check_difference_fibres() -> None:
    for values in (
        tuple(5 * 4 ** r + r for r in range(10)),
        tuple(row(3, j)[1] - row(3, j)[0] for j in range(1, 9)),
    ):
        assert all(values[j + 1] > 3 * values[j]
                   for j in range(len(values) - 1))
        fibres = Counter(x - y for x in values for y in values if x != y)
        assert fibres
        assert max(fibres.values()) == 1
        for c, multiplicity in fibres.items():
            assert c != 0 and multiplicity < float("inf")


def generator(r: int, k: int) -> int:
    # Mixed signs by summand position; absolute value grows quadratically.
    sign = -1 if r % 2 else 1
    return sign * ((r + 3) * (k + 2) ** 2 + (5 * r + 1) * (k + 2))


def check_ordered_index_mechanism() -> None:
    for m in range(2, 10):
        u, v = 1, 4
        c = generator(0, u) - generator(0, v)
        assert c != 0

        if m == 2:
            middle_indices = ()
            last_start = max(u, v) + 1
        else:
            middle_indices = tuple(range(max(u, v) + 1,
                                         max(u, v) + m - 1))
            assert len(middle_indices) == m - 2
            last_start = middle_indices[-1] + 1

        pairs = []
        for t in range(last_start, last_start + 12):
            assert u < (middle_indices[0] if middle_indices else t)
            assert v < (middle_indices[0] if middle_indices else t)
            if middle_indices:
                assert tuple(sorted(middle_indices)) == middle_indices
                assert middle_indices[-1] < t
            middle = sum(
                generator(r, middle_indices[r - 1])
                for r in range(1, m - 1)
            )
            x = generator(0, u) + middle + generator(m - 1, t)
            y = generator(0, v) + middle + generator(m - 1, t)
            assert x - y == c
            pairs.append((x, y))
        assert len(set(pairs)) == len(pairs)
        assert len({x for x, _ in pairs}) == len(pairs)


def vector_generator(r: int, k: int, dimension: int) -> tuple[int, ...]:
    # Each coordinate escapes; coordinate differences have a nonzero
    # quadratic leading coefficient and hence escape as well.
    return tuple(
        (t + 1) * (k + 3) ** 2 + (r + 2) * (t + 2) * (k + 3)
        for t in range(dimension)
    )


def check_arbitrary_vector_projection() -> None:
    for dimension in (3, 5, 7):
        for m in (2, 3, 5):
            for indices in combinations(range(2, 9), m):
                vector_sum = tuple(
                    sum(vector_generator(r, indices[r], dimension)[t]
                        for r in range(m))
                    for t in range(dimension)
                )
                scalar_sum = sum(
                    vector_generator(r, indices[r], dimension)[0]
                    for r in range(m)
                )
                assert vector_sum[0] == scalar_sum

        for r in range(3):
            for t, u in combinations(range(dimension), 2):
                differences = [
                    vector_generator(r, k, dimension)[t]
                    - vector_generator(r, k, dimension)[u]
                    for k in range(10, 20)
                ]
                assert len(set(differences)) == len(differences)
                assert min(abs(x) for x in differences) > 0


def check_subsequence_tail_stability() -> None:
    theta = 0.37
    selected = (3, 8, 21, 55, 144, 377)

    def coefficient(i: int, k: int) -> float:
        assert i < k
        return theta + 1.0 / (i + 1)

    errors = [
        max(abs(coefficient(selected[r], selected[t]) - theta)
            for t in range(r + 1, len(selected)))
        for r in range(len(selected) - 1)
    ]
    assert all(errors[j + 1] < errors[j]
               for j in range(len(errors) - 1))
    assert errors[-1] < errors[0]


def check_explicit_rows_and_circuits() -> None:
    minimum_separations = []
    for first_row in range(1, 5):
        physical = [
            value
            for j in range(first_row, first_row + 4)
            for value in row(4, j)
        ]
        assert physical == sorted(physical)
        assert len(physical) == len(set(physical))
        minimum_separations.append(min(
            abs(x - y) for x, y in combinations(physical, 2)
        ))
    assert all(minimum_separations[j + 1] > minimum_separations[j]
               for j in range(len(minimum_separations) - 1))

    for s in range(2, 8):
        gaps = [row(s, j)[1] - row(s, j)[0] for j in range(1, 7)]
        assert all(gap > 0 for gap in gaps)
        assert all(gaps[j + 1] > 3 * gaps[j]
                   for j in range(len(gaps) - 1))

    labels = range(5, 10)
    coefficient_bound = 2
    for length in range(1, 5):
        for chosen_labels in combinations(labels, length):
            largest = chosen_labels[-1]
            lower_bound = height(largest) - (
                coefficient_bound * (length - 1) * height(largest - 1)
            )
            for coefficients in product(
                    (-coefficient_bound, -1, 1, coefficient_bound),
                    repeat=length):
                value = sum(c * height(r)
                            for c, r in zip(coefficients, chosen_labels))
                assert value != 0
                assert abs(value) >= lower_bound


def check_scope_text() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS / THE PROJECTION LEMMA IS QUANTIFIER-CORRECT",
        "No repair to the frozen R-898 files is required.",
        "480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb",
        "signed sense",
        "early values repeat",
        "For `m=2`",
        "For `m>2`",
        "admissible vector `tilde-Sigma_m`",
        "if no strict tail exists, the literal material\n"
        "implication with that premise is vacuous",
        "full signed physical\nseparation",
        "G_Ramsey-off-surface-propagation(s)",
        "pure on-surface Ramsey extraction from packet geometry;          FALSE",
        "ambient off-surface propagation from strict packet badness;      OPEN",
        "R-898 -> any strict gate G_s or universal multiple mixing;       NOT DERIVED",
        "The frozen R-898 conclusion is accepted without repair.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "R-898 proves G_s",
        "R-898 solves Rokhlin",
        "Bad_epsilon is admissible-free;                                  PROVED",
        "G_Ramsey-off-surface-propagation(s);                              PROVED",
        "strict bad tail constructed;                                      PROVED",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_exact_projection()
    check_signed_thinning_and_duplicates()
    check_difference_fibres()
    check_ordered_index_mechanism()
    check_arbitrary_vector_projection()
    check_subsequence_tail_stability()
    check_explicit_rows_and_circuits()
    check_scope_text()
    print("R-901 hostile audit finite checks: PASS")
    print("Frozen R-898 repair status: NONE")
    print("Direct on-surface extraction: FALSE")
    print("Ambient off-surface propagation and every G_s: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent finite audit for the corrected R-758 mark-extension memo."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r758_mark_extension.md"


def sgn(value: int) -> int:
    assert value != 0
    return 1 if value > 0 else -1


def phi(matrix: list[list[Fraction]]) -> Fraction:
    n = len(matrix)
    flat = sum(sum(row) for row in matrix) / n
    diagonal = sum(matrix[i][i] for i in range(n)) / n
    return flat - diagonal


def check_majority_operators(n: int, rho: Fraction) -> None:
    """Enumerate the exact-anchor, coarsened, and residual Grams."""
    assert n % 2 == 1
    anchors = list(product((-1, 1), repeat=n))
    mass = Fraction(1, len(anchors))
    labels = {x: sgn(sum(x)) for x in anchors}

    conditional_means: dict[tuple[int, int], Fraction] = {}
    for label in (-1, 1):
        atom = [x for x in anchors if labels[x] == label]
        assert len(atom) * 2 == len(anchors)
        for w in range(n):
            conditional_means[(label, w)] = sum(Fraction(x[w], len(atom)) for x in atom)

    beta = conditional_means[(1, 0)]
    assert all(conditional_means[(1, w)] == beta for w in range(n))
    assert all(conditional_means[(-1, w)] == -beta for w in range(n))

    exact = [
        [rho * rho * sum(mass * x[u] * x[v] for x in anchors) for v in range(n)]
        for u in range(n)
    ]
    coarse = [
        [
            rho
            * rho
            * sum(
                Fraction(1, 2)
                * conditional_means[(label, u)]
                * conditional_means[(label, v)]
                for label in (-1, 1)
            )
            for v in range(n)
        ]
        for u in range(n)
    ]
    residual = [[exact[u][v] - coarse[u][v] for v in range(n)] for u in range(n)]

    assert all(exact[u][v] == rho * rho * Fraction(u == v) for u in range(n) for v in range(n))
    assert all(coarse[u][v] == rho * rho * beta * beta for u in range(n) for v in range(n))
    assert phi(exact) == 0
    assert phi(coarse) > 0
    assert phi(residual) == -phi(coarse)


def check_posterior_absorption_exactly() -> None:
    """Check the real finite version of (1.4), (1.5), and (1.14)."""
    px = (Fraction(1, 5), Fraction(3, 10), Fraction(1, 2))
    labels = (0, 0, 1)
    # P(Y=1|X=x)
    py1_x = (Fraction(1, 6), Fraction(2, 3), Fraction(3, 4))
    f = (Fraction(-2), Fraction(3))
    g = (Fraction(5), Fraction(-1))

    masses = tuple(sum(px[x] for x in range(3) if labels[x] == a) for a in range(2))

    def k(values: tuple[Fraction, Fraction], x: int) -> Fraction:
        return (1 - py1_x[x]) * values[0] + py1_x[x] * values[1]

    kf = tuple(k(f, x) for x in range(3))
    kg = tuple(k(g, x) for x in range(3))
    pkg = tuple(
        sum(px[z] * kg[z] for z in range(3) if labels[z] == labels[x])
        / masses[labels[x]]
        for x in range(3)
    )
    operator = sum(px[x] * kf[x] * pkg[x] for x in range(3))
    matching = sum(
        px[x0]
        * px[x1]
        * (1 / masses[labels[x0]] if labels[x0] == labels[x1] else 0)
        * kf[x0]
        * kg[x1]
        for x0 in range(3)
        for x1 in range(3)
    )
    assert operator == matching

    py = tuple(
        sum(px[x] * (py1_x[x] if y else 1 - py1_x[x]) for x in range(3))
        for y in range(2)
    )
    posterior = {}
    for a, y in product(range(2), repeat=2):
        joint = sum(
            px[x] * (py1_x[x] if y else 1 - py1_x[x])
            for x in range(3)
            if labels[x] == a
        )
        posterior[(a, y)] = joint / py[y]

    absorbed = Fraction(0)
    for a in range(2):
        left = sum(py[y] * posterior[(a, y)] * f[y] for y in range(2))
        right = sum(py[y] * posterior[(a, y)] * g[y] for y in range(2))
        absorbed += left * right / masses[a]
    assert absorbed == matching


def check_full_matching_finite_obstruction() -> None:
    """At q+1 arms the fixed zero matching value is impossible."""
    probability_vectors = (
        (Fraction(2, 5), Fraction(3, 5)),
        (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2)),
    )
    for probs in probability_vectors:
        q = len(probs)

        def w(a: int, b: int) -> Fraction:
            return Fraction(0) if a != b else 1 / probs[a]

        fixed_zero_states = []
        for labels in product(range(q), repeat=q + 1):
            pair_values = {
                w(labels[i], labels[j])
                for i in range(q + 1)
                for j in range(i + 1, q + 1)
            }
            if pair_values == {Fraction(0)}:
                fixed_zero_states.append(labels)
        assert not fixed_zero_states
        assert 1 - sum(p * p for p in probs) > 0

    # This guards the exact quantifier: for q=3, three arms can all differ,
    # so the uniform finite obstruction is q+1 rather than always three.
    probs3 = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
    labels3 = (0, 1, 2)
    assert all(
        (Fraction(0) if labels3[i] != labels3[j] else 1 / probs3[labels3[i]]) == 0
        for i in range(3)
        for j in range(i + 1, 3)
    )


def check_weighted_common_label_extension() -> None:
    """The changed coarsened law, unlike the iid law, extends exactly."""
    probs = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
    for n in range(2, 8):
        total = Fraction(0)
        for gamma, p in enumerate(probs):
            labels = (gamma,) * n
            pair_marks = {
                1 / p if labels[i] == labels[j] else Fraction(0)
                for i in range(n)
                for j in range(i + 1, n)
            }
            assert pair_marks == {1 / p}
            total += p
        assert total == 1


def check_text_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "Use throughout the Hilbert convention",
        "full matching fixed-mark obstruction",
        "every retained matching subkernel fails countably",
        "canonical abstract posterior localization",
        "independent two-anchor law",
        "G_anchor/G_chron",
        "convenient sufficient gate",
        "no necessity claim",
        "No multiple-mixing theorem",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "posterior localization closes G_match-plane",
        "G_match-plane is necessary",
        "the protected arms contain the deleted anchors",
        "R-758 proves multiple mixing",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    for n in (3, 5, 7):
        check_majority_operators(n, Fraction(2, 3))
    check_posterior_absorption_exactly()
    check_full_matching_finite_obstruction()
    check_weighted_common_label_extension()
    check_text_scope()
    print("independent R758 mark-extension audit: PASS")


if __name__ == "__main__":
    main()

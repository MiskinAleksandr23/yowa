#!/usr/bin/env python3
"""Finite checks and scope guards for r758_mark_extension.md."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import isclose
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r758_mark_extension.md"


def sign(x: int) -> int:
    assert x != 0
    return 1 if x > 0 else -1


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def phi(a):
    n = len(a)
    total = sum(sum(row) for row in a) / n
    diag = sum(a[i][i] for i in range(n)) / n
    return total - diag


def check_column_privacy(t: int, rho: Fraction) -> None:
    """Check (5.1)--(5.3) exactly for one word column."""
    for x in (-1, 1):
        law = {}
        for y in product((-1, 1), repeat=t):
            f = 1
            for value in y:
                f *= value
            law[y] = Fraction(1, 2**t) * (1 + rho * x * f)
        assert sum(law.values()) == 1
        mean_f = sum(law[y] * sign_product(y) for y in law)
        assert mean_f == rho * x

        # Every proper coordinate projection is uniform and independent of x.
        for mask in range(1 << t):
            indices = [i for i in range(t) if mask & (1 << i)]
            if len(indices) == t:
                continue
            marginal = {}
            for y, weight in law.items():
                key = tuple(y[i] for i in indices)
                marginal[key] = marginal.get(key, Fraction(0)) + weight
            expected = Fraction(1, 2 ** len(indices))
            assert all(weight == expected for weight in marginal.values())


def majority_data(n: int):
    assert n % 2 == 1
    states = list(product((-1, 1), repeat=n))
    mass = Fraction(1, 2**n)
    beta = []
    for w in range(n):
        value = sum(mass * x[w] * sign(sum(x)) for x in states)
        beta.append(value)
    assert len(set(beta)) == 1
    b = beta[0]
    c2 = n * b * b
    return states, b, c2


def check_exact_and_coarsened(n: int, rho: Fraction) -> None:
    states, beta, c2 = majority_data(n)

    exact = [[rho * rho * Fraction(i == j) for j in range(n)] for i in range(n)]
    coarse = [[rho * rho * beta * beta for _ in range(n)] for _ in range(n)]
    residual = [[exact[i][j] - coarse[i][j] for j in range(n)] for i in range(n)]

    assert phi(exact) == 0
    expected = rho * rho * c2 * Fraction(n - 1, n)
    assert phi(coarse) == expected
    assert phi(residual) == -expected

    # P_L is the orthogonal conditional expectation on the two majority atoms.
    # Its compression to the coordinate signs is beta^2 * 11^T.
    for i in range(n):
        for j in range(n):
            direct = Fraction(0)
            for x in states:
                lx = sign(sum(x))
                ex_i = beta * lx
                ex_j = beta * lx
                direct += Fraction(1, len(states)) * ex_i * ex_j
            assert direct == beta * beta
            assert coarse[i][j] == rho * rho * direct

    # Full binary matching density W=2*1_(L0=L1) integrates to one.
    integral_w = Fraction(0)
    for x0 in states:
        for x1 in states:
            w = 2 if sign(sum(x0)) == sign(sum(x1)) else 0
            integral_w += Fraction(w, len(states) ** 2)
    assert integral_w == 1


def check_fixed_mark_three_arm_obstruction() -> None:
    """For fair binary labels, W as one fixed mark already fails at n=3."""
    triples = list(product((-1, 1), repeat=3))
    for labels in triples:
        equalities = [labels[i] == labels[j] for i in range(3) for j in range(i + 1, 3)]
        # A single fixed W would require either every pair equal (W=2)
        # or every pair unequal (W=0).  The second alternative is impossible.
        assert not all(not value for value in equalities)


def check_n_replica_matching_density() -> None:
    probs = (Fraction(1, 4), Fraction(3, 4))
    for n in range(2, 7):
        total = Fraction(0)
        for labels in product(range(2), repeat=n):
            base = Fraction(1)
            for label in labels:
                base *= probs[label]
            weight = Fraction(0)
            if all(label == labels[0] for label in labels):
                p = probs[labels[0]]
                weight = p ** (1 - n)
            total += base * weight
        assert total == 1


def check_full_matching_fixed_mark_obstruction() -> None:
    """The full iid matching mark already fails at q+1 arms."""
    for probs in (
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2)),
        (Fraction(1, 10), Fraction(1, 5), Fraction(3, 10), Fraction(2, 5)),
    ):
        q = len(probs)

        def matching(a: int, b: int) -> Fraction:
            return Fraction(0) if a != b else 1 / probs[a]

        feasible_zero = []
        for labels in product(range(q), repeat=q + 1):
            values = {
                matching(labels[i], labels[j])
                for i in range(q + 1)
                for j in range(i + 1, q + 1)
            }
            if values == {Fraction(0)}:
                feasible_zero.append(labels)
        assert not feasible_zero
        assert 1 - sum(p * p for p in probs) > 0

    # Three distinct labels can support W=0 on three arms; q+1 is the
    # uniform finite obstruction, not an unjustified universal 3-arm claim.
    assert all(a != b for a, b in ((0, 1), (0, 2), (1, 2)))


def check_complex_orientation_and_posterior() -> None:
    """Check (1.4)--(1.5) and the posterior identity (1.14)."""
    px = (0.25, 0.25, 0.5)
    label = (0, 0, 1)
    py1_x = (0.2, 0.55, 0.8)
    f = (1 + 2j, -0.5 + 0.75j)
    g = (0.25 - 1.5j, 2 + 0.5j)

    def k_value(values, x):
        p1 = py1_x[x]
        return (1 - p1) * values[0] + p1 * values[1]

    kf = tuple(k_value(f, x) for x in range(3))
    kg = tuple(k_value(g, x) for x in range(3))
    masses = tuple(sum(px[x] for x in range(3) if label[x] == a) for a in range(2))
    pk_g = tuple(
        sum(px[z] * kg[z] for z in range(3) if label[z] == label[x])
        / masses[label[x]]
        for x in range(3)
    )
    operator = sum(px[x] * kf[x].conjugate() * pk_g[x] for x in range(3))
    matching = sum(
        px[x0]
        * px[x1]
        * (1 / masses[label[x0]] if label[x0] == label[x1] else 0)
        * kf[x0].conjugate()
        * kg[x1]
        for x0 in range(3)
        for x1 in range(3)
    )
    assert isclose(operator.real, matching.real, abs_tol=1e-12)
    assert isclose(operator.imag, matching.imag, abs_tol=1e-12)

    # Coarsened y-law, evaluated directly with conjugate(f)g.
    coarse = 0j
    for a in range(2):
        x_given = [px[x] / masses[a] if label[x] == a else 0 for x in range(3)]
        bar_p1 = sum(x_given[x] * py1_x[x] for x in range(3))
        for y0, y1 in product(range(2), repeat=2):
            wy0 = bar_p1 if y0 else 1 - bar_p1
            wy1 = bar_p1 if y1 else 1 - bar_p1
            coarse += masses[a] * wy0 * wy1 * f[y0].conjugate() * g[y1]
    assert isclose(operator.real, coarse.real, abs_tol=1e-12)
    assert isclose(operator.imag, coarse.imag, abs_tol=1e-12)

    # Posterior r_a(y)=P(L(X)=a|Y=y) on the independent two-anchor law.
    py = tuple(sum(px[x] * (py1_x[x] if y else 1 - py1_x[x]) for x in range(3)) for y in range(2))
    posterior = [[0.0 for _ in range(2)] for _ in range(2)]
    for a in range(2):
        for y in range(2):
            joint = sum(
                px[x] * (py1_x[x] if y else 1 - py1_x[x])
                for x in range(3)
                if label[x] == a
            )
            posterior[a][y] = joint / py[y]
    absorbed = 0j
    for a in range(2):
        left = sum(py[y] * posterior[a][y] * f[y] for y in range(2))
        right = sum(py[y] * posterior[a][y] * g[y] for y in range(2))
        absorbed += left.conjugate() * right / masses[a]
    assert isclose(matching.real, absorbed.real, abs_tol=1e-12)
    assert isclose(matching.imag, absorbed.imag, abs_tol=1e-12)


def check_text_guards() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = [
        "two-anchor matching kernel",
        "deleted anchors, not",
        "edge-marked array",
        "full matching fixed-mark obstruction",
        "posterior localization",
        "G_match-plane",
        "convenient sufficient gate",
        "compact invariant Rajchman",
        "implication stress, not a Rokhlin",
        "No proof or counterexample",
    ]
    for phrase in required:
        assert phrase in text, phrase
    forbidden = [
        "G_mark-ext is proved for the actual physical row",
        "the Rokhlin problem is solved",
        "separability closes G_PSD-identification",
        "G_match-plane is necessary",
    ]
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    for t in (2, 3, 4):
        check_column_privacy(t, Fraction(1, 2))
    for n in (3, 5, 7):
        check_exact_and_coarsened(n, Fraction(1, 2))
    check_fixed_mark_three_arm_obstruction()
    check_n_replica_matching_density()
    check_full_matching_fixed_mark_obstruction()
    check_complex_orientation_and_posterior()
    check_text_guards()
    print("r758 mark-extension checks: PASS")


if __name__ == "__main__":
    main()

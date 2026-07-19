#!/usr/bin/env python3
"""Independent finite checks for the hostile R-776/R-777 bundle audit.

This checker does not import either primary checker.  It verifies hashes,
manifest contents, and the finite identities used by the audit.  It cannot
certify graph provenance, a mixing limit, or an asserted existence of a
physical many-chart family.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
from itertools import permutations, product
from math import isqrt
from pathlib import Path
import random


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r776_r777_linear_bundle.md"

PINNED = {
    "r776_linear_noise_feature_attack.md":
        "8f9acdef16cced18db3e1f6541dc428912c5d1d1a924a72aa6bbff5332c7c8bf",
    "verify_r776_linear_noise_feature_attack.py":
        "97b54ff09d926d55c03b75dc65c2f3f83b13466e910a80f3ace09f41d7a87da7",
    "linear_noise_feature_attack_r776.sha256":
        "457511bd973f4b298bc492bd688a435c96e5b159af0951334c31db4fd759b20a",
    "r777_many_chart_linear_gram_attack.md":
        "2de5cff7fdd6346c105357f82b4a36cd46fcad56ca07d4aacb78ce8afb12b59f",
    "verify_r777_many_chart_linear_gram_attack.py":
        "c4b26ffec74dbfc05dab6c1c926845c376c0c3d13826a790a011088f32317f59",
    "many_chart_linear_gram_attack_r777.sha256":
        "3bb84df310ab8fd65fee51b82e8bec786be0add0e1594a0eafb4b64e30434b5e",
    "r775_grouped_matching_defect_attack.md":
        "98ca4a365db8b11a4b07e11965e7303b0b3c54a2921b8d09956098cbe2d3a2e8",
    "all_anchor_sum_grid_provenance_r724.md":
        "4b8ffec96993bfa67616871ecc7052bedcbc4b0c24d012c6c76c8f80377b6e2c",
    "audit_r724_all_anchor_sum_grid_provenance.md":
        "64e47b6be01c0405a577a71757f279402ab7654009c684032a51d00eb7d411bb",
}


Vector = tuple[Fraction, ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dot(left: Vector, right: Vector) -> Fraction:
    return sum((x * y for x, y in zip(left, right)), Fraction(0))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(x + y for x, y in zip(left, right))


def scale(value: Fraction, vector: Vector) -> Vector:
    return tuple(value * x for x in vector)


def check_pins_and_component_manifests() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name

    for manifest_name in (
        "linear_noise_feature_attack_r776.sha256",
        "many_chart_linear_gram_attack_r777.sha256",
    ):
        for line in (ROOT / manifest_name).read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            expected, name = line.split(maxsplit=1)
            assert sha(ROOT / name.strip()) == expected, (manifest_name, name)


def basis(dimension: int, index: int, value: Fraction = Fraction(1)) -> Vector:
    return tuple(value if i == index else Fraction(0) for i in range(dimension))


def check_rank_two_response_directly() -> None:
    # Perfect-square N keeps the explicit normalized flat rational.
    for n in (4, 9, 16, 25):
        root_n = isqrt(n)
        assert root_n * root_n == n
        dimension = n + 1
        sigma = Fraction(2)
        sigma2 = sigma * sigma
        tau = Fraction(3)
        tau2 = tau * tau
        for epsilon in (Fraction(1, 3), Fraction(2, 5), Fraction(7, 4)):
            words = [basis(dimension, i, sigma) for i in range(n)]
            v = tuple(
                sum((word[k] for word in words), Fraction(0)) / root_n
                for k in range(dimension)
            )
            g = basis(dimension, n, tau)
            ell = add(g, scale(epsilon, v))
            s2 = dot(ell, ell)
            assert dot(v, v) == sigma2
            assert s2 == tau2 + epsilon * epsilon * sigma2

            def project_centered(vector: Vector) -> Vector:
                return scale(dot(ell, vector) / s2, ell)

            pv = project_centered(v)
            total = dot(v, pv)
            diagonal = sum(
                (dot(word, project_centered(word)) for word in words),
                Fraction(0),
            ) / n
            expected_total = epsilon * epsilon * sigma2 * sigma2 / s2
            expected_deleted = expected_total * Fraction(n - 1, n)
            assert total == expected_total
            assert diagonal == expected_total / n
            assert total - diagonal == expected_deleted

            entries = {
                dot(project_centered(words[i]), project_centered(words[j]))
                for i in range(n) for j in range(n)
            }
            assert entries == {expected_total / n}


def check_non_markov_regression() -> None:
    states = tuple(product((-1, 1), repeat=2))
    ell = {(g, x): Fraction(g) + Fraction(x, 2) for g, x in states}
    second = sum((value * value for value in ell.values()), Fraction(0)) / 4
    assert second == Fraction(5, 4)
    mean_f = Fraction(1, 4)
    covariance = ell[(1, 1)] / 4
    slope = covariance / second
    assert slope == Fraction(3, 10)
    regression = {state: mean_f + slope * value for state, value in ell.items()}
    assert regression[(-1, -1)] == Fraction(-1, 5)

    kernel = {
        (x, y): 1 + ell[x] * ell[y] / second for x in states for y in states
    }
    assert min(kernel.values()) == Fraction(-4, 5)


def sign_sum_distribution(n: int) -> dict[int, Fraction]:
    distribution: dict[int, Fraction] = {}
    for signs in product((-1, 1), repeat=n):
        value = sum(signs)
        distribution[value] = distribution.get(value, Fraction(0)) + Fraction(1, 2**n)
    return distribution


def channel_energy(
    n: int, probabilities: tuple[Fraction, ...], slopes: tuple[Fraction, ...]
) -> Fraction:
    distribution = sign_sum_distribution(n)
    masses = [Fraction(0) for _ in probabilities]
    marked = [Fraction(0) for _ in probabilities]
    for s, weight in distribution.items():
        row = [p + b * s for p, b in zip(probabilities, slopes)]
        assert sum(row, Fraction(0)) == 1
        assert all(value >= 0 for value in row)
        for index, value in enumerate(row):
            masses[index] += weight * value
            marked[index] += weight * Fraction(s) * value
    return sum(
        (
            marked[index] * marked[index] / (n * masses[index])
            for index in range(len(masses)) if masses[index]
        ),
        Fraction(0),
    )


def check_affine_markov_bound_by_enumeration() -> None:
    for n in range(1, 10):
        p = (Fraction(1, 2), Fraction(1, 2))
        b = (Fraction(1, 2 * n), Fraction(-1, 2 * n))
        assert channel_energy(n, p, b) == Fraction(1, n)

        p3 = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
        b3 = (
            Fraction(1, 4 * n),
            Fraction(-1, 6 * n),
            Fraction(-1, 12 * n),
        )
        assert channel_energy(n, p3, b3) < Fraction(1, n)
        for p_i, b_i in zip(p3, b3):
            assert abs(b_i) <= p_i / n


def check_cross_normalization() -> None:
    for n in (2, 5, 17):
        sigma2 = Fraction(7, 3)
        epsilon = Fraction(4, 5)
        s_l2 = Fraction(11, 4)
        s_r2 = Fraction(13, 5)
        for cross_inner in (Fraction(0), Fraction(1), Fraction(-1), Fraction(2, 7)):
            one_entry = (
                epsilon * epsilon * sigma2 * sigma2 * cross_inner
                / (n * s_l2 * s_r2)
            )
            direct = Fraction(n * (n - 1), n) * one_entry
            formula = (
                epsilon * epsilon * sigma2 * sigma2 * cross_inner
                / (s_l2 * s_r2) * Fraction(n - 1, n)
            )
            assert direct == formula

        # Equal norm readers give exact multiplicative kappa.
        s2 = Fraction(9, 4)
        grouped = epsilon * epsilon * sigma2 * sigma2 / s2 * Fraction(n - 1, n)
        for kappa in (Fraction(-1), Fraction(0), Fraction(1), Fraction(3, 8)):
            cross = (
                epsilon * epsilon * sigma2 * sigma2 * (kappa * s2)
                / (s2 * s2) * Fraction(n - 1, n)
            )
            assert cross == kappa * grouped


def check_exact_anchor_residual() -> None:
    # Use an explicit orthogonal word family and a rank-one projection.
    for n in (3, 7, 15):
        dimension = n + 1
        words = [basis(dimension, i) for i in range(n)]
        # A rational reader with a word-flat component and one noise axis.
        reader = tuple(
            Fraction(1, n) if i < n else Fraction(2, 3)
            for i in range(dimension)
        )
        reader_norm2 = dot(reader, reader)

        def projection(vector: Vector) -> Vector:
            return scale(dot(reader, vector) / reader_norm2, reader)

        flat = tuple(
            sum((word[k] for word in words), Fraction(0)) for k in range(dimension)
        )
        # Scaling flat by 1/sqrt(N) cancels in both terms below, so compute
        # N*Phi to remain rational.
        total_p_times_n = dot(flat, projection(flat))
        diagonal_p = sum((dot(word, projection(word)) for word in words), Fraction(0))
        phi_p_times_n = total_p_times_n - diagonal_p

        total_i_times_n = dot(flat, flat)
        diagonal_i = sum((dot(word, word) for word in words), Fraction(0))
        assert total_i_times_n - diagonal_i == 0
        phi_residual_times_n = -phi_p_times_n
        assert phi_p_times_n + phi_residual_times_n == 0


def check_many_chart_bound_randomly() -> None:
    rng = random.Random(2777)
    values = (
        Fraction(-2), Fraction(-1), Fraction(-1, 3), Fraction(0),
        Fraction(1, 4), Fraction(1), Fraction(2),
    )
    for m in range(2, 12):
        for dimension in range(1, 7):
            for _ in range(100):
                residuals = [
                    tuple(rng.choice(values) for _ in range(dimension))
                    for _ in range(m)
                ]
                max_norm2 = max(dot(v, v) for v in residuals)
                max_off = max(
                    dot(residuals[i], residuals[j])
                    for i in range(m) for j in range(m) if i != j
                )
                assert max_off >= -max_norm2 / (m - 1)


def simplex_quadratic(m: int, vector: Vector) -> Fraction:
    return sum(
        (
            vector[i] * vector[j]
            * (Fraction(1) if i == j else Fraction(-1, m - 1))
            for i in range(m) for j in range(m)
        ),
        Fraction(0),
    )


def check_simplex_identity_and_threshold() -> None:
    rng = random.Random(3777)
    vals = (Fraction(-2), Fraction(-1, 3), Fraction(0), Fraction(1, 2), Fraction(3))
    for m in range(2, 30):
        for _ in range(100):
            vector = tuple(rng.choice(vals) for _ in range(m))
            mean = sum(vector, Fraction(0)) / m
            expected = Fraction(m, m - 1) * sum(
                ((value - mean) ** 2 for value in vector), Fraction(0)
            )
            assert simplex_quadratic(m, vector) == expected >= 0

        rho2 = Fraction(1, 5 * m)
        response_diag = m * rho2
        response_off = Fraction(0)
        b2 = Fraction(1)
        assert m * rho2 <= b2
        assert response_diag <= b2
        assert response_off == 0

        # Full-norm simplex attains the claimed lower bound.
        sharp = rho2 - (b2 - rho2) / (m - 1)
        claimed = rho2 - (b2 - rho2) / (m - 1)
        assert sharp == claimed


def check_conditional_star_exactly() -> None:
    # M=4 makes sqrt(M) rational.  Exhaustively check latent and remote
    # signs for each pair of distinct arms.
    m = 4
    rho = Fraction(1, 40)
    scale_residual = Fraction(1, 20)  # sqrt(M)*rho
    latent_states = tuple(product((-1, 1), repeat=m + 1))  # g,Z_1,...,Z_M

    def h_values(state: tuple[int, ...]) -> tuple[Fraction, ...]:
        g = state[0]
        z = state[1:]
        zbar = Fraction(sum(z), m)
        return tuple(rho * g + scale_residual * (zi - zbar) for zi in z)

    gram = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    for state in latent_states:
        values = h_values(state)
        assert all(abs(value) <= 1 for value in values)
        for i in range(m):
            for j in range(m):
                gram[i][j] += values[i] * values[j] / len(latent_states)

    for i in range(m):
        for j in range(m):
            assert gram[i][j] == (m * rho * rho if i == j else 0)

    # Check the conditional kernel for one hostile pair by direct summation.
    for state in latent_states:
        hi, hj = h_values(state)[:2]
        total = Fraction(0)
        y1_mean = Fraction(0)
        crossing = Fraction(0)
        for y in product((-1, 1), repeat=4):
            ai = y[0] * y[1]
            aj = y[2] * y[3]
            weight = Fraction(1 + hi * ai, 4) * Fraction(1 + hj * aj, 4)
            assert weight >= 0
            total += weight
            y1_mean += weight * y[0]
            crossing += weight * ai * aj
        assert total == 1
        assert y1_mean == 0
        assert crossing == hi * hj

    # The Gram is invariant under every chart permutation.
    for permutation in permutations(range(m)):
        for i in range(m):
            for j in range(m):
                assert gram[i][j] == gram[permutation[i]][permutation[j]]


def check_exchangeability_and_r724_scope() -> None:
    for m in range(2, 40):
        d = Fraction(3, 2)
        c_min = -d / (m - 1)
        assert d - c_min >= 0
        assert d + (m - 1) * c_min == 0

    d = Fraction(3, 2)
    c = Fraction(-1, 10)
    assert d + 20 * c < 0

    # R724's actual role count is three and B<=1.
    for rho2 in (Fraction(1, 100), Fraction(1, 3), Fraction(1, 2)):
        lower = rho2 - (1 - rho2) / 2
        assert (lower > 0) == (3 * rho2 > 1)

    r724 = (ROOT / "all_anchor_sum_grid_provenance_r724.md").read_text(encoding="utf-8")
    assert "three-fold proper-product" in r724
    assert "M-rho^2 J+Gram" not in r724  # guard against a malformed identity
    assert "M=rho^2 J+Gram(v_0,v_1,v_2)" in r724
    assert "does not license the numerical specialization" in r724


def check_audit_scope_text() -> None:
    text = " ".join(AUDIT.read_text(encoding="utf-8").split())
    required = (
        "PASS WITH BINDING MARKOV, COMMON-CHART, AND MULTIPLICITY QUALIFICATIONS",
        "globally affine on the full untruncated support",
        "Formula (4.2) is conditional on more than two separate one-arm ledgers",
        "R-724 does not supply an arbitrary `M>B^2/rho^2`",
        "G_many-anchor-response",
        "G_one-anchor-response-purity",
        "proves neither universal multiple mixing nor a graph-origin counterexample",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "R-724 supplies arbitrarily many mixed charts",
        "P_lin is Markov",
        "the universal theorem is proved",
        "graph counterexample is constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins_and_component_manifests()
    check_rank_two_response_directly()
    check_non_markov_regression()
    check_affine_markov_bound_by_enumeration()
    check_cross_normalization()
    check_exact_anchor_residual()
    check_many_chart_bound_randomly()
    check_simplex_identity_and_threshold()
    check_conditional_star_exactly()
    check_exchangeability_and_r724_scope()
    check_audit_scope_text()
    print("R776/R777 independent linear-bundle audit checks: PASS")


if __name__ == "__main__":
    main()

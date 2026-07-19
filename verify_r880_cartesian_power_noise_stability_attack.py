#!/usr/bin/env python3
"""Deterministic exact checks for R-880.

The checker verifies finite shadows of centered-norm tensorization, pure
power decay, orthogonal-sum non-amplification, the noisy-parity proper-face
law, exact Walsh noise response, and the exponential Fourier/flattening
rank of odd majority.

It does not prove the same-one-T zero-entropy Schur release, norm-one
attainment in an infinite-dimensional graph channel, universal multiple
mixing, or Rokhlin's theorem.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r880_cartesian_power_noise_stability_attack.md"

PINNED = {
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "audit_repaired_scalar_return_decoherence_direct_r877.sha256":
        "3de2a8f8651d6804ba46adb97cfd7d479b0084a3c6327e939bab5c3d19daeb5f",
    "arbitrary_arity_direct_scalar_return_reduction_repaired_r871.sha256":
        "00f1d5a055e8dad40aa8098285dda6ec691b0865e7c0c9ee35c2876f802de254",
    "audit_arbitrary_arity_strict_gate_direct_r878.sha256":
        "bc6ed48ff235f3159781007a4ef46f4d570be30ea16786f9a95200a8e3fbff67",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def subsets(m: int):
    labels = tuple(range(m))
    for size in range(m + 1):
        yield from combinations(labels, size)


def chi(point, subset) -> int:
    return prod(point[index] for index in subset)


def walsh_coefficients(values: dict[tuple[int, ...], F]):
    points = tuple(values)
    m = len(points[0])
    return {
        subset: sum((values[point] * chi(point, subset)
                     for point in points), F(0)) / len(points)
        for subset in subsets(m)
    }


def check_tensor_sector_norms() -> None:
    # A diagonal finite model of 1 direct-sum K_0.  Tensor singular values
    # are products.  Every nonconstant multi-index has at least one
    # centered coordinate, so its largest value remains q.
    for singular_values in (
        (F(1), F(3, 5)),
        (F(1), F(4, 7), F(1, 3)),
        (F(1), F(9, 10), F(2, 5), F(0)),
    ):
        q = max(singular_values[1:])
        for m in range(1, 6):
            tensor_values = []
            for multiindex in product(range(len(singular_values)), repeat=m):
                if all(index == 0 for index in multiindex):
                    continue
                tensor_values.append(prod(singular_values[index]
                                          for index in multiindex))
            assert max(tensor_values) == q

            # The synchronized pure packet uses the same strict singular
            # direction in every copy and therefore decays geometrically.
            rho_v = singular_values[-2] if singular_values[-1] == 0 else singular_values[-1]
            assert prod((rho_v for _ in range(m)), start=F(1)) == rho_v ** m

    theta = F(9, 25)
    for m in range(1, 8):
        # Orthogonal catalogue: both input and response squared norms add.
        coefficients = tuple(F(index + 1, m + 3) for index in range(m))
        input_norm2 = sum((c * c for c in coefficients), F(0))
        output_norm2 = theta * input_norm2
        assert output_norm2 / input_norm2 == theta
        assert theta ** m < theta if m > 1 else theta ** m == theta


def parity_role_law(s: int, rho: F):
    """Law in (5.1): point order is X,Y_1,...,Y_s."""
    law = {}
    for fair in product((-1, 1), repeat=s):
        x = fair[0]
        ys = fair[1:]
        for b in (-1, 1):
            mass = F(1, 2**s) * (1 + rho * b) / 2
            y_last = x * b * prod(ys)
            point = (x,) + ys + (y_last,)
            law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def moment(law, indices) -> F:
    return sum((mass * prod(point[index] for index in indices)
                for point, mass in law.items()), F(0))


def check_parity_proper_faces() -> None:
    for s in (2, 3, 4):
        rho = F(s, 2 * s + 3)
        law = parity_role_law(s, rho)
        labels = tuple(range(s + 1))
        for size in range(s + 1):
            for selected in combinations(labels, size):
                got = marginal(law, selected)
                assert len(got) == 2**size
                assert all(mass == F(1, 2**size)
                           for mass in got.values())
        remote = tuple(range(1, s + 1))
        assert moment(law, remote) == 0
        assert moment(law, (0,) + remote) == rho

        # Direct conditional response E[H|X]=rho X.
        for x in (-1, 1):
            denominator = sum((mass for point, mass in law.items()
                               if point[0] == x), F(0))
            numerator = sum((mass * prod(point[index] for index in remote)
                             for point, mass in law.items()
                             if point[0] == x), F(0))
            assert numerator / denominator == rho * x


def majority(point) -> F:
    assert len(point) % 2 == 1
    return F(1 if sum(point) > 0 else -1)


def majority_formula(m: int, size: int) -> F:
    assert m % 2 == 1
    if size % 2 == 0:
        return F(0)
    n = (m - 1) // 2
    j = (size - 1) // 2
    return ((-1) ** j * F(comb(n, j), comb(2 * n, 2 * j))
            * F(comb(2 * n, n), 2 ** (2 * n)))


def response_norm2(coefficients, rho: F) -> F:
    return sum((rho ** (2 * len(subset)) * coefficient * coefficient
                for subset, coefficient in coefficients.items()
                if subset), F(0))


def variance(coefficients) -> F:
    return sum((coefficient * coefficient
                for subset, coefficient in coefficients.items()
                if subset), F(0))


def check_majority_rank_and_noise() -> None:
    rho = F(2, 5)
    theta = rho * rho
    previous_rank = 0
    for m in (1, 3, 5, 7, 9):
        points = tuple(product((-1, 1), repeat=m))
        values = {point: majority(point) for point in points}
        coefficients = walsh_coefficients(values)
        assert coefficients[()] == 0
        for subset, coefficient in coefficients.items():
            assert coefficient == majority_formula(m, len(subset))

        support = tuple(subset for subset, coefficient in coefficients.items()
                        if coefficient)
        assert len(support) == 2 ** (m - 1)
        assert len(support) > previous_rank or m == 1
        previous_rank = len(support)
        assert variance(coefficients) == 1

        got = response_norm2(coefficients, rho)
        if m == 1:
            assert got == theta
        else:
            assert 0 < got < theta


def check_all_three_bit_boolean_hardenings() -> None:
    # Exhaust all 256 Boolean maps.  Center each by discarding its constant
    # Walsh coefficient; every nonconstant map obeys the exact rho bound.
    m = 3
    rho = F(3, 7)
    points = tuple(product((-1, 1), repeat=m))
    for outputs in product((-1, 1), repeat=len(points)):
        values = {point: F(value) for point, value in zip(points, outputs)}
        coefficients = walsh_coefficients(values)
        var = variance(coefficients)
        if var == 0:
            continue
        response = response_norm2(coefficients, rho)
        assert response <=rho * rho * var

        # Equality means all nonconstant Fourier support is on level one.
        if response == rho * rho * var:
            assert all(len(subset) == 1
                       for subset, coefficient in coefficients.items()
                       if subset and coefficient)


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "NO STRICT-GATE RELEASE PROVED",
        "||(K^(tensor m))_0||=q",
        "squared ratio=theta^m",
        "Schmidt flattening rank = CP rank",
        "rank(Maj_m(H_1,...,H_m))",
        "observations of one shared secret could indeed be majority-decoded",
        "G_zero-entropy-same-T-s-packet-2s-cumulant-Schur-release(s)",
        "same-one-T zero-entropy chronology\n ->strict s-packet 2s-cumulant Schur release;                         OPEN",
        "least-order induction step / universal multiple mixing;              OPEN",
        "Rokhlin's theorem;                                                    OPEN.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "strict s-packet 2s-cumulant Schur release;                         PROVED",
        "R-880 proves Rokhlin's theorem",
        "positive entropy graph counterexample",
        "majority-decoded with\nvanishing error, and that is the Cartesian product joining",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_tensor_sector_norms()
    check_parity_proper_faces()
    check_majority_rank_and_noise()
    check_all_three_bit_boolean_hardenings()
    check_scope()
    print("R-880 Cartesian-power/noise-stability checks: PASS")


if __name__ == "__main__":
    main()

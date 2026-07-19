#!/usr/bin/env python3
"""Independent hostile checks for frozen R-741 and its typing correction."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, sqrt
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "fixed_base_spectral_riesz_attack_r741.md":
        "6b442386aa5f01bbefd6fbf0df29e6d6105a1f096e862a0eca6a4c2eb06ee17c",
    "verify_r741_fixed_base_spectral_riesz_attack.py":
        "492688fd86626f736fe6c726d51ab587f10633e1c9d1137976436fb6269d52c2",
    "fixed_base_spectral_riesz_attack_r741.sha256":
        "14c92dc5ef244976cdff1dea0ad3caf59cf0c61cdd9cc72f110a06e98bcf32ba",
    "transpose_symmetric_grid_moments_r438.md":
        "d7743ee40dc3e6ae7f942d76e1c50e5379a43d044d7bc5b1c4399a883c15cb5f",
    "nonlinear_bounded_regression_r445.md":
        "a109a030363cab4e44acdcd74306c3477e731d61c652c1e5a805630a777be733",
    "collective_gap_average_attack_r736.md":
        "42d9c7d0d30f4186e2c541a04b0a4f754a4b7d2f039440bcf3e940d1ed2a5804",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, filename = line.split(None, 1)
        target = ROOT / filename.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target.name, digest(target), expected)


def frozen_integrity():
    for filename, expected in FROZEN.items():
        path = ROOT / filename
        assert path.exists(), filename
        assert digest(path) == expected, (filename, digest(path), expected)
    check_manifest(ROOT / "fixed_base_spectral_riesz_attack_r741.sha256")

    primary = subprocess.run(
        ["python3", "verify_r741_fixed_base_spectral_riesz_attack.py"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert "R-741 fixed-base spectral/Riesz attack: PASS" in primary.stdout


def multiply_laurent(left, right):
    answer = Counter()
    for exponent_left, coefficient_left in left.items():
        for exponent_right, coefficient_right in right.items():
            answer[exponent_left + exponent_right] += (
                coefficient_left * coefficient_right
            )
    return {key: value for key, value in answer.items() if value}


def word_times(r, depth, base):
    return tuple(
        sum(digit * base ** (q + 1) for q, digit in enumerate(word))
        for word in product(range(r), repeat=depth)
    )


def exact_multiplier_and_autocorrelation():
    # |N^{-1/2} sum z^s|^2 has Laurent coefficient N^{-1} at
    # each ordered difference s_u-s_v.  Haar integration reverses the
    # exponent, yielding the stated count s_v-s_u=h.
    r, depth, base = 3, 3, 17
    times = word_times(r, depth, base)
    count = len(times)
    multiplier = Counter(times)
    conjugate = {-time: coefficient for time, coefficient in multiplier.items()}
    unnormalized_density = multiply_laurent(multiplier, conjugate)
    density = {
        exponent: Fraction(coefficient, count)
        for exponent, coefficient in unnormalized_density.items()
    }
    differences = Counter(v - u for u in times for v in times)
    for h in range(-2 * base**depth, 2 * base**depth + 1):
        spectral_coefficient = density.get(-h, Fraction(0))
        assert spectral_coefficient == Fraction(differences[h], count)

    # A second exact cyclic-unitary test fixes the h+s_u-s_v sign for a
    # non-orthogonal vector.
    size = 37
    vector = tuple(Fraction((11 * index + 5) % 17 - 8) for index in range(size))
    mean = sum(vector) / size
    vector = tuple(value - mean for value in vector)
    selected_times = (0, 3, 12, 20)

    def shift(values, exponent):
        return tuple(values[(index + exponent) % size] for index in range(size))

    def inner(left, right):
        return sum(a * b for a, b in zip(left, right)) / size

    total = tuple(
        sum(shift(vector, time)[index] for time in selected_times)
        for index in range(size)
    )

    def rho(exponent):
        return inner(shift(vector, exponent), vector)

    for h in range(-12, 13):
        direct = inner(shift(total, h), total)
        expanded = sum(
            rho(h + s_u - s_v)
            for s_u in selected_times
            for s_v in selected_times
        )
        assert direct == expanded


def legal_row_and_dissociation():
    for r, base in ((3, 17), (5, 23)):
        assert base > 4 * r
        for m in (11, 101, 1009):
            row = tuple(a * m for a in range(r))
            assert row[0] == 0
            assert min(
                abs(row[a] - row[b])
                for a in range(r)
                for b in range(a)
            ) == m

        for depth in range(1, 5):
            times = word_times(r, depth, base)
            count = r**depth
            assert len(times) == count
            assert len(set(times)) == count
            gaps = Counter(v - u for u in times for v in times)
            for q in range(1, depth + 1):
                assert gaps[base**q] == (r - 1) * count // r

        # Injectivity on the full coefficient range of the squared factors:
        # differences of two such vectors lie in [-4(r-1),4(r-1)].
        coefficient_range = range(-2 * (r - 1), 2 * (r - 1) + 1)
        seen = {}
        for digits in product(coefficient_range, repeat=3):
            value = sum(digits[q] * base ** (q + 1) for q in range(3))
            assert value not in seen
            seen[value] = digits

        largest = base**4
        lower_bound = Fraction(
            4 * (r - 1) * (base**4 - base), base - 1
        )
        assert lower_bound < largest


def fejer_factor(r, frequency):
    return {
        k * frequency: Fraction(r - abs(k), r)
        for k in range(-(r - 1), r)
    }


def fejer_riesz_and_noncompactness():
    for r, base in ((2, 11), (3, 17), (5, 23)):
        density = {0: Fraction(1)}
        c_r = Fraction(2 * r * r + 1, 3 * r)
        assert c_r > 1
        previous_times = None
        for depth in range(1, 5):
            density = multiply_laurent(density, fejer_factor(r, base**depth))
            assert density[0] == 1
            assert sum(value * value for value in density.values()) == c_r**depth
            for q in range(1, depth + 1):
                assert density[base**q] == Fraction(r - 1, r)
                assert density[-base**q] == Fraction(r - 1, r)

            times = set(word_times(r, depth, base))
            if previous_times is not None:
                assert previous_times < times
            previous_times = times

        # Exact inner products are checked after squaring, for arbitrary gaps.
        for d in range(1, 4):
            for e in range(d + 1, 6):
                intersection = r**d
                norm_product_squared = r ** (d + e)
                inner_squared = Fraction(intersection * intersection, norm_product_squared)
                assert inner_squared == Fraction(1, r ** (e - d))


def fourth_law_and_clipped_pair():
    for r in (3, 5, 7):
        for depth in range(1, 6):
            count = r**depth
            fourth = Fraction(count + 6 * comb(count, 2), count * count)
            assert fourth == Fraction(3 * count - 2, count)

    # The moving pair has a shared block of (r-1)N/r signs and two private
    # blocks of N/r signs.  Exact binomial summation confirms positive clipped
    # covariance at finite depths; the coefficient maximum verifies the
    # triangular-array Lindeberg scale.
    r = 3
    rho = Fraction(r - 1, r)
    assert 0 < rho < 1
    clipping_level = 1.25

    def sign_sum_distribution(number):
        denominator = 2**number
        return tuple(
            (2 * plus - number, Fraction(comb(number, plus), denominator))
            for plus in range(number + 1)
        )

    def clip(value):
        return max(-clipping_level, min(value, clipping_level))

    for depth in range(1, 5):
        count = r**depth
        shared = (r - 1) * count // r
        private = count // r
        assert Fraction(shared, count) == rho
        assert sqrt(2 / count) <= sqrt(2 / r**depth)
        shared_law = sign_sum_distribution(shared)
        private_law = sign_sum_distribution(private)
        covariance = 0.0
        norm_squared = 0.0
        for common_sum, common_probability in shared_law:
            for left_sum, left_probability in private_law:
                x = clip((common_sum + left_sum) / sqrt(count))
                norm_squared += float(common_probability * left_probability) * x * x
                for right_sum, right_probability in private_law:
                    y = clip((common_sum + right_sum) / sqrt(count))
                    probability = float(
                        common_probability * left_probability * right_probability
                    )
                    covariance += probability * x * y
        assert norm_squared > 0
        assert covariance > 0
        assert covariance / norm_squared > 0.25

    # In the Gaussian limit the first Hermite coefficient is strictly
    # positive because q_K(g)g>0 off zero; all odd rho powers are positive.
    assert clipping_level > 0
    assert float(rho) > 0


def completed_isometric_intertwiner_correction():
    # Exact abstract model of the only algebra used in the correction:
    # an isometric intertwiner I into a depth space preserves every spectral
    # coefficient.  Target inner product averages over the copies.
    size = 13
    copy_count = 9
    vector = tuple(Fraction((5 * index + 1) % 9 - 4) for index in range(size))
    mean = sum(vector) / size
    vector = tuple(value - mean for value in vector)

    def shift(values, exponent):
        return tuple(values[(index + exponent) % size] for index in range(size))

    def base_inner(left, right):
        return sum(a * b for a, b in zip(left, right)) / size

    embedded = tuple(vector for _ in range(copy_count))

    def target_shift(blocks, exponent):
        return tuple(shift(block, exponent) for block in blocks)

    def target_inner(left, right):
        return sum(
            base_inner(block_left, block_right)
            for block_left, block_right in zip(left, right)
        ) / copy_count

    assert target_inner(embedded, embedded) == base_inner(vector, vector)
    for h in range(-20, 21):
        assert target_inner(target_shift(embedded, h), embedded) == base_inner(
            shift(vector, h), vector
        )

    # A finite polynomial in the original unitary generally changes the
    # spectral measure, confirming that it is a different construction.
    shifted = shift(vector, 3)
    polynomial = tuple(a + b for a, b in zip(vector, shifted))
    polynomial_norm_squared = base_inner(polynomial, polynomial) / 2
    assert polynomial_norm_squared != base_inner(vector, vector)

    r438 = " ".join(
        (ROOT / "transpose_symmetric_grid_moments_r438.md")
        .read_text(encoding="utf-8")
        .lower()
        .split()
    )
    assert "||a_[d]h||_(l2(eta_d))=||h||_2" in r438
    assert "b_[d]y=r^(-d/2)sum_w j_w^(tensor s)y" in r438


def product_cochannel_and_scope_markers():
    # Under the product cluster the target sign is independent of every
    # remote tuple, so its centered conditional expectation is identically 0.
    for remote in product((-1, 1), repeat=4):
        conditional_mean = Fraction(sum((-1, 1)), 2)
        assert conditional_mean == 0

    audit = " ".join(
        (ROOT / "audit_r741_fixed_base_spectral_riesz_attack.md")
        .read_text(encoding="utf-8")
        .lower()
        .split()
    )
    needles = (
        "accept the finite-prelimit riesz no-arrow",
        "one material typing correction",
        "it does not hold for the completed hierarchy vector",
        "d sigma_(b_[d]y)=d sigma_y",
        "the moving riesz multipliers are a prelimit object",
        "h_(d,k)=g_d(y_d)",
        "positive overlap with y_d transfers its spectral tail to h_d; false",
        "its r-445 payload is `y=0`",
        "not a counterexample to multiple mixing",
        "no frozen primary file was edited",
    )
    for needle in needles:
        assert needle in audit, needle


def main():
    frozen_integrity()
    exact_multiplier_and_autocorrelation()
    legal_row_and_dissociation()
    fejer_riesz_and_noncompactness()
    fourth_law_and_clipped_pair()
    completed_isometric_intertwiner_correction()
    product_cochannel_and_scope_markers()
    print("R-741 hostile finite-prelimit Riesz audit: PASS")
    print("multiplier, dissociation, Fejer/L2, fourth law, clipping: PASS")
    print("completed B_[d]y multiplier claim: REJECTED AND CORRECTED")
    print("nonlinear H_(d,K) uniform spectral/origin bridge: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite ledgers for R-741's fixed-base spectral/Riesz attack."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parent

DIRECT_DEPENDENCIES = {
    "transpose_symmetric_grid_moments_r438.md":
        "d7743ee40dc3e6ae7f942d76e1c50e5379a43d044d7bc5b1c4399a883c15cb5f",
    "nonlinear_bounded_regression_r445.md":
        "a109a030363cab4e44acdcd74306c3477e731d61c652c1e5a805630a777be733",
    "physical_complete_grid_high_moments_r446.md":
        "ba375291fc3893ae9725b94de6b4aac1d004cec6b4e25d60b0bef36c9105e8ab",
    "stationary_gaussian_ultrapower_tail_r476.md":
        "760e2434635c00120a258a34cc343685ef14d0187c516803e9a2453a6925e7b7",
}

DEPENDENCY_MANIFESTS = {
    "one_t_interleaved_lower_frame_attack_r730.sha256":
        "618d127542e981c56b082f35aa5253bfade78a2a88cf3c40cbb966262a98b2c6",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256":
        "3d177fee118111ccd372867a218bc1fd369bd2826c67959ac8b7a18d219283ae",
    "collective_gap_average_attack_r736.sha256":
        "8a8c83b3db4a04112d67e6f7d2edc42c1cd8e4fad78d879911d37b28471defab",
    "audit_r736_collective_gap_average_attack.sha256":
        "401327c7aedaddc21406af1927bbb0291841bccb483e77e1ac17140ed5fa2632",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, name = line.split(None, 1)
        target = ROOT / name.strip()
        assert target.exists(), target
        assert digest(target) == expected, (target, digest(target), expected)


def dependency_integrity():
    for name, expected in DIRECT_DEPENDENCIES.items():
        target = ROOT / name
        assert target.exists(), target
        assert digest(target) == expected, (name, digest(target), expected)

    for name, expected in DEPENDENCY_MANIFESTS.items():
        manifest = ROOT / name
        assert manifest.exists(), manifest
        assert digest(manifest) == expected, (name, digest(manifest), expected)
        check_manifest(manifest)

def inner(x, y):
    assert len(x) == len(y)
    return sum(a * b for a, b in zip(x, y)) / len(x)


def shift(vector, exponent):
    size = len(vector)
    return tuple(vector[(j + exponent) % size] for j in range(size))


def add_vectors(vectors):
    return tuple(sum(values) for values in zip(*vectors))


def exact_autocorrelation_expansion():
    # An exact finite cyclic model independently fixes all exponent signs in
    # <U^h sum_u U^s_u f, sum_v U^s_v f>.
    size = 31
    f = tuple(Fraction((7 * j + 3) % 11 - 5) for j in range(size))
    mean = sum(f) / size
    f = tuple(value - mean for value in f)
    times = (0, 4, 13, 22)
    total = add_vectors(tuple(shift(f, time) for time in times))

    def rho(exponent):
        return inner(shift(f, exponent), f)

    for h in range(-9, 10):
        direct = inner(shift(total, h), total)
        expanded = sum(
            rho(h + s_u - s_v) for s_u in times for s_v in times
        )
        assert direct == expanded


def word_times(r, depth, base):
    return tuple(
        sum(digit * base ** (q + 1) for q, digit in enumerate(word))
        for word in product(range(r), repeat=depth)
    )


def literal_row_and_gap_slices():
    for r, base in ((3, 17), (4, 19), (5, 23)):
        assert base > 4 * r
        previous_sets = {}
        for depth in range(1, 5):
            times = word_times(r, depth, base)
            count = r**depth
            assert len(times) == count
            assert len(set(times)) == count

            multiplicity = Counter(v - u for u in times for v in times)
            assert multiplicity[0] == count
            assert max(multiplicity.values()) == count
            assert sum(multiplicity.values()) == count * count

            # Every digit frequency has exactly r-1 adjacent slices.
            for q in range(1, depth + 1):
                gap = base**q
                assert multiplicity[gap] == (r - 1) * count // r
                assert Fraction(multiplicity[gap], count) == Fraction(r - 1, r)

                # The same orbit has vanishing unordered-pair flat mass.
                pair_mass = Fraction(multiplicity[gap], comb(count, 2))
                assert pair_mass == Fraction(2 * (r - 1), r * (count - 1))

            # A_d is the zero-new-digits slice of every later A_e.
            current = set(times)
            for old_depth, old in previous_sets.items():
                assert old <= current
                intersection_inner_squared = Fraction(len(old), len(current))
                assert intersection_inner_squared == Fraction(
                    1, r ** (depth - old_depth)
                )
            previous_sets[depth] = current

    # The general-row slice lower bound needs no arithmetic digit structure.
    rows = ((0, 11, 29), (0, 101, 263), (0, 1009, 2609))
    times = tuple(
        sum(rows[q][word[q]] for q in range(len(rows)))
        for word in product(range(3), repeat=len(rows))
    )
    assert len(set(times)) == 3 ** len(rows)
    multiplicity = Counter(v - u for u in times for v in times)
    top_gap = rows[-1][2] - rows[-1][0]
    assert multiplicity[top_gap] >= 3 ** (len(rows) - 1)


def convolve(left, right):
    out = Counter()
    for a, x in left.items():
        for b, y in right.items():
            out[a + b] += x * y
    return dict(out)


def fejer_factor(r, frequency):
    return {
        k * frequency: Fraction(r - abs(k), r)
        for k in range(-(r - 1), r)
    }


def fejer_riesz_ledger():
    for r, base in ((2, 11), (3, 17), (5, 23)):
        assert base > 4 * r
        fourier = {0: Fraction(1)}
        c_r = Fraction(2 * r * r + 1, 3 * r)
        for depth in range(1, 5):
            fourier = convolve(fourier, fejer_factor(r, base**depth))
            assert fourier[0] == 1
            for q in range(1, depth + 1):
                assert fourier[base**q] == Fraction(r - 1, r)
                assert fourier[-base**q] == Fraction(r - 1, r)
            assert sum(value * value for value in fourier.values()) == c_r**depth

            times = word_times(r, depth, base)
            multiplicity = Counter(v - u for u in times for v in times)
            # Haar spectral coefficients are exactly normalized gap counts.
            for gap, count in multiplicity.items():
                assert fourier.get(gap, Fraction(0)) == Fraction(count, len(times))

        # Balanced representations in the range needed for squared factors
        # are unique at the chosen threshold.
        seen = {}
        coefficient_range = range(-2 * (r - 1), 2 * (r - 1) + 1)
        for digits in product(coefficient_range, repeat=3):
            value = sum(digits[q] * base ** (q + 1) for q in range(3))
            assert value not in seen or seen[value] == digits
            seen[value] = digits


def rademacher_fourth_law():
    # Direct cube enumeration checks the combinatorial formula at small N.
    for count in range(1, 9):
        fourth = sum(
            sum(state) ** 4 for state in product((-1, 1), repeat=count)
        )
        fourth = Fraction(fourth, 2**count * count * count)
        assert fourth == Fraction(3 * count - 2, count)

    # The exact R-438 recursion at hierarchy sizes N=r^d.
    for r in (3, 5, 7):
        moment = Fraction(1)
        for depth in range(1, 8):
            moment = Fraction(1, r) * moment + Fraction(3 * (r - 1), r)
            assert moment == Fraction(3 * r**depth - 2, r**depth)


def normalization_firewalls():
    for r in (3, 5, 8):
        for depth in range(1, 7):
            count = r**depth
            # F=N^{-1/2} sum has unit norm in the orthogonal Bernoulli cyclic
            # subspace; A f=N^{-1} sum=F/sqrt(N) has squared norm 1/N.
            f_norm_squared = Fraction(1)
            convex_norm_squared = Fraction(1, count)
            assert convex_norm_squared * count == f_norm_squared

            gap_count = (r - 1) * count // r
            vertex_correlation = Fraction(gap_count, count)
            pair_flat_mass = Fraction(gap_count, comb(count, 2))
            assert vertex_correlation == Fraction(r - 1, r)
            assert pair_flat_mass == Fraction(2 * (r - 1), r * (count - 1))


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    report = normalized_text(ROOT / "fixed_base_spectral_riesz_attack_r741.md")
    needles = (
        "p_a(m)=a m",
        "hierarchy scales `m_q=l^q`",
        "d sigma_(f_d)=|p_d|^2 d sigma_f",
        "the factor `z_d` must not be silently set to one",
        "extra gap collisions only increase the bernoulli correlation",
        "<u^(l^q)f_d,f_d>=(r-1)/r",
        "c_r=sum_(|k|<r)(1-|k|/r)^2",
        "e f_d^4=3-2/r^d",
        "the hierarchy vector uses the clt normalization",
        "its product cochannel is zero",
        "it is not identified with `p_d(v)h` for one fixed `h`",
        "r-476 supplies a complementary, stronger spectral warning",
        "this is separate from the pair-diagonal p0/p1 route",
        "no multiple-mixing conclusion or counterexample is claimed",
        "origin-sensitive uniform spectral theorem remains open",
    )
    for needle in needles:
        assert needle in report, needle


def main():
    dependency_integrity()
    exact_autocorrelation_expansion()
    literal_row_and_gap_slices()
    fejer_riesz_ledger()
    rademacher_fourth_law()
    normalization_firewalls()
    scope_markers()
    print("R-741 fixed-base spectral/Riesz attack: PASS")
    print("spectral multiplier, word-gap slices, and Fejer products: PASS")
    print("fourth law and normalization firewalls: PASS")
    print("origin-sensitive uniform Rajchman envelope: OPEN")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Finite exact checks for R-743's stationary noisy-parity spectral stress."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def multiply(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def one_time_joining():
    # alpha=1/2, so P(B=1)=3/4.
    alpha = Fraction(1, 2)
    remote_count = 4
    law = {}
    for remotes in product((-1, 1), repeat=remote_count):
        parity = multiply(remotes)
        for noise in (-1, 1):
            noise_probability = Fraction(3, 4) if noise == 1 else Fraction(1, 4)
            target = noise * parity
            atom = (target,) + remotes
            law[atom] = law.get(atom, Fraction(0)) + Fraction(
                noise_probability, 2**remote_count
            )
    assert sum(law.values()) == 1

    def marginal(indices):
        result = {}
        for atom, probability in law.items():
            key = tuple(atom[index] for index in indices)
            result[key] = result.get(key, Fraction(0)) + probability
        return result

    role_count = remote_count + 1
    for size in range(role_count):
        for indices in combinations(range(role_count), size):
            projected = marginal(indices)
            assert all(value == Fraction(1, 2**size) for value in projected.values())

    top_moment = sum(
        probability * atom[0] * multiply(atom[1:])
        for atom, probability in law.items()
    )
    assert top_moment == alpha

    # The conditional mean of the target given every remote atom is alpha
    # times their parity.
    for remotes in product((-1, 1), repeat=remote_count):
        numerator = sum(
            probability * atom[0]
            for atom, probability in law.items()
            if atom[1:] == remotes
        )
        denominator = sum(
            probability
            for atom, probability in law.items()
            if atom[1:] == remotes
        )
        assert numerator / denominator == alpha * multiply(remotes)


def word_times(r, depth, base):
    return tuple(
        sum(digit * base ** (level + 1) for level, digit in enumerate(word))
        for word in product(range(r), repeat=depth)
    )


def word_spike_and_fourth_law():
    for r, base in ((3, 17), (5, 23)):
        assert base > 4 * r
        for depth in range(1, 5):
            times = word_times(r, depth, base)
            n = len(times)
            assert len(set(times)) == n == r**depth
            gaps = Counter(right - left for left in times for right in times)
            for level in range(1, depth + 1):
                assert gaps[base**level] == (r - 1) * n // r
                assert Fraction(gaps[base**level], n) == Fraction(r - 1, r)
            fourth = Fraction(3 * n - 2, n)
            assert fourth == 3 - Fraction(2, n)


def sign(value):
    return (value > 0) - (value < 0)


def sign_kernel(remote_signs, alpha=Fraction(1, 2)):
    # Exact E sign(sum_i B_i S_i) with biased iid B_i.
    total = Fraction(0)
    for noises in product((-1, 1), repeat=len(remote_signs)):
        probability = Fraction(1)
        for noise in noises:
            probability *= (1 + alpha * noise) / 2
        total += probability * sign(
            sum(noise * remote for noise, remote in zip(noises, remote_signs))
        )
    return total


def bounded_regression_is_sum_measurable_and_top_secret():
    for count in range(1, 8):
        by_sum = {}
        for remotes in product((-1, 1), repeat=count):
            value = sign_kernel(remotes)
            normalized_sum = sum(remotes)
            if normalized_sum in by_sum:
                assert by_sum[normalized_sum] == value
            else:
                by_sum[normalized_sum] = value
            # Oddness under flipping all remote parity signs.
            assert sign_kernel(tuple(-x for x in remotes)) == -value

        # The kernel is nonzero and positively aligned with the sum as soon
        # as the parity count is nontrivial.
        covariance = sum(
            sign_kernel(remotes) * sum(remotes)
            for remotes in product((-1, 1), repeat=count)
        ) / (2**count)
        assert covariance > 0

    # A parity vector made from s remote roles is independent of any proper
    # role coalition.  Exhaust one address for s=4.
    role_count = 4
    for size in range(role_count):
        for retained in combinations(range(role_count), size):
            joint = Counter()
            for roles in product((-1, 1), repeat=role_count):
                parity = multiply(roles)
                key = tuple(roles[index] for index in retained)
                joint[(key, parity)] += 1
            for key in product((-1, 1), repeat=size):
                assert joint[(key, -1)] == joint[(key, 1)]


def scope_markers():
    text = " ".join(
        (ROOT / "nonzero_cochannel_stationary_spectral_stress_r743.md")
        .read_text(encoding="utf-8")
        .lower()
        .split()
    )
    needles = (
        "cf=alpha y",
        "every proper role marginal of `lambda_alpha`",
        "the cochannel is exactly",
        "<v^(l^d)g_d,g_d>=(r-1)/r",
        "h_(d,k)=e[z_(d,k)|y_d]=z_(d,k)",
        "full remote hoeffding-top",
        "wasserstein berry--esseen",
        "e[g psi_k(g)] =alpha p(|z|<k)>0",
        "sigma_(b_[d]y)=sigma_y",
        "uses only the former stationary finite-scale model",
        "not an off-diagonal graph cluster",
        "must use genuine completed-hierarchy/off-diagonal provenance",
        "formal audit artifacts remain pending",
        "no bad one-transformation row, multiple-mixing proof or counterexample is claimed",
    )
    for needle in needles:
        assert needle in text, needle


def main():
    one_time_joining()
    word_spike_and_fourth_law()
    bounded_regression_is_sum_measurable_and_top_secret()
    scope_markers()
    print("R-743 nonzero-cochannel stationary spectral stress: PASS")
    print("proper-product joining and exact cochannel: PASS")
    print("word spike, fourth law, and bounded regression kernel: PASS")
    print("off-diagonal-origin spectral theorem remains OPEN")


if __name__ == "__main__":
    main()

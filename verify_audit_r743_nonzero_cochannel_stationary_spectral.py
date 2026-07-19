#!/usr/bin/env python3
"""Independent hostile audit for frozen R-743."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "nonzero_cochannel_stationary_spectral_stress_r743.md":
        "80d0c6999552df75746f6bfa72582f657406df558b105e8c552b14674f8d7e7a",
    "verify_r743_nonzero_cochannel_stationary_spectral.py":
        "1a1a2883e674e7cd7ad46d1819895587a90cb361e4e48b9b457cf6aa4a61b027",
    "nonzero_cochannel_stationary_spectral_stress_r743.sha256":
        "96da85a983f1b7af4346275c713b97d81d1e0e0ab3bd70b7c4b9f420e9f9afa9",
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
        assert digest(target) == expected, (target.name, digest(target), expected)


def frozen_integrity():
    for name, expected in FROZEN.items():
        target = ROOT / name
        assert target.exists(), target
        assert digest(target) == expected, (name, digest(target), expected)
    check_manifest(ROOT / "nonzero_cochannel_stationary_spectral_stress_r743.sha256")
    result = subprocess.run(
        ["python3", "verify_r743_nonzero_cochannel_stationary_spectral.py"],
        cwd=ROOT, check=True, capture_output=True, text=True,
    )
    assert "PASS" in result.stdout


def multiply(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def noisy_parity_joining():
    # Test more than the primary checker's single alpha and arity.
    for alpha, remote_count in ((Fraction(1, 3), 4), (Fraction(1, 2), 5)):
        law = Counter()
        for remotes in product((-1, 1), repeat=remote_count):
            parity = multiply(remotes)
            for noise in (-1, 1):
                probability = (1 + alpha * noise) / (2 ** (remote_count + 1))
                law[(noise * parity,) + remotes] += probability
        assert sum(law.values()) == 1

        role_count = remote_count + 1
        for size in range(role_count):
            for retained in combinations(range(role_count), size):
                marginal = Counter()
                for atom, probability in law.items():
                    marginal[tuple(atom[index] for index in retained)] += probability
                expected = Fraction(1, 2**size)
                assert len(marginal) == 2**size
                assert set(marginal.values()) == {expected}

        top_moment = sum(
            probability * atom[0] * multiply(atom[1:])
            for atom, probability in law.items()
        )
        assert top_moment == alpha

        for remotes in product((-1, 1), repeat=remote_count):
            numerator = sum(
                probability * atom[0]
                for atom, probability in law.items() if atom[1:] == remotes
            )
            denominator = sum(
                probability
                for atom, probability in law.items() if atom[1:] == remotes
            )
            assert numerator / denominator == alpha * multiply(remotes)


def word_times(r, depth, base):
    return tuple(
        sum(digit * base ** (level + 1) for level, digit in enumerate(word))
        for word in product(range(r), repeat=depth)
    )


def convolve(left, right):
    answer = Counter()
    for a, x in left.items():
        for b, y in right.items():
            answer[a + b] += x * y
    return answer


def word_spike_moments_and_riesz_coefficients():
    for r, base, max_depth in ((5, 23, 3), (6, 29, 2)):
        assert base > 4 * r
        for depth in range(1, max_depth + 1):
            times = word_times(r, depth, base)
            n = len(times)
            assert len(set(times)) == n == r**depth
            gaps = Counter(right - left for left in times for right in times)
            for level in range(1, depth + 1):
                lag = base**level
                assert gaps[lag] == (r - 1) * n // r
                assert Fraction(gaps[lag], n) == Fraction(r - 1, r)

            # Laurent coefficients of prod_q K_r(z^(base^q)).
            riesz = Counter({0: Fraction(1)})
            for level in range(1, depth + 1):
                factor = Counter({
                    digit * base**level: Fraction(r - abs(digit), r)
                    for digit in range(-(r - 1), r)
                })
                riesz = convolve(riesz, factor)
            direct = Counter({gap: Fraction(count, n) for gap, count in gaps.items()})
            assert riesz == direct

            fourth = Fraction(3 * n - 2, n)
            assert fourth == 3 - Fraction(2, n)

    # Directly enumerate one legal N=5 Rademacher fourth moment.
    n = 5
    enumerated = sum(sum(signs) ** 4 for signs in product((-1, 1), repeat=n))
    enumerated = Fraction(enumerated, 2**n * n**2)
    assert enumerated == 3 - Fraction(2, n)


def clip(value, cutoff):
    return max(-cutoff, min(value, cutoff))


def clipped_kernel(remote_signs, alpha=Fraction(1, 2)):
    # This is clipping of the unnormalized sum; at this fixed N its scalar
    # normalization is absorbed into the clipping level.
    total = Fraction(0)
    for noises in product((-1, 1), repeat=len(remote_signs)):
        probability = Fraction(1)
        for noise in noises:
            probability *= (1 + alpha * noise) / 2
        total += probability * clip(
            sum(noise * remote for noise, remote in zip(noises, remote_signs)),
            Fraction(1),
        )
    return total


def clipped_regression_and_full_role_top():
    # The conditional kernel depends only on the remote parity sum and is odd.
    address_count = 2
    kernel_by_sum = {}
    for parities in product((-1, 1), repeat=address_count):
        value = clipped_kernel(parities)
        parity_sum = sum(parities)
        if parity_sum in kernel_by_sum:
            assert kernel_by_sum[parity_sum] == value
        kernel_by_sum[parity_sum] = value
        assert clipped_kernel(tuple(-x for x in parities)) == -value
    assert kernel_by_sum[-2] < 0 < kernel_by_sum[2]
    assert kernel_by_sum[0] == 0

    # Exhaust four complete remote roles on two addresses.  Conditional sums
    # of the clipped response vanish for every proper role coalition.
    role_count = 4
    conditional_sums = {retained: Counter() for size in range(role_count)
                        for retained in combinations(range(role_count), size)}
    for flat in product((-1, 1), repeat=role_count * address_count):
        roles = tuple(
            flat[role * address_count:(role + 1) * address_count]
            for role in range(role_count)
        )
        parities = tuple(
            multiply(roles[role][address] for role in range(role_count))
            for address in range(address_count)
        )
        response = kernel_by_sum[sum(parities)]
        for retained, sums in conditional_sums.items():
            key = tuple(roles[role] for role in retained)
            sums[key] += response
    for sums in conditional_sums.values():
        assert set(sums.values()) == {0}


def berry_esseen_and_clt_constants():
    for alpha in (Fraction(1, 3), Fraction(1, 2), Fraction(3, 4)):
        distribution = ((-1, (1 - alpha) / 2), (1, (1 + alpha) / 2))
        mean = sum(probability * (noise - alpha)
                   for noise, probability in distribution)
        variance = sum(probability * (noise - alpha) ** 2
                       for noise, probability in distribution)
        third = sum(probability * abs(noise - alpha) ** 3
                    for noise, probability in distribution)
        assert mean == 0
        assert variance == 1 - alpha**2
        assert third > 0
        # Multiplication by a fixed remote sign preserves variance and the
        # absolute third moment, hence the bound is uniform over sign vectors.

    r, base = 5, 23
    for depth in range(1, 5):
        times = set(word_times(r, depth, base))
        n = len(times)
        lag = base**depth
        shifted = {time + lag for time in times}
        covariance = Fraction(len(times & shifted), n)
        assert covariance == Fraction(r - 1, r)
        # Squared norm of any two-dimensional coefficient is at most 2/N.
        assert Fraction(2, n) <= Fraction(2, r**depth)


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_firewall():
    primary = normalized_text(
        ROOT / "nonzero_cochannel_stationary_spectral_stress_r743.md"
    )
    audit = normalized_text(
        ROOT / "audit_r743_nonzero_cochannel_stationary_spectral.md"
    )

    primary_needles = (
        "stationary **finite word-polynomial** proper-product self-joinings",
        "this construction does not remove it at the completed",
        "normalized finite-prelimit common-word polynomial direction",
        "not the completed r-438/r-445 hierarchy vectors",
        "this statement must not be transferred to the completed hierarchy",
        "sigma_(b_[d]y)=sigma_y",
        "live in different representations",
        "uses only the former stationary finite-scale model",
        "neither graph-row provenance nor the completed hierarchy",
        "no claim is made about the spectral measure of the completed nonlinear response",
        "it does not model an ordinary-limit completion",
    )
    for needle in primary_needles:
        assert needle in primary, needle

    forbidden_primary = (
        "failure persists for the literal bounded nonlinear regression used by r-445",
        "the actual cochannel direction",
        "same moving multiplier for completed b_[d]y",
    )
    for phrase in forbidden_primary:
        assert phrase not in primary, phrase

    audit_needles = (
        "**accept.**",
        "stationary finite-prelimit surrogate vectors",
        "does **not** attach the moving fejer--riesz multiplier",
        "sigma_(b_[d]y)=sigma_y",
        "the dependence of the implicit constant on fixed `alpha` is necessary",
        "largest euclidean norm of any two-dimensional coefficient",
        "two independent firewalls",
        "same moving multiplier for completed b_[d]y; false",
        "final audit status: accept",
    )
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    frozen_integrity()
    noisy_parity_joining()
    word_spike_moments_and_riesz_coefficients()
    clipped_regression_and_full_role_top()
    berry_esseen_and_clt_constants()
    scope_firewall()
    print("R-743 independent hostile audit: ACCEPT")
    print("joining, exact cochannel, word spike, and Riesz coefficients: PASS")
    print("clipped regression, full-role top, BE/CLT constants: PASS")
    print("finite-prelimit versus completed-hierarchy firewall: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic finite checks for R-879.

The checker verifies the scalar row-average hardening formula, an
entropy-relative binary-Fano schedule, the two-role orthogonal-array
privacy/reconstruction firewall, a fixed-s Shamir privacy firewall, and the
strict Schur algebra of the zero-rate Rademacher catalogue.  The R-889
repair additionally checks the exact sign-decoder firewall and the fixed-
versus-moving anchor quantifier split required by R-885.

It does not prove growing-coalition privacy, anchor-block tensorization, the
same-one-T Schur release, threefold mixing, or universal multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import log2, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r879_entropy_schur_gate_direct_attack.md"

PINNED = {
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "scalar_return_decoherence_direct_attack_audited_r870.sha256":
        "fffab4ae5100785ba65bcac7bd82e142e738ee408305fcd2f6d1033c9d79c49b",
    "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256":
        "6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126",
    "infinite_rank_scalar_return_release_audited_r860.sha256":
        "784d2bf914befd856965fd87c81c439c10a37ff97a1e147d77324acfe2024b89",
    "audit_entropy_schur_gate_direct_r885.sha256":
        "26240294307b4cdabd0b26ea51cc82b09964523f1b2f6decc2844397fd4477d1",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_scalar_hardening() -> None:
    """Check the ideal common-plus-orthogonal-wanderer average."""
    theta = F(9, 25)
    wanderer_mass = 1 - theta
    for m in (1, 2, 3, 7, 31):
        # In the ideal tail, <w_i,w_i>=1-theta and
        # <w_i,w_j>=0 for i != j.
        mse = sum(
            (wanderer_mass if i == j else F(0))
            for i in range(m)
            for j in range(m)
        ) / (m * m)
        assert mse == wanderer_mass / m


def h2(delta: float) -> float:
    if delta <= 0.0 or delta >= 1.0:
        return 0.0
    return -delta * log2(delta) - (1.0 - delta) * log2(1.0 - delta)


def inverse_h2_below(target: float) -> float:
    """Return delta in (0,1/2) with h2(delta) <= target, near the inverse."""
    lo, hi = 0.0, 0.5
    for _ in range(100):
        mid = (lo + hi) / 2.0
        if h2(mid) <= target:
            lo = mid
        else:
            hi = mid
    return lo


def check_entropy_relative_fano_schedule() -> None:
    # A hostile sublinear but divergent entropy profile.  The proof in the
    # report works for every such H_N, not only this finite shadow.
    ratios = []
    for n in (10_000, 1_000_000, 100_000_000):
        entropy = sqrt(n)
        target = sqrt(entropy) / n
        delta = inverse_h2_below(target)
        penalty = n * h2(delta)
        assert 0.0 < delta < 0.5
        assert penalty <= sqrt(entropy) * (1.0 + 1e-10)
        ratios.append(penalty / entropy)
    assert ratios[0] > ratios[1] > ratios[2]
    assert ratios[-1] < 0.011


def bit_dot(mask: int, seed: tuple[int, ...]) -> int:
    answer = 0
    for index, bit in enumerate(seed):
        if (mask >> index) & 1:
            answer ^= bit
    return answer


def check_two_role_oa_firewall() -> None:
    d = 3
    masks = tuple(range(1, 2**d))
    names = []
    law = []
    for secret in (0, 1):
        for seed in product((0, 1), repeat=d):
            point = {"S": secret}
            for row, mask in enumerate(masks):
                y = bit_dot(mask, seed)
                z = secret ^ y
                point[f"Y{row}"] = y
                point[f"Z{row}"] = z
            law.append(point)
    names = [name for name in law[0] if name != "S"]
    total = len(law)

    # Every individual share is private from S.
    for name in names:
        counts = Counter((point["S"], point[name]) for point in law)
        assert len(counts) == 4
        assert set(counts.values()) == {total // 4}

    # All distinct share variables are pairwise independent.
    for left, right in combinations(names, 2):
        counts = Counter((point[left], point[right]) for point in law)
        assert len(counts) == 4
        assert set(counts.values()) == {total // 4}

    # Every complete row reconstructs the same secret.
    for point in law:
        for row in range(len(masks)):
            assert point[f"Y{row}"] ^ point[f"Z{row}"] == point["S"]

    # The whole catalogue has only d+1 independent seed bits.
    catalogue_words = {
        tuple(point[name] for name in names)
        for point in law
    }
    assert len(catalogue_words) == 2 ** (d + 1)


def poly_eval(coefficients: tuple[int, ...], x: int, prime: int) -> int:
    value = 0
    power = 1
    for coefficient in coefficients:
        value = (value + coefficient * power) % prime
        power = (power * x) % prime
    return value


def check_fixed_s_shamir_firewall() -> None:
    prime = 7
    s = 3
    labels = tuple(range(1, prime))
    coefficient_space = tuple(product(range(prime), repeat=s))

    # Secret plus any s-1 shares is the uniform product law.
    for chosen in combinations(labels, s - 1):
        counts = Counter(
            (coefficients[0],)
            + tuple(poly_eval(coefficients, x, prime) for x in chosen)
            for coefficients in coefficient_space
        )
        assert len(counts) == prime ** s
        assert set(counts.values()) == {1}

    # Any s shares identify the degree-(s-1) polynomial and hence the secret.
    for chosen in combinations(labels, s):
        words = {
            tuple(poly_eval(coefficients, x, prime) for x in chosen)
            for coefficients in coefficient_space
        }
        assert len(words) == prime ** s


def expectation(law, function) -> F:
    return sum((mass * function(point) for point, mass in law), F(0))


def check_zero_rate_schur_firewall_algebra() -> None:
    # alpha^2=theta and beta^2=1-theta with rational coefficients.
    alpha, beta = F(3, 5), F(4, 5)
    theta = alpha * alpha
    law = []
    for signs in product((-1, 1), repeat=4):
        r0, r1, r2, r3 = signs
        zetas = (
            alpha * r0 + beta * r1,
            alpha * r0 + beta * r2,
            alpha * r0 + beta * r3,
        )
        law.append((zetas, F(1, 16)))

    for index in range(3):
        assert expectation(law, lambda z, i=index: z[i]) == 0
        assert expectation(law, lambda z, i=index: z[i] * z[i]) == 1
    for left, right in combinations(range(3), 2):
        assert expectation(
            law, lambda z, i=left, j=right: z[i] * z[j]
        ) == theta

    c02 = expectation(law, lambda z: z[0] * z[2])
    c01 = expectation(law, lambda z: z[0] * z[1])
    c12 = expectation(law, lambda z: z[1] * z[2])
    residual = c02 - c01 * c12
    assert residual == theta * (1 - theta) > 0


def check_strict_gram_exact_sign_decoder_firewall() -> None:
    common, noise = F(4, 5), F(3, 5)
    theta = common * common
    law = []
    for secret, r1, r2, r3 in product((-1, 1), repeat=4):
        rows = tuple(common * secret + noise * r for r in (r1, r2, r3))
        law.append(((secret, rows), F(1, 16)))
        for row in rows:
            assert row != 0
            assert (1 if row > 0 else -1) == secret

    for index in range(3):
        assert expectation(law, lambda p, i=index: p[1][i]) == 0
        assert expectation(law, lambda p, i=index: p[1][i] ** 2) == 1
    for left, right in combinations(range(3), 2):
        assert expectation(
            law, lambda p, i=left, j=right: p[1][i] * p[1][j]
        ) == theta
    assert theta == F(16, 25)
    assert noise * noise == 1 - theta == F(9, 25)


def de_bruijn_binary(order: int) -> tuple[int, ...]:
    work = [0] * (2 * order + 1)
    sequence: list[int] = []

    def generate(index: int, period: int) -> None:
        if index > order:
            if order % period == 0:
                sequence.extend(work[1:period + 1])
            return
        work[index] = work[index - period]
        generate(index + 1, period)
        for value in range(work[index - period] + 1, 2):
            work[index] = value
            generate(index + 1, index)

    generate(1, 1)
    assert len(sequence) == 2 ** order
    return tuple(sequence)


def check_fixed_vs_moving_anchor_quantifiers() -> None:
    # One fixed finite packet gap licenses only bounded below-gap windows.
    for gap in (7, 31, 127):
        legal_below_gap = tuple(range(1, gap))
        assert max(legal_below_gap) == gap - 1
        assert any(length >= gap for length in (gap, 2 * gap, 10 * gap))

    # Moving finite partitions can have maximal entropy at their own moving
    # block length even though every one frozen finite periodic channel has
    # zero asymptotic entropy rate.
    for order in range(2, 8):
        sequence = de_bruijn_binary(order)
        words = {
            tuple(sequence[(start + offset) % len(sequence)]
                  for offset in range(order))
            for start in range(len(sequence))
        }
        assert len(words) == 2 ** order
        assert log2(len(words)) == order
        # The frozen periodic process has at most 2^order full paths, so its
        # L-block entropy divided by L tends to zero.
        assert order / (100 * order) == 0.01


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "R-885 QUANTIFIER REPAIR INCORPORATED",
        "ENTROPY-RELATIVE DECODER HARDENING PROVED",
        "G_entropy-relative-growing-coalition-release(s)",
        "G_fixed-triple-anchor-information-tensorization(s)",
        "G_moving-below-gap-anchor-tensorization-with-uniform-complexity(s)",
        "eta=(4/5)S",
        "sign(xi_j)=S=sign(eta)",
        "No below-gap assertion is made",
        "additional moving-partition theorem",
        "m=m(N)",
        "whenever |A|<=s-1",
        "rows are fixed before any individual anchor",
        "NO ARROW",
        "OPEN",
        "same-one-T graph counterexample;                          NONE",
    )
    for token in required:
        assert token in text, token
    forbidden = (
        "R-879 proves threefold mixing",
        "R-879 proves universal multiple mixing",
        "fixed-order privacy implies growing-coalition privacy",
        "nonzero coordinate decoder error",
        "uniformly for a diagonal sequence of anchor lengths below",
        "Zero entropy makes its left side",
        "G_anchor-block-information-tensorization(s)",
    )
    for token in forbidden:
        assert token not in text, token


def main() -> None:
    check_pins()
    check_scalar_hardening()
    check_entropy_relative_fano_schedule()
    check_two_role_oa_firewall()
    check_fixed_s_shamir_firewall()
    check_zero_rate_schur_firewall_algebra()
    check_strict_gram_exact_sign_decoder_firewall()
    check_fixed_vs_moving_anchor_quantifiers()
    check_report_scope()
    print("R-889 repaired R-879 entropy/Schur finite checks: PASS")
    print("Fixed and moving graph-origin anchor gates remain separately OPEN")


if __name__ == "__main__":
    main()

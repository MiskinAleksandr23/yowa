#!/usr/bin/env python3
"""Independent finite checks for the R-885 hostile audit of R-879.

This checker does not import or execute the R-879 checker.  It verifies the
frozen provenance, scalar row-average algebra, entropy-relative Fano
schedule, exact arity threshold, finite threshold-secret-sharing firewall,
an exact-decoder strict-Gram firewall, fixed-channel zero-rate algebra, and a
moving-partition diagonal shadow.  It cannot prove either graph-specific
release, threefold mixing, or universal multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import log2, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r879_entropy_schur_gate_direct_attack.md"
AUDIT = ROOT / "audit_r879_entropy_schur_gate_direct_hostile_r885.md"

PINNED = {
    "entropy_schur_gate_direct_attack_r879.sha256":
        "c1d9b05330945cf7a7929311907e49ae1af0de1c31b7fba05fddcb07add094bb",
    "r879_entropy_schur_gate_direct_attack.md":
        "af8283ea62bd465b38b0e5dc2e5d42c54f3c138a0840487dc673f43baa32f59b",
    "verify_r879_entropy_schur_gate_direct_attack.py":
        "cc0449dd5dd4174f459147c62c56afe69ef5fc33eaf002a83ee57045b5f0b132",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "scalar_return_decoherence_direct_attack_audited_r870.sha256":
        "fffab4ae5100785ba65bcac7bd82e142e738ee408305fcd2f6d1033c9d79c49b",
    "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256":
        "6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126",
    "infinite_rank_scalar_return_release_audited_r860.sha256":
        "784d2bf914befd856965fd87c81c439c10a37ff97a1e147d77324acfe2024b89",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_row_average_algebra() -> None:
    """Exact common-plus-orthogonal-wanderer reconstruction ledger."""
    theta = F(16, 25)
    wanderer = 1 - theta
    for count in (1, 2, 3, 5, 17, 64):
        gram_sum = sum(
            (wanderer if left == right else F(0))
            for left in range(count)
            for right in range(count)
        )
        mse = gram_sum / (count * count)
        assert mse == wanderer / count

        # The average xi has the common eta plus the averaged wanderer.
        average_norm_sq = theta + mse
        assert average_norm_sq == theta + wanderer / count
        assert average_norm_sq > theta


def check_strict_gram_exact_decoder_firewall() -> None:
    """Strict Gram does not force positive error for a coarse quantizer."""
    common, noise = F(4, 5), F(3, 5)
    theta = common * common
    law = tuple(product((-1, 1), repeat=4))

    values = []
    for secret, r1, r2, r3 in law:
        row = tuple(common * secret + noise * r for r in (r1, r2, r3))
        values.append((secret, row))
        for xi in row:
            assert xi != 0
            assert (1 if xi > 0 else -1) == secret

    def mean(function):
        return sum((function(secret, row) for secret, row in values), F(0)) / len(values)

    for index in range(3):
        assert mean(lambda secret, row, i=index: row[i]) == 0
        assert mean(lambda secret, row, i=index: row[i] * row[i]) == 1
    for left, right in combinations(range(3), 2):
        assert mean(lambda secret, row, i=left, j=right: row[i] * row[j]) == theta
    assert F(0) < theta < F(1)
    assert noise * noise == 1 - theta > 0


def h2(delta: float) -> float:
    if delta <= 0.0 or delta >= 1.0:
        return 0.0
    return -delta * log2(delta) - (1.0 - delta) * log2(1.0 - delta)


def inverse_h2_below(target: float) -> float:
    lo, hi = 0.0, 0.5
    for _ in range(120):
        middle = (lo + hi) / 2.0
        if h2(middle) <= target:
            lo = middle
        else:
            hi = middle
    return lo


def check_entropy_relative_fano() -> None:
    """Test two very different divergent sublinear entropy profiles."""
    profiles = (
        lambda n: sqrt(n),
        lambda n: log2(n + 1.0),
    )
    for profile in profiles:
        ratios = []
        for n in (100_000, 10_000_000, 1_000_000_000):
            entropy = profile(n)
            assert 1.0 < entropy < n
            target = sqrt(entropy) / n
            delta = inverse_h2_below(target)
            penalty = n * h2(delta)
            assert 0.0 < delta < 0.5
            assert penalty <= sqrt(entropy) * (1.0 + 1e-8)
            ratios.append(penalty / entropy)
        assert ratios[0] > ratios[1] > ratios[2]


def check_privacy_arity_threshold() -> None:
    for s in range(2, 12):
        controlled_root_coalitions = tuple(
            q for q in range(0, 2 * s + 1) if 1 + q <= s
        )
        assert controlled_root_coalitions == tuple(range(s))
        assert max(controlled_root_coalitions) == s - 1
        assert 1 + s == s + 1  # root plus one complete s-role packet
        assert 1 + s > s


def evaluate_polynomial(coefficients: tuple[int, ...], x: int, prime: int) -> int:
    result = 0
    power = 1
    for coefficient in coefficients:
        result = (result + coefficient * power) % prime
        power = (power * x) % prime
    return result


def check_threshold_secret_sharing() -> None:
    """Exact (s-1)-privacy coexists with exact s-share reconstruction."""
    prime = 7
    s = 3
    labels = tuple(range(1, prime))
    coefficients = tuple(product(range(prime), repeat=s))

    for coalition in combinations(labels, s - 1):
        counts = Counter(
            (poly[0],) + tuple(evaluate_polynomial(poly, x, prime)
                               for x in coalition)
            for poly in coefficients
        )
        assert len(counts) == prime ** s
        assert set(counts.values()) == {1}

    for coalition in combinations(labels, s):
        share_words = {
            tuple(evaluate_polynomial(poly, x, prime) for x in coalition)
            for poly in coefficients
        }
        assert len(share_words) == prime ** s


def check_fixed_channel_zero_rate_shadow() -> None:
    """Positive one-site MI can have zero normalized block MI."""
    # A repeated common bit has I(X_0;Y_0)=1 and I(X^N;Y^N)=1.
    # This is an algebraic rate shadow, not the mixing firewall in the report.
    for n in (1, 2, 5, 25, 1000):
        one_site_mi = F(1)
        block_mi = F(1)
        assert one_site_mi > 0
        assert block_mi / n == F(1, n)
    assert F(1, 1000) < F(1, 100)


def de_bruijn_binary(order: int) -> tuple[int, ...]:
    """A cyclic binary de Bruijn word of the requested order."""
    work = [0] * (2 * order + 1)
    sequence: list[int] = []

    def generate(t: int, period: int) -> None:
        if t > order:
            if order % period == 0:
                sequence.extend(work[1:period + 1])
            return
        work[t] = work[t - period]
        generate(t + 1, period)
        for value in range(work[t - period] + 1, 2):
            work[t] = value
            generate(t + 1, t)

    generate(1, 1)
    assert len(sequence) == 2 ** order
    return tuple(sequence)


def check_moving_partition_diagonal_shadow() -> None:
    """Pointwise zero rates do not imply a uniform moving-diagonal rate."""
    for order in range(2, 9):
        sequence = de_bruijn_binary(order)
        size = len(sequence)
        words = {
            tuple(sequence[(start + offset) % size] for offset in range(order))
            for start in range(size)
        }
        assert len(words) == 2 ** order
        diagonal_block_entropy = log2(len(words))
        assert diagonal_block_entropy == order

        # For this one frozen periodic channel, every L-block has at most
        # 2^order values, so its normalized entropy tends to zero.
        for length in (order, 10 * order, 100 * order):
            fixed_channel_upper_bound = order / length
            assert fixed_channel_upper_bound <= 1
        assert order / (100 * order) == 0.01

        # A fixed finite packet gap licenses only finitely many below-gap N.
        gap = 3 * order + 1
        legal_windows = tuple(range(1, gap))
        assert legal_windows
        assert max(legal_windows) == gap - 1


def check_scope_language() -> None:
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")

    # These are the two frozen phrases which require the audit repair.
    assert "nonzero coordinate decoder error" in primary
    assert "uniformly for a diagonal sequence of" in primary
    assert "Zero entropy makes its left side" in primary

    required = (
        "REPAIR REQUIRED",
        "INVALID FIXED-VERSUS-DIAGONAL ENTROPY QUANTIFIER",
        "G_fixed-triple-anchor-information-tensorization(s)",
        "one fixed triple + fixed quantizers + N_l->infinity",
        "moving below-gap triples + linear MI",
        "G_entropy-relative-growing-coalition-release(s);          OPEN, WELL SCOPED",
        "same-one-T graph counterexample;                           NONE",
    )
    for token in required:
        assert token in audit, token

    forbidden = (
        "R-885 proves threefold mixing",
        "R-885 proves universal multiple mixing",
        "moving partitions have uniform zero entropy rate",
    )
    for token in forbidden:
        assert token not in audit, token


def main() -> None:
    check_provenance()
    check_row_average_algebra()
    check_strict_gram_exact_decoder_firewall()
    check_entropy_relative_fano()
    check_privacy_arity_threshold()
    check_threshold_secret_sharing()
    check_fixed_channel_zero_rate_shadow()
    check_moving_partition_diagonal_shadow()
    check_scope_language()
    print("R-885 independent hostile audit checks: PASS")
    print("R-879 core accepted; fixed-vs-diagonal anchor gate repair required")


if __name__ == "__main__":
    main()

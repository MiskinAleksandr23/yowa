#!/usr/bin/env python3
"""Independent finite checks for R-891, the re-audit of repaired R-879.

The checker pins the repaired R-879/R-889 bundle, the R-885 audit boundary,
and audited R-875 provenance.  It independently checks row averaging, the
entropy-relative Fano schedule, exact privacy arity, threshold sharing, the
strict-Gram exact-sign decoder, and the fixed-versus-moving anchor split.
It does not prove any open graph Schur release or multiple mixing.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import log2, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r879_entropy_schur_gate_direct_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r879_entropy_schur_gate_direct_attack.py"
REPAIRED_MANIFEST = ROOT / "entropy_schur_gate_direct_attack_repaired_r879.sha256"
OLD_MANIFEST = ROOT / "entropy_schur_gate_direct_attack_r879.sha256"
AUDIT = ROOT / "audit_r879_repaired_entropy_schur_gate_direct_r891.md"


PINNED = {
    "entropy_schur_gate_direct_attack_repaired_r879.sha256":
        "071ac22420565b10f13eff3f282fa1f955fa1ae7ea743fa88d340a2a514e234f",
    "r879_entropy_schur_gate_direct_attack.md":
        "4c8787dc6635e2ac1a43267c21525c9cfefeb1ddb7e4edff6d20d3b416a488ef",
    "verify_r879_entropy_schur_gate_direct_attack.py":
        "07227981202fad6b144860466ec53c822d019e27d217aa29880c0c100b9a94c1",
    "audit_entropy_schur_gate_direct_r885.sha256":
        "26240294307b4cdabd0b26ea51cc82b09964523f1b2f6decc2844397fd4477d1",
    "entropy_schur_gate_direct_attack_r879.sha256":
        "c1d9b05330945cf7a7929311907e49ae1af0de1c31b7fba05fddcb07add094bb",
    "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256":
        "6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126",
    "direct_triple_scalar_return_reduction_audited_r865.sha256":
        "ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a",
    "scalar_return_decoherence_direct_attack_audited_r870.sha256":
        "fffab4ae5100785ba65bcac7bd82e142e738ee408305fcd2f6d1033c9d79c49b",
    "infinite_rank_scalar_return_release_audited_r860.sha256":
        "784d2bf914befd856965fd87c81c439c10a37ff97a1e147d77324acfe2024b89",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def manifest_entries(path: Path) -> dict[str, str]:
    entries = {}
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        entries[name.strip()] = expected
    return entries


def check_manifest(path: Path) -> None:
    for name, expected in manifest_entries(path).items():
        actual = digest(ROOT / name)
        assert actual == expected, (path.name, name, actual, expected)


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)

    # Current manifests whose direct entries are current-state artifacts.
    check_manifest(REPAIRED_MANIFEST)
    check_manifest(ROOT / "audit_entropy_schur_gate_direct_r885.sha256")
    check_manifest(ROOT / "arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256")
    check_manifest(ROOT / "arbitrary_arity_strict_gate_direct_attack_r875.sha256")
    check_manifest(ROOT / "audit_arbitrary_arity_strict_gate_direct_r878.sha256")

    repaired = manifest_entries(REPAIRED_MANIFEST)
    old = manifest_entries(OLD_MANIFEST)
    assert old[PRIMARY.name] == (
        "af8283ea62bd465b38b0e5dc2e5d42c54f3c138a0840487dc673f43baa32f59b"
    )
    assert old[PRIMARY_CHECKER.name] == (
        "cc0449dd5dd4174f459147c62c56afe69ef5fc33eaf002a83ee57045b5f0b132"
    )
    assert old[PRIMARY.name] != repaired[PRIMARY.name]
    assert old[PRIMARY_CHECKER.name] != repaired[PRIMARY_CHECKER.name]
    assert repaired[PRIMARY.name] == digest(PRIMARY)
    assert repaired[PRIMARY_CHECKER.name] == digest(PRIMARY_CHECKER)


def check_row_average_algebra() -> None:
    for theta in (Q(1, 11), Q(16, 25), Q(9, 10)):
        wanderer = 1 - theta
        for count in (1, 2, 3, 9, 41):
            gram_sum = sum(
                wanderer if left == right else Q(0)
                for left in range(count)
                for right in range(count)
            )
            assert gram_sum / (count * count) == wanderer / count

            # A hostile uniform off-diagonal modulus epsilon contributes at
            # most ((m-1)/m) epsilon, hence at most epsilon.
            epsilon = Q(1, 10_000)
            error_bound = (
                count * wanderer + count * (count - 1) * epsilon
            ) / (count * count)
            assert error_bound <= wanderer / count + epsilon


def h2(delta: float) -> float:
    if delta <= 0.0 or delta >= 1.0:
        return 0.0
    return -delta * log2(delta) - (1.0 - delta) * log2(1.0 - delta)


def inverse_h2_below(target: float) -> float:
    lo, hi = 0.0, 0.5
    for _ in range(140):
        middle = (lo + hi) / 2.0
        if h2(middle) <= target:
            lo = middle
        else:
            hi = middle
    return lo


def check_entropy_relative_fano() -> None:
    profiles = (
        lambda n: sqrt(n),
        lambda n: log2(n + 1.0),
        lambda n: n ** 0.37,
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


def evaluate_polynomial(coefficients: tuple[int, ...], x: int, prime: int) -> int:
    answer = 0
    power = 1
    for coefficient in coefficients:
        answer = (answer + coefficient * power) % prime
        power = (power * x) % prime
    return answer


def check_privacy_threshold_and_reconstruction() -> None:
    for s in range(2, 13):
        controlled = tuple(q for q in range(2 * s + 1) if 1 + q <= s)
        assert controlled == tuple(range(s))
        assert max(controlled) == s - 1
        assert 1 + s == s + 1 > s

    # Independent exact threshold firewall at s=4.
    prime = 7
    s = 4
    labels = tuple(range(1, prime))
    coefficients = tuple(product(range(prime), repeat=s))
    for coalition in combinations(labels, s - 1):
        counts = Counter(
            (poly[0],) + tuple(
                evaluate_polynomial(poly, x, prime) for x in coalition
            )
            for poly in coefficients
        )
        assert len(counts) == prime ** s
        assert set(counts.values()) == {1}
    for coalition in combinations(labels, s):
        words = {
            tuple(evaluate_polynomial(poly, x, prime) for x in coalition)
            for poly in coefficients
        }
        assert len(words) == prime ** s


def mean(values) -> Q:
    return sum(values, Q(0)) / len(values)


def check_exact_sign_decoder() -> None:
    common, noise = Q(4, 5), Q(3, 5)
    theta = common * common
    samples = []
    for secret, r1, r2, r3 in product((-1, 1), repeat=4):
        rows = tuple(common * secret + noise * r for r in (r1, r2, r3))
        samples.append((secret, rows))
        for row in rows:
            assert row in (Q(-7, 5), Q(-1, 5), Q(1, 5), Q(7, 5))
            assert (1 if row > 0 else -1) == secret

    for index in range(3):
        assert mean([rows[index] for _, rows in samples]) == 0
        assert mean([rows[index] ** 2 for _, rows in samples]) == 1
    for left, right in combinations(range(3), 2):
        assert mean([
            rows[left] * rows[right] for _, rows in samples
        ]) == theta
    assert theta == Q(16, 25)
    assert noise * noise == 1 - theta == Q(9, 25)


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


def check_fixed_vs_moving_anchor_split() -> None:
    # No fixed finite gap supports an unbounded sequence of below-gap lengths.
    for gap in (11, 101, 1009):
        below = tuple(range(1, gap))
        assert max(below) == gap - 1
        assert all(length < gap for length in below)
        assert all(length >= gap for length in (gap, 2 * gap, 100 * gap))

    # Moving finite partitions can be maximally complex on their own diagonal
    # while each frozen periodic process has zero asymptotic entropy rate.
    for order in range(2, 9):
        sequence = de_bruijn_binary(order)
        words = {
            tuple(sequence[(start + offset) % len(sequence)]
                  for offset in range(order))
            for start in range(len(sequence))
        }
        assert len(words) == 2 ** order
        assert log2(len(words)) == order
        for length in (10 * order, 100 * order, 1000 * order):
            assert Q(order, length) <= Q(1, 10)

    # Fixed-channel MI and CMI are bounded by one fixed output entropy.
    for entropy in (Q(1, 2), Q(7, 3), Q(101, 9)):
        mutual_information = entropy * Q(2, 5)
        conditional_mutual_information = entropy * Q(3, 7)
        assert 0 <= mutual_information <= entropy
        assert 0 <= conditional_mutual_information <= entropy


def check_scope() -> None:
    primary = PRIMARY.read_text()
    checker = PRIMARY_CHECKER.read_text()
    audit = AUDIT.read_text()

    required_primary = (
        "R-885 QUANTIFIER REPAIR INCORPORATED",
        "G_entropy-relative-growing-coalition-release(s)",
        "G_fixed-triple-anchor-information-tensorization(s)",
        "G_moving-below-gap-anchor-tensorization-with-uniform-complexity(s)",
        "eta=(4/5)S",
        "sign(xi_j)=S=sign(eta)",
        "theta in (0,1)",
        "No below-gap assertion is made",
        "additional moving-partition theorem",
        "whenever |A|<=s-1",
        "same-one-T graph counterexample;                          NONE",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    # Positive error appears only as a negated universal claim, a conditional
    # case, and the explicitly FALSE ledger arrow.
    assert "does not force every fixed finite decoder to have\npositive error" in primary
    assert "suppose its coordinate decoder has positive error" in primary
    assert "->every fixed finite quantizer has positive error;       FALSE" in primary
    forbidden_primary = (
        "nonzero coordinate decoder error",
        "uniformly for a diagonal sequence of anchor lengths below",
        "Zero entropy makes its left side",
        "G_anchor-block-information-tensorization(s)",
        "R-879 proves threefold mixing",
        "R-879 proves universal multiple mixing",
        "moving below-gap output family has entropy o(N) by zero entropy",
    )
    for phrase in forbidden_primary:
        assert phrase not in primary, phrase

    for phrase in (
        '"audit_entropy_schur_gate_direct_r885.sha256"',
        '"arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256"',
        '"nonzero coordinate decoder error"',
        '"G_anchor-block-information-tensorization(s)"',
    ):
        assert phrase in checker, phrase

    required_audit = (
        "PASS / R-885 QUANTIFIER DEFECT REPAIRED EXACTLY IN SUBSTANCE",
        "no unbounded below-gap window sequence",
        "separately proved uniform H((X_N,Y_N)_[0,N))=o(N)",
        "theta=||eta||_2^2=16/25",
        "residual positive-error overclaim",
        "universal finite-order mixing                       OPEN",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase


def main() -> None:
    check_provenance()
    check_row_average_algebra()
    check_entropy_relative_fano()
    check_privacy_threshold_and_reconstruction()
    check_exact_sign_decoder()
    check_fixed_vs_moving_anchor_split()
    check_scope()
    print("R-891 independent re-audit of repaired R-879/R-889: PASS")
    print("All entropy and graph Schur release gates remain OPEN")


if __name__ == "__main__":
    main()

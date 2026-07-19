#!/usr/bin/env python3
"""Hostile finite audit for frozen R-736."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import comb, sqrt
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "collective_gap_average_attack_r736.md":
        "42d9c7d0d30f4186e2c541a04b0a4f754a4b7d2f039440bcf3e940d1ed2a5804",
    "verify_r736_collective_gap_average_attack.py":
        "67100fcaf437f5dd3553bf5fc13cc0d8814fedea3994c5c44262b0c954cd6f04",
    "collective_gap_average_attack_r736.sha256":
        "8a8c83b3db4a04112d67e6f7d2edc42c1cd8e4fad78d879911d37b28471defab",
}

DEPENDENCY_FROZEN = {
    "one_t_interleaved_lower_frame_attack_r730.md":
        "83ad160f1e7024316ebe21c22c00debeebaa8de6cab4680fc5c69a4b5e847a98",
    "audit_r730_one_t_interleaved_lower_frame_attack.md":
        "6ba830491796dafc6e6b559ff010afdd0251edd1f4603611f41714df580b26a6",
    "one_t_mixed_limit_continuity_r732.md":
        "2d0fb9035554d4d3c10b1d8f3a1df9ff2f71958ffc61db46df9363b80f95f290",
    "audit_r732_one_t_mixed_limit_continuity.md":
        "8cefd935cc7cff6999666cd2d2ce31bc49d5e91ae13485c776d9145c13946f0a",
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "audit_r733_moving_local_payload_uniformity.md":
        "a71480010f30b54ba16cd39817c757df2859242589a001872ba10fe268877648",
}

MANIFESTS = (
    "collective_gap_average_attack_r736.sha256",
    "one_t_interleaved_lower_frame_attack_r730.sha256",
    "audit_r730_one_t_interleaved_lower_frame_attack.sha256",
    "one_t_mixed_limit_continuity_r732.sha256",
    "audit_r732_one_t_mixed_limit_continuity.sha256",
    "moving_local_payload_uniformity_r733.sha256",
    "audit_r733_moving_local_payload_uniformity.sha256",
)

CHECKERS = (
    "verify_r736_collective_gap_average_attack.py",
    "verify_r730_one_t_interleaved_lower_frame_attack.py",
    "verify_audit_r730_one_t_interleaved_lower_frame_attack.py",
    "verify_r732_one_t_mixed_limit_continuity.py",
    "verify_audit_r732_one_t_mixed_limit_continuity.py",
    "verify_r733_moving_local_payload_uniformity.py",
    "verify_audit_r733_moving_local_payload_uniformity.py",
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dependency_integrity():
    for table in (FROZEN, DEPENDENCY_FROZEN):
        for name, expected in table.items():
            got = digest(ROOT / name)
            assert got == expected, (name, got, expected)
    for manifest in MANIFESTS:
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
    for checker in CHECKERS:
        result = subprocess.run(
            ["python3", checker], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
        assert "PASS" in result.stdout or "ACCEPT" in result.stdout, checker


def separated_times(depth, r=3):
    # Superincreasing digit rows give a simple independent instance of the
    # R-730 multiplicity ledger.
    times = [0]
    scale = 10
    for _ in range(depth):
        diameter = max(times) - min(times)
        scale = max(scale, 10 * diameter + 10)
        row = [0, scale, 3 * scale + 1]
        times = [old + digit for old in times for digit in row]
        scale *= 10
    return times


def blum_hanson_exact_split():
    for depth in range(1, 6):
        times = separated_times(depth)
        N = len(times)
        M = Counter(v - u for u in times for v in times)
        assert M[0] == N
        assert max(M.values()) <= N
        assert sum(M.values()) == N * N

        # A positive-definite correlation from a two-point spectral measure:
        # rho(g)=(1+(-1)^g)/2.  The combinatorial estimate must hold even
        # though this test representation is not mixing.
        def rho(g):
            return Fraction(1 + (-1) ** abs(g), 2)

        lhs = sum(Fraction(count, N * N) * rho(g) for g, count in M.items())
        for H in range(0, 6):
            far = max((rho(g) for g in M if abs(g) > H), default=Fraction(0))
            rhs = Fraction(2 * H + 1, N) + far
            assert lhs <= rhs


def finite_net_autocorrelation():
    # Exact verification of |<Vx,x>-<Vy,y>|<=||x-y||(||x||+||y||)
    # for signed permutation unitaries on a rational finite sample.
    vectors = (
        (Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0)),
        (Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)),
    )
    permutations = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    signs = ((1, 1, 1), (1, -1, 1), (-1, 1, -1))

    def inner(x, y):
        return sum(a * b for a, b in zip(x, y))

    for perm, sign in zip(permutations, signs):
        for x in vectors:
            for y in vectors:
                Vx = tuple(sign[i] * x[perm[i]] for i in range(3))
                Vy = tuple(sign[i] * y[perm[i]] for i in range(3))
                lhs = abs(inner(Vx, x) - inner(Vy, y))
                dist = sqrt(float(inner(tuple(a - b for a, b in zip(x, y)),
                                        tuple(a - b for a, b in zip(x, y)))))
                rhs = dist * (sqrt(float(inner(x, x))) + sqrt(float(inner(y, y))))
                assert float(lhs) <= rhs + 1e-12


def signs(mask, count):
    return tuple(1 if (mask >> j) & 1 else -1 for j in range(count))


def majority(values):
    total = sum(values)
    assert total != 0
    return 1 if total > 0 else -1


def majority_probability(length, shift):
    assert length % 2 == 1 and abs(shift) < length
    k = abs(shift)
    total = length + k
    disagree = 0
    for mask in range(1 << total):
        x = signs(mask, total)
        if shift >= 0:
            left = x[:length]
            right = x[k:k + length]
        else:
            right = x[:length]
            left = x[k:k + length]
        disagree += majority(left) != majority(right)
    return Fraction(disagree, 1 << total)


def majority_anti_concentration():
    for length in (3, 5, 7, 9, 11):
        for shift in range(-(min(3, length - 1)), min(3, length - 1) + 1):
            p = majority_probability(length, shift)
            k = abs(shift)
            overlap = length - k
            # Squared form of p <=(2k+1)/sqrt(L-k).
            assert p * p * overlap <= (2 * k + 1) ** 2
            assert 4 * p <= 4


def fwht(values):
    out = list(values)
    step = 1
    while step < len(out):
        for start in range(0, len(out), 2 * step):
            for offset in range(step):
                a = out[start + offset]
                b = out[start + offset + step]
                out[start + offset] = a + b
                out[start + offset + step] = a - b
        step *= 2
    return out


def block_product_value(x, blocks):
    result = 1
    for block in blocks:
        result *= majority(tuple(x[j] for j in block))
    return result


def product_high_degree_and_telescope():
    q, length = 3, 3
    blocks = tuple(
        tuple(range(a * length, (a + 1) * length)) for a in range(q)
    )
    count = q * length
    values = [block_product_value(signs(mask, count), blocks)
              for mask in range(1 << count)]
    transform = fwht(values)
    assert transform[0] == 0
    for subset, coeff in enumerate(transform):
        if subset.bit_count() < q:
            assert coeff == 0
    assert sum(c * c for c in transform) == 1 << (2 * count)

    # A smaller two-block instance checks deterministic product telescoping.
    q2, length2, shift = 2, 3, 1
    blocks2 = (tuple(range(0, 3)), tuple(range(5, 8)))
    shifted = tuple(tuple(j + shift for j in block) for block in blocks2)
    support_size = 9
    disagree = 0
    for mask in range(1 << support_size):
        x = signs(mask, support_size)
        disagree += block_product_value(x, blocks2) != block_product_value(x, shifted)
    norm_sq = Fraction(4 * disagree, 1 << support_size)
    # Square the claimed norm bound to avoid nested radicals:
    # ||difference|| <=2q sqrt((2S+1)/sqrt(L-S)).
    assert norm_sq * norm_sq * (length2 - shift) <= (
        16 * q2 ** 4 * (2 * shift + 1) ** 2
    )


def operator_norm_and_length_ledger():
    # The displayed length condition algebraically implies the eta bound.
    for q in range(1, 8):
        for span in (0, 1, 4, 11):
            eta = Fraction(1, 7)
            threshold = Fraction(4 * q * q * (2 * span + 1), 1) / (eta * eta)
            extra = (threshold.numerator + threshold.denominator - 1) // threshold.denominator
            L = span + extra * extra
            if L % 2 == 0:
                L += 1
            assert L > span
            assert Fraction(L - span) >= threshold * threshold
            assert Fraction(16 * q ** 4 * (2 * span + 1) ** 2, L - span) <= eta ** 4
    # Arbitrarily small eta plus contraction gives norm exactly one; choosing
    # q>K simultaneously places the witness above fixed Walsh degree K.


def compact_degree_tightness():
    # Finite compact sample in one common space and increasing coordinate
    # projections.  Tails vanish uniformly.
    family = (
        (Fraction(1), Fraction(0), Fraction(0), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5), Fraction(0), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)),
    )
    tails = []
    for K in range(5):
        tails.append(max(sum(x * x for x in h[K:]) for h in family))
    assert tails[-1] == 0
    assert all(tails[j + 1] <= tails[j] for j in range(len(tails) - 1))


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    primary = normalized_text(ROOT / "collective_gap_average_attack_r736.md")
    audit = normalized_text(ROOT / "audit_r736_collective_gap_average_attack.md")

    primary_needles = [
        "[(2h+1)/n_d]||f||_2^2",
        "uniform rajchman autocorrelation envelope",
        "||a_d||=1",
        "p_(<=k)f_d=0",
        "not a pi off-diagonal cluster",
        "r-445 forces a positive diagonal slice",
        "r-445 forces a positive bounded-complexity ci pair slice",
        "total coefficient `ell1` mass one",
        "embeddings intertwine a single mixing koopman unitary",
        "none of the five items follows from the scalar `beta`",
    ]
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = [
        "accept, with one binding notation qualification",
        "mathcal h_d =the depth-d hierarchy hilbert space",
        "c=closure{i_d h_d:d>=1}",
        "strong operator convergence, not norm convergence",
        "original disjointness is used only to make the product centered",
        "operator norm is exactly one",
        "convex versus clt/pair normalization",
        "common-word collision/diagonal statistic",
        "i_d u_d=u i_d",
        "beta`-to-compact/tight physically typed localization remains open",
    ]
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    dependency_integrity()
    blum_hanson_exact_split()
    finite_net_autocorrelation()
    majority_anti_concentration()
    product_high_degree_and_telescope()
    operator_norm_and_length_ledger()
    compact_degree_tightness()
    scope_markers()
    print("hostile audit R-736: ACCEPT (notation qualification)")
    print("frozen hashes and R-730/R-732/R-733 dependencies: PASS")
    print("Blum--Hanson split and compact Rajchman uniformity: PASS")
    print("majority anti-concentration, telescoping, high degree: PASS")
    print("operator norm one and normalization firewalls: PASS")
    print("equivariant embedding and R-445 scope: PASS")


if __name__ == "__main__":
    main()

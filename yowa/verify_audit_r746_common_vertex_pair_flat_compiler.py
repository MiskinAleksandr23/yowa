#!/usr/bin/env python3
"""Independent hostile verifier for the frozen R-746 package."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "common_vertex_pair_flat_compiler_r746.md"
PRIMARY_CHECKER = ROOT / "verify_r746_common_vertex_pair_flat_compiler.py"
PRIMARY_MANIFEST = ROOT / "common_vertex_pair_flat_compiler_r746.sha256"
AUDIT = ROOT / "audit_r746_common_vertex_pair_flat_compiler.md"

EXPECTED = {
    PRIMARY: "c0b13fd3786a1962fab01208ef7d47423d90d09a1270949e7f57919d3f961703",
    PRIMARY_CHECKER: "7fc2ce24d475bb57bfc696ff6ded2a0e371871764c9a79e995b03722698f36ad",
    PRIMARY_MANIFEST: "b8fa74b2d81d1588c773994ccb04c74916515c72a5e9713fdc49975680b98623",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_primary():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    subprocess.run(
        ["sha256sum", "-c", PRIMARY_MANIFEST.name],
        cwd=ROOT,
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run([sys.executable, str(PRIMARY_CHECKER)], cwd=ROOT, check=True)


def check_two_edge_normalizations():
    for n in range(3, 40):
        m = n * (n - 1) // 2
        hilbert_factor_sq = Fraction(2 * m, n * n)
        scalar_factor_sq = Fraction(4 * m, n * n)
        assert hilbert_factor_sq == Fraction(n - 1, n)
        assert scalar_factor_sq == Fraction(2 * (n - 1), n)
        assert scalar_factor_sq == 2 * hilbert_factor_sq
        diagonal_norm_sq = Fraction(n, n * n)
        off_diagonal_norm_sq = Fraction(n * (n - 1), n * n)
        assert diagonal_norm_sq == Fraction(1, n)
        assert off_diagonal_norm_sq == hilbert_factor_sq


def check_rank_one_versus_gram_mask():
    # In the normalized word basis, A=|b><b| has every entry 1/N,
    # while G=I.  Their total flat energies agree, but their masked masses do
    # not.  All calculations avoid irrational coordinates of b.
    for n in range(2, 40):
        a_total = Fraction(1, n) * n * n * Fraction(1, n)
        a_diag = Fraction(1, n) * n * Fraction(1, n)
        a_off = a_total - a_diag
        g_total = Fraction(1, n) * n
        g_diag = Fraction(1, n) * n
        g_off = g_total - g_diag
        assert a_total == g_total == 1
        assert a_diag == Fraction(1, n)
        assert a_off == Fraction(n - 1, n)
        assert g_diag == 1
        assert g_off == 0


def check_history_support_and_partition_scales():
    for t in range(2, 9):
        r = 2 * t
        assert (r - 1) - (r - t) == t - 1
        assert (r - t) - 0 == t
        assert (r - 1) - 0 == r - 1
        for d in range(2, 7):
            coherent = 2 * t**d
            physical = (2 * t) ** d
            assert Fraction(coherent, physical) == Fraction(1, 2 ** (d - 1))
            edge_ratio = Fraction(
                coherent * (coherent - 1),
                physical * (physical - 1),
            )
            # The squared unit edge-flat overlap is asymptotic to the square
            # of the vertex fraction and is already strictly smaller than it.
            vertex_fraction = Fraction(coherent, physical)
            assert 0 < edge_ratio < vertex_fraction


def sign(value):
    assert value != 0
    return 1 if value > 0 else -1


def parity_majority(bits, t, n):
    parities = []
    for u in range(n):
        value = 1
        for i in range(t):
            value *= bits[i * n + u]
        parities.append(value)
    return sign(sum(parities))


def check_stationary_zero_pair_sector():
    # Two independent finite enumerations, with t=2 and t=3 remote roles.
    for t, n in ((2, 3), (2, 5), (3, 3)):
        edges = tuple(combinations(range(n), 2))
        assignments = tuple(product((-1, 1), repeat=t * n))
        for edge_tuple in product(edges, repeat=t):
            total = 0
            for bits in assignments:
                value = parity_majority(bits, t, n)
                for i, edge in enumerate(edge_tuple):
                    for u in edge:
                        value *= bits[i * n + u]
                total += value
            assert total == 0, (t, n, edge_tuple)

        # Conditional mean after deleting the last complete role is zero.
        retained = tuple(product((-1, 1), repeat=(t - 1) * n))
        missing = tuple(product((-1, 1), repeat=n))
        for fixed in retained:
            total = 0
            for miss in missing:
                total += parity_majority(fixed + miss, t, n)
            assert total == 0, (t, n, fixed)


def check_scope_markers():
    audit = AUDIT.read_text(encoding="utf-8")
    required = [
        "**ACCEPT.**",
        "sqrt((N-1)/N)v_E^sym",
        "sqrt(2(N-1)/N)",
        "K_d^*|g_d><g_d|K_d",
        "K_d^*K_d",
        "masked off-diagonal sum=0",
        "The R-438 exception does not apply",
        "moving marked arrays",
        "sqrt[binom(2t^d,2)/binom((2t)^d,2)]",
        "pi_all -> pi_pair:  M_R^((t-1)/2)",
        "pi_pair -> pi_disc: M_R^(t/2)",
        "E[H_NS_uS_v]=0",
        "stationary stress -> bad one-T graph row;                       NO ARROW",
        "full multiple-mixing theorem;                                  NOT PROVED",
        "The frozen primary files remain untouched.",
    ]
    for marker in required:
        assert marker in audit, marker


def main():
    check_frozen_primary()
    check_two_edge_normalizations()
    check_rank_one_versus_gram_mask()
    check_history_support_and_partition_scales()
    check_stationary_zero_pair_sector()
    check_scope_markers()
    print("R-746 independent hostile audit: ACCEPT")
    print("frozen primary and both edge-normalization ledgers: PASS")
    print("rank-one/Gram mask and R438 chronology firewalls: PASS")
    print("R738 exponents and stationary zero-pair stress: PASS")


if __name__ == "__main__":
    main()


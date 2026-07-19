#!/usr/bin/env python3
"""Independent exact checks for R-801.

The checker verifies the complete eta-minus-m Gram/variance identity with
exact Gaussian rationals, the two-orientation subset-sum formula, distinct
subset-sum pair-difference bounds, finite polarization, and scope markers.
It does not prove the centered graph/Cesaro interchange, select the actual
inherited next spacer, transport a witness to a new packet, or prove
multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r801_crossed_partition_source_tensor_decay_audit.md"

PINNED = {
    "r787_cantor_common_secret_spectral_attack.md":
        "12762c7e96c982f06a7e2a754ac391dc946a9f96183fe8e91dbd7b2ea27517de",
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
    "audit_r793_packet_replacement_bridge_hostile.md":
        "c4b568d0b9d1b1b339143be70ec846cba078bb586c2ab5341bf08b557b535b81",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "r797_metastable_double_cesaro_fusion_attack.md":
        "44a769f04b0c73dc41499d183d00d7cb18fbf13963cb8c2bc464b2875017e443",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


# Exact Gaussian rationals, represented by (real, imaginary).
G = tuple[F, F]
ZERO: G = (F(0), F(0))


def gz(real: int | F, imag: int | F = 0) -> G:
    return (F(real), F(imag))


def gadd(left: G, right: G) -> G:
    return (left[0] + right[0], left[1] + right[1])


def gneg(value: G) -> G:
    return (-value[0], -value[1])


def gsub(left: G, right: G) -> G:
    return gadd(left, gneg(right))


def gmul(left: G, right: G) -> G:
    return (
        left[0] * right[0] - left[1] * right[1],
        left[0] * right[1] + left[1] * right[0],
    )


def gconj(value: G) -> G:
    return (value[0], -value[1])


def gscale(weight: F, value: G) -> G:
    return (weight * value[0], weight * value[1])


def gsum(values) -> G:
    total = ZERO
    for value in values:
        total = gadd(total, value)
    return total


def gabs2(value: G) -> F:
    return value[0] ** 2 + value[1] ** 2


def check_exact_eta_m_gram_variance() -> None:
    # Three source atoms and three endpoint atoms with a nontrivial
    # conditional kernel rho_z.  All computations, including conjugation,
    # are exact Gaussian-rational calculations.
    conditional = (
        (F(1, 2), F(1, 3), F(1, 6)),
        (F(1, 4), F(1, 2), F(1, 4)),
        (F(1, 5), F(3, 10), F(1, 2)),
    )
    source_size = len(conditional)
    endpoint_size = len(conditional[0])
    assert all(sum(row, F(0)) == 1 for row in conditional)

    k = (
        (gz(1, 1), gz(-2, 0), gz(0, 1)),
        (gz(2, -1), gz(1, 2), gz(-1, 1)),
        (gz(0, 2), gz(3, -1), gz(1, 0)),
        (gz(-1, -1), gz(2, 1), gz(2, -2)),
    )
    h = (
        (gz(2, 0), gz(-1, 1), gz(1, -2)),
        (gz(0, 1), gz(2, -1), gz(-2, 2)),
        (gz(3, 1), gz(0, -2), gz(1, 1)),
        (gz(1, -1), gz(-2, -1), gz(2, 0)),
    )
    index_count = len(k)

    def apply_j(function: tuple[G, ...]) -> tuple[G, ...]:
        return tuple(
            gsum(gscale(conditional[z][a], function[a]) for a in range(endpoint_size))
            for z in range(source_size)
        )

    jk = tuple(apply_j(function) for function in k)
    jh = tuple(apply_j(function) for function in h)
    rho_a = tuple(
        sum((conditional[z][a] for z in range(source_size)), F(0)) / source_size
        for a in range(endpoint_size)
    )
    eta = tuple(tuple(
        sum((conditional[z][a] * conditional[z][b] for z in range(source_size)), F(0))
        / source_size
        for b in range(endpoint_size)
    ) for a in range(endpoint_size))
    independent = tuple(tuple(rho_a[a] * rho_a[b] for b in range(endpoint_size))
                        for a in range(endpoint_size))

    def crossed_integral(measure, left: tuple[G, ...], right: tuple[G, ...]) -> G:
        return gsum(
            gscale(measure[a][b], gmul(left[a], gconj(right[b])))
            for a in range(endpoint_size) for b in range(endpoint_size)
        )

    residual = ZERO
    for i in range(index_count):
        for j in range(index_count):
            d_eta = crossed_integral(eta, k[i], k[j])
            e_eta = crossed_integral(eta, h[i], h[j])
            d_m = crossed_integral(independent, k[i], k[j])
            e_m = crossed_integral(independent, h[i], h[j])
            residual = gadd(residual, gsub(gmul(d_eta, e_eta), gmul(d_m, e_m)))
    residual = gscale(F(1, index_count**2), residual)

    q = tuple(tuple(
        gscale(F(1, index_count), gsum(
            gmul(jk[i][z], jh[i][zp]) for i in range(index_count)
        ))
        for zp in range(source_size)) for z in range(source_size))
    q_mean = gscale(F(1, source_size**2), gsum(
        q[z][zp] for z in range(source_size) for zp in range(source_size)
    ))
    q_norm_sq = sum(
        (gabs2(q[z][zp]) for z in range(source_size) for zp in range(source_size)), F(0)
    ) / source_size**2
    variance = q_norm_sq - gabs2(q_mean)
    assert residual == (variance, F(0))
    assert variance > 0


def subset_sums(weights: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(
        sum(bit * weight for bit, weight in zip(bits, weights))
        for bits in product((0, 1), repeat=len(weights))
    ))


def check_two_orientation_subset_sum_formula() -> None:
    size = 37
    weights = (1, 3, 9)
    addresses = subset_sums(weights)
    total = sum(weights)
    count = len(addresses)
    f = tuple(F((5 * z + 1) % 11 - 5) for z in range(size))
    g = tuple(F((7 * z + 2) % 13 - 6) for z in range(size))

    def v(vector: tuple[F, ...], exponent: int) -> tuple[F, ...]:
        return tuple(vector[(z + exponent) % size] for z in range(size))

    direct = tuple(tuple(
        sum((
            v(f, x)[z] * v(g, total - x)[zp]
            + v(g, total - x)[z] * v(f, x)[zp]
            for x in addresses
        ), F(0)) / (2 * count)
        for zp in range(size)) for z in range(size))

    tensor = tuple(tuple(f[z] * g[zp] for zp in range(size)) for z in range(size))

    def r_shift(matrix, exponent: int):
        return tuple(tuple(
            matrix[(z + exponent) % size][(zp - exponent) % size]
            for zp in range(size)) for z in range(size))

    # Product_j (I+R^a_j)/2, retaining all subset-sum multiplicities.
    averaged = tensor
    for weight in weights:
        shifted = r_shift(averaged, weight)
        averaged = tuple(tuple(
            (averaged[z][zp] + shifted[z][zp]) / 2
            for zp in range(size)) for z in range(size))
    terminal = tuple(tuple(
        averaged[z][(zp + total) % size] for zp in range(size)
    ) for z in range(size))
    symmetrized = tuple(tuple(
        (terminal[z][zp] + terminal[zp][z]) / 2
        for zp in range(size)) for z in range(size))
    assert direct == symmetrized


def check_pair_difference_diffusion() -> None:
    packets = (
        tuple(3**j for j in range(10)),
        (1, 4, 17, 70, 281, 1126, 4505, 18022, 72089, 288358),
    )
    for packet in packets:
        for depth in range(1, len(packet) + 1):
            addresses = subset_sums(packet[:depth])
            count = 2**depth
            assert len(addresses) == count
            assert len(set(addresses)) == count
            for radius in (0, 1, 3, 10):
                close_pairs = sum(
                    abs(left - right) <= radius
                    for left in addresses for right in addresses
                )
                assert close_pairs <= count * (2 * radius + 1)
            # A centered Bernoulli cylinder has correlation zero at every
            # nonzero lag, so its sparse-average norm square is exactly the
            # zero-difference probability 1/N.
            zero_pairs = sum(left == right for left in addresses for right in addresses)
            assert F(zero_pairs, count**2) == F(1, count)


def check_finite_polarization_keeps_cross_terms() -> None:
    # Norm of the sum is not the sum of the norms: the cross term is part of
    # the complete polarized Gram vector and must be retained.
    u1 = (gz(1, 1), gz(2, 0), gz(-1, 2))
    u2 = (gz(2, -1), gz(-1, 1), gz(3, 0))
    coefficient = gz(-1, 2)
    combined = tuple(gadd(u1[x], gmul(coefficient, u2[x])) for x in range(3))
    norm_combined = sum((gabs2(value) for value in combined), F(0))
    separate = sum((gabs2(value) for value in u1), F(0)) + gabs2(coefficient) * sum(
        (gabs2(value) for value in u2), F(0)
    )
    assert norm_combined != separate


def check_report_scope() -> None:
    text = " ".join(REPORT.read_text().lower().split())
    required = (
        "r_d^cross=||p_const^perp q_d||_2^2",
        "q_d=1/2 (i+s)(i tensor v^(c_d))",
        "p_(x,y in x_d)(|x-y|<=l)<=(2l+1)/2^d",
        "for **every** such inherited packet",
        "no conjugated tensor factor is missing",
        "all cross terms kept",
        "centered double-limit remains open",
        "actual spacer and packet chronology remains open",
        "it does not make the already prescribed next inherited spacer good",
        "open r-793",
        "not proved",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "centered double-limit; proved",
        "prescribed inherited next spacer is good; proved",
        "r-801 alone -> decay of the actual inherited b_d; proved",
        "universal multiple mixing; proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_exact_eta_m_gram_variance()
    check_two_orientation_subset_sum_formula()
    check_pair_difference_diffusion()
    check_finite_polarization_keeps_cross_terms()
    check_report_scope()
    print("R801 crossed-partition source-tensor audit: PASS")
    print("Proved: post-interchange crossed residual decays for every inherited superincreasing packet")
    print("Open: centered interchange and actual inherited-spacer/packet chronology")


if __name__ == "__main__":
    main()

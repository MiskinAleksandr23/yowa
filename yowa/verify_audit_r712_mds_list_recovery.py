#!/usr/bin/env python3
"""Independent hostile certificate for the frozen R-712 AES MDS audit."""

from __future__ import annotations

from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


MODULUS = 0x11B
L = (0, 1, 2, 4, 8, 16, 32, 64, 128)
LSET = frozenset(L)
EXPECTED_EXCEPTIONS = {
    (0x02, 0),
    (0x03, 0),
    (0x8C, 0),
    (0x8D, 0),
    (0xF6, 0),
    (0xF7, 0),
}


def polynomial_mul(left: int, right: int) -> int:
    """Raw binary-polynomial multiplication, followed by separate reduction."""
    raw = 0
    bit = 0
    while right:
        if right & 1:
            raw ^= left << bit
        right >>= 1
        bit += 1
    while raw.bit_length() > 8:
        shift = raw.bit_length() - MODULUS.bit_length()
        raw ^= MODULUS << shift
    return raw


def field_pow(value: int, exponent: int) -> int:
    answer = 1
    while exponent:
        if exponent & 1:
            answer = polynomial_mul(answer, value)
        value = polynomial_mul(value, value)
        exponent >>= 1
    return answer


def field_inv(value: int) -> int:
    assert value != 0
    return field_pow(value, 254)


def dot(left: int, right: int) -> int:
    return (left & right).bit_count() & 1


def build_adjoint() -> tuple[tuple[int, ...], ...]:
    rows = []
    for scalar in range(256):
        row = []
        images_of_basis = tuple(
            polynomial_mul(scalar, 1 << bit) for bit in range(8)
        )
        for xi in range(256):
            image = sum(dot(xi, column) << bit for bit, column in enumerate(images_of_basis))
            row.append(image)
        rows.append(tuple(row))
    return tuple(rows)


def frozen_integrity() -> None:
    root = Path(__file__).parent
    expected = {
        "mds_list_recovery_r712.md":
            "06cbe8f98402a22c149d3d5aab99a14df6698b5101a823f5477b4e4e556233e4",
        "verify_r712_mds_list_recovery.py":
            "f3df6626474a1835ec3bf9304b17299d35a6a776785819f515e00ee5b2614576",
    }
    manifest = (root / "mds_list_recovery_r712.sha256").read_text()
    for name, digest in expected.items():
        assert f"{digest}  {name}" in manifest
        assert sha256((root / name).read_bytes()).hexdigest() == digest


def field_and_adjoint_checks(adj) -> None:
    assert polynomial_mul(0x57, 0x83) == 0xC1
    for value in range(1, 256):
        assert polynomial_mul(value, field_inv(value)) == 1

    # Multiplication by every nonzero byte is a permutation.
    for scalar in range(1, 256):
        assert len({polynomial_mul(scalar, value) for value in range(256)}) == 256

    # Basis tests prove the adjoint identity for all y by bilinearity.
    for scalar in range(256):
        for xi in range(256):
            for bit in range(8):
                y = 1 << bit
                assert dot(adj[scalar][xi], y) == dot(xi, polynomial_mul(scalar, y))

    # Exhaust composition and additivity on a basis of xi.
    for c in range(256):
        for d in range(256):
            cd = polynomial_mul(c, d)
            for xi in (1, 2, 4, 8, 16, 32, 64, 128):
                assert adj[c][adj[d][xi]] == adj[cd][xi]
                assert adj[c ^ d][xi] == (adj[c][xi] ^ adj[d][xi])


def normalization_checks(adj) -> None:
    probes_b = (0, 1, 2, 128, 255)
    probes_x = (0, 1, 2, 17, 128, 255)
    a = 0xA5
    for s0 in range(256):
        for s1 in range(256):
            if s0 == s1:
                continue
            delta = s0 ^ s1
            inv_delta = field_inv(delta)
            assert polynomial_mul(s0 ^ s0, inv_delta) == 0
            assert polynomial_mul(s1 ^ s0, inv_delta) == 1
            for sx in set(probes_x + (s0, s1)):
                normalized = polynomial_mul(sx ^ s0, inv_delta)
                for b in probes_b:
                    a_prime = a ^ adj[s0][b]
                    b_prime = adj[delta][b]
                    assert (
                        a ^ adj[sx][b]
                        == a_prime ^ adj[normalized][b_prime]
                    )

    # Unique recovery of every deleted pair in one six-slope code.  The
    # displayed formula is field-generic; probes test affine right sides.
    slopes = (0, 1, 2, 3, 4, 5)
    probes = (0, 1, 2, 0x53, 0x80, 0xFF)
    for i, j in combinations(range(6), 2):
        denominator = slopes[i] ^ slopes[j]
        for total0, total1 in product(probes, repeat=2):
            yi = polynomial_mul(
                total1 ^ polynomial_mul(slopes[j], total0),
                field_inv(denominator),
            )
            yj = total0 ^ yi
            assert yi ^ yj == total0
            assert (
                polynomial_mul(slopes[i], yi)
                ^ polynomial_mul(slopes[j], yj)
                == total1
            )


def f_value(adj, slope: int, u: int, v: int) -> int:
    return u ^ adj[slope][u ^ v]


def incidence_ledger(adj):
    pairs = tuple(product(L, repeat=2))
    maxima = Counter()
    exceptions = set()
    f_tables = {}
    for slope in range(2, 256):
        values = tuple(f_value(adj, slope, u, v) for u, v in pairs)
        f_tables[slope] = values
        # Direct membership test, not the primary's increment-by-z loop.
        counts = tuple(
            sum((value ^ translate) in LSET for value in values)
            for translate in range(256)
        )
        maximum = max(counts)
        maxima[maximum] += 1
        exceptions.update(
            (slope, translate)
            for translate, count in enumerate(counts)
            if count == 19
        )
        assert all(
            count <= 15 or (slope, translate) in EXPECTED_EXCEPTIONS
            for translate, count in enumerate(counts)
        )

    assert maxima == Counter({
        9: 66,
        10: 66,
        11: 30,
        12: 50,
        13: 12,
        14: 18,
        15: 6,
        19: 6,
    })
    assert exceptions == EXPECTED_EXCEPTIONS
    return pairs, f_tables


def exceptional_fourth_slope(pairs, f_tables) -> None:
    global_maximum = 0
    witnesses = set()
    for slope, translate in sorted(EXPECTED_EXCEPTIONS):
        assert translate == 0
        first_indices = tuple(
            index for index, value in enumerate(f_tables[slope]) if value in LSET
        )
        assert len(first_indices) == 19
        for fourth in range(2, 256):
            if fourth == slope:
                continue
            restricted = tuple(f_tables[fourth][index] for index in first_indices)
            counts = tuple(
                sum((value ^ translate2) in LSET for value in restricted)
                for translate2 in range(256)
            )
            local = max(counts)
            assert local <= 12
            if local > global_maximum:
                global_maximum = local
                witnesses.clear()
            if local == global_maximum:
                witnesses.update(
                    (slope, fourth, translate2)
                    for translate2, count in enumerate(counts)
                    if count == local
                )
    assert global_maximum == 12
    assert (0x02, 0x04, 0) in witnesses


def histories_for_matching(matching):
    unequal_pairs = tuple((a, b) for a in range(3) for b in range(3) if a != b)
    out = []
    for edge_labels in product(unequal_pairs, repeat=3):
        word = [-1] * 6
        for edge, labels in zip(matching, edge_labels):
            word[edge[0]], word[edge[1]] = labels
        if tuple(word.count(label) for label in range(3)) != (2, 2, 2):
            out.append(tuple(word))
    return tuple(out)


def history_and_energy() -> None:
    p_matching = ((0, 1), (2, 3), (4, 5))
    q_matching = ((1, 2), (3, 4), (5, 0))
    hp = histories_for_matching(p_matching)
    hq = histories_for_matching(q_matching)
    assert len(hp) == len(hq) == 168
    assert 6**3 - len(hp) == 48

    addresses = {
        tuple(3 * theta[x] + eta[x] for x in range(6))
        for theta in hp
        for eta in hq
    }
    assert len(addresses) == 168**2 == 28224

    theta = (0, 1, 0, 1, 0, 1)
    eta = (1, 0, 1, 0, 1, 0)
    assert theta in hp and eta in hq
    labels = tuple(
        0 if 3 * theta[x] + eta[x] == 0
        else 1 << (3 * theta[x] + eta[x] - 1)
        for x in range(6)
    )
    assert labels == (1, 4, 1, 4, 1, 4)

    m2 = 15 * len(addresses)
    assert m2 == 423360
    assert 729**2 == 531441
    assert 729**2 - m2 == 108081
    assert m2 < 729**2
    assert Fraction(m2, 729**2) < 1

    getcontext().prec = 60
    ratio = Decimal(m2).sqrt() / Decimal(729)
    assert str(ratio).startswith("0.8925393719654952492594191867811291284")


def nonlinear_firewall(adj) -> None:
    slopes = (0, 1, 2, 3, 4, 5)
    b = 0xA7
    forbidden = {adj[slope][b] for slope in slopes}
    assert len(forbidden) == 6
    a = next(value for value in range(256) if value not in forbidden)
    annihilator = tuple(a ^ adj[slope][b] for slope in slopes)
    assert all(annihilator)

    # Verify the annihilator directly on a deterministic family of codewords.
    probes = (0, 1, 2, 0x80)
    denominator = slopes[4] ^ slopes[5]
    for prefix in product(probes, repeat=4):
        total0 = 0
        total1 = 0
        for slope, value in zip(slopes[:4], prefix):
            total0 ^= value
            total1 ^= polynomial_mul(slope, value)
        y4 = polynomial_mul(
            total1 ^ polynomial_mul(slopes[5], total0),
            field_inv(denominator),
        )
        y5 = total0 ^ y4
        word = prefix + (y4, y5)
        check0 = 0
        check1 = 0
        character_exponent = 0
        for slope, dual, value in zip(slopes, annihilator, word):
            check0 ^= value
            check1 ^= polynomial_mul(slope, value)
            character_exponent ^= dot(dual, value)
        assert check0 == check1 == 0
        assert character_exponent == 0

    # Swap two symbols of opposite value for the xi=1 Walsh character.
    def transpose_zero_one(value: int) -> int:
        if value == 0:
            return 1
        if value == 1:
            return 0
        return value

    numerator = 0
    disagreements = 0
    for value in range(256):
        old = -1 if dot(1, value) else 1
        new = -1 if dot(1, transpose_zero_one(value)) else 1
        numerator += old * new
        disagreements += old != new
    assert disagreements == 2
    assert Fraction(numerator, 256) == Fraction(63, 64)


def scope_markers() -> None:
    root = Path(__file__).parent
    primary = (root / "mds_list_recovery_r712.md").read_text()
    for marker in (
        "Coordinatewise nonlinear permutations",
        "all-odd payload `b`",
        "unrestricted R-701 transport LP",
        "63/64",
        "The unrestricted relaxed R-701 LP",
    ):
        assert marker in primary, marker

    audit = (root / "audit_r712_mds_list_recovery.md").read_text()
    for marker in (
        "normalized parity-check",
        "multipliers can be normalized",
        "nonlinear/quasigroup orthogonal arrays",
        "unrestricted R-701",
        "honest all-odd payload `b`",
        "not a value-one counterexample",
    ):
        assert marker in audit, marker


def main() -> None:
    frozen_integrity()
    adj = build_adjoint()
    field_and_adjoint_checks(adj)
    normalization_checks(adj)
    pairs, f_tables = incidence_ledger(adj)
    exceptional_fourth_slope(pairs, f_tables)
    history_and_energy()
    nonlinear_firewall(adj)
    scope_markers()
    print("Independent R-712 AES MDS list-recovery audit: PASS")
    print("class cap 15; six 19-exceptions; fourth-slope cap 12")
    print("M2=423360; norm ratio=0.892539371965495249...")
    print("nonlinear one-symbol firewall=63/64; scope checks PASS")


if __name__ == "__main__":
    main()

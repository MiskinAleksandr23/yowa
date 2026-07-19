#!/usr/bin/env python3
"""Exact finite checks for R-810.

The checker verifies the common-normalization decomposition of current
physical energy versus R-799 source-tensor variance, both signs of the
diagonal-transfer defect, unbounded diagonal amplification, and the
pairwise-independent parity covariance stress.  It does not license the
centered graph/Cesaro interchange, a diagonal trace estimate, covariance
release, packet continuation, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r810_current_energy_crossed_variance_comparison_attack.md"

PINNED = {
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r795_literal_graph_invariant_release_attack.md":
        "a658baf69f4dd0250a5ee59ff89175103ef00b6986c91283d476fb93fcd73020",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r807_two_parameter_arbitrary_block_append_attack.md":
        "d2e017f54b24a43f431ffc32140b4552ec78e1c3dc2f7b9b4a3f54954238da5c",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def average(values: list[Fraction]) -> Fraction:
    return sum(values, Fraction(0)) / len(values)


def centered(values: list[Fraction]) -> list[Fraction]:
    mean = average(values)
    return [value - mean for value in values]


def norm_source(values: list[Fraction]) -> Fraction:
    return average([value * value for value in values])


def norm_tensor(matrix: list[list[Fraction]]) -> Fraction:
    return average([value * value for row in matrix for value in row])


def inner_source(left: list[Fraction], right: list[Fraction]) -> Fraction:
    return average([x * y for x, y in zip(left, right)])


def check_exact_current_vs_variance_decomposition() -> None:
    source_size = 5
    packet_size = 4
    a = [
        [Fraction((x + 2) * (z - 1) + (z * z) % 3 - 2)
         for z in range(source_size)]
        for x in range(packet_size)
    ]
    b = [
        [Fraction((2 * x - 1) * (z + 1) - (x * z) % 4)
         for z in range(source_size)]
        for x in range(packet_size)
    ]
    covariance = [
        [Fraction(((-1) ** (x + z)) * (1 + (x * z) % 3), 3)
         for z in range(source_size)]
        for x in range(packet_size)
    ]

    S = [[
        sum((a[x][z] * b[x][w] + b[x][z] * a[x][w]
             for x in range(packet_size)), Fraction(0))
        / (2 * packet_size)
        for w in range(source_size)
    ] for z in range(source_size)]
    mean_S = average([value for row in S for value in row])
    S0 = [[value - mean_S for value in row] for row in S]

    diag = centered([S0[z][z] for z in range(source_size)])
    c_bar = [
        sum((covariance[x][z] for x in range(packet_size)), Fraction(0))
        / packet_size
        for z in range(source_size)
    ]
    c0 = centered(c_bar)

    r_bar = [
        sum((a[x][z] * b[x][z] + covariance[x][z]
             for x in range(packet_size)), Fraction(0))
        / packet_size
        for z in range(source_size)
    ]
    current = centered(r_bar)
    reconstructed = [x + y for x, y in zip(diag, c0)]
    assert current == reconstructed

    current_energy = norm_source(current)
    crossed_variance = norm_tensor(S0)
    difference = current_energy - crossed_variance
    expanded_difference = (
        norm_source(diag) - crossed_variance
        + 2 * inner_source(diag, c0)
        + norm_source(c0)
    )
    assert difference == expanded_difference


def check_diagonal_transfer_both_signs() -> None:
    # Positive amplification: S(z,w)=1_(z=w) h(z), h centered and |h|=1.
    for size in (2, 4, 8, 16, 32):
        h = [Fraction(1 if z % 2 == 0 else -1) for z in range(size)]
        S = [[Fraction(int(z == w)) * h[z] for w in range(size)]
             for z in range(size)]
        assert average([value for row in S for value in row]) == 0
        tensor_energy = norm_tensor(S)
        diagonal = centered([S[z][z] for z in range(size)])
        diagonal_energy = norm_source(diagonal)
        assert tensor_energy == Fraction(1, size)
        assert diagonal_energy == 1
        assert diagonal_energy / tensor_energy == size
        assert diagonal_energy - tensor_energy > 0

    # Negative defect: symmetric, mean zero, zero diagonal.
    S_minus = [
        [Fraction(0), Fraction(1), Fraction(-1)],
        [Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(-1), Fraction(0), Fraction(0)],
    ]
    assert all(S_minus[z][w] == S_minus[w][z]
               for z in range(3) for w in range(3))
    assert average([value for row in S_minus for value in row]) == 0
    assert norm_tensor(S_minus) == Fraction(4, 9)
    assert norm_source(centered([S_minus[z][z] for z in range(3)])) == 0


def check_parity_covariance_stress() -> None:
    # Uniform atoms (Z,A), B=ZA.  Verify all proper pairs are uniform.
    atoms = []
    for z, a in product((-1, 1), repeat=2):
        b = z * a
        atoms.append((z, a, b))

    for left, right in ((0, 1), (0, 2), (1, 2)):
        counts = {(x, y): 0 for x, y in product((-1, 1), repeat=2)}
        for atom in atoms:
            counts[(atom[left], atom[right])] += 1
        assert set(counts.values()) == {1}

    # Conditional expectations over the endpoint fiber A at fixed Z.
    conditional_JA = []
    conditional_JB = []
    conditional_JAB = []
    for z in (-1, 1):
        fiber = [(a, z * a) for a in (-1, 1)]
        conditional_JA.append(average([Fraction(a) for a, _ in fiber]))
        conditional_JB.append(average([Fraction(b) for _, b in fiber]))
        conditional_JAB.append(average([Fraction(a * b) for a, b in fiber]))
    assert conditional_JA == [0, 0]
    assert conditional_JB == [0, 0]
    assert conditional_JAB == [-1, 1]

    # Hence S^0=0 and Rfac=0, while c=B=Z has unit energy.
    S0 = [[Fraction(0), Fraction(0)],
          [Fraction(0), Fraction(0)]]
    assert norm_tensor(S0) == 0
    covariance = conditional_JAB
    assert norm_source(centered(covariance)) == 1

    # Direct eta-minus-m check for f=AB=Z: eta replicas share Z; m
    # replicas have independent Z labels.
    eta_integral = average([
        Fraction((a * (z * a)) * (a2 * (z * a2)))
        for z in (-1, 1) for a in (-1, 1) for a2 in (-1, 1)
    ])
    m_integral = average([
        Fraction((a * (z * a)) * (a2 * (z2 * a2)))
        for z in (-1, 1) for a in (-1, 1)
        for z2 in (-1, 1) for a2 in (-1, 1)
    ])
    assert eta_integral == 1
    assert m_integral == 0
    assert eta_integral - m_integral == 1


def check_complete_symmetrized_normalization() -> None:
    # Directly verify Diag of the 2N-entry swapped catalogue equals the
    # N-entry physical product average.
    source_size = 6
    packet_size = 5
    a = [[Fraction((x + 1) * (z - 2)) for z in range(source_size)]
         for x in range(packet_size)]
    b = [[Fraction((z + 1) * (3 - x) + z * x) for z in range(source_size)]
         for x in range(packet_size)]
    for z in range(source_size):
        physical_factor_average = sum((a[x][z] * b[x][z]
                                       for x in range(packet_size)), Fraction(0)) / packet_size
        swapped_diagonal = sum((
            a[x][z] * b[x][z] + b[x][z] * a[x][z]
            for x in range(packet_size)
        ), Fraction(0)) / (2 * packet_size)
        assert swapped_diagonal == physical_factor_average


def check_report_scope() -> None:
    text = REPORT.read_text().lower()
    required = (
        "b_x=p_0[diag s_x^0+c_x]",
        "||b_x||_2^2-r_x^fac",
        "conditional covariance",
        "diag:l2(mu tensor mu)->l2(mu)",
        "1-1/n>0",
        "-4/9<0",
        "a_x=b_x=0",
        "g_current-diagonal-covariance-release",
        "r-803 does not control",
        "open r-804",
        "global theorem;",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "missing current term\n+ -> only one nonnegative residual;                               proved",
        "source diagonal on finite symmetric tensors\n+ -> bounded l2(mu tensor mu)-to-l2(mu) map;                       proved",
        "proper source/role and role/role pair faces\n+ -> fiber covariance c_x vanishes;                               proved",
        "g_current-diagonal-covariance-release;                            proved",
        "global theorem;                                                   proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_exact_current_vs_variance_decomposition()
    check_complete_symmetrized_normalization()
    check_diagonal_transfer_both_signs()
    check_parity_covariance_stress()
    check_report_scope()
    print("R810 current-energy/crossed-variance comparison checks: OPEN")
    print("Certified: exact decomposition, both diagonal signs, parity covariance firewall")
    print("Remaining: graph-specific diagonal+covariance release on phase-persistent subcubes")


if __name__ == "__main__":
    main()

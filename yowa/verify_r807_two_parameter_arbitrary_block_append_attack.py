#!/usr/bin/env python3
"""Exact finite checks for R-807.

The checker verifies the `(g,h)` append algebra, endpoint tensor exponent
factorization, inherited ternary torsion, iid/distinct pair-energy
identities, Jensen for fair pair laws, and the multi-block Walsh/noise
decomposition.  It does not prove a graph/Cesaro cofinal fusion, physical
current-energy release, marked continuation, or multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import cmath
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r807_two_parameter_arbitrary_block_append_attack.md"

PINNED = {
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
    "r794_direct_adaptive_physical_diagonal_attack.md":
        "deb17d4fd62399fc7e9243337f8d632f8f1e90a73dbc60a8b594647b07ae3602",
    "r799_crossed_partition_gram_variance_attack.md":
        "f538e0566694f5762741fa608aa34cd026636db2a28e69bf4ea92ac6f3048933",
    "r803_centered_four_row_cesaro_interchange_attack.md":
        "d8bee5ebd4e091ced15bcb17d277034ef245b9c42eedb4d514641ee15a75557b",
    "r804_positive_block_subcube_packet_bridge_attack.md":
        "338653902d7f523c60249dde0fa505fdf35d61783d8775e593d4383b3ee8475c",
    "r805_complete_energy_convexification_minimax_attack.md":
        "57d41a0fc859474c33333d1c4859f856d43db88ba339d677ddcd0cff622bedeb",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, (name, expected, sha(ROOT / name))


def bits(length: int) -> list[tuple[int, ...]]:
    return list(product((0, 1), repeat=length))


def check_parameter_and_exponent_algebra() -> None:
    for total in range(1, 80):
        for u in range(total + 1):
            for v in range(total + 1):
                g = v - u
                h_a = total - 2 * u
                h_b = total - 2 * v
                assert h_a - 2 * g == h_b
                assert 2 * g == h_a - h_b
                assert (v == total - u) == (h_a == g and h_b == -g)

    # Exponent form of
    # (I x W^(C+T)) R^(x+q) = W^(x+q) x W^(C+T-x-q).
    for prefix_total in range(0, 15):
        for block_total in range(1, 15):
            for x in range(0, 12):
                for q in range(0, block_total + 1):
                    left_exponents = (x + q,
                                      prefix_total + block_total - x - q)
                    factored_exponents = (x + q,
                                          prefix_total + block_total - (x + q))
                    assert left_exponents == factored_exponents


def check_physical_recursion_in_toy_covariant_model() -> None:
    # Y(s,t)=z^s phi(t-s) obeys Y(s+q,t+q)=z^qY(s,t).
    z = cmath.exp(2j * cmath.pi / 101)

    def phi(k: int) -> complex:
        return complex((k * k + 3 * k + 11) % 17,
                       (5 * k * k - 2 * k + 7) % 19)

    def Y(s: int, t: int) -> complex:
        return z ** s * phi(t - s)

    X = (0, 2, 9, 11)
    prefix_total = 14

    def H(offset: int) -> complex:
        return sum((Y(x, prefix_total - x + offset) for x in X), 0j) / len(X)

    for total in (4, 13, 40):
        for u, v in ((0, total), (1, 3), (total // 3, total // 2)):
            if not (0 <= u <= total and 0 <= v <= total):
                continue
            direct = sum((
                Y(x + u, prefix_total + total - x - u)
                + Y(x + v, prefix_total + total - x - v)
                for x in X
            ), 0j) / (2 * len(X))
            g = v - u
            h = total - 2 * u
            recursed = z ** u * (H(h) + z ** g * H(h - 2 * g)) / 2
            assert abs(direct - recursed) < 1e-9


def check_ternary_torsion() -> None:
    for start in range(1, 7):
        local_weights = tuple(3 ** (start + j) for j in range(4))
        total = sum(local_weights)
        times = [sum(bit * weight for bit, weight in zip(word, local_weights))
                 for word in bits(4)]
        for u in times:
            for v in times:
                g = v - u
                assert total % 3 == 0
                assert u % 3 == 0
                assert v % 3 == 0
                assert g % 3 == 0
                # On a primitive cube-root R-sector, both spectral powers
                # are therefore exactly one.
                assert u % 3 == g % 3 == 0


def dot(x: tuple[Fraction, ...], y: tuple[Fraction, ...]) -> Fraction:
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def add(x: tuple[Fraction, ...], y: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(a + b for a, b in zip(x, y))


def scale(c: Fraction, x: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(c * a for a in x)


def mean(vectors: list[tuple[Fraction, ...]]) -> tuple[Fraction, ...]:
    result = tuple(Fraction(0) for _ in vectors[0])
    for vector in vectors:
        result = add(result, vector)
    return scale(Fraction(1, len(vectors)), result)


def check_pair_energy_identities() -> None:
    vectors = [
        (Fraction(2 * q - 3), Fraction(q * q - 2), Fraction((-1) ** q))
        for q in range(7)
    ]
    N = len(vectors)
    mu = mean(vectors)
    D = sum((dot(z, z) for z in vectors), Fraction(0)) / N
    variance = sum((dot(add(z, scale(-1, mu)), add(z, scale(-1, mu)))
                    for z in vectors), Fraction(0)) / N
    assert D == dot(mu, mu) + variance

    iid_energy = sum((
        dot(scale(Fraction(1, 2), add(x, y)),
            scale(Fraction(1, 2), add(x, y)))
        for x in vectors for y in vectors
    ), Fraction(0)) / (N * N)
    assert iid_energy == Fraction(1, 2) * D + Fraction(1, 2) * dot(mu, mu)
    assert iid_energy == dot(mu, mu) + Fraction(1, 2) * variance

    distinct_energy = sum((
        dot(scale(Fraction(1, 2), add(vectors[i], vectors[j])),
            scale(Fraction(1, 2), add(vectors[i], vectors[j])))
        for i in range(N) for j in range(N) if i != j
    ), Fraction(0)) / (N * (N - 1))
    expected_distinct = (
        Fraction(N - 2, 2 * (N - 1)) * D
        + Fraction(N, 2 * (N - 1)) * dot(mu, mu)
    )
    assert distinct_energy == expected_distinct
    assert distinct_energy >= dot(mu, mu)

    # Complement coupling is another fair selected-endpoint law; Jensen
    # survives despite strong dependence.
    complement_energy = sum((
        dot(scale(Fraction(1, 2), add(vectors[i], vectors[N - 1 - i])),
            scale(Fraction(1, 2), add(vectors[i], vectors[N - 1 - i])))
        for i in range(N)
    ), Fraction(0)) / N
    complement_mean = mean([
        scale(Fraction(1, 2), add(vectors[i], vectors[N - 1 - i]))
        for i in range(N)
    ])
    assert complement_mean == mu
    assert complement_energy >= dot(mu, mu)


def subsets(size: int) -> list[tuple[int, ...]]:
    result: list[tuple[int, ...]] = []
    for count in range(size + 1):
        result.extend(combinations(range(size), count))
    return result


def check_multiblock_walsh_noise_identity() -> None:
    dimension = 4
    omega = bits(dimension)

    def F(word: tuple[int, ...]) -> tuple[Fraction, Fraction]:
        return (
            Fraction(2 + sum((j + 1) * bit for j, bit in enumerate(word))
                     + 3 * word[0] * word[2]),
            Fraction((-1) ** sum(word) * (1 + 2 * word[1])
                     + word[0] * word[3]),
        )

    # Walsh coefficients are the Hoeffding components for binary blocks.
    coefficients: dict[tuple[int, ...], tuple[Fraction, Fraction]] = {}
    for S in subsets(dimension):
        values = []
        for word in omega:
            character = (-1) ** sum(word[j] for j in S)
            values.append(scale(Fraction(character), F(word)))
        coefficients[S] = mean(values)
    rhs = sum((Fraction(1, 2 ** len(S)) * dot(value, value)
               for S, value in coefficients.items()), Fraction(0))

    # Enumerate iid endpoint pairs in each block.  A sampled subcube mean is
    # the average over all selectors.
    accumulated = Fraction(0)
    sample_count = 0
    endpoint_options = list(product((0, 1), repeat=2))
    for sampled_pairs in product(endpoint_options, repeat=dimension):
        selected_values = []
        for selector in bits(dimension):
            word = tuple(sampled_pairs[j][selector[j]]
                         for j in range(dimension))
            selected_values.append(F(word))
        barycenter = mean(selected_values)
        accumulated += dot(barycenter, barycenter)
        sample_count += 1
    lhs = accumulated / sample_count
    assert lhs == rhs

    full_mean = coefficients[tuple()]
    assert lhs >= dot(full_mean, full_mean)


def check_report_scope() -> None:
    text = REPORT.read_text().lower()
    required = (
        "1/2[h_d(h)+v^g h_d(h-2g)]",
        "r^u (i+r^g)/2",
        "2g=h_a-h_b",
        "primitive cube-root",
        "1/2 d+1/2||mu||^2",
        "(n-2)/(2(n-1)) d",
        "e_z||b_z||^2",
        "hoeffding energy formula",
        "one-configuration physical",
        "g_block-subcube-current-energy-release",
        "open r-803",
        "global theorem;",
    )
    for phrase in required:
        assert phrase in text, phrase
    forbidden = (
        "apparent h parameter\n+ -> second independent riesz contraction;                      proved",
        "source centering\n+ -> removes block-coordinate barycenter component;              proved",
        "two-parameter arbitrary-pair append\n+ -> closes marked packet persistence;                            proved",
        "global theorem;                                                  proved",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_parameter_and_exponent_algebra()
    check_physical_recursion_in_toy_covariant_model()
    check_ternary_torsion()
    check_pair_energy_identities()
    check_multiblock_walsh_noise_identity()
    check_report_scope()
    print("R807 two-parameter arbitrary-block append checks: OPEN")
    print("Certified: exact recursion/factorization, torsion, energy and noise ledgers")
    print("Remaining: centered cofinal fusion and current physical energy release")


if __name__ == "__main__":
    main()

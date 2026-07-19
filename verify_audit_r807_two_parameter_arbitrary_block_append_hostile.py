#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-807 bundle.

This checker pins the primary bundle, rederives the append and tensor
exponents, tests cube-root torsion in exact Eisenstein arithmetic, verifies
iid/without-replacement energies, and enumerates the Hoeffding identity on
a nonbinary product alphabet.  It certifies no graph-origin release or
multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY_REPORT = ROOT / "r807_two_parameter_arbitrary_block_append_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r807_two_parameter_arbitrary_block_append_attack.py"
PRIMARY_MANIFEST = ROOT / "two_parameter_arbitrary_block_append_r807.sha256"
AUDIT_REPORT = ROOT / "audit_r807_two_parameter_arbitrary_block_append_hostile.md"

PINNED = {
    "r807_two_parameter_arbitrary_block_append_attack.md":
        "d2e017f54b24a43f431ffc32140b4552ec78e1c3dc2f7b9b4a3f54954238da5c",
    "verify_r807_two_parameter_arbitrary_block_append_attack.py":
        "2384097a3a8189a7b1fcb93de7bed12408c378de4d5a738f56d74feadf66ece7",
    "two_parameter_arbitrary_block_append_r807.sha256":
        "04e99ae7fe196bf5570fdcd8949c3bfcc133cc74f39f1f82df6dfd8c2a99676a",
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


def check_pins_and_primary_manifest() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name
    for raw_line in PRIMARY_MANIFEST.read_text().splitlines():
        expected, name = raw_line.split(maxsplit=1)
        assert sha(ROOT / name) == expected, name


def check_append_and_tensor_exponents() -> None:
    for prefix_total in range(0, 12):
        for block_total in range(1, 30):
            for u in range(block_total + 1):
                for v in range(block_total + 1):
                    g = v - u
                    h = block_total - 2 * u
                    assert h - 2 * g == block_total - 2 * v
                    assert 2 * g == h - (block_total - 2 * v)
                    assert (v == block_total - u) == (
                        h == g and block_total - 2 * v == -g
                    )
                    for x in (0, 1, 5, 17):
                        for q in (u, v):
                            literal = (
                                x + q,
                                prefix_total + block_total - x - q,
                            )
                            factored = (
                                x + q,
                                prefix_total + block_total - (x + q),
                            )
                            assert literal == factored


# Exact arithmetic in Q[zeta]/(zeta^2+zeta+1).  A pair (a,b) means a+b*zeta.
Eisenstein = tuple[Fraction, Fraction]


def emul(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def epower(exponent: int) -> Eisenstein:
    residue = exponent % 3
    if residue == 0:
        return (Fraction(1), Fraction(0))
    if residue == 1:
        return (Fraction(0), Fraction(1))
    return (Fraction(-1), Fraction(-1))


def eadd(x: Eisenstein, y: Eisenstein) -> Eisenstein:
    return (x[0] + y[0], x[1] + y[1])


def escale(c: Fraction, x: Eisenstein) -> Eisenstein:
    return (c * x[0], c * x[1])


def check_exact_ternary_torsion() -> None:
    one = (Fraction(1), Fraction(0))
    for start in range(1, 6):
        weights = tuple(3 ** (start + j) for j in range(5))
        times = [sum(bit * weight for bit, weight in zip(word, weights))
                 for word in product((0, 1), repeat=len(weights))]
        for u in times:
            for v in times:
                g = v - u
                assert u % 3 == v % 3 == g % 3 == 0
                riesz_factor = escale(Fraction(1, 2),
                                      eadd(one, epower(g)))
                scalar = emul(epower(u), riesz_factor)
                assert scalar == one


Vector = tuple[Fraction, ...]


def vadd(x: Vector, y: Vector) -> Vector:
    return tuple(a + b for a, b in zip(x, y))


def vscale(c: Fraction, x: Vector) -> Vector:
    return tuple(c * a for a in x)


def vdot(x: Vector, y: Vector) -> Fraction:
    return sum((a * b for a, b in zip(x, y)), Fraction(0))


def vmean(values: list[Vector]) -> Vector:
    total = tuple(Fraction(0) for _ in values[0])
    for value in values:
        total = vadd(total, value)
    return vscale(Fraction(1, len(values)), total)


def check_energy_identities_independently() -> None:
    for size in (2, 3, 5, 9):
        vectors = [
            (Fraction(i * i - 3 * i + 1),
             Fraction((-1) ** i * (i + 2)),
             Fraction(2 * i - 5, 3))
            for i in range(size)
        ]
        mu = vmean(vectors)
        D = sum((vdot(z, z) for z in vectors), Fraction(0)) / size
        mu2 = vdot(mu, mu)

        iid = sum((
            vdot(vscale(Fraction(1, 2), vadd(x, y)),
                 vscale(Fraction(1, 2), vadd(x, y)))
            for x in vectors for y in vectors
        ), Fraction(0)) / (size * size)
        assert iid == Fraction(1, 2) * D + Fraction(1, 2) * mu2
        assert iid >= mu2

        distinct = sum((
            vdot(vscale(Fraction(1, 2), vadd(vectors[i], vectors[j])),
                 vscale(Fraction(1, 2), vadd(vectors[i], vectors[j])))
            for i in range(size) for j in range(size) if i != j
        ), Fraction(0)) / (size * (size - 1))
        claimed = (Fraction(size - 2, 2 * (size - 1)) * D
                   + Fraction(size, 2 * (size - 1)) * mu2)
        assert distinct == claimed
        assert distinct >= mu2


def all_subsets(size: int) -> list[tuple[int, ...]]:
    result: list[tuple[int, ...]] = []
    for count in range(size + 1):
        result.extend(combinations(range(size), count))
    return result


def check_nonbinary_hoeffding_identity() -> None:
    alphabets = (tuple(range(2)), tuple(range(3)), tuple(range(2)))
    words = list(product(*alphabets))
    dimension = len(alphabets)

    def F(word: tuple[int, ...]) -> Vector:
        x, y, z = word
        return (
            Fraction(2 + 3 * x - y + 2 * z + x * y - 2 * y * z),
            Fraction((-1) ** (x + z) * (y + 1) + x * y * z),
            Fraction(x - 2 * y + 4 * z + x * z, 2),
        )

    # Conditional mean given the coordinates in T, evaluated at word.
    def conditional(T: tuple[int, ...], word: tuple[int, ...]) -> Vector:
        compatible = [candidate for candidate in words
                      if all(candidate[i] == word[i] for i in T)]
        return vmean([F(candidate) for candidate in compatible])

    components: dict[tuple[int, ...], dict[tuple[int, ...], Vector]] = {}
    for S in all_subsets(dimension):
        values: dict[tuple[int, ...], Vector] = {}
        for word in words:
            total = (Fraction(0), Fraction(0), Fraction(0))
            for T in all_subsets(len(S)):
                actual_T = tuple(S[i] for i in T)
                sign = Fraction((-1) ** (len(S) - len(actual_T)))
                total = vadd(total, vscale(sign, conditional(actual_T, word)))
            values[word] = total
        components[S] = values

    # Reconstruction and orthogonality.
    for word in words:
        reconstructed = (Fraction(0), Fraction(0), Fraction(0))
        for S in components:
            reconstructed = vadd(reconstructed, components[S][word])
        assert reconstructed == F(word)
    subset_list = list(components)
    for i, S in enumerate(subset_list):
        for T in subset_list[i + 1:]:
            cross = sum((vdot(components[S][word], components[T][word])
                         for word in words), Fraction(0)) / len(words)
            assert cross == 0

    rhs = Fraction(0)
    for S, values in components.items():
        component_norm = sum((vdot(values[word], values[word])
                              for word in words), Fraction(0)) / len(words)
        rhs += Fraction(1, 2 ** len(S)) * component_norm

    # Enumerate two iid endpoints in every nonbinary block and the full
    # selector cube.
    pair_options = [list(product(alphabet, repeat=2)) for alphabet in alphabets]
    accumulated = Fraction(0)
    sample_count = 0
    for sampled_pairs in product(*pair_options):
        selected = []
        for selector in product((0, 1), repeat=dimension):
            word = tuple(sampled_pairs[i][selector[i]]
                         for i in range(dimension))
            selected.append(F(word))
        barycenter = vmean(selected)
        accumulated += vdot(barycenter, barycenter)
        sample_count += 1
    lhs = accumulated / sample_count
    assert lhs == rhs

    full_mean = vmean([F(word) for word in words])
    assert lhs >= vdot(full_mean, full_mean)


def check_primary_and_audit_scope() -> None:
    primary = PRIMARY_REPORT.read_text().lower()
    required_primary = (
        "the honest outcome is an exact no-go for this shortcut",
        "there is no factor indexed independently by `h`",
        "r-794's exact complement-pair",
        "g_centered-four-row-cofinal-fejer-fusion;                        open r-803",
        "g_block-subcube-current-energy-release;                          open r-804",
        "two-parameter arbitrary-pair append\n -> closes marked packet persistence;                            no",
        "global theorem;                                                  open",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase
    forbidden_primary = (
        "apparent h parameter\n -> second independent riesz contraction;                      proved",
        "source centering\n -> removes block-coordinate barycenter component;              proved",
        "two-parameter arbitrary-pair append\n -> closes marked packet persistence;                            proved",
        "global theorem;                                                  proved",
    )
    for phrase in forbidden_primary:
        assert phrase not in primary, phrase

    # Record the checker-only finding without treating it as a mathematical
    # failure.
    primary_checker = PRIMARY_CHECKER.read_text()
    assert '"apparent h parameter\\n+ ->' in primary_checker

    audit = AUDIT_REPORT.read_text().lower()
    for phrase in (
        "**pass.**",
        "nonmaterial checker defect",
        "general finite-alphabet hoeffding",
        "primary bundle is left unchanged",
        "global theorem;",
        "open r-803",
        "open r-804",
    ):
        assert phrase in audit, phrase
    assert "global theorem;                                                   proved" not in audit


def main() -> None:
    check_pins_and_primary_manifest()
    check_append_and_tensor_exponents()
    check_exact_ternary_torsion()
    check_energy_identities_independently()
    check_nonbinary_hoeffding_identity()
    check_primary_and_audit_scope()
    print("R807 hostile audit checks: PASS")
    print("Certified independently: recursion, tensor gap, torsion, energies, nonbinary Hoeffding")
    print("Nonmaterial: ineffective '+' scope prefixes in primary checker")


if __name__ == "__main__":
    main()

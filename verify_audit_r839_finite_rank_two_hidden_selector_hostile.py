#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-839 bundle.

The checker pins the primary bundle and verifies switch-mask/free-orbit
typing, the mixed-(2,1) Fourier firewall, the D=2C+E and carry identities,
the private hidden parity in the nonmixing period-eight scope stress, and
the adjacent-phase centered rank-one product.

It does not prove that mixing supplies switch richness, makes the hidden
parity private, exposes an adjacent phase, realizes scalar-power graph
origin, or proves multiple mixing.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as F
import hashlib
from itertools import product
from math import log
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r839_finite_rank_two_hidden_selector_hostile.md"

PINNED = {
    "r839_finite_rank_two_hidden_selector_attack.md":
        "e0b20df7b9659327007fe1c5ad69a12909fd254e1e783d6ebdb6ca32b24e0d52",
    "verify_r839_finite_rank_two_hidden_selector_attack.py":
        "f9e9c3c99b198b744c7b3373e2fba486377785b8b9c0e1039df535a4e8e93362",
    "finite_rank_two_hidden_selector_r839.sha256":
        "0fe951f0a3d5e2af4de8acc45037bf8809074c9a20e01cf24724d5f4252f2776",
    "r834_finite_selector_process_privacy_attack.md":
        "aebd6b8a4239914460136b12046cccf3bb3d633370d7e94b375fbce906b70052",
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


SIGN = (1, 1, -1, -1)


def sign_code(value: int) -> int:
    return SIGN[value % 4]


def xor(left, right):
    return tuple(a ^ b for a, b in zip(left, right))


def span(generators, width: int):
    space = {(0,) * width}
    for generator in generators:
        space |= {xor(vector, generator) for vector in tuple(space)}
    return tuple(sorted(space))


def binary_rank(vectors, width: int) -> int:
    work = [sum(bit << index for index, bit in enumerate(vector))
            for vector in vectors]
    rank = 0
    for column in range(width):
        pivot = next((row for row in range(rank, len(work))
                      if (work[row] >> column) & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for row in range(len(work)):
            if row != rank and ((work[row] >> column) & 1):
                work[row] ^= work[rank]
        rank += 1
    return rank


def real_rank(matrix) -> int:
    work = [[F(entry) for entry in row] for row in matrix]
    rank = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(rank, len(work))
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][column]
        work[rank] = [entry / value for entry in work[rank]]
        for row in range(len(work)):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [left - factor * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def entropy(probabilities) -> float:
    return -sum(float(p) * log(float(p)) for p in probabilities if p)


def check_switch_masks_and_free_orbits() -> None:
    width = 3
    generators = ((1, 0, 1), (0, 1, 1))
    group = span(generators, width)
    assert binary_rank(generators, width) == 2
    assert len(group) == 4

    row = (0, 1, 3)
    column = (3, 0, 2)
    decoded = tuple(sign_code(column[n] - row[n]) for n in range(width))
    for mask in group:
        changed_row = tuple((row[n] + 2 * mask[n]) % 4
                            for n in range(width))
        changed_column = tuple((column[n] + 2 * mask[n]) % 4
                               for n in range(width))
        flipped = tuple(decoded[n] * (-1 if mask[n] else 1)
                        for n in range(width))
        assert tuple(sign_code(column[n] - changed_row[n])
                     for n in range(width)) == flipped
        assert tuple(sign_code(changed_column[n] - row[n])
                     for n in range(width)) == flipped

    cube = tuple(product((-1, 1), repeat=width))

    def flip(word, mask):
        return tuple(word[n] * (-1 if mask[n] else 1)
                     for n in range(width))

    orbits = []
    unseen = set(cube)
    while unseen:
        representative = min(unseen)
        orbit = {flip(representative, mask) for mask in group}
        assert len(orbit) == len(group)  # freeness
        orbits.append(tuple(sorted(orbit)))
        unseen -= orbit

    orbit_masses = (F(3, 4), F(1, 4))
    law = {}
    for orbit, mass in zip(orbits, orbit_masses):
        for word in orbit:
            law[word] = mass / len(orbit)
    assert sum(law.values()) == 1
    assert all(law[flip(word, mask)] == probability
               for mask in group for word, probability in law.items())
    assert abs(entropy(law.values())
               - (entropy(orbit_masses) + 2 * log(2))) < 1e-12

    units = tuple(tuple(int(i == j) for i in range(width))
                  for j in range(width))
    assert len(span(units, width)) == 2 ** width


def check_mixed_frequency_firewall() -> None:
    epsilon = F(1, 2)
    real_i_power = (1, 0, -1, 0)
    law = {
        (first, second): F(1, 16) * (
            1 + epsilon * ((-1) ** first) * real_i_power[second]
        )
        for first in range(4) for second in range(4)
    }
    assert min(law.values()) == F(1, 32)
    assert max(law.values()) == F(3, 32)
    assert sum(law.values()) == 1
    for value in range(4):
        assert sum((p for (first, _), p in law.items() if first == value), F(0)) \
            == F(1, 4)
        assert sum((p for (_, second), p in law.items() if second == value), F(0)) \
            == F(1, 4)

    for row in product(range(4), repeat=2):
        output = defaultdict(F)
        for selector, probability in law.items():
            word = tuple(sign_code(selector[n] - row[n]) for n in range(2))
            output[word] += probability
        assert set(output) == set(product((-1, 1), repeat=2))
        assert all(probability == F(1, 4) for probability in output.values())

    mixed = sum((probability * ((-1) ** first) * real_i_power[second]
                 for (first, second), probability in law.items()), F(0))
    assert mixed == F(1, 4)
    shifted = {(first, second): law[(first, (second - 2) % 4)]
               for first in range(4) for second in range(4)}
    assert shifted != law


def check_hidden_bit_and_carry_ledger() -> None:
    for i in range(4):
        for j in range(4):
            d = (j - i) % 4
            c, e = divmod(d, 2)
            x, a = divmod(i, 2)
            y, b = divmod(j, 2)
            assert (i + 2 * c + e) % 4 == j
            assert sign_code(d) == (-1) ** c
            assert e == (a + b) % 2
            assert c == (x + y + a * (1 - b)) % 2


PERIOD_U = (1, 1, 0, 2, 3, 3, 2, 0)
PERIOD_W = (3, 0, 2, 1, 1, 2, 0, 3)


def rotate(word, phase):
    return tuple(word[(n + phase) % len(word)] for n in range(len(word)))


def is_independent(joint, left_law, right_law, total: int) -> bool:
    for left in left_law:
        for right in right_law:
            if joint[(left, right)] * total != left_law[left] * right_law[right]:
                return False
    return True


def coset_subgroup(support):
    base = min(support)
    subgroup = {xor(word, base) for word in support}
    zero = (0,) * len(base)
    assert zero in subgroup
    assert all(xor(left, right) in subgroup
               for left in subgroup for right in subgroup)
    return subgroup


def check_private_e_nonmixing_scope_stress() -> None:
    law_a, law_b, law_e = Counter(), Counter(), Counter()
    joint_ea, joint_eb = Counter(), Counter()
    law_i, law_j, law_c = Counter(), Counter(), Counter()
    entropy_joint = Counter()

    for row_phase in range(8):
        i_path = rotate(PERIOD_U, row_phase)
        a_path = tuple(symbol % 2 for symbol in i_path)
        for column_phase in range(8):
            j_path = rotate(PERIOD_W, column_phase)
            b_path = tuple(symbol % 2 for symbol in j_path)
            d_path = tuple((j_path[n] - i_path[n]) % 4 for n in range(8))
            c_path = tuple(d // 2 for d in d_path)
            e_path = tuple(d % 2 for d in d_path)
            law_a[a_path] += 1
            law_b[b_path] += 1
            law_e[e_path] += 1
            joint_ea[(e_path, a_path)] += 1
            joint_eb[(e_path, b_path)] += 1
            law_i[i_path] += 1
            law_j[j_path] += 1
            law_c[c_path] += 1
            entropy_joint[(e_path, i_path, c_path)] += 1

    total = 64
    assert is_independent(joint_ea, law_e, law_a, total)
    assert is_independent(joint_eb, law_e, law_b, total)
    subgroup_a = coset_subgroup(set(law_a))
    subgroup_b = coset_subgroup(set(law_b))
    subgroup_e = coset_subgroup(set(law_e))
    assert subgroup_a == subgroup_b == subgroup_e
    assert len(subgroup_e) == 4 > 1
    assert {rotate(word, 1) for word in subgroup_e} == subgroup_e
    assert all(count == 16 for count in law_e.values())

    # Exact finite-window entropy identity H(E|I,C)=H(J)-H(C).
    def shannon(counter):
        count = sum(counter.values())
        return entropy(F(value, count) for value in counter.values())

    joint_ic = Counter()
    for (_, i_path, c_path), count in entropy_joint.items():
        joint_ic[(i_path, c_path)] += count
    conditional = shannon(entropy_joint) - shannon(joint_ic)
    assert abs(conditional - (shannon(law_j) - shannon(law_c))) < 1e-12

    # Each path has period dividing eight, so this factor cannot be mixing.
    assert all(rotate(path, 8) == path for path in law_a)


def check_adjacent_phase_rank_one() -> None:
    matrix = tuple(tuple(sign_code(j - i) for j in range(4)) for i in range(4))
    adjacent = tuple(tuple(sign_code(j - i - 1) for j in range(4))
                     for i in range(4))
    parity = tuple((-1) ** value for value in range(4))
    exposed = tuple(tuple(-matrix[i][j] * adjacent[i][j]
                          for j in range(4)) for i in range(4))
    outer = tuple(tuple(parity[i] * parity[j] for j in range(4))
                  for i in range(4))
    assert exposed == outer
    assert real_rank(matrix) == 2
    assert real_rank(adjacent) == 2
    assert real_rank(exposed) == 1
    assert sum(parity) == 0
    assert all(sum(row) == 0 for row in exposed)
    assert all(sum(exposed[i][j] for i in range(4)) == 0 for j in range(4))


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_scope() -> None:
    primary = normalized(ROOT / "r839_finite_rank_two_hidden_selector_attack.md")
    audit = normalized(REPORT)
    for phrase in (
        "mixing alone does not furnish the required homoclinic/support switches",
        "distribution (2.5) is a finite-window firewall",
        "only `a` and `b` are automatically independent",
        "the actual `s_3` reroots only provide moving output translates",
        "no mixing zero-entropy process firewall is constructed",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "accepted unchanged",
        "stationary entropy limit and limsup direction: pass",
        "strictly positive mixed-(2,1) finite-window firewall: pass",
        "private-e second haar reduction on high-bit paths: pass",
        "adjacent phase product is centered rank one under fair marginals: pass",
        "mixing -> switch richness or private e: open",
        "literal graph origin -> fixed adjacent phase: open",
        "multiple mixing theorem: open",
        "graph-origin counterexample: none",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_pins()
    check_switch_masks_and_free_orbits()
    check_mixed_frequency_firewall()
    check_hidden_bit_and_carry_ledger()
    check_private_e_nonmixing_scope_stress()
    check_adjacent_phase_rank_one()
    check_scope()
    print("R-846 frozen R-839 provenance/switch entropy: PASS")
    print("R-846 Fourier mixed-mode and D=2C+E ledger: PASS")
    print("R-846 private-E Haar scope and adjacent rank-one typing: PASS")
    print("R-846 scope: finite-selector graph-origin branch OPEN")


if __name__ == "__main__":
    main()


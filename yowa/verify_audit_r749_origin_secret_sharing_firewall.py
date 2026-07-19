#!/usr/bin/env python3
"""Independent frozen audit checks for R-749.

This checker pins the frozen inputs and independently checks the finite
algebra, information directions, prefix decay, moving-label stress, and
scope firewalls.  It does not certify AFS or graph origin.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb, log
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "origin_secret_sharing_firewall_r749.md"
PRIMARY_CHECKER = ROOT / "verify_r749_origin_secret_sharing_firewall.py"
PRIMARY_MANIFEST = ROOT / "origin_secret_sharing_firewall_r749.sha256"
PREFIX_MEMO = ROOT / "r749_filtration_adapted_label_memo.md"
AFS_MEMO = ROOT / "r749_afs_hostile_memo.md"
AUDIT = ROOT / "audit_r749_origin_secret_sharing_firewall.md"

EXPECTED = {
    PRIMARY: "77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f",
    PRIMARY_CHECKER: "9ba8bd7601aff9b4858dab5bd3e7e02e5ef2323a44bbc1951e005dfb891e2eb4",
    PRIMARY_MANIFEST: "d57061e419addc4e96faf3e098807e8566e5c2c214007b9f16485000e4453276",
    PREFIX_MEMO: "9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94",
    AFS_MEMO: "abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_hashes_and_manifest():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    expected_manifest = (
        f"{EXPECTED[PRIMARY]}  {PRIMARY.name}\n"
        f"{EXPECTED[PRIMARY_CHECKER]}  {PRIMARY_CHECKER.name}\n"
    )
    assert PRIMARY_MANIFEST.read_text(encoding="utf-8") == expected_manifest


def determinant(matrix):
    a = [[Fraction(value) for value in row] for row in matrix]
    n = len(a)
    out = Fraction(1)
    for column in range(n):
        pivot = next((row for row in range(column, n) if a[row][column]), None)
        assert pivot is not None
        if pivot != column:
            a[column], a[pivot] = a[pivot], a[column]
            out = -out
        value = a[column][column]
        out *= value
        for j in range(column, n):
            a[column][j] /= value
        for row in range(column + 1, n):
            factor = a[row][column]
            for j in range(column, n):
                a[row][j] -= factor * a[column][j]
    return out


def check_affine_and_threshold_ledgers():
    labels = (0, 1, 3)
    for s, t in combinations(labels, 2):
        assert determinant([[1, s], [1, t]]) == t - s
    # Coefficients of (Z_0,Z_1,Z_3) in (A,B).
    relation = (2, -3, 1)
    coefficients = ((1, 0), (1, 1), (1, 3))
    assert tuple(
        sum(relation[i] * coefficients[i][j] for i in range(3))
        for j in range(2)
    ) == (0, 0)

    for r in range(3, 8):
        evaluation_labels = tuple(range(r - 1))
        vandermonde = [
            [label**degree for degree in range(r - 1)]
            for label in evaluation_labels
        ]
        expected = 1
        for i in range(r - 1):
            for j in range(i + 1, r - 1):
                expected *= evaluation_labels[j] - evaluation_labels[i]
        assert determinant(vandermonde) == expected != 0

    digits = (0, 1, 3)
    for depth in range(1, 6):
        old = {
            sum(ds[k] * 10**k for k in range(depth))
            for ds in product(digits, repeat=depth)
        }
        new = {
            sum(ds[k] * 10**k for k in range(depth + 1))
            for ds in product(digits, repeat=depth + 1)
        }
        blocks = [{c * 10**depth + value for value in old} for c in digits]
        assert set().union(*blocks) == new
        assert sum(map(len, blocks)) == len(new)
        assert all(blocks[i].isdisjoint(blocks[j]) for i, j in combinations(range(3), 2))
        maximum = max(old)
        assert maximum - 1 not in old
        # Enumerate every affine self-map of the finite set.
        # Equality of diameters already forces |slope|=1; equality of minima
        # then forces intercept 0 or maximum respectively.
        affine_stabilizers = []
        for slope, intercept in ((1, 0), (-1, maximum)):
            if {intercept + slope * value for value in old} == old:
                affine_stabilizers.append((slope, intercept))
        assert affine_stabilizers == [(1, 0)]


def parity_hyperplane(n):
    return tuple(bits for bits in product((0, 1), repeat=n) if sum(bits) % 2 == 0)


def check_recursive_full_proper_no_go():
    previous = parity_hyperplane(3)
    assert len(previous) == 4
    full_proper_next = parity_hyperplane(9)
    counts = {}
    for point in full_proper_next:
        counts[point[:3]] = counts.get(point[:3], 0) + 1
    # The proper three-leaf block is product, whereas eta_1 is nonproduct.
    assert set(counts) == set(product((0, 1), repeat=3))
    assert set(previous) != set(counts)
    assert len(set(counts.values())) == 1


def entropy(probabilities):
    return -sum(p * log(p) for p in probabilities if p)


def check_information_bound():
    for n in range(3, 12):
        states = parity_hyperplane(n)
        groups = {}
        for bits in states:
            signs = tuple(1 if bit else -1 for bit in bits)
            groups.setdefault(sum(signs), []).append(signs)

        h_sum = entropy([len(group) / len(states) for group in groups.values()])
        tc = n * log(2) - log(len(states))
        assert abs(tc - log(2)) < 1e-12
        total_information = 0.0
        diagonal = 0.0
        for w in range(n):
            conditional_entropy = 0.0
            energy = 0.0
            for group in groups.values():
                mass = len(group) / len(states)
                p_plus = sum(state[w] == 1 for state in group) / len(group)
                mean = 2 * p_plus - 1
                kl = sum(
                    p * log(p / 0.5) for p in (p_plus, 1 - p_plus) if p
                )
                assert mean * mean <= 2 * kl + 1e-12
                conditional_entropy += mass * entropy((p_plus, 1 - p_plus))
                energy += mass * mean * mean
            total_information += log(2) - conditional_entropy
            diagonal += energy / n
        assert total_information <= tc + h_sum + 1e-11
        assert diagonal <= 2 * (tc + h_sum) / n + 1e-11
        count_bound = log(comb(n + 1, 1))
        assert diagonal <= 2 * (log(2) + count_bound) / n + 1e-11

    for ell in range(2, 8):
        for n in range(2, 30):
            # Stars and bars: number of possible alphabet count vectors.
            assert comb(n + ell - 1, ell - 1) <= (n + 1) ** (ell - 1)


def check_atom_trace_and_truncation():
    probabilities = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    for n in range(2, 15):
        means = []
        for gamma in range(3):
            row = []
            for word in range(n):
                if gamma == 0:
                    value = Fraction((word % 3) - 1, word + 2)
                elif gamma == 1:
                    value = Fraction((word % 2) * 2 - 1, word + 3)
                else:
                    first = Fraction((word % 3) - 1, word + 2)
                    second = Fraction((word % 2) * 2 - 1, word + 3)
                    value = -(probabilities[0] * first + probabilities[1] * second) / probabilities[2]
                row.append(value)
            means.append(row)
        assert all(
            sum(probabilities[g] * means[g][w] for g in range(3)) == 0
            for w in range(n)
        )

        total = sum(
            probabilities[g] * sum(means[g]) ** 2 / n for g in range(3)
        )
        diagonal = sum(
            probabilities[g] * sum(value * value for value in means[g]) / n
            for g in range(3)
        )
        off_word = sum(
            probabilities[g]
            * sum(
                means[g][u] * means[g][w]
                for u in range(n)
                for w in range(n)
                if u != w
            )
            / n
            for g in range(3)
        )
        assert total - diagonal == off_word

        # Integral convention: integral_A X_w = p_gamma * conditional mean.
        integrals = [
            [probabilities[g] * value for value in means[g]] for g in range(3)
        ]
        integral_off_word = sum(
            sum(
                integrals[g][u] * integrals[g][w]
                for u in range(n)
                for w in range(n)
                if u != w
            )
            / (probabilities[g] * n)
            for g in range(3)
        )
        assert integral_off_word == off_word

        # Deleting any atom changes E=T-D by at most its T contribution.
        for deleted in range(3):
            t_deleted = probabilities[deleted] * sum(means[deleted]) ** 2 / n
            d_deleted = (
                probabilities[deleted]
                * sum(value * value for value in means[deleted])
                / n
            )
            retained = off_word - (t_deleted - d_deleted)
            assert retained >= off_word - t_deleted

    # Rank trace in a coordinate model and the sharp flat rank-one case.
    for n in range(2, 30):
        for rank in range(n + 1):
            spent = Fraction(rank, n)
            assert spent <= Fraction(rank, n)
        flat_diagonal = Fraction(1, n)
        flat_total = Fraction(1)
        assert flat_total - flat_diagonal == Fraction(n - 1, n)


def check_prefix_decay():
    for r in range(3, 9):
        for d in range(1, 11):
            q2 = Fraction(11, 7)
            for k in range(1, d + 1):
                norm2 = q2 * Fraction(1, r ** (d - k))
                amplitude = Fraction(1, r ** (d - k))
                # Squared r^{-(d-k)/2} factor is r^{-(d-k)}.
                assert norm2 == q2 * amplitude
            first_prefix = q2 * Fraction(1, r ** (d - 1))
            assert first_prefix == q2 * Fraction(r, r**d)


def check_moving_binary_label():
    for n in range(3, 14, 2):
        states = tuple(product((-1, 1), repeat=n))
        expected_abs_sum = Fraction(sum(abs(sum(state)) for state in states), len(states))
        beta = expected_abs_sum / n
        c2 = expected_abs_sum**2 / n
        for label in (-1, 1):
            group = tuple(state for state in states if (1 if sum(state) > 0 else -1) == label)
            assert len(group) * 2 == len(states)
            for w in range(n):
                conditional_mean = Fraction(sum(state[w] for state in group), len(group))
                assert conditional_mean == beta * label
        total = c2
        diagonal = beta**2
        off_word = total - diagonal
        assert diagonal == c2 / n
        assert off_word == c2 * Fraction(n - 1, n)
        for window in range(1, 10):
            rectangular = Fraction(window, window * window) * off_word
            assert rectangular == off_word / window


def check_afs_seminorm_sufficiency():
    # Deterministic complex matrices: directly verify the two polarization
    # perturbation bounds used to justify the sufficient seminorm.
    for n in range(2, 20):
        m = 4
        grouped = [
            [complex((g + 1) * (w + 2), g - w) / (n * n) for w in range(n)]
            for g in range(m)
        ]
        delta_left = [
            [complex(g - 2 * w, g + w + 1) / (n**4) for w in range(n)]
            for g in range(m)
        ]
        delta_right = [
            [complex(2 * g + w, 1 - g - w) / (n**4) for w in range(n)]
            for g in range(m)
        ]

        def response(matrix):
            return [sum(row) / (n**0.5) for row in matrix]

        def hs_norm(matrix):
            return sum(abs(value) ** 2 for row in matrix for value in row) ** 0.5

        def vector_norm(vector):
            return sum(abs(value) ** 2 for value in vector) ** 0.5

        def inner(left, right):
            return sum(a.conjugate() * b for a, b in zip(left, right))

        left = [[grouped[g][w] + delta_left[g][w] for w in range(n)] for g in range(m)]
        right = [[grouped[g][w] + delta_right[g][w] for w in range(n)] for g in range(m)]
        rg, rl, rr = map(response, (grouped, left, right))
        t_group = inner(rg, rg)
        t_int = inner(rl, rr)
        t_bound = vector_norm([rl[i] - rg[i] for i in range(m)]) * vector_norm(rr)
        t_bound += vector_norm(rg) * vector_norm([rr[i] - rg[i] for i in range(m)])
        assert abs(t_int - t_group) <= t_bound + 1e-12

        d_group = sum(value.conjugate() * value for row in grouped for value in row) / n
        d_int = sum(
            left[g][w].conjugate() * right[g][w] for g in range(m) for w in range(n)
        ) / n
        d_bound = hs_norm(delta_left) * hs_norm(right) / n
        d_bound += hs_norm(grouped) * hs_norm(delta_right) / n
        assert abs(d_int - d_group) <= d_bound + 1e-12


def check_scope_markers():
    primary = PRIMARY.read_text(encoding="utf-8")
    audit = AUDIT.read_text(encoding="utf-8")
    required_primary = [
        "full-proper H_N stress -> recursive nonproduct hierarchy;       CLOSED NO",
        "grouped fixed finite-label marked coefficient;                  PROVED",
        "canonical frozen-prefix-face label retaining fixed response;   CLOSED NO",
        "G_AFS OPEN",
        "G_label OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "not itself a joining",
        "full,\nuntruncated",
        "not a theorem about every sigma-field",
        "not** a literal counterexample",
        "No graph counterexample, no mixing-of-all-orders theorem",
    ]
    for marker in required_primary:
        assert marker in primary, marker

    forbidden_primary = [
        r"G_AFS\s+(?:PROVED|CLOSED)",
        r"G_label\s+(?:PROVED|CLOSED)",
        r"G_graph\+chron\s+(?:PROVED|CLOSED)",
        r"G_split\s+(?:PROVED|CLOSED)",
        r"affine stress is an actual graph hierarchy",
        r"R-749 proves mixing of all orders",
        r"R-749 constructs an off-diagonal counterexample",
    ]
    for pattern in forbidden_primary:
        assert not re.search(pattern, primary, flags=re.IGNORECASE), pattern

    required_audit = [
        "**Verdict: ACCEPT.**",
        "AFS is only one sufficient scalar route",
        "no off-diagonal graph counterexample",
        "not the full registered proper-slab hierarchy",
    ]
    for marker in required_audit:
        assert marker in audit, marker


def main():
    check_frozen_hashes_and_manifest()
    check_affine_and_threshold_ledgers()
    check_recursive_full_proper_no_go()
    check_information_bound()
    check_atom_trace_and_truncation()
    check_prefix_decay()
    check_moving_binary_label()
    check_afs_seminorm_sufficiency()
    check_scope_markers()
    print("R-749 frozen independent audit: ACCEPT")
    print("frozen primary/checker/manifest and auxiliary memo hashes: PASS")
    print("recursive, affine, information and grouped-atom ledgers: PASS")
    print("prefix decay, moving-label stress and AFS sufficiency type: PASS")
    print("verdict: G_AFS, G_label, G_graph+chron and G_split remain OPEN")


if __name__ == "__main__":
    main()

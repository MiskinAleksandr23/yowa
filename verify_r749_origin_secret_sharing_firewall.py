#!/usr/bin/env python3
"""Exact finite checks and scope markers for R-749.

The checker audits the grouped finite-label trace/atom formulas, the exact
canonical frozen-prefix-face decay, the recursive full-proper incompatibility, the
Bernoulli moving-label stress, and the direction of the entropy/KL
inequalities.  It edits no files and certifies neither AFS nor one-T graph
origin.
"""

from fractions import Fraction
from itertools import product
from math import comb, log
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "origin_secret_sharing_firewall_r749.md"
ADAPTED_MEMO = ROOT / "r749_filtration_adapted_label_memo.md"
AFS_MEMO = ROOT / "r749_afs_hostile_memo.md"


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [
        [sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt]
        for row in a
    ]


def identity(n):
    return [[Fraction(i == j) for j in range(n)] for i in range(n)]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Fraction(0))


def matvec(a, v):
    return [sum((x * y for x, y in zip(row, v)), Fraction(0)) for row in a]


def dot(v, w):
    return sum((x * y for x, y in zip(v, w)), Fraction(0))


def coordinate_projection(n, rank):
    return [[Fraction(i == j and i < rank) for j in range(n)] for i in range(n)]


def flat_projection(n):
    return [[Fraction(1, n) for _ in range(n)] for _ in range(n)]


def check_trace_bound_and_grouped_flat_sharpness():
    for n in range(2, 24):
        words = identity(n)
        for rank in range(1, n + 1):
            p = coordinate_projection(n, rank)
            assert matmul(p, p) == p
            spent = sum((dot(word, matvec(p, word)) for word in words), Fraction(0)) / n
            assert spent == Fraction(rank, n)
            assert spent <= Fraction(rank, n)

        # The rank-one flat label projection retains all flat energy and
        # spends exactly 1/N on the word diagonal.
        p_flat = flat_projection(n)
        assert matmul(p_flat, p_flat) == p_flat
        assert trace(p_flat) == 1
        flat = [Fraction(1) for _ in range(n)]  # normalized through the 1/N form
        assert matvec(p_flat, flat) == flat
        total = dot(flat, matvec(p_flat, flat)) / n
        assert total == 1
        diagonal = trace(p_flat) / n
        assert total - diagonal == Fraction(n - 1, n)


def check_exact_atom_formulas():
    probabilities = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    for n in range(2, 13):
        # Make each word globally centered across the three atoms.
        atom_values = []
        for gamma in range(3):
            row = []
            for w in range(n):
                if gamma == 0:
                    value = Fraction((w % 3) - 1, w + 2)
                elif gamma == 1:
                    value = Fraction((w % 2) * 2 - 1, w + 3)
                else:
                    a0 = Fraction((w % 3) - 1, w + 2)
                    a1 = Fraction((w % 2) * 2 - 1, w + 3)
                    value = -(probabilities[0] * a0 + probabilities[1] * a1) / probabilities[2]
                row.append(value)
            atom_values.append(row)

        for w in range(n):
            assert sum((probabilities[g] * atom_values[g][w] for g in range(3)), Fraction(0)) == 0

        # Work with the unnormalized sum; multiplying every displayed term
        # by 1/N gives the report's b_gamma normalization.
        total = Fraction(0)
        diagonal = Fraction(0)
        off_diagonal = Fraction(0)
        for probability, values in zip(probabilities, atom_values):
            total += probability * sum(values, Fraction(0)) ** 2 / n
            diagonal += probability * sum((value * value for value in values), Fraction(0)) / n
            off_diagonal += probability * sum(
                (values[u] * values[w] for u in range(n) for w in range(n) if u != w),
                Fraction(0),
            ) / n
        assert total - diagonal == off_diagonal

        # Exact feature-cohesion form of the same identity, avoiding square
        # roots by evaluating the weighted feature norms directly.
        zbar_norm2 = Fraction(0)
        dispersion = Fraction(0)
        for probability, values in zip(probabilities, atom_values):
            mean_value = sum(values, Fraction(0)) / n
            zbar_norm2 += probability * mean_value * mean_value
            dispersion += probability * sum(
                ((value - mean_value) ** 2 for value in values), Fraction(0)
            ) / n
        assert off_diagonal == (n - 1) * zbar_norm2 - dispersion


def check_bernoulli_moving_label_stress():
    # For odd N the flat sign never vanishes.  Enumerate the exact fair
    # Bernoulli law and verify beta_N, the diagonal, and the off-word response.
    for n in range(3, 14, 2):
        states = tuple(product((-1, 1), repeat=n))
        expected_abs_sum = Fraction(
            sum(abs(sum(state)) for state in states), len(states)
        )
        beta = expected_abs_sum / n
        c2 = expected_abs_sum * expected_abs_sum / n

        conditional_means = {}
        for label in (-1, 1):
            group = tuple(state for state in states if (1 if sum(state) > 0 else -1) == label)
            assert len(group) * 2 == len(states)
            for w in range(n):
                mean = Fraction(sum(state[w] for state in group), len(group))
                assert mean == beta * label
            conditional_means[label] = tuple(
                Fraction(sum(state[w] for state in group), len(group)) for w in range(n)
            )

        total = c2
        diagonal = beta * beta
        off_word = Fraction(0)
        for label in (-1, 1):
            means = conditional_means[label]
            off_word += Fraction(1, 2 * n) * sum(
                (means[u] * means[w] for u in range(n) for w in range(n) if u != w),
                Fraction(0),
            )
        assert diagonal == c2 / n
        assert off_word == total - diagonal
        assert off_word == c2 * Fraction(n - 1, n)

        # An independent payload block is centered conditionally on the label,
        # so every rectangular off-diagonal entry is exactly zero.  Hence a
        # J-by-J rectangular average keeps only J synchronized entries.
        for j in range(1, 10):
            rectangular = Fraction(j, j * j) * off_word
            assert rectangular == off_word / j


def check_canonical_prefix_face_decay_ledger():
    for r in range(3, 9):
        for d in range(1, 10):
            q2 = Fraction(7, 5)
            for k in range(d + 1):
                conditional_norm2 = q2 * Fraction(1, r ** (d - k))
                assert conditional_norm2 <= q2
                if k < d:
                    next_norm2 = q2 * Fraction(1, r ** (d - (k + 1)))
                    assert next_norm2 == r * conditional_norm2

            if d >= 2:
                first_prefix = q2 * Fraction(1, r ** (d - 1))
                assert first_prefix == q2 * Fraction(r, r**d)
                if d == 2:
                    assert first_prefix == q2 / r


def parity_hyperplane(n):
    return tuple(bits for bits in product((0, 1), repeat=n) if sum(bits) % 2 == 0)


def check_recursive_full_proper_incompatibility():
    # eta_1 is the nonproduct even-parity triple; every pair is uniform.
    eta1 = parity_hyperplane(3)
    assert len(eta1) == 4
    for i in range(3):
        for j in range(i + 1, 3):
            counts = {}
            for point in eta1:
                key = (point[i], point[j])
                counts[key] = counts.get(key, 0) + 1
            assert counts == {(0, 0): 1, (0, 1): 1, (1, 0): 1, (1, 1): 1}

    # A depth-two full-proper hyperplane on nine leaves has uniform product
    # marginal on the first three-leaf block, not eta_1.
    full_proper_depth2 = parity_hyperplane(9)
    block_counts = {}
    for point in full_proper_depth2:
        key = point[:3]
        block_counts[key] = block_counts.get(key, 0) + 1
    assert len(block_counts) == 8
    assert set(block_counts.values()) == {2 ** (9 - 3 - 1)}
    assert set(block_counts) != set(eta1)
    assert any(key not in eta1 for key in block_counts)


def entropy(probabilities):
    return -sum(p * log(p) for p in probabilities if p > 0)


def check_entropy_and_kl_directions():
    # Even-parity signs are (N-1)-wise independent.  Check Pinsker's
    # mean/KL direction and sum I <= TC+H(S) numerically for exact finite laws.
    for n in range(3, 12):
        states = parity_hyperplane(n)
        state_probability = 1 / len(states)
        by_sum = {}
        for bits in states:
            signs = tuple(1 if bit else -1 for bit in bits)
            total = sum(signs)
            by_sum.setdefault(total, []).append(signs)

        h_s = entropy([len(group) / len(states) for group in by_sum.values()])
        h_x = log(2)
        h_joint = log(len(states))
        total_correlation = n * h_x - h_joint
        assert abs(total_correlation - log(2)) < 1e-12

        sum_mutual_information = 0.0
        d_stat = 0.0
        for w in range(n):
            conditional_entropy = 0.0
            word_energy = 0.0
            for group in by_sum.values():
                p_group = len(group) / len(states)
                p_plus = sum(1 for signs in group if signs[w] == 1) / len(group)
                p_minus = 1 - p_plus
                conditional_entropy += p_group * entropy([p_plus, p_minus])
                conditional_mean = p_plus - p_minus
                word_energy += p_group * conditional_mean**2

                kl = 0.0
                for probability in (p_plus, p_minus):
                    if probability > 0:
                        kl += probability * log(probability / 0.5)
                assert conditional_mean**2 <= 2 * kl + 1e-12
            sum_mutual_information += h_x - conditional_entropy
            d_stat += word_energy / n

        assert n * d_stat <= 2 * sum_mutual_information + 1e-11
        assert sum_mutual_information <= total_correlation + h_s + 1e-11
        cardinality_bound = log(comb(n + 1, 1))
        report_bound = Fraction(2, n) * (log(2) + cardinality_bound)
        assert d_stat <= float(report_bound) + 1e-11

    # Purely symbolic count-vector cardinality for a fixed ell-point alphabet.
    for ell in range(2, 7):
        for n in range(2, 20):
            number_of_counts = comb(n + ell - 1, ell - 1)
            assert number_of_counts <= (n + 1) ** (ell - 1)


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    memo = ADAPTED_MEMO.read_text(encoding="utf-8")
    required_literals = [
        "grouped fixed finite-label marked coefficient;                  PROVED",
        "fixed finite-alphabet full-proper fixed-window D>=c>0;          CLOSED NO",
        "canonical frozen-prefix-face label retaining fixed response;   CLOSED NO",
        "G_AFS OPEN",
        "G_label OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "averaged finite-window swap",
        "b_1 <-> a_2",
        "Re E_(d,delta)^int(L_d)",
        ">=E_(d,delta)^grp(L_d)-o(1)",
        "-m C_4^2 sqrt(delta)",
        "D_d^lab<=m||q||_2^2/N_d",
        "T_d(L)<=r^(1-d)||q||_2^2 ->0",
        "E_N^grp=c_N^2(1-1/N)",
        "not** a literal counterexample",
        "N^(-1/2)||A^int-A^grp||_HS=o(1)",
        "canonical frozen-prefix-face response retention;   CLOSED NO",
        "No graph counterexample, no mixing-of-all-orders theorem",
    ]
    for marker in required_literals:
        assert marker in text, marker

    required_patterns = [
        r"full-proper H_N stress -> recursive nonproduct hierarchy;\s+CLOSED NO",
        r"effective conditional diagonal\s+`O\(log N/N\)`.*?cannot retain a diagonal `D>=c>0`",
        r"exactly decode shares whose marginal variance stays\s+bounded below",
        r"sum_i I\(X_i;S\)<=TC\(X\)\+I\(X;S\)",
        r"E\(v_d\|A_\(k,d\)\).*?r\^\(-\(d-k\)/2\)iota_\(k,d\)v_k",
        r"labels are inside the tests;\s+they have not been compiled",
        r"p_gamma\^\(-1\)<=delta\^\(-1\)",
        r"probability-law statement.*?\*\*full,\s+untruncated\*\* label partition",
        r"rare-atom deletion.*?only a retained sub-sum.*?marked scalar coefficient",
        r"not a theorem about every sigma-field.*?physically visible",
        r"every summand defining `E_\(d,delta\)\^int`.*?one common.*?proper-face graph row",
        r"G_AFS OPEN.*?sufficient (?:scalar )?route to G_graph\+chron",
        r"actual `E_\(d,delta\)\^int` has not been identified with the rectangular",
        r"constructs no off-diagonal counterexample and proves no new mixing",
    ]
    for pattern in required_patterns:
        assert re.search(pattern, text, flags=re.IGNORECASE | re.DOTALL), pattern

    forbidden_patterns = [
        r"G_AFS\s+(?:PROVED|CLOSED)",
        r"G_label\s+(?:PROVED|CLOSED)",
        r"G_graph\+chron\s+(?:PROVED|CLOSED)",
        r"G_split\s+(?:PROVED|CLOSED)",
        r"affine stress is an actual graph hierarchy",
        r"R-749 constructs (?:an )?off-diagonal counterexample",
        r"R-749 proves mixing of all orders",
        r"every full-proper stress recurses",
        r"prefix-adapted label retaining fixed response;\s+CLOSED NO",
        r"prefix-adapted response retention;\s+CLOSED NO",
        r"finite-alphabet full-proper one-time or fixed-window decoder;\s+CLOSED NO",
        r"fixed finite-alphabet full-proper.*?cannot be decoded",
        r"(?m)^E_\(d,delta\)\^int\(L_d\)\s*$",
    ]
    for pattern in forbidden_patterns:
        assert not re.search(pattern, text, flags=re.IGNORECASE), pattern

    memo_required_patterns = [
        r"canonical frozen-prefix-face version is impossible",
        r"does not cover every\s+sigma-field which may be physically visible",
        r"If a label at depth `d` factors through the canonical registered face",
        r"E_\(d,delta\)\^grp.*?-mC_4\^2sqrt\(delta\)",
        r"not itself a joining\s+or a proper-face probability law",
        r"Other physically visible adapted channels remain open",
        r"every retained summand must be evaluated on one common unweighted",
    ]
    for pattern in memo_required_patterns:
        assert re.search(pattern, memo, flags=re.IGNORECASE | re.DOTALL), pattern

    memo_forbidden_patterns = [
        r"literal\s+filtration-adapted version is impossible",
        r"If a label at depth `d` is already available.*?then",
        r"Prefix adaptation therefore closes negatively",
        r"replace it by a literal frozen-prefix label.*?CLOSED NO",
    ]
    for pattern in memo_forbidden_patterns:
        assert not re.search(pattern, memo, flags=re.IGNORECASE | re.DOTALL), pattern

    afs_memo = AFS_MEMO.read_text(encoding="utf-8")
    afs_required_patterns = [
        r"averaged finite-window swap \(AFS\)",
        r"scalar sum may be\s+complex",
        r"Re E_int=E_grp\+o\(1\)",
        r"sum_\(sharp=L,R\).*?A\^\(int,sharp\)-A\^grp",
    ]
    for pattern in afs_required_patterns:
        assert re.search(pattern, afs_memo, flags=re.IGNORECASE | re.DOTALL), pattern


def main():
    check_trace_bound_and_grouped_flat_sharpness()
    check_exact_atom_formulas()
    check_bernoulli_moving_label_stress()
    check_canonical_prefix_face_decay_ledger()
    check_recursive_full_proper_incompatibility()
    check_entropy_and_kl_directions()
    check_report_scope()
    print("R-749 origin/secret-sharing firewall audit: PASS")
    print("finite-label trace and atom ledgers: PASS")
    print("Bernoulli moving-label chronology stress: PASS")
    print("canonical prefix-face decay and recursive incompatibility: PASS")
    print("entropy/KL inequality directions: PASS")
    print("verdict: AFS, label, graph+chron and split gates remain OPEN")


if __name__ == "__main__":
    main()

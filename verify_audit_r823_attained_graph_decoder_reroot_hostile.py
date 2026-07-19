#!/usr/bin/env python3
"""Independent hostile checks for frozen R-823.

The checker stresses the bounded graph-pullback domain, expands all six
full S3 rows, verifies fixed-difference arithmetic and lacunary product
separation, exhausts weighted finite Haar-coset shadows, and checks the
rank-two firewall including two-time process-secret independence.

It does not prove moving-base release, exclude rank at least two in the
lacunary zero-entropy graph branch, prove threefold/multiple mixing, or
construct a graph-origin counterexample.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r823_attained_graph_decoder_reroot_hostile.md"

PINNED = {
    "r823_attained_graph_decoder_reroot_attack.md":
        "2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237",
    "verify_r823_attained_graph_decoder_reroot_attack.py":
        "2caa8d2af4e3150f215f281f0a29d8c8f1bf5ad94c050a74f184cfd793ea53bd",
    "attained_graph_decoder_reroot_r823.sha256":
        "03931f93423b223fca7018a0299f20aecd4d70c2d5c5660bb9231fb92c3f7a68",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_l2_not_l4_domain_stress() -> None:
    # g(x)=x^(-1/3) on (0,1) is L2 but not L4.  Pairing it at one graph row
    # with h=U^(a-b)g makes the literal pullback (U^a g)^2, not an L2 vector.
    alpha = F(1, 3)
    assert 2 * alpha < 1
    assert 4 * alpha >= 1
    assert F(1, 1 - 2 * alpha) == 3

    # A bounded finite tensor difference remains finite after taking |w|^2:
    # R simple tensors become at most (2R)^2 coordinate-product terms.
    rank = 5
    comparison_terms = 2 * rank
    square_terms = comparison_terms ** 2
    assert square_terms == 100


Exponent = tuple[int, int]


def add(left: Exponent, right: Exponent) -> Exponent:
    return left[0] + right[0], left[1] + right[1]


def sub(left: Exponent, right: Exponent) -> Exponent:
    return left[0] - right[0], left[1] - right[1]


def check_all_full_s3_rows_and_outputs() -> None:
    times = {"x": (0, 0), "y": (1, 0), "z": (0, 1)}
    expected = {
        ("x", "y", "z"): ((0, 0), (1, 0), (0, 1)),
        ("x", "z", "y"): ((0, 0), (0, 1), (1, 0)),
        ("y", "x", "z"): ((0, 0), (-1, 0), (-1, 1)),
        ("y", "z", "x"): ((0, 0), (-1, 1), (-1, 0)),
        ("z", "x", "y"): ((0, 0), (0, -1), (1, -1)),
        ("z", "y", "x"): ((0, 0), (1, -1), (0, -1)),
    }

    signed_catalogue = {
        sub(times[left], times[right])
        for left in times for right in times
    }

    seen = {}
    for order in permutations(("x", "y", "z")):
        root = times[order[0]]
        row = tuple(sub(times[label], root) for label in order)
        seen[order] = row
        assert row == expected[order]
        assert row[0] == (0, 0)
        assert {
            sub(row[left], row[right])
            for left in range(3) for right in range(3)
        } == signed_catalogue

        decoder_arguments = (sub(times["y"], root), sub(times["z"], root))
        output = sub(times["x"], root)
        assert add(decoder_arguments[0], root) == times["y"]
        assert add(decoder_arguments[1], root) == times["z"]
        assert add(output, root) == times["x"]

        if order[0] == "x":
            assert output == (0, 0)
        elif order[0] == "y":
            assert output == (-1, 0)
        else:
            assert output == (0, -1)

    assert len(seen) == 6


def check_affine_one_use_obstruction() -> None:
    for a in range(-30, 31):
        for b in range(-30, 31):
            if {2 * a, a + b} == {0, b}:
                assert a == 0
            if {a + b, 2 * b} == {0, a}:
                assert b == 0


def shift_tensor(vector, p: int, q: int):
    return {(left + p, right + q): coefficient
            for (left, right), coefficient in vector.items()}


def inner(left, right) -> F:
    return sum((coefficient * right.get(index, 0)
                for index, coefficient in left.items()), F(0))


def subtract(left, right):
    answer = defaultdict(F)
    for key, value in left.items():
        answer[key] += value
    for key, value in right.items():
        answer[key] -= value
    return {key: value for key, value in answer.items() if value}


def check_fixed_and_escaping_difference_ledgers() -> None:
    fixed_p, fixed_q = 7, -4
    for level in range(5, 10):
        a_k = 10 ** level
        b_k = -3 * 10 ** level
        a_j = a_k + fixed_p
        b_j = b_k + fixed_q
        assert (a_j - a_k, b_j - b_k) == (fixed_p, fixed_q)
        assert (a_k + fixed_p, b_k + fixed_q) == (a_j, b_j)

    vector = {
        (0, 0): F(2),
        (1, -2): F(-3, 2),
        (4, 3): F(5, 4),
    }
    original_norm = inner(vector, vector)
    assert original_norm > 0
    for p, q in ((100, 230), (-300, 170), (700, -1100)):
        shifted = shift_tensor(vector, p, q)
        assert inner(vector, shifted) == 0
        gap = subtract(shifted, vector)
        assert inner(gap, gap) == 2 * original_norm
        transforms = ((p, q), (q - p, -p), (-q, p - q))
        assert all(left and right and left != right for left, right in transforms)


def weak_compositions(total: int, length: int):
    if length == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in weak_compositions(total - first, length - 1):
            yield (first,) + tail


def convolution(alpha, beta):
    modulus = len(alpha)
    return tuple(
        sum((alpha[a] * beta[(c - a) % modulus]
             for a in range(modulus)), F(0))
        for c in range(modulus)
    )


def stabilizer(law):
    modulus = len(law)
    return frozenset(
        shift for shift in range(modulus)
        if all(law[(value - shift) % modulus] == law[value]
               for value in range(modulus))
    )


def support(law):
    return frozenset(index for index, mass in enumerate(law) if mass)


def translate_set(values, shift: int, modulus: int):
    return frozenset((value + shift) % modulus for value in values)


def pairwise_product_sum_law(alpha, beta) -> bool:
    modulus = len(alpha)
    gamma = convolution(alpha, beta)
    for a in range(modulus):
        for c in range(modulus):
            joint_ac = alpha[a] * beta[(c - a) % modulus]
            if joint_ac != alpha[a] * gamma[c]:
                return False
    for b in range(modulus):
        for c in range(modulus):
            joint_bc = beta[b] * alpha[(c - b) % modulus]
            if joint_bc != beta[b] * gamma[c]:
                return False
    return True


def assert_uniform_coset(law, subgroup) -> None:
    modulus = len(law)
    law_support = support(law)
    representative = next(iter(law_support))
    assert law_support == translate_set(subgroup, representative, modulus)
    assert set(law[index] for index in law_support) == {F(1, len(subgroup))}


def check_weighted_common_haar_coset_shadow() -> None:
    accepted = 0
    accepted_nontrivial = 0
    for modulus in range(2, 5):
        for denominator in range(1, 6):
            laws = tuple(
                tuple(F(count, denominator) for count in counts)
                for counts in weak_compositions(denominator, modulus)
            )
            for alpha in laws:
                for beta in laws:
                    if not pairwise_product_sum_law(alpha, beta):
                        continue
                    accepted += 1
                    gamma = convolution(alpha, beta)
                    l_alpha = stabilizer(alpha)
                    l_beta = stabilizer(beta)
                    l_gamma = stabilizer(gamma)
                    assert l_alpha == l_beta == l_gamma
                    subgroup = l_alpha
                    assert_uniform_coset(alpha, subgroup)
                    assert_uniform_coset(beta, subgroup)
                    assert_uniform_coset(gamma, subgroup)
                    if 1 < len(subgroup) < modulus:
                        accepted_nontrivial += 1
    assert accepted > 0
    # Z/4 has a proper two-point subgroup and its coset Haar laws occur.
    assert accepted_nontrivial > 0


def matrix_rank(matrix) -> int:
    work = [[F(value) for value in row] for row in matrix]
    rows = len(work)
    columns = len(work[0])
    rank = 0
    for column in range(columns):
        pivot = next((row for row in range(rank, rows)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        scale = work[rank][column]
        work[rank] = [value / scale for value in work[rank]]
        for row in range(rows):
            if row == rank:
                continue
            coefficient = work[row][column]
            if coefficient:
                work[row] = [left - coefficient * right
                             for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


B_MATRIX = (
    (1, 1, -1, -1),
    (-1, 1, 1, -1),
    (-1, -1, 1, 1),
    (1, -1, -1, 1),
)


def one_time_rank_two_states():
    states = tuple((sign, auxiliary)
                   for sign in (-1, 1) for auxiliary in range(4))
    triples = []
    for y in states:
        for z in states:
            x_sign = B_MATRIX[y[1]][z[1]]
            for x_auxiliary in range(4):
                triples.append(((x_sign, x_auxiliary), y, z))
    return states, tuple(triples)


def check_rank_two_matrix_and_process_secret() -> None:
    assert all(sum(row) == 0 for row in B_MATRIX)
    assert all(sum(B_MATRIX[row][column] for row in range(4)) == 0
               for column in range(4))
    assert B_MATRIX[2] == tuple(-value for value in B_MATRIX[0])
    assert B_MATRIX[3] == tuple(-value for value in B_MATRIX[1])
    assert matrix_rank(B_MATRIX) == 2

    states, triples = one_time_rank_two_states()
    assert len(triples) == 256

    for left, right in combinations(range(3), 2):
        marginal = Counter((triple[left], triple[right]) for triple in triples)
        assert len(marginal) == len(states) ** 2
        assert set(marginal.values()) == {4}

    reverse_y = defaultdict(set)
    reverse_z = defaultdict(set)
    for x, y, z in triples:
        assert x[0] == B_MATRIX[y[1]][z[1]]
        reverse_y[(x, z)].add(y[0])
        reverse_z[(x, y)].add(z[0])
    assert set(map(frozenset, reverse_y.values())) == {frozenset((-1, 1))}
    assert set(map(frozenset, reverse_z.values())) == {frozenset((-1, 1))}

    full_kernel = [[B_MATRIX[y[1]][z[1]] for z in states] for y in states]
    assert matrix_rank(full_kernel) == 2
    assert all(sum(row) == 0 for row in full_kernel)
    assert all(sum(full_kernel[row][column] for row in range(8)) == 0
               for column in range(8))

    # Two-time iid lift: the decoded sign process is independent of either
    # complete two-time input state process.
    secret_y = Counter()
    secret_z = Counter()
    reverse_y_process = defaultdict(set)
    reverse_z_process = defaultdict(set)
    total = 0
    for first in triples:
        for second in triples:
            x_process = (first[0], second[0])
            y_process = (first[1], second[1])
            z_process = (first[2], second[2])
            secret = (x_process[0][0], x_process[1][0])
            decoded = (
                B_MATRIX[y_process[0][1]][z_process[0][1]],
                B_MATRIX[y_process[1][1]][z_process[1][1]],
            )
            assert decoded == secret
            secret_y[(secret, y_process)] += 1
            secret_z[(secret, z_process)] += 1
            reverse_y_process[(x_process, z_process)].add(
                (y_process[0][0], y_process[1][0])
            )
            reverse_z_process[(x_process, y_process)].add(
                (z_process[0][0], z_process[1][0])
            )
            total += 1

    assert total == 256 ** 2
    assert len(secret_y) == 4 * 64
    assert len(secret_z) == 4 * 64
    assert set(secret_y.values()) == {256}
    assert set(secret_z.values()) == {256}
    all_sign_processes = frozenset(product((-1, 1), repeat=2))
    assert set(map(frozenset, reverse_y_process.values())) == {all_sign_processes}
    assert set(map(frozenset, reverse_z_process.values())) == {all_sign_processes}


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    required = (
        "pass. no primary repair required",
        "bounded finite-tensor domains",
        "g in l2\\l4",
        "the decoder is a process secret",
        "independence from the entire input process",
        "expanded `s3` exponent and output ledger",
        "`(y,x,z)` | `(0,-a,b-a)`",
        "`(z,y,x)` | `(0,a-b,-b)`",
        "the zero difference is deliberately excluded",
        "common-stabilizer lemma",
        "no same-law assumption is used",
        "difference map is a factor of their cartesian square",
        "rank_r(b)=2",
        "full decoded two-time process is independent",
        "rank-at-least-two lacunary zero-entropy graph branch; open",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "arbitrary algebraic l2 tensor graph pullback; pass",
        "old-y/old-z outputs are fixed reverse readers; pass",
        "escaping moving-base transfer; pass",
        "rank-two reverse decoder; pass",
        "threefold/multiple mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_l2_not_l4_domain_stress()
    check_all_full_s3_rows_and_outputs()
    check_affine_one_use_obstruction()
    check_fixed_and_escaping_difference_ledgers()
    check_weighted_common_haar_coset_shadow()
    check_rank_two_matrix_and_process_secret()
    check_audit_scope()
    print("R-823 hostile audit: PASS")
    print("Domains, process privacy, S3, fixed transfer, Haar cosets, rank two verified")


if __name__ == "__main__":
    main()

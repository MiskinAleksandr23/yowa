#!/usr/bin/env python3
"""Finite exact checks for R-823.

The checker verifies the six reroot exponent/output formulas, the affine
one-use reverse obstruction, literal row-to-row composition, the fixed versus
escaping difference ledger, a finite compact-group shadow of the common
Haar-coset lemma, and a pair-product rank-two hard-secret firewall with no
reverse reader.

It does not prove moving-base release, exclude finite Schmidt rank at least
two on a lacunary zero-entropy graph row, produce Latin divisions, prove
threefold or multiple mixing, or construct a graph-origin counterexample.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r823_attained_graph_decoder_reroot_attack.md"

PINNED = {
    "r819_minimal_threefold_graph_origin_attack.md":
        "f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b",
    "minimal_threefold_graph_origin_attack_r819.sha256":
        "7f6049b6b91a3daaa9640cc4a6db0899c0ce19cd589244d8330c7d23a0bf4e70",
    "r817_graph_origin_norm_attainment_attack.md":
        "fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d",
    "zero_entropy_secret_factor_r487.md":
        "179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee",
    "singular_secret_decoder.md":
        "41d7843f5ac56cd39d1d1312c8fef34df090229a010a3175ee6ddc4a87a49aa3",
    "kernel_fz_return_r375.md":
        "d17ddb39da5c26aa424a18335fb1100cd7b7d428b801430fccaa19070d66ebc8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


Exponent = tuple[int, int]


def add(left: Exponent, right: Exponent) -> Exponent:
    return left[0] + right[0], left[1] + right[1]


def neg(value: Exponent) -> Exponent:
    return -value[0], -value[1]


def sub(left: Exponent, right: Exponent) -> Exponent:
    return add(left, neg(right))


def check_six_reroot_formulas() -> None:
    zero = (0, 0)
    a = (1, 0)
    b = (0, 1)
    roots = (zero, a, b)
    normalized = []
    for root in roots:
        inputs = (sub(a, root), sub(b, root))
        output = neg(root)
        # Translating the root variable back by c recovers the old input
        # exponents a,b and the old output exponent zero.
        assert add(inputs[0], root) == a
        assert add(inputs[1], root) == b
        assert add(output, root) == zero
        normalized.append((inputs, output, "v"))
        normalized.append(((inputs[1], inputs[0]), output, "v_tau"))

    assert len(set(normalized)) == 6
    assert (((1, 0), (0, 1)), (0, 0), "v") in normalized
    assert (((0, 0), (-1, 1)), (-1, 0), "v") in normalized
    assert (((1, -1), (0, 0)), (0, -1), "v") in normalized

    original_differences = {a, b, sub(a, b), neg(a), neg(b), sub(b, a)}
    for (left, right), _output, _orientation in normalized:
        difference = sub(left, right)
        assert difference in original_differences
        assert neg(difference) in original_differences


def check_affine_reverse_incidence() -> None:
    zero = (0, 0)
    a = (1, 0)
    b = (0, 1)

    # A translated use of the decoder has output t and inputs t+a,t+b.
    # Asking for output at old y (t=a) while using only old x,z gives the
    # incompatible coefficient sets below.  Swapping inputs changes no set.
    y_inputs = {add(a, a), add(a, b)}
    assert y_inputs != {zero, b}
    z_inputs = {add(b, a), add(b, b)}
    assert z_inputs != {zero, a}

    # Exhaust the integer scalar equations in a moderate box.  Any equality
    # {2a,a+b}={0,b} forces a=0 (and in the crossed matching also b=0).
    for a_value in range(-20, 21):
        for b_value in range(-20, 21):
            if {2 * a_value, a_value + b_value} == {0, b_value}:
                assert a_value == 0
            if {a_value + b_value, 2 * b_value} == {0, a_value}:
                assert b_value == 0


def check_row_to_row_composition() -> None:
    fixed_p, fixed_q = 3, -2
    for level in range(5, 11):
        scale = 10 ** level
        a_k, b_k = scale, 3 * scale
        a_j, b_j = a_k + fixed_p, b_k + fixed_q
        assert (a_j - a_k, b_j - b_k) == (fixed_p, fixed_q)

        # Applying the coordinatewise row difference maps row k exactly to
        # row j; this is the arithmetic behind equation (3.2).
        assert (a_k + fixed_p, b_k + fixed_q) == (a_j, b_j)
        assert min(abs(a_k), abs(b_k), abs(b_k - a_k)) >= scale
        assert min(abs(a_j), abs(b_j), abs(b_j - a_j)) >= scale - 5

    # The S3 difference transforms are invertible and retain the complete
    # signed catalogue p,q,p-q.
    p, q = (17, 43)
    transforms = ((p, q), (q - p, -p), (-q, p - q))
    for left, right in transforms:
        assert left != 0 and right != 0 and left != right


def shift_tensor(vector, p: int, q: int):
    return {(left + p, right + q): coefficient
            for (left, right), coefficient in vector.items()}


def inner(left, right) -> Fraction:
    return sum(coefficient * right.get(index, 0)
               for index, coefficient in left.items())


def norm_squared(vector) -> Fraction:
    return inner(vector, vector)


def subtract_vectors(left, right):
    answer = defaultdict(Fraction)
    for key, value in left.items():
        answer[key] += value
    for key, value in right.items():
        answer[key] -= value
    return {key: value for key, value in answer.items() if value}


def check_lacunary_product_gap_shadow() -> None:
    # A finite-support tensor vector models one finite tensor catalogue.
    # Fully escaping independent shifts make the shifted support disjoint,
    # so the squared difference is exactly twice the original norm.
    vector = {
        (0, 0): Fraction(2),
        (1, -1): Fraction(-1),
        (3, 2): Fraction(3, 2),
    }
    original_norm = norm_squared(vector)
    assert original_norm == Fraction(29, 4)
    for p, q in ((20, 30), (100, -70), (-200, 310)):
        shifted = shift_tensor(vector, p, q)
        assert inner(vector, shifted) == 0
        gap = subtract_vectors(shifted, vector)
        assert norm_squared(gap) == 2 * original_norm


def shift_vector(vector, amount: int):
    return {index + amount: coefficient for index, coefficient in vector.items()}


def vector_inner(left, right) -> Fraction:
    return sum(coefficient * right.get(index, 0)
               for index, coefficient in left.items())


def check_moving_output_weak_escape_shadow() -> None:
    f = {0: Fraction(1), 2: Fraction(-1), 5: Fraction(1, 2)}
    marks = (
        {0: Fraction(1)},
        {-2: Fraction(3), 4: Fraction(1)},
        {10: Fraction(-1), 12: Fraction(2)},
    )
    norm = vector_inner(f, f)
    assert norm > 0
    previous = None
    for amount in (100, 300, 700, 1500):
        moved = shift_vector(f, -amount)
        assert all(vector_inner(mark, moved) == 0 for mark in marks)
        assert vector_inner(moved, moved) == norm
        if previous is not None:
            difference = subtract_vectors(moved, previous)
            assert norm_squared(difference) == 2 * norm
        previous = moved


def translate(subset: frozenset[int], amount: int, modulus: int):
    return frozenset((value + amount) % modulus for value in subset)


def stabilizer(subset: frozenset[int], modulus: int):
    return frozenset(
        amount for amount in range(modulus)
        if translate(subset, amount, modulus) == subset
    )


def check_finite_common_haar_coset_shadow() -> None:
    # Exhaust all nonempty uniform-support laws on small cyclic groups.
    # Pairwise independence of A,B,A+B is equivalent here to constancy of
    # the two translated conditional supports.  Every accepted pair is a
    # pair of cosets of one common subgroup, exactly as Lemma 4.1 predicts.
    for modulus in range(2, 9):
        subsets = tuple(
            frozenset(value for value in range(modulus) if mask & (1 << value))
            for mask in range(1, 1 << modulus)
        )
        accepted = 0
        for left in subsets:
            for right in subsets:
                conditional_c_given_a = {
                    translate(right, value, modulus) for value in left
                }
                conditional_c_given_b = {
                    translate(left, value, modulus) for value in right
                }
                if len(conditional_c_given_a) != 1:
                    continue
                if len(conditional_c_given_b) != 1:
                    continue
                accepted += 1
                h_left = stabilizer(left, modulus)
                h_right = stabilizer(right, modulus)
                assert h_left == h_right
                subgroup = h_left
                left_coset = translate(subgroup, next(iter(left)), modulus)
                right_coset = translate(subgroup, next(iter(right)), modulus)
                assert left == left_coset
                assert right == right_coset

                sums = Counter(
                    (a + b) % modulus for a in left for b in right
                )
                target = translate(
                    subgroup, (next(iter(left)) + next(iter(right))) % modulus,
                    modulus,
                )
                assert set(sums) == set(target)
                assert len(set(sums.values())) == 1
        assert accepted > 0


def matrix_rank(matrix) -> int:
    work = [[Fraction(value) for value in row] for row in matrix]
    row_count = len(work)
    column_count = len(work[0]) if work else 0
    rank = 0
    for column in range(column_count):
        pivot = next((row for row in range(rank, row_count)
                      if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        pivot_value = work[rank][column]
        work[rank] = [value / pivot_value for value in work[rank]]
        for row in range(row_count):
            if row == rank or not work[row][column]:
                continue
            factor = work[row][column]
            work[row] = [left - factor * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def check_rank_two_one_way_firewall() -> None:
    b_matrix = (
        (1, 1, -1, -1),
        (-1, 1, 1, -1),
        (-1, -1, 1, 1),
        (1, -1, -1, 1),
    )
    assert all(sum(row) == 0 for row in b_matrix)
    assert all(sum(b_matrix[row][column] for row in range(4)) == 0
               for column in range(4))
    assert matrix_rank(b_matrix) == 2

    states = tuple((sign, auxiliary)
                   for sign in (-1, 1) for auxiliary in range(4))
    triples = []
    for y in states:
        for z in states:
            x_sign = b_matrix[y[1]][z[1]]
            for x_auxiliary in range(4):
                x = (x_sign, x_auxiliary)
                triples.append((x, y, z))
                assert x[0] == b_matrix[y[1]][z[1]]
    total = len(triples)
    assert total == 256

    for coordinate in range(3):
        marginal = Counter(triple[coordinate] for triple in triples)
        assert len(marginal) == len(states)
        assert set(marginal.values()) == {total // len(states)}

    for left, right in combinations(range(3), 2):
        marginal = Counter((triple[left], triple[right]) for triple in triples)
        assert len(marginal) == len(states) ** 2
        assert set(marginal.values()) == {total // (len(states) ** 2)}

    # The secret f(Y)=s_y is not a function of (X,Z), and symmetrically for
    # f(Z).  Every conditioning bucket contains both signs.
    reverse_y = defaultdict(set)
    reverse_z = defaultdict(set)
    for x, y, z in triples:
        reverse_y[(x, z)].add(y[0])
        reverse_z[(x, y)].add(z[0])
    assert set(map(frozenset, reverse_y.values())) == {frozenset((-1, 1))}
    assert set(map(frozenset, reverse_z.values())) == {frozenset((-1, 1))}

    # As a kernel on the full eight-state roles, repeating rows and columns
    # over the unused sign coordinates retains Schmidt rank exactly two.
    full_kernel = [
        [b_matrix[y[1]][z[1]] for z in states]
        for y in states
    ]
    assert matrix_rank(full_kernel) == 2
    assert all(sum(row) == 0 for row in full_kernel)
    assert all(sum(full_kernel[row][column] for row in range(8)) == 0
               for column in range(8))


def check_report_scope() -> None:
    text = REPORT.read_text()
    required = (
        "**TWO POSITIVE SUBCASES / RESIDUAL OPEN.**",
        "The bounded admissible tensor hypothesis",
        "G_attained-decoder-moving-base-release",
        "Theorem 3.1 (fixed nonzero row differences are impossible)",
        "Proposition 3.2 (maximal product-base gap in the lacunary branch)",
        "This section adds the standing hypothesis",
        "h(T)=0.",
        "Theorem 4.2 (rank-one exclusion)",
        "does not extend formally to finite rank at least two",
        "ambient one-time construction",
        "not a separated scalar-power graph cluster",
        "**Not proved here**",
        "Without zero entropy, even the",
    )
    for needle in required:
        assert needle in text, needle


def main() -> None:
    check_pins()
    check_six_reroot_formulas()
    check_affine_reverse_incidence()
    check_row_to_row_composition()
    check_lacunary_product_gap_shadow()
    check_moving_output_weak_escape_shadow()
    check_finite_common_haar_coset_shadow()
    check_rank_two_one_way_firewall()
    check_report_scope()
    print("R-823 attained graph-decoder reroot checks: PASS")


if __name__ == "__main__":
    main()

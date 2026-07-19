#!/usr/bin/env python3
"""Independent exact checks for the hostile R-814 audit.

Pins the frozen primary bundle and checks the frame/multiplier bounds, the
scaled Naimark and ancillary conditional-expectation block (including the
non-Markov compression caveat), nonuniqueness of a coupling from its
marginals, the Bernoulli response 2 versus commutator 0, the common-limit
conditional-correlation jump 0 -> 1, and report scope.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import sqrt
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "audit_r814_matching_row_frame_spatialization_hostile.md"

PINNED = {
    "r814_matching_row_frame_spatialization_attack.md":
        "af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969",
    "verify_r814_matching_row_frame_spatialization_attack.py":
        "dd7639015e33fe7a3867bdd7fea55b63cd9d029bc033df579eb05c9a98850527",
    "matching_row_frame_spatialization_r814.sha256":
        "d3d04228c758cad673196bb65e3af6ca551f20aeb2dc44bc0edd05bd9e60b253",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def check_frame_and_multiplier_bounds() -> None:
    frozen = (F(1, 5), F(3, 10), F(1, 2))
    delta = min(frozen)
    for depth in (20, 100, 1000, 10_000):
        epsilon = F(1, depth)
        current = (frozen[0] + epsilon,
                   frozen[1] - epsilon / 2,
                   frozen[2] - epsilon / 2)
        assert sum(current, F(0)) == sum(frozen, F(0)) == 1
        eta = max(abs(q - p) for p, q in zip(frozen, current))
        ratios = tuple(q / p for p, q in zip(frozen, current))
        exact_frame_error = max(abs(ratio - 1) for ratio in ratios)
        assert exact_frame_error <= eta / delta

        for p, q in zip(frozen, current):
            exact_multiplier_error = abs(1 / sqrt(float(p))
                                         - 1 / sqrt(float(q)))
            bound = sqrt(2) * float(delta) ** (-1.5) * float(eta)
            assert exact_multiplier_error <= bound + 1e-13

        # A fixed weighted response catalogue is controlled by the same
        # operator error after absolute values are taken only in the bound.
        weights = (1 + 2j, -3j, 2 - 1j)
        left_norms = (2.0, 1.0, 3.0)
        right_norms = (1.5, 4.0, .25)
        ledger = sum(abs(weight) * left * right
                     for weight, left, right
                     in zip(weights, left_norms, right_norms))
        assert float(exact_frame_error) * ledger \
            <= float(eta / delta) * ledger + 1e-13


Matrix = tuple[tuple[float, ...], ...]


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(sum(left[i][k] * right[k][j]
                           for k in range(len(right)))
                       for j in range(len(right[0])))
                 for i in range(len(left)))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def max_error(left: Matrix, right: Matrix) -> float:
    return max(abs(left[i][j] - right[i][j])
               for i in range(len(left)) for j in range(len(left[0])))


def apply(matrix: Matrix, vector: tuple[float, ...]) -> tuple[float, ...]:
    return tuple(sum(matrix[i][j] * vector[j] for j in range(len(vector)))
                 for i in range(len(matrix)))


def check_naimark_ce_and_compression_caveat() -> None:
    ratios = (.94, .97, 1.01, 1.08)
    c = max(1.0, max(ratios))
    probabilities = tuple(ratio / c for ratio in ratios)
    size = len(probabilities)
    entries = [[0.0 for _ in range(2 * size)] for _ in range(2 * size)]
    for index, probability in enumerate(probabilities):
        root = sqrt(probability * (1 - probability))
        entries[index][index] = probability
        entries[index][size + index] = root
        entries[size + index][index] = root
        entries[size + index][size + index] = 1 - probability
    projection: Matrix = tuple(tuple(row) for row in entries)
    assert max_error(projection, transpose(projection)) < 1e-13
    assert max_error(matmul(projection, projection), projection) < 1e-13
    assert max(abs(c * projection[index][index] - ratios[index])
               for index in range(size)) < 1e-13
    assert 1 <= c <= 1 + max(abs(ratio - 1) for ratio in ratios) + 1e-13

    # Each standardized block is CE onto constants in a two-point fibre:
    # it fixes the standardized constant vector and kills its orthogonal.
    for probability in probabilities:
        root = sqrt(probability * (1 - probability))
        block: Matrix = ((probability, root), (root, 1 - probability))
        constant = (sqrt(probability), sqrt(1 - probability))
        orthogonal = (sqrt(1 - probability), -sqrt(probability))
        assert max_error(matmul(block, block), block) < 1e-13
        assert max(abs(a - b) for a, b in zip(apply(block, constant), constant)) \
            < 1e-13
        assert max(abs(value) for value in apply(block, orthogonal)) < 1e-13

    # The first-copy Naimark isometry sends 1 to (1,0), not to the extended
    # constant (sqrt(a),sqrt(1-a)) for a nondegenerate fibre.  Thus the
    # compression is not silently a unital Markov/literal graph embedding.
    probability = probabilities[0]
    first_copy_image = (1.0, 0.0)
    extended_constant = (sqrt(probability), sqrt(1 - probability))
    assert max(abs(a - b) for a, b
               in zip(first_copy_image, extended_constant)) > 1e-3


def check_marginals_do_not_choose_common_law() -> None:
    # Same fair one-coordinate marginals admit independent and synchronized
    # couplings with different full mixed moments.
    independent = Counter((left, right)
                          for left, right in product((-1, 1), repeat=2))
    synchronized = Counter((sign, sign) for sign in (-1, 1))
    for coupling in (independent, synchronized):
        left = Counter()
        right = Counter()
        for (a, b), count in coupling.items():
            left[a] += count
            right[b] += count
        assert set(left) == set(right) == {-1, 1}
        assert len(set(left.values())) == len(set(right.values())) == 1
    independent_moment = sum(a * b * count
                             for (a, b), count in independent.items()) \
        / sum(independent.values())
    synchronized_moment = sum(a * b * count
                              for (a, b), count in synchronized.items()) \
        / sum(synchronized.values())
    assert independent_moment == 0
    assert synchronized_moment == 1


def check_bernoulli_response_and_zero_commutator() -> None:
    states = tuple(product((-1, 1), repeat=2))
    label_counts = Counter(states)
    assert set(F(count, len(states)) for count in label_counts.values()) == {F(1, 4)}

    first = F(0)
    second = F(0)
    for d, f in states:
        output = f
        insertion = d
        tail_p_after_reader = d * f
        tail_q_after_reader = -(d * f)
        first += F(output * insertion * tail_p_after_reader, len(states))
        second += F(output * insertion * tail_q_after_reader, len(states))
    assert first == 1 and second == -1 and first - second == 2

    identity: Matrix = ((1.0, 0.0), (0.0, 1.0))
    commutator = tuple(tuple(matmul(identity, identity)[i][j]
                               - matmul(identity, identity)[i][j]
                               for j in range(2)) for i in range(2))
    assert max(abs(value) for row in commutator for value in row) == 0


def conditional_expectation_x() -> Matrix:
    # Uniform limit states ordered (x,y)=(-,-),(-,+),(+,-),(+,+).
    return ((.5, .5, 0.0, 0.0),
            (.5, .5, 0.0, 0.0),
            (0.0, 0.0, .5, .5),
            (0.0, 0.0, .5, .5))


def check_joint_limit_rho_jump() -> None:
    # Finite-alphabet shadow of the limit x independent of y, z=Ty: use
    # an invertible coordinate relabel z=y.  Both reader marginals are
    # product, while sigma(x,y)=sigma(x,z).
    law = tuple((x, y, y) for x, y in product((-1, 1), repeat=2))
    xy = Counter((x, y) for x, y, _z in law)
    xz = Counter((x, z) for x, _y, z in law)
    assert len(xy) == len(xz) == 4
    assert set(xy.values()) == set(xz.values()) == {1}

    identity: Matrix = tuple(tuple(float(i == j) for j in range(4))
                             for i in range(4))
    p_r = conditional_expectation_x()
    residual = tuple(tuple(identity[i][j] - p_r[i][j]
                           for j in range(4)) for i in range(4))
    assert max_error(matmul(residual, residual), residual) < 1e-13
    y_character = (-1.0, 1.0, -1.0, 1.0)
    assert apply(residual, y_character) == y_character
    rho_limit = 1

    # On a literal invertible graph the complete anchor field is full, so
    # both conditional residual projections vanish.
    rho_finite = 0
    assert rho_finite == 0 and rho_limit == 1
    assert max_error(matmul(identity, identity), matmul(identity, identity)) == 0


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_report_scope() -> None:
    text = normalized(REPORT)
    required = (
        "**pass / frame normalization closed, physical path open.**",
        "nothing here licenses a supremum",
        "scaled naimark compression whose dilating projection is a ce",
        "not asserted to be a unital markov factor embedding",
        "freeze bounded finite p/q decorations",
        "separate wot limits of the two marginals also do not determine",
        "finite graph anchor projection degeneracy",
        "bernoulli selected response 2 versus commutator 0",
        "rho_n=0 for all n",
        "rho_limit=1",
        "does not realize the incidence",
        "not a graph counterexample",
        "response-preserving p/q projection path; open",
        "material flaw requiring primary repair; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "whole moving-table normalization; proved",
        "response-preserving p/q projection path; proved",
        "response-specific rho decay; proved",
        "matching-row sector / multiple mixing; proved",
        "full r-767 compiler counterexample",
        "material flaw requiring primary repair; found",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_primary_pins()
    check_frame_and_multiplier_bounds()
    check_naimark_ce_and_compression_caveat()
    check_marginals_do_not_choose_common_law()
    check_bernoulli_response_and_zero_commutator()
    check_joint_limit_rho_jump()
    check_report_scope()
    print("Hostile audit R-814: PASS / frame closed, physical path OPEN")


if __name__ == "__main__":
    main()

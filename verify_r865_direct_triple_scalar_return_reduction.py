#!/usr/bin/env python3
"""Deterministic checks for R-865.

The checker verifies the bounded rank-one exposure in finite shadows, the
scalar weak-limit/Gram normal form, the exact P/Q path tree, coherent versus
individual path energy, the N-span residual, and strict/equality noisy-parity
channel shadows.  It pins the audited R-819 and R-823 inputs and the hostile
audit of the R-860 scalar core.

It does not prove graph-origin scalar-return decoherence, threefold mixing,
the compiler bridges, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r865_direct_triple_scalar_return_reduction.md"

PINNED = {
    "minimal_threefold_graph_origin_audited_r819.sha256":
        "8c755768b8c791a4d946a2169f3679920b012707e10d86452d900fc7c33821c0",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "audit_infinite_rank_scalar_return_r864.sha256":
        "7b5756e1d6d2cb57b8d58b484433224e57449ea58e6b766b76f8be6a60563be2",
    "theorem_wide_dependency_audit_r850.sha256":
        "1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba",
}


Vector = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size))
                 for i in range(size))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[j][i] for j in range(len(matrix)))
                 for i in range(len(matrix[0])))


def matmul(left: Matrix, right: Matrix) -> Matrix:
    columns = transpose(right)
    return tuple(
        tuple(sum((a * b for a, b in zip(row, column)), F(0))
              for column in columns)
        for row in left
    )


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0))
                 for row in matrix)


def sub(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(row_left, row_right))
                 for row_left, row_right in zip(left, right))


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def outer(left: Vector, right: Vector) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def projection(unit_vector: Vector) -> Matrix:
    assert dot(unit_vector, unit_vector) == 1
    return outer(unit_vector, unit_vector)


def check_rank_one_exposure_shadow() -> None:
    # Columns are images of the four basis simple tensors e_i tensor e_j.
    channel = (
        (F(0), F(1, 3), F(0), F(1, 5)),
        (F(0), F(0), F(2, 7), F(0)),
    )
    assert any(any(entry != 0 for entry in column)
               for column in transpose(channel))
    nonzero_simple_images = [
        column for column in transpose(channel)
        if any(entry != 0 for entry in column)
    ]
    assert len(nonzero_simple_images) == 3

    # If every basis simple tensor were killed, linearity would kill the
    # entire finite tensor product.  This is the finite shadow of the dense
    # bounded-simple-tensor argument.
    killed = tuple(tuple(F(0) for _ in range(4)) for _ in range(2))
    for vector in product(range(-2, 3), repeat=4):
        assert matvec(killed, tuple(F(value) for value in vector)) == (F(0), F(0))


def equicorrelated_vectors(count: int) -> tuple[Vector, ...]:
    # theta=(3/5)^2=9/25 and 1-theta=(4/5)^2=16/25.
    common = F(3, 5)
    private = F(4, 5)
    dimension = count + 1
    vectors = []
    for index in range(count):
        vector = [F(0)] * dimension
        vector[0] = common
        vector[index + 1] = private
        vectors.append(tuple(vector))
    return tuple(vectors)


def check_tail_gram_normal_form() -> None:
    vectors = equicorrelated_vectors(18)
    theta = F(9, 25)
    for i, left in enumerate(vectors):
        assert dot(left, left) == 1
        for j, right in enumerate(vectors):
            expected = 1 if i == j else theta
            assert dot(left, right) == expected

    # In the infinite version the private coordinates weakly escape and
    # the weak limit is (3/5)e_0, of squared norm theta.
    weak_limit = tuple([F(3, 5)] + [F(0)] * 18)
    assert dot(weak_limit, weak_limit) == theta
    for vector in vectors:
        assert dot(vector, weak_limit) == theta

    # Rational unit vectors with weak/norm limit a unit vector illustrate
    # why theta=1 upgrades weak convergence to strong convergence.
    for n in range(2, 40):
        a = F(n * n - 1, n * n + 1)
        b = F(2 * n, n * n + 1)
        vector = (a, b)
        assert dot(vector, vector) == 1
        distance_square = (a - 1) ** 2 + b * b
        assert distance_square == F(4, n * n + 1)


def check_scalar_pq_tree() -> None:
    theta = F(9, 25)
    for edge_count in range(2, 9):
        vectors = equicorrelated_vectors(edge_count + 1)
        dimension = len(vectors[0])
        projections = tuple(projection(vector) for vector in vectors)
        complements = tuple(sub(identity(dimension), matrix)
                            for matrix in projections)
        endpoint_left = vectors[0]
        endpoint_right = vectors[edge_count]

        coherent_sum = F(0)
        individual_energy = F(0)
        for word in product((0, 1), repeat=edge_count - 1):
            current = endpoint_right
            for position in reversed(range(1, edge_count)):
                operator = projections[position] if word[position - 1] else complements[position]
                current = matvec(operator, current)
            amplitude = dot(endpoint_left, current)
            p_count = sum(word)
            q_count = len(word) - p_count
            expected = theta ** (p_count + 1) * (1 - theta) ** q_count
            assert amplitude == expected
            coherent_sum += amplitude
            individual_energy += amplitude * amplitude

        assert coherent_sum == theta
        formula = theta * theta * (
            theta * theta + (1 - theta) * (1 - theta)
        ) ** (edge_count - 1)
        assert individual_energy == formula
        assert coherent_sum * coherent_sum >= individual_energy

    late_individual = theta * theta * (
        theta * theta + (1 - theta) * (1 - theta)
    ) ** 30
    assert 100000 * late_individual < theta * theta


def check_old_span_residual() -> None:
    for theta in (F(1, 5), F(9, 25), F(3, 4)):
        previous_capture = F(0)
        for row_count in range(1, 80):
            capture = (row_count * theta * theta
                       / (1 + (row_count - 1) * theta))
            residual = 1 - capture
            residual_formula = ((1 - theta) * (1 + row_count * theta)
                                / (1 + (row_count - 1) * theta))
            assert residual == residual_formula
            assert capture > previous_capture
            assert capture < theta
            assert residual > 1 - theta
            previous_capture = capture


def noisy_parity_states(rho: F) -> dict[tuple[int, int, int], F]:
    return {
        (x, a, b): F(1, 8) * (1 + rho * x * a * b)
        for x, a, b in product((-1, 1), repeat=3)
    }


def check_strict_and_equality_channel_shadows() -> None:
    for rho in (F(1, 2), F(1)):
        states = noisy_parity_states(rho)
        assert all(probability >= 0 for probability in states.values())
        assert sum(states.values(), F(0)) == 1

        # All three pair marginals are uniform products.
        for fixed_positions in ((0, 1), (0, 2), (1, 2)):
            for values in product((-1, 1), repeat=2):
                marginal = sum(
                    (probability for state, probability in states.items()
                     if tuple(state[index] for index in fixed_positions) == values),
                    F(0),
                )
                assert marginal == F(1, 4)

        # For v(a,b)=ab, conditional expectation is Kv(x)=rho*x.
        for x in (-1, 1):
            numerator = sum((probability * a * b
                             for (source, a, b), probability in states.items()
                             if source == x), F(0))
            source_mass = sum((probability
                               for (source, _, _), probability in states.items()
                               if source == x), F(0))
            assert numerator / source_mass == rho * x

        theta = rho * rho
        assert 0 < theta <= 1
        conditional_variance = 1 - theta
        if rho == 1:
            assert conditional_variance == 0
            assert all(probability == 0 or x == a * b
                       for (x, a, b), probability in states.items())
        else:
            assert 0 < conditional_variance < 1


def check_noncentered_bernoulli_scope_firewall() -> None:
    # On four independent fair signs, phi=psi=1+X has L2 norm sqrt(2).
    # Two disjoint normalized packet rows therefore have norm one but
    # crossed Gram 1/4.  This is why the strict gate must retain the
    # centeredness inherited from the nonproduct top channel.
    norm_left = F(0)
    norm_right = F(0)
    crossed = F(0)
    for x1, x2, x3, x4 in product((-1, 1), repeat=4):
        left = F((1 + x1) * (1 + x2), 2)
        right = F((1 + x3) * (1 + x4), 2)
        weight = F(1, 16)
        norm_left += weight * left * left
        norm_right += weight * right * right
        crossed += weight * left * right
    assert norm_left == norm_right == 1
    assert crossed == F(1, 4)


def check_scope() -> None:
    text = REPORT.read_text()
    required = (
        "chosen **after** this",
        "lambda!=mu^3  iff  K_0!=0",
        "v=phi tensor psi,              Kv!=0",
        "theta=||eta||_2^2=||Kv||_2^2/||v||_2^2",
        "uniformly on late i<k",
        "G_graph-origin-scalar-return-decoherence",
        "phi,psi in L_infinity(mu) intersect L2_0(mu)",
        "h_mu(T)=0",
        "||eta||_2^2 notin (0,1)",
        "The `P/Q` tree is an algebraic contradiction",
        "Centering is essential",
        "does **not** inherit R-860's upstream equality secret",
        "The gain is a sharp normal form, not a smaller already-solved theorem",
        "R-813 cluster weak-mixing gate for order three;               BYPASSED",
        "compiler C1--C4 for order three;                              BYPASSED",
        "arbitrary-arity compiler/terminal C5;                         OPEN",
        "threefold mixing from presently proved inputs;                OPEN",
        "universal multiple mixing;                                    OPEN",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "threefold mixing;                                             PROVED",
        "universal multiple mixing;                                    PROVED",
        "ordinary twofold mixing proves (5.10)",
        "lambda is weakly mixing by R-813",
        "theta=1 by same-row convergence",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_rank_one_exposure_shadow()
    check_tail_gram_normal_form()
    check_scalar_pq_tree()
    check_old_span_residual()
    check_strict_and_equality_channel_shadows()
    check_noncentered_bernoulli_scope_firewall()
    check_scope()
    print("R-865 direct triple scalar-return reduction checks: PASS")


if __name__ == "__main__":
    main()

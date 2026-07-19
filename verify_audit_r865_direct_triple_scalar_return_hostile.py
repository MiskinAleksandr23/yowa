#!/usr/bin/env python3
"""Independent deterministic checks for the R-869 hostile audit of R-865.

The script does not import the R-865 checker.  It pins the frozen provenance,
checks a finite simple-tensor exposure shadow, a non-ideal tail-uniform Gram
family, the strict P/Q tree and old-span formulas with different rational
parameters, the norm-one weak/strong edge, strict versus equality noisy-
parity channels, and the uncentered Bernoulli counterexample to the boxed gate
as worded.  It also enforces the required repair and exact open scope.

No finite calculation can prove the imported relative-Pinsker theorem, the
open graph-origin chronology gate, threefold mixing, or all-orders mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r865_direct_triple_scalar_return_hostile.md"
PRIMARY = ROOT / "r865_direct_triple_scalar_return_reduction.md"

PINNED = {
    "direct_triple_scalar_return_reduction_r865.sha256":
        "a24689874f0b49ecd1896590ac35f2c883f2b5335ebb3e87f3183af7daf8cabb",
    "minimal_threefold_graph_origin_audited_r819.sha256":
        "8c755768b8c791a4d946a2169f3679920b012707e10d86452d900fc7c33821c0",
    "attained_graph_decoder_reroot_audited_r823.sha256":
        "406288e218d2a498d2f2d9e02dd22ce01cd9fc34da202d9f4464c47f5d3fd26b",
    "audit_infinite_rank_scalar_return_r864.sha256":
        "7b5756e1d6d2cb57b8d58b484433224e57449ea58e6b766b76f8be6a60563be2",
    "theorem_wide_dependency_audit_r850.sha256":
        "1f1b2c109952cec2b104fd6b84cf5fe375518986f59764e2613acf455423f4ba",
    "all_cut_tail_square_function_r597.md":
        "da0496cc76f8c594c08719b029c60e1884a2cc2913923dec093e8b170f7690e0",
    "zero_entropy_causal_tail_r624.md":
        "4f670a2d04bb4b47dd300f772d60bdcc4c149e1a48d301b4c0ae8a2c72d361b4",
    "cluster_diagonal_mixing_r297.md":
        "a0fcdc9b83b4bd6be99ba713e52914b59d352e84da7e710e753a73123164ca3f",
}


Vector = tuple[F, ...]
Matrix = tuple[tuple[F, ...], ...]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_provenance() -> None:
    for name, expected in PINNED.items():
        actual = sha256(ROOT / name)
        assert actual == expected, (name, actual, expected)


def dot(left: Vector, right: Vector) -> F:
    return sum((a * b for a, b in zip(left, right)), F(0))


def transpose(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[row][column] for row in range(len(matrix)))
                 for column in range(len(matrix[0])))


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum((a * b for a, b in zip(row, vector)), F(0))
                 for row in matrix)


def identity(size: int) -> Matrix:
    return tuple(tuple(F(int(i == j)) for j in range(size))
                 for i in range(size))


def subtract(left: Matrix, right: Matrix) -> Matrix:
    return tuple(tuple(a - b for a, b in zip(lrow, rrow))
                 for lrow, rrow in zip(left, right))


def outer(left: Vector, right: Vector) -> Matrix:
    return tuple(tuple(a * b for b in right) for a in left)


def projection(unit: Vector) -> Matrix:
    assert dot(unit, unit) == 1
    return outer(unit, unit)


def solve(matrix: Matrix, rhs: Vector) -> Vector:
    """Exact rational Gaussian elimination."""

    rows = [list(row) + [value] for row, value in zip(matrix, rhs)]
    size = len(rows)
    for column in range(size):
        pivot = next(row for row in range(column, size)
                     if rows[row][column] != 0)
        rows[column], rows[pivot] = rows[pivot], rows[column]
        scale = rows[column][column]
        rows[column] = [entry / scale for entry in rows[column]]
        for row in range(size):
            if row == column:
                continue
            multiplier = rows[row][column]
            if multiplier:
                rows[row] = [a - multiplier * b
                             for a, b in zip(rows[row], rows[column])]
    return tuple(row[-1] for row in rows)


def check_simple_tensor_exposure_shadow() -> None:
    # Six columns are images of the basis simple tensors e_i tensor f_j in
    # a 2-by-3 finite top tensor product.  A nonzero linear map must expose
    # at least one nonzero basis-simple image.
    channel = (
        (F(0), F(2, 11), F(0), F(0), F(-3, 17), F(0)),
        (F(0), F(0), F(0), F(5, 19), F(0), F(0)),
        (F(0), F(1, 13), F(0), F(0), F(0), F(7, 23)),
    )
    columns = transpose(channel)
    exposed = [column for column in columns if any(column)]
    assert len(exposed) == 4

    witness = (F(0), F(3), F(0), F(-2), F(0), F(1))
    assert any(matvec(channel, witness))
    contributing = [index for index, coefficient in enumerate(witness)
                    if coefficient and any(columns[index])]
    assert contributing

    killed = tuple(tuple(F(0) for _ in range(6)) for _ in range(3))
    for coefficients in product(range(-1, 2), repeat=6):
        assert matvec(killed, tuple(map(F, coefficients))) == (F(0),) * 3


def rational_unit_pair(parameter: F) -> tuple[F, F]:
    common = 2 * parameter / (1 + parameter * parameter)
    private = (1 - parameter * parameter) / (1 + parameter * parameter)
    assert common * common + private * private == 1
    return common, private


def varying_tail_vectors(count: int) -> tuple[tuple[Vector, ...], tuple[F, ...]]:
    vectors: list[Vector] = []
    commons: list[F] = []
    for index in range(count):
        # t_n decreases rationally to 1/5, giving c_n -> 5/13.
        parameter = F(1, 5) + F(1, 40 + index)
        common, private = rational_unit_pair(parameter)
        vector = [F(0)] * (count + 1)
        vector[0] = common
        vector[index + 1] = private
        vectors.append(tuple(vector))
        commons.append(common)
    return tuple(vectors), tuple(commons)


def check_nonideal_tail_uniform_gram() -> None:
    vectors, commons = varying_tail_vectors(80)
    common_limit = F(5, 13)
    theta = F(25, 169)
    eta = tuple([common_limit] + [F(0)] * 80)
    assert dot(eta, eta) == theta

    for index, vector in enumerate(vectors):
        assert dot(vector, vector) == 1
        assert dot(vector, eta) == commons[index] * common_limit
        for later in range(index + 1, len(vectors)):
            assert dot(vector, vectors[later]) == commons[index] * commons[later]

    tail_errors = []
    for cutoff in (0, 10, 20, 35, 50, 65):
        errors = [abs(dot(vectors[i], vectors[j]) - theta)
                  for i in range(cutoff, len(vectors))
                  for j in range(i + 1, len(vectors))]
        tail_errors.append(max(errors))
    assert all(later < earlier
               for earlier, later in zip(tail_errors, tail_errors[1:]))
    assert tail_errors[-1] < tail_errors[0] / 2

    # A finite fully separated chronology shadow: every later row's two
    # times are far from all earlier packet times, with the minimum distance
    # increasing down the selected tail.
    rows = tuple((2 ** (4 * n), 3 * 2 ** (4 * n)) for n in range(2, 12))
    for tail in range(1, len(rows)):
        old = [time for row in rows[:tail] for time in row]
        new_a, new_b = rows[tail]
        assert min(abs(new_a - time) for time in old) >= tail
        assert min(abs(new_b - time) for time in old) >= tail
        assert abs(new_a - new_b) >= tail


def ideal_vectors(count: int) -> tuple[Vector, ...]:
    common = F(5, 13)
    private = F(12, 13)
    vectors = []
    for index in range(count):
        vector = [F(0)] * (count + 1)
        vector[0] = common
        vector[index + 1] = private
        vectors.append(tuple(vector))
    return tuple(vectors)


def check_strict_pq_tree() -> None:
    theta = F(25, 169)
    contraction = theta * theta + (1 - theta) * (1 - theta)
    assert 0 < contraction < 1

    for edge_count in range(2, 9):
        vectors = ideal_vectors(edge_count + 1)
        dimension = len(vectors[0])
        projections = tuple(projection(vector) for vector in vectors)
        complements = tuple(subtract(identity(dimension), operator)
                            for operator in projections)
        endpoint_left = vectors[0]
        endpoint_right = vectors[-1]

        coherent = F(0)
        individual = F(0)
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
            coherent += amplitude
            individual += amplitude * amplitude

        assert coherent == theta
        assert individual == theta * theta * contraction ** (edge_count - 1)

    assert theta * theta * contraction ** 80 < theta * theta / 10**6


def check_old_span_formula() -> None:
    for theta in (F(2, 9), F(25, 169), F(7, 10)):
        previous = F(0)
        for size in range(1, 18):
            gram = tuple(tuple((1 if i == j else theta)
                               for j in range(size))
                         for i in range(size))
            cross = tuple(theta for _ in range(size))
            coefficients = solve(gram, cross)
            captured = dot(cross, coefficients)
            formula = size * theta * theta / (1 + (size - 1) * theta)
            residual = 1 - captured
            residual_formula = ((1 - theta) * (1 + size * theta)
                                / (1 + (size - 1) * theta))
            assert captured == formula
            assert residual == residual_formula
            assert previous < captured < theta
            assert residual > 1 - theta
            previous = captured


def check_theta_one_weak_plus_norm_shadow() -> None:
    # Rational unit vectors converge weakly (in this two-coordinate shadow,
    # strongly) to the unit vector e_0.  The exact distance verifies the
    # Hilbert weak-plus-norm edge used by R-865.
    distances = []
    for n in range(3, 80):
        first = F(n * n - 4, n * n + 4)
        second = F(4 * n, n * n + 4)
        vector = (first, second)
        assert dot(vector, vector) == 1
        distance_squared = (first - 1) ** 2 + second * second
        assert distance_squared == F(16, n * n + 4)
        distances.append(distance_squared)
    assert all(later < earlier for earlier, later in zip(distances, distances[1:]))


def noisy_parity(rho: F) -> dict[tuple[int, int, int], F]:
    return {(x, a, b): F(1, 8) * (1 + rho * x * a * b)
            for x, a, b in product((-1, 1), repeat=3)}


def check_strict_without_equality_and_theta_one_channel() -> None:
    for rho in (F(2, 3), F(1)):
        law = noisy_parity(rho)
        assert all(probability >= 0 for probability in law.values())
        assert sum(law.values(), F(0)) == 1

        for pair in ((0, 1), (0, 2), (1, 2)):
            for values in product((-1, 1), repeat=2):
                marginal = sum((probability
                                for state, probability in law.items()
                                if tuple(state[index] for index in pair) == values),
                               F(0))
                assert marginal == F(1, 4)

        # With v(a,b)=ab, K v(x)=rho*x and theta=rho^2.
        for x in (-1, 1):
            source_mass = sum((probability
                               for (source, _, _), probability in law.items()
                               if source == x), F(0))
            conditional = sum((probability * a * b
                               for (source, a, b), probability in law.items()
                               if source == x), F(0)) / source_mass
            assert conditional == rho * x

        theta = rho * rho
        variance = 1 - theta
        if rho == 1:
            assert variance == 0
            assert all(probability == 0 or x == a * b
                       for (x, a, b), probability in law.items())
        else:
            assert 0 < variance < 1
            # Both equality and inequality have positive conditional mass:
            # the strict channel has no deterministic equality secret.
            assert any(probability > 0 and x == a * b
                       for (x, a, b), probability in law.items())
            assert any(probability > 0 and x != a * b
                       for (x, a, b), probability in law.items())


def check_uncentered_bernoulli_gate_counterexample() -> None:
    # On iid signs, phi=psi=1+X has E(phi)=1 and ||phi||_2^2=2.
    # Every row uses two distinct coordinates and different rows use four
    # distinct coordinates.  Normalized packets have norm one but strict
    # off-row Gram theta=1/4.  This is a literal all-orders-mixing firewall
    # against omitting centeredness from the boxed gate.
    signs = (-1, 1)
    mean = sum((F(1 + sign, 2) for sign in signs), F(0))
    second_moment = sum((F((1 + sign) ** 2, 2) for sign in signs), F(0))
    assert mean == 1
    assert second_moment == 2

    packet_norm_square = sum(
        (F(((1 + first) * (1 + second)) ** 2, 4)
         for first, second in product(signs, repeat=2)),
        F(0),
    ) / 4
    assert packet_norm_square == 1

    cross_gram = sum(
        (F((1 + x1) * (1 + x2) * (1 + x3) * (1 + x4), 4)
         for x1, x2, x3, x4 in product(signs, repeat=4)),
        F(0),
    ) / 16
    theta = F(1, 4)
    assert cross_gram == theta
    assert 0 < theta < 1

    # For centered phi=psi=X the same independent-coordinate calculation
    # gives zero, showing exactly which omitted hypothesis the firewall uses.
    centered_cross = sum(
        (F(x1 * x2 * x3 * x4)
         for x1, x2, x3, x4 in product(signs, repeat=4)),
        F(0),
    ) / 16
    assert centered_cross == 0

    # The P/Q identity itself forces aggregate cross coherence to theta^2:
    # it cannot simultaneously be declared zero while retaining this Gram.
    contraction = theta * theta + (1 - theta) * (1 - theta)
    individual_energy = theta * theta * contraction ** 60
    aggregate_cross = theta * theta - individual_energy
    assert aggregate_cross > F(99, 100) * theta * theta


def check_scope_and_chronology_firewall() -> None:
    audit = AUDIT.read_text()
    primary = PRIMARY.read_text()

    required_audit = (
        "REPAIR / CORE REDUCTION ACCEPTED",
        "Pinsker reduction is performed before the channel",
        "G_graph-origin-scalar-return-decoherence",
        "no equality secret, singular",
        "arbitrary-arity bridge and it proves neither",
        "Centeredness is mandatory: a literal Bernoulli firewall",
        "zero-entropy centered same-one-T strict-Gram exclusion;         OPEN",
        "boxed gate retains phi,psi centered and nonzero;                REPAIR",
        "threefold mixing from current inputs;                           OPEN",
        "universal multiple mixing;                                     OPEN",
        "same-one-T graph counterexample;                                NONE",
    )
    for phrase in required_audit:
        assert phrase in audit, phrase

    required_primary = (
        "chosen **after** this",
        "uniformly on late i<k",
        "does **not** inherit R-860's upstream equality secret",
        "arbitrary-arity compiler/terminal C5;                         OPEN",
        "threefold mixing from presently proved inputs;                OPEN",
        "universal multiple mixing;                                    OPEN",
    )
    for phrase in required_primary:
        assert phrase in primary, phrase

    gate_text = primary.split("### 5.1 Exact remaining gate", 1)[1].split(
        "For example", 1
    )[0]
    gate_flat = " ".join(gate_text.split())
    assert "on one mixing" in gate_flat and "transformation" in gate_flat
    assert "centered" not in gate_text
    assert "zero-entropy" not in gate_text

    forbidden = (
        "PASS / ACCEPT R-865 UNCHANGED",
        "zero-entropy centered same-one-T strict-Gram exclusion;         PROVED",
        "threefold mixing from current inputs;                           PROVED",
        "universal multiple mixing;                                     PROVED",
        "R-860 privacy therefore proves",
        "threefold mixing implies all finite orders",
    )
    for phrase in forbidden:
        assert phrase not in audit, phrase

    remote_counts = {arity: arity - 1 for arity in range(3, 9)}
    assert remote_counts[3] == 2
    assert all(remote_counts[arity] > 2 for arity in range(4, 9))


def main() -> None:
    check_provenance()
    check_simple_tensor_exposure_shadow()
    check_nonideal_tail_uniform_gram()
    check_strict_pq_tree()
    check_old_span_formula()
    check_theta_one_weak_plus_norm_shadow()
    check_strict_without_equality_and_theta_one_channel()
    check_uncentered_bernoulli_gate_counterexample()
    check_scope_and_chronology_firewall()
    print("R-869 hostile audit checks: PASS (verdict REPAIR; core accepted)")


if __name__ == "__main__":
    main()

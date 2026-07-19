#!/usr/bin/env python3
"""Independent exact checks for the R-902 hostile audit of frozen R-900.

The checker pins and validates R-900 plus repaired/audited R-883 provenance,
then independently checks finite equivalence under products, seeds, Markov
kernels and postselection; complex conditional-expectation Pythagoras; every
top-parity product face; finite full support; replica moments, posterior
correlations and the vanishing arity gap; diagonal flattening rank; and the
relative-versus-Cartesian distinction.

Finite computation does not replace the report's measurable-space proofs and
does not prove same-one-T chronological extraction, any strict G_s, universal
multiple mixing, or Rokhlin's problem.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r900_replica_rank_one_extraction_hostile.md"

PINNED = {
    "replica_rank_one_extraction_attack_r900.sha256":
        "ab24fba0d530d5ec6a560bfe179a2613f5ae27c69a8ed2648dadcec0b7e10fee",
    "shared_source_replica_purification_attack_repaired_r890.sha256":
        "bebe2aa6f0f29928cf09d21f8a5f7f52f79683813b533ee8148f546c28e5d91f",
    "audit_repaired_shared_source_replica_purification_r895.sha256":
        "fdc7f2265299246060e0d6217a068159e862dd3dc28a4c6efb8396d5aa84883b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def validate_manifest(path: Path) -> None:
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        expected, name = line.split(maxsplit=1)
        assert digest(ROOT / name) == expected, (path.name, name)


def check_provenance() -> None:
    for name, expected in PINNED.items():
        path = ROOT / name
        assert digest(path) == expected, (name, digest(path), expected)
        validate_manifest(path)


# Exact complex arithmetic is represented by pairs of rational numbers.
ComplexQ = tuple[F, F]


def cadd(left: ComplexQ, right: ComplexQ) -> ComplexQ:
    return left[0] + right[0], left[1] + right[1]


def cscale(scale: F, value: ComplexQ) -> ComplexQ:
    return scale * value[0], scale * value[1]


def csub(left: ComplexQ, right: ComplexQ) -> ComplexQ:
    return left[0] - right[0], left[1] - right[1]


def abs2(value: ComplexQ) -> F:
    return value[0] ** 2 + value[1] ** 2


def weighted_mean(law, values) -> ComplexQ:
    answer = (F(0), F(0))
    for point, mass in law.items():
        answer = cadd(answer, cscale(mass, values[point]))
    return answer


def check_complex_conditional_pythagoras() -> None:
    # A nontrivial finite channel with positive, unequal conditional laws.
    plus = (F(1, 2), F(1, 3), F(1, 6))
    minus = (F(1, 5), F(3, 10), F(1, 2))
    values = ((F(2), F(-1)), (F(-3, 2), F(4)), (F(5, 3), F(7, 5)))
    priors = (F(2, 5), F(3, 5))

    means = []
    input_norm2 = F(0)
    for prior, law in zip(priors, (plus, minus)):
        mean = (F(0), F(0))
        for mass, value in zip(law, values):
            mean = cadd(mean, cscale(mass, value))
            input_norm2 += prior * mass * abs2(value)
        means.append(mean)

    projection_norm2 = sum(
        prior * abs2(mean) for prior, mean in zip(priors, means)
    )
    residual_norm2 = F(0)
    for prior, law, mean in zip(priors, (plus, minus), means):
        for mass, value in zip(law, values):
            residual_norm2 += prior * mass * abs2(csub(value, mean))
    assert input_norm2 - projection_norm2 == residual_norm2
    assert residual_norm2 > 0

    constant = (F(7, 4), F(-9, 5))
    constant_input = abs2(constant)
    constant_projection = sum(prior * abs2(constant) for prior in priors)
    assert constant_input == constant_projection


def tensor_law(base: tuple[F, ...], copies: int) -> dict[tuple[int, ...], F]:
    law = {}
    for point in product(range(len(base)), repeat=copies):
        law[point] = prod((base[index] for index in point), start=F(1))
    assert sum(law.values(), F(0)) == 1
    return law


def pushforward(law, kernel):
    output = {z: F(0) for z in range(len(next(iter(kernel.values()))))}
    for point, mass in law.items():
        for z, transition in enumerate(kernel[point]):
            output[z] += mass * transition
    assert sum(output.values(), F(0)) == 1
    return output


def check_products_seed_markov_and_postselection() -> None:
    p_plus = (F(1, 2), F(1, 3), F(1, 6))
    p_minus = (F(1, 6), F(1, 2), F(1, 3))
    seed = (F(1, 4), F(3, 4))
    copies = 3
    plus_rows = tensor_law(p_plus, copies)
    minus_rows = tensor_law(p_minus, copies)
    plus = {}
    minus = {}
    for rows in plus_rows:
        for coin, coin_mass in enumerate(seed):
            plus[rows + (coin,)] = plus_rows[rows] * coin_mass
            minus[rows + (coin,)] = minus_rows[rows] * coin_mass
    assert set(plus) == set(minus)
    assert all(plus[w] > 0 and minus[w] > 0 for w in plus)

    # An arbitrary non-deterministic root-blind finite Markov kernel.
    kernel = {}
    for w in plus:
        score = sum((index + 1) * value for index, value in enumerate(w))
        first = F(1 + score % 5, 12)
        second = F(2 + (score + 1) % 4, 12)
        third = 1 - first - second
        assert min(first, second, third) > 0
        kernel[w] = (first, second, third)
    q_plus = pushforward(plus, kernel)
    q_minus = pushforward(minus, kernel)
    assert all(q_plus[z] > 0 and q_minus[z] > 0 for z in q_plus)

    # Positive root-blind postselection on outputs {0,2} preserves support.
    event = (0, 2)
    mass_plus = sum(q_plus[z] for z in event)
    mass_minus = sum(q_minus[z] for z in event)
    assert mass_plus > 0 and mass_minus > 0
    restricted_plus = {z: q_plus[z] / mass_plus for z in event}
    restricted_minus = {z: q_minus[z] / mass_minus for z in event}
    assert set(restricted_plus) == set(restricted_minus)
    assert all(restricted_plus[z] > 0 and restricted_minus[z] > 0
               for z in event)

    # Exhaust complex values from a small catalogue.  Equality can only be
    # achieved by the same constant on every common-support output atom.
    catalogue = ((F(0), F(0)), (F(1), F(0)), (F(0), F(1)))
    equality = 0
    priors = (F(3, 7), F(4, 7))
    for output_values in product(catalogue, repeat=len(event)):
        values = dict(zip(event, output_values))
        means = (
            weighted_mean(restricted_plus, values),
            weighted_mean(restricted_minus, values),
        )
        input_norm2 = sum(
            prior * sum(law[z] * abs2(values[z]) for z in event)
            for prior, law in zip(priors, (restricted_plus, restricted_minus))
        )
        response_norm2 = sum(
            prior * abs2(mean) for prior, mean in zip(priors, means)
        )
        assert response_norm2 <= input_norm2
        if response_norm2 == input_norm2:
            equality += 1
            assert len(set(output_values)) == 1
    assert equality == len(catalogue)


def parity_kernel(s: int, rho: F, root: int):
    law = {
        row: F(1, 2**s) * (1 + rho * root * prod(row))
        for row in product((-1, 1), repeat=s)
    }
    assert sum(law.values(), F(0)) == 1
    assert all(mass > 0 for mass in law.values())
    return law


def marginal(law, indices):
    answer = {}
    for point, mass in law.items():
        key = tuple(point[index] for index in indices)
        answer[key] = answer.get(key, F(0)) + mass
    return answer


def check_parity_faces_response_and_support() -> None:
    for s in range(2, 7):
        rho = F(s, 2 * s + 5)
        joint = {}
        for root in (-1, 1):
            kernel = parity_kernel(s, rho, root)
            for row, mass in kernel.items():
                joint[(root,) + row] = mass / 2
        assert sum(joint.values(), F(0)) == 1

        labels = tuple(range(s + 1))
        for size in range(s + 1):
            for selected in combinations(labels, size):
                got = marginal(joint, selected)
                assert len(got) == 2**size
                assert all(mass == F(1, 2**size) for mass in got.values())

        remote = marginal(joint, tuple(range(1, s + 1)))
        assert all(mass == F(1, 2**s) for mass in remote.values())

        kernels = {root: parity_kernel(s, rho, root) for root in (-1, 1)}
        assert set(kernels[-1]) == set(kernels[1])
        for root, kernel in kernels.items():
            for size in range(s):
                for selected in combinations(range(s), size):
                    got = marginal(kernel, selected)
                    assert all(mass == F(1, 2**size)
                               for mass in got.values())
            response = sum(mass * prod(row) for row, mass in kernel.items())
            assert response == rho * root


def packet_law(rows: int, rho: F, root: int):
    law = {}
    for hs in product((-1, 1), repeat=rows):
        law[hs] = prod(
            (F(1 + rho * root * h, 2) for h in hs), start=F(1)
        )
    assert sum(law.values(), F(0)) == 1
    assert all(mass > 0 for mass in law.values())
    return law


def posterior_correlation2(rows: int, rho: F) -> F:
    plus = packet_law(rows, rho, 1)
    minus = packet_law(rows, rho, -1)
    answer = F(0)
    for hs in plus:
        mixture = (plus[hs] + minus[hs]) / 2
        posterior = (plus[hs] - minus[hs]) / (plus[hs] + minus[hs])
        assert -1 < posterior < 1
        answer += mixture * posterior**2
    return answer


def check_finite_moments_tail_shadows_and_gap() -> None:
    rho = F(2, 5)
    theta = rho**2
    previous_q2 = F(-1)
    deficits = []
    for rows in range(1, 11):
        joint = {}
        for root in (-1, 1):
            for hs, mass in packet_law(rows, rho, root).items():
                joint[(root,) + hs] = mass / 2

        def average(point):
            return sum(point[1:], F(0)) / rows

        input_norm2 = sum(mass * average(point) ** 2
                          for point, mass in joint.items())
        assert input_norm2 == theta + (1 - theta) / rows
        for root in (-1, 1):
            response = sum(2 * mass * average(point)
                           for point, mass in joint.items()
                           if point[0] == root)
            assert response == rho * root
        ratio2 = theta / input_norm2
        deficit = 1 - ratio2
        assert deficit == (1 - theta) / (rows * theta + 1 - theta)
        assert ratio2 < 1 and deficit > 0
        deficits.append(deficit)

        q2 = posterior_correlation2(rows, rho)
        assert previous_q2 < q2 < 1
        previous_q2 = q2
    assert all(deficits[index + 1] < deficits[index]
               for index in range(len(deficits) - 1))

    # For every tested epsilon, the exact formula supplies a finite arity
    # with deficit below epsilon: a finite shadow of the no-uniform-gap proof.
    for epsilon in (F(1, 2), F(1, 10), F(1, 100), F(1, 1000)):
        rows = 1
        while (1 - theta) / (rows * theta + 1 - theta) >= epsilon:
            rows += 1
        assert (1 - theta) / (rows * theta + 1 - theta) < epsilon

    # Crossed remote packet moments reveal that a two-row shared-root
    # relative product is not a product across all literal remote cells.
    crossed = F(0)
    for root in (-1, 1):
        law = packet_law(2, rho, root)
        crossed += F(1, 2) * sum(mass * hs[0] * hs[1]
                                for hs, mass in law.items())
    assert crossed == theta > 0


def matrix_rank(matrix: list[list[F]]) -> int:
    work = [row[:] for row in matrix]
    height = len(work)
    width = len(work[0]) if height else 0
    rank = 0
    for column in range(width):
        pivot = next((row for row in range(rank, height)
                      if work[row][column] != 0), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        scale = work[rank][column]
        work[rank] = [entry / scale for entry in work[rank]]
        for row in range(height):
            if row == rank:
                continue
            scale = work[row][column]
            work[row] = [left - scale * right
                         for left, right in zip(work[row], work[rank])]
        rank += 1
    return rank


def check_diagonal_rank() -> None:
    catalogues = (
        (F(0),),
        (F(3),),
        (F(2), F(-5)),
        (F(0), F(7), F(0), F(-4), F(9)),
        tuple(F(index - 4, 11) for index in range(9)),
    )
    for coefficients in catalogues:
        matrix = [
            [coefficient if row == column else F(0)
             for column, coefficient in enumerate(coefficients)]
            for row in range(len(coefficients))
        ]
        support = sum(coefficient != 0 for coefficient in coefficients)
        assert matrix_rank(matrix) == support
        if support:
            assert (support == 1) == (matrix_rank(matrix) == 1)


def check_cartesian_vs_relative() -> None:
    rho = F(2, 5)
    previous_relative = F(0)
    for copies in range(1, 9):
        sectors = [
            rho ** sum(active)
            for active in product((0, 1), repeat=copies)
            if any(active)
        ]
        assert max(sectors) == rho
        assert rho**copies <= rho

        relative = posterior_correlation2(copies, rho)
        assert previous_relative < relative < 1
        previous_relative = relative


def check_scope_text() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS / THE CONDITIONAL-EXPECTATION EQUALITY CASE IS EXACT",
        "No repair to the frozen R-900 files is required.",
        "ab24fba0d530d5ec6a560bfe179a2613f5ae27c69a8ed2648dadcec0b7e10fee",
        "real or complex",
        "standard-Borel assumptions",
        "arbitrary root-blind Markov kernel",
        "restricted laws",
        "first fix m",
        "every proper subset of\n`(A,Y_1,...,Y_s)`",
        "absence of any arity-uniform gap",
        "Schmidt-rank(L_c)=CP-rank(L_c)=r",
        "ambient product-role reader rank",
        "independent Cartesian power",
        "G_same-T-finite-pure-common-factor-singularization(s)",
        "same-one-T chronological finite-pure extraction                           OPEN",
        "strict Schur/cumulant gates G_s for every s>=2                            OPEN",
        "The frozen R-900 conclusion is accepted without repair.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "same-one-T chronological finite-pure extraction                           PASS",
        "strict Schur/cumulant gates G_s for every s>=2                            PASS",
        "universal multiple mixing                                                 PASS",
        "parity channel is a mixing zero-entropy graph joining",
        "uniform finite-arity gap                                                  PASS",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_complex_conditional_pythagoras()
    check_products_seed_markov_and_postselection()
    check_parity_faces_response_and_support()
    check_finite_moments_tail_shadows_and_gap()
    check_diagonal_rank()
    check_cartesian_vs_relative()
    check_scope_text()
    print("R-902 hostile audit exact checks: PASS")
    print("Frozen R-900 repair status: NONE")
    print("Finite common-support no-distillation: PROVED (abstract channel)")
    print("Same-one-T chronological finite-pure extraction and every G_s: OPEN")


if __name__ == "__main__":
    main()

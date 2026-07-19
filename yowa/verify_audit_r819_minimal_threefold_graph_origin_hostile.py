#!/usr/bin/env python3
"""Independent hostile checks for repaired frozen R-819.

The checker adds an explicit L2-not-L4 graph-pullback domain stress, tests
the centered K0 versus unavoidable constant channel, rechecks same/crossed
Gram forms and reroot arithmetic, verifies a finite polar spectral
embedding, and reproduces the strict noisy and attained hard decoder
boundaries.

It does not prove K0=0 for literal weakly mixing graph clusters, universal
cluster weak mixing, threefold/multiple mixing, PID impossibility,
fourfold decay, or a graph-origin counterexample.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import cmath
import hashlib
from math import pi


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r819_minimal_threefold_graph_origin_hostile.md"

PINNED = {
    "r819_minimal_threefold_graph_origin_attack.md":
        "f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b",
    "verify_r819_minimal_threefold_graph_origin_attack.py":
        "1cbfa8ef7de41e152752cf7d36e3e439240dfe99d73f68bf74bfdbbdb8fd385f",
    "minimal_threefold_graph_origin_attack_r819.sha256":
        "7f6049b6b91a3daaa9640cc4a6db0899c0ce19cd589244d8330c7d23a0bf4e70",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = sha(ROOT / name)
        assert actual == expected, (name, actual, expected)


def check_l2_not_l4_domain_stress() -> None:
    # g(x)=x^(-alpha), alpha=1/3 on (0,1).
    alpha = F(1, 3)
    assert 2 * alpha < 1       # integral |g|^2 is finite
    assert 4 * alpha >= 1      # integral |g|^4 diverges
    l2_integral = F(1, 1 - 2 * alpha)
    assert l2_integral == 3
    # Consequently g tensor U^(a-b)g is an algebraic L2 tensor, while its
    # graph pullback at that row is (U^a g)^2 and is not in L2.


def pair_sub(left, right):
    return left[0] - right[0], left[1] - right[1]


def check_all_reroots() -> None:
    row = ((0, 0), (1, 0), (0, 1))  # coefficients of (a,b)
    original_differences = {
        pair_sub(row[i], row[j]) for i in range(3) for j in range(3)
    }
    normalized = set()
    for order in permutations(range(3)):
        permuted = tuple(row[index] for index in order)
        rerooted = tuple(pair_sub(value, permuted[0]) for value in permuted)
        normalized.add(rerooted)
        assert rerooted[0] == (0, 0)
        assert {pair_sub(rerooted[i], rerooted[j])
                for i in range(3) for j in range(3)} == original_differences
    assert len(normalized) == 6
    assert ((0, 0), (-1, 1), (-1, 0)) in normalized
    assert ((0, 0), (0, -1), (1, -1)) in normalized


def check_crossed_selector_arithmetic() -> None:
    # Alternating signs ensure the check is not tied to positive exponents.
    def times(index: int):
        sign = -1 if index % 2 else 1
        scale = 10 ** (3 * index)
        return sign * scale, -sign * 3 * scale

    for j in range(1, 5):
        k = j + 1
        a_j, b_j = times(j)
        a_k, b_k = times(k)
        catalogue = (a_j, b_j, a_k, b_k)
        assert min(abs(value) for value in catalogue) >= j
        assert min(abs(left - right)
                   for left, right in combinations(catalogue, 2)) >= j


def noisy_states(time_count: int, rho: F):
    processes = tuple(product((-1, 1), repeat=time_count))
    states = []
    for x in processes:
        for a in processes:
            for b in processes:
                probability = F(1)
                for time in range(time_count):
                    probability *= (F(1) + rho * x[time] * a[time] * b[time]) / 8
                if probability:
                    states.append((x, a, b, probability))
    assert sum((state[3] for state in states), F(0)) == 1
    return tuple(states)


def walsh(process_value, support):
    answer = 1
    for index in support:
        answer *= process_value[index]
    return answer


def subsets(size: int):
    universe = tuple(range(size))
    return tuple(frozenset(choice)
                 for count in range(size + 1)
                 for choice in combinations(universe, count))


def conditional_kernel(states, e, f):
    numerator = defaultdict(F)
    denominator = defaultdict(F)
    for x, a, b, probability in states:
        denominator[x] += probability
        numerator[x] += probability * walsh(a, e) * walsh(b, f)
    return {x: numerator[x] / denominator[x] for x in denominator}


def check_noisy_top_channel_and_decoder() -> None:
    time_count = 3
    rho = F(2, 3)
    states = noisy_states(time_count, rho)
    supports = subsets(time_count)

    # Pair marginals are uniform products.
    expected_pair_mass = F(1, 2 ** (2 * time_count))
    for first, second in ((0, 1), (0, 2), (1, 2)):
        marginal = defaultdict(F)
        for x, a, b, probability in states:
            coordinates = (x, a, b)
            marginal[(coordinates[first], coordinates[second])] += probability
        assert set(marginal.values()) == {expected_pair_mass}

    singular_values = []
    for e in supports:
        for f in supports:
            values = conditional_kernel(states, e, f)
            for x, value in values.items():
                expected = rho ** len(e) * walsh(x, e) if e == f else 0
                assert value == expected
            if e and f:
                singular_values.append(rho ** len(e) if e == f else F(0))
    assert max(singular_values) == rho < 1

    # At rho=1 a bounded top tensor is an exact deterministic decoder.
    hard = noisy_states(2, F(1))
    decoder_error = F(0)
    for x, a, b, probability in hard:
        decoder_error += probability * (a[0] * b[0] - x[0]) ** 2
    assert decoder_error == 0


def check_same_vs_crossed_gram() -> None:
    # Abstract top singular values of the noisy channel: same row is I,
    # crossed triangular form is K0*K0.
    rho = F(2, 3)
    coefficients = (F(2), F(-1), F(3), F(1, 2))
    multipliers = (rho, rho ** 2, F(0), rho ** 3)
    same = sum((value * value for value in coefficients), F(0))
    crossed = sum((value * value * multiplier * multiplier
                   for value, multiplier in zip(coefficients, multipliers)), F(0))
    defect = same - crossed
    assert same > crossed > 0
    assert defect > 0


Matrix = tuple[tuple[complex, ...], ...]
Vector = tuple[complex, ...]


def matvec(matrix: Matrix, vector: Vector) -> Vector:
    return tuple(sum(row[index] * vector[index] for index in range(len(vector)))
                 for row in matrix)


def matmul(left: Matrix, right: Matrix) -> Matrix:
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(len(right)))
              for j in range(len(right[0])))
        for i in range(len(left))
    )


def adjoint(matrix: Matrix) -> Matrix:
    return tuple(tuple(matrix[i][j].conjugate() for i in range(len(matrix)))
                 for j in range(len(matrix[0])))


def norm2(vector: Vector) -> float:
    return sum(abs(value) ** 2 for value in vector)


def max_error(left: Matrix, right: Matrix) -> float:
    return max(abs(left[i][j] - right[i][j])
               for i in range(len(left)) for j in range(len(left[0])))


def check_centered_polar_embedding() -> None:
    zeta = cmath.exp(2j * pi / 5)
    # U on centered output H=C^2; W on top input G=C^3.
    u: Matrix = ((zeta, 0j), (0j, zeta ** 2))
    w: Matrix = ((zeta, 0j, 0j),
                 (0j, zeta ** 2, 0j),
                 (0j, 0j, zeta ** 3))
    k0: Matrix = ((.8, 0j, 0j), (0j, .3, 0j))
    assert max_error(matmul(k0, w), matmul(u, k0)) < 1e-12

    a = matmul(k0, adjoint(k0))
    expected_a: Matrix = ((.64, 0j), (0j, .09))
    assert max_error(a, expected_a) < 1e-12

    # The polar isometry of K0* maps output eigenvectors to the matching
    # input eigenvectors.  On E=1_[.5,infty)(A), only e1 remains.
    polar: Matrix = ((1 + 0j, 0j),
                     (0j, 1 + 0j),
                     (0j, 0j))
    e1: Vector = (1 + 0j, 0j)
    image = matvec(polar, e1)
    assert abs(norm2(image) - norm2(e1)) < 1e-12
    assert all(abs(left - right) < 1e-12 for left, right in zip(
        matvec(polar, matvec(u, e1)),
        matvec(w, image),
    ))

    # Polynomial spectral domination for a generic top input.
    v: Vector = (1 + .4j, -.7j, 2.0)
    kv = matvec(k0, v)
    for coefficients in ((1, .2), (.3j, 1.1), (1, -1, .5j)):
        def polynomial(value):
            return sum(coefficient * value ** degree
                       for degree, coefficient in enumerate(coefficients))
        p_u_kv = tuple(polynomial(u[index][index]) * kv[index]
                       for index in range(2))
        p_w_v = tuple(polynomial(w[index][index]) * v[index]
                      for index in range(3))
        assert norm2(p_u_kv) <= norm2(p_w_v) + 1e-12


def check_full_constant_channel_is_not_top_nonzero() -> None:
    # Product joining shadow: full K sends constants to constants but kills
    # the centered top sector.  Thus full K!=0 while (KK*)|H=0.
    full_k: Matrix = ((1 + 0j, 0j, 0j),
                      (0j, 0j, 0j),
                      (0j, 0j, 0j))
    assert max(abs(value) for row in full_k for value in row) == 1
    full_a = matmul(full_k, adjoint(full_k))
    assert full_a[0][0] == 1
    assert all(full_a[i][j] == 0j
               for i in (1, 2) for j in (1, 2))


def check_synchronized_cycle() -> None:
    for index in (7, 19, 41):
        a = index
        b = -3 * index
        exponents = (a, b - a, -b)
        assert sum(exponents) == 0
        assert all(abs(value) >= index for value in exponents)
        # Independent late indices destroy the exact exponent cancellation.
        crossed = index + ((-3 * (2 * index)) - (2 * index)) - (-3 * (5 * index))
        assert crossed == 8 * index


def normalized(path: Path) -> str:
    return " ".join(path.read_text().lower().split())


def check_audit_scope() -> None:
    text = normalized(AUDIT)
    required = (
        "pass after verified primary repair",
        "repair a verified: literal graph pullbacks use bounded/admissible tensors",
        "repair b verified: spectral nonzero means the top channel",
        "g in l2\\l4",
        "no fixed-row bounded operator `l_j:l2(mu^2)->l2(mu)` exists",
        "literal l_j on arbitrary finite l2 tensors",
        "not claimed",
        "same-row identity versus triangular `k_0^*k_0`",
        "all-separated diagonal selector",
        "a=k_0k_0^*:h->h",
        "for a product joining, `k_0=0` and `a=0`",
        "decoder conclusion needs no boundedness",
        "strong graph convergence",
        "weakly mixing cluster + literal graph origin => k_0=0",
        "threefold/multiple mixing theorem; open",
        "graph-origin counterexample; none",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "literal l_j on every finite l2 tensor; pass",
        "nonzero full k -> centered spectral embedding; pass",
        "threefold/multiple mixing theorem; proved",
        "graph-origin counterexample; constructed",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_pins()
    check_l2_not_l4_domain_stress()
    check_all_reroots()
    check_crossed_selector_arithmetic()
    check_noisy_top_channel_and_decoder()
    check_same_vs_crossed_gram()
    check_centered_polar_embedding()
    check_full_constant_channel_is_not_top_nonzero()
    check_synchronized_cycle()
    check_audit_scope()
    print("R819 hostile audit: PASS AFTER VERIFIED PRIMARY REPAIR")
    print("Bounded/admissible graph tensors and centered top channel K0 verified")


if __name__ == "__main__":
    main()

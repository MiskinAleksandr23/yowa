#!/usr/bin/env python3
"""Independent hostile checks for frozen R-728."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path


SIGNS = (-1, 1)


def prod(values):
    result = 1
    for value in values:
        result *= value
    return result


def dot(left, right):
    return sum((x * y for x, y in zip(left, right)), Fraction())


def test_frozen_primary():
    root = Path(__file__).parent
    expected = {
        "residual_response_iteration_r728.md":
            "241cbcaac9a80f862ad904fb1509973e0cbd275a3b0a9945bcf452dca656998b",
        "verify_r728_residual_response_iteration.py":
            "bc8cb970e721c909c4938a83c2e71644f67b1c96e105122e6c606b68f3c82b73",
        "residual_response_iteration_r728.sha256":
            "6e695c5b920038e5f62243f17d5dac308919d7750f1484e4402d9c4f53e3478a",
    }
    for name, digest in expected.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest
    assert (root / "residual_response_iteration_r728.sha256").read_text().splitlines() == [
        "241cbcaac9a80f862ad904fb1509973e0cbd275a3b0a9945bcf452dca656998b  residual_response_iteration_r728.md",
        "bc8cb970e721c909c4938a83c2e71644f67b1c96e105122e6c606b68f3c82b73  verify_r728_residual_response_iteration.py",
    ]


def test_fixed_response_cycle_and_square():
    rho, sigma = Fraction(5, 13), Fraction(12, 13)
    g = (Fraction(1), Fraction(0))
    e = (Fraction(0), Fraction(1))
    h = (rho, sigma)
    assert dot(g, e) == 0
    assert dot(h, h) == rho**2 + sigma**2 == 1
    residual_from_g = tuple(h[i] - dot(g, h) * g[i] for i in range(2))
    residual_from_e = tuple(h[i] - dot(e, h) * e[i] for i in range(2))
    assert residual_from_g == tuple(sigma * x for x in e)
    assert residual_from_e == tuple(rho * x for x in g)
    assert tuple(dot(basis, h) for basis in (g, e)) == (rho, sigma)


def test_full_support_pi_density():
    states = tuple(product(SIGNS, repeat=4))
    mu = Fraction(1, 16)
    rho = Fraction(-1, 7)
    sigmas = (Fraction(1, 9), Fraction(-1, 11), Fraction(1, 13))
    assert abs(rho) + sum(map(abs, sigmas)) < 1

    def g(state):
        return state[0]

    def e(index, state):
        return state[index + 1]

    law = {}
    for triple in product(states, repeat=3):
        density = 1 + rho * prod(g(state) for state in triple)
        density += sum(
            sigmas[i]
            * e(i, triple[i])
            * prod(g(triple[j]) for j in range(3) if j != i)
            for i in range(3)
        )
        assert density > 0
        law[triple] = mu**3 * density
    assert sum(law.values()) == 1

    for deleted in range(3):
        kept = tuple(i for i in range(3) if i != deleted)
        marginal = defaultdict(Fraction)
        for triple, probability in law.items():
            marginal[tuple(triple[i] for i in kept)] += probability
        assert len(marginal) == 16**2
        assert set(marginal.values()) == {mu**2}

    top = sum(
        probability * prod(g(state) for state in triple)
        for triple, probability in law.items()
    )
    assert top == rho

    responses = []
    for anchor in range(3):
        remote = tuple(i for i in range(3) if i != anchor)
        response = {}
        for state in states:
            value = sum(
                probability * prod(g(triple[j]) for j in remote)
                for triple, probability in law.items()
                if triple[anchor] == state
            ) / mu
            expected = rho * g(state) + sigmas[anchor] * e(anchor, state)
            assert value == expected
            response[state] = value
        responses.append(response)
        assert sum(mu * e(anchor, state) * response[state] for state in states) == sigmas[anchor]

    for i, j in product(range(3), repeat=2):
        value = sum(mu * responses[i][state] * responses[j][state] for state in states)
        expected = rho**2 + (sigmas[i] ** 2 if i == j else 0)
        assert value == expected

    all_residual = sum(
        probability * prod(e(i, triple[i]) for i in range(3))
        for triple, probability in law.items()
    )
    assert all_residual == 0
    for anchor in range(3):
        remote = tuple(i for i in range(3) if i != anchor)
        for state in states:
            conditional = sum(
                probability * prod(e(j, triple[j]) for j in remote)
                for triple, probability in law.items()
                if triple[anchor] == state
            ) / mu
            assert conditional == 0


def residual_direction(coefficients):
    assert dot(coefficients, coefficients) == 1
    rho = sum(x**3 for x in coefficients)
    raw = tuple(x**2 - rho * x for x in coefficients)
    norm2 = dot(raw, raw)
    return raw, rho, norm2


def test_rational_two_cycle():
    first = (Fraction(3, 5), Fraction(4, 5))
    raw, rho0, norm20 = residual_direction(first)
    assert rho0 == Fraction(91, 125)
    assert norm20 == Fraction(12, 125) ** 2
    second = tuple(x / Fraction(12, 125) for x in raw)
    assert second == (Fraction(-4, 5), Fraction(3, 5))

    raw, rho1, norm21 = residual_direction(second)
    assert rho1 == Fraction(-37, 125)
    assert norm21 == Fraction(84, 125) ** 2
    third = tuple(x / Fraction(84, 125) for x in raw)
    assert third == first


def bent_value(state, pairs):
    exponent = state & 1
    for j in range(pairs):
        u = (state >> (1 + 2 * j)) & 1
        v = (state >> (2 + 2 * j)) & 1
        exponent ^= u & v
    return -1 if exponent else 1


def walsh(mask, state):
    return -1 if (mask & state).bit_count() & 1 else 1


def test_bent_fourier_and_projective_constants():
    for pairs in range(1, 5):
        dimension = 1 + 2 * pairs
        group_size = 1 << dimension
        n = 4**pairs
        root_n = 2**pairs
        coefficients = {}
        for mask in range(group_size):
            value = Fraction(
                sum(bent_value(state, pairs) * walsh(mask, state) for state in range(group_size)),
                group_size,
            )
            if value:
                coefficients[mask] = value

        assert sum(bent_value(state, pairs) for state in range(group_size)) == 0
        assert len(coefficients) == n
        assert all(mask & 1 for mask in coefficients)
        assert {abs(value) for value in coefficients.values()} == {Fraction(1, root_n)}
        assert sum(coefficients.values()) == 1
        plus = sum(value > 0 for value in coefficients.values())
        minus = sum(value < 0 for value in coefficients.values())
        assert (plus, minus) == ((n + root_n) // 2, (n - root_n) // 2)

        rho = sum(value**3 for value in coefficients.values())
        response = {mask: value**2 for mask, value in coefficients.items()}
        response_norm2 = sum(value**2 for value in response.values())
        residual = {
            mask: response[mask] - rho * coefficients[mask]
            for mask in coefficients
        }
        residual_norm2 = sum(value**2 for value in residual.values())
        residual_l1 = sum(abs(value) for value in residual.values())
        residual_max = max(abs(value) for value in residual.values())
        assert rho == Fraction(1, n)
        assert response_norm2 == Fraction(1, n)
        assert residual_norm2 == Fraction(n - 1, n * n)
        assert residual_l1**2 / residual_norm2 == n - 1
        assert residual_max**2 / residual_norm2 == (
            Fraction(1) + Fraction(1, root_n)
        ) ** 2 / (n - 1)

        # Entrywise polynomial residual maps cannot split either original
        # equality class.  The cardinality bounds hold for every normalized
        # vector constant on the two classes.
        assert minus >= 1
        assert Fraction(1, minus) >= residual_max**2 / residual_norm2
        assert n - 1 >= minus


def test_bessel_column_firewall():
    for dimension in (2, 7, 31):
        identity = tuple(
            tuple(Fraction(i == j) for j in range(dimension))
            for i in range(dimension)
        )
        assert all(sum(identity[i][j] ** 2 for i in range(dimension)) == 1 for j in range(dimension))
        assert sum(x * x for row in identity for x in row) == dimension


def test_scope_markers():
    report = Path(__file__).with_name("residual_response_iteration_r728.md").read_text()
    required = (
        "fixed anchor witness",
        "rho^2+sigma_i^2",
        "Full Gram--Schmidt stops after two",
        "there is no trace or projective bound",
        "strictly positive",
        "residuals in all three roles while every all-residual",
        "T(c^(1))=c^(0)",
        "sqrt(N-1)",
        "two classes",
        "R-716 noncommutative square defect is zero",
        "R-720 cannot be invoked",
        "off-diagonal cluster of a mixing",
        "B0 remains open",
    )
    for marker in required:
        assert marker in report, marker


def main():
    test_frozen_primary()
    test_fixed_response_cycle_and_square()
    test_bessel_column_firewall()
    test_full_support_pi_density()
    test_rational_two_cycle()
    test_bent_fourier_and_projective_constants()
    test_scope_markers()
    print("R-728 independent hostile audit: PASS")
    print("conditional response, square energy, and fixed-word cycle: PASS")
    print("full-support PI residual stress and Bessel firewall: PASS")
    print("rational abelian two-cycle: PASS")
    print("centered bent Fourier counts and projective constants: PASS")
    print("physical/off-diagonal/B0 scope: PASS")


if __name__ == "__main__":
    main()

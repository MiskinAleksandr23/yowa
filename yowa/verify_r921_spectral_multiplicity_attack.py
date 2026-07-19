#!/usr/bin/env python3
"""Deterministic exact checks for R-921.

The checker verifies the proportional Haar instance of the exact
multiplicity-one spectral firewall, its common cyclic-space identity,
arbitrarily many finite-window all-shift channels, the two reroot formulas,
and the literal aligned-reader coefficient.  It also checks a finite
pairwise-independent three-block law with a nonzero top moment.

It does not prove Host's theorem, an original-space multiplicity descent,
G_2, triple mixing, or universal multiple mixing.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r921_spectral_multiplicity_attack.md"

PINNED = {
    "centered_two_reroot_attack_r912.sha256":
        "6e8468cd81cc4a0db94f2e49b45b946eb43e80f749110945eb1b0dec2b44a4b5",
    "audit_centered_two_reroot_r917.sha256":
        "5eded2c44318d77bf4d81005b5e1215760b9b399c6c796def7850c86a23b3a9b",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        actual = digest(ROOT / name)
        assert actual == expected, (name, actual, expected)


# Laurent monomials in L2(Haar).  Multiplication by z is the bilateral
# shift, a multiplicity-one representation.
Vector = dict[int, F]


def shift(vector: Vector, amount: int) -> Vector:
    return {index + amount: value for index, value in vector.items()}


def add(first: Vector, second: Vector) -> Vector:
    answer = dict(first)
    for index, value in second.items():
        answer[index] = answer.get(index, F(0)) + value
        if answer[index] == 0:
            del answer[index]
    return answer


def inner(first: Vector, second: Vector) -> F:
    return sum(
        (value * second.get(index, F(0))
         for index, value in first.items()),
        F(0),
    )


def spectral_coefficient(vector: Vector, power: int) -> F:
    return inner(shift(vector, power), vector)


def check_simple_spectrum_strict_split() -> None:
    alpha, beta = F(3, 5), F(4, 5)
    theta = alpha * alpha
    eta = {0: alpha}
    residual_seed = {0: beta}
    rows = []

    for j in range(1, 8):
        scale = 1000**j
        a, b, n_phase = scale, 3 * scale, 5 * scale
        residual = shift(residual_seed, n_phase)
        packet = add(eta, residual)
        fshape = shift(packet, -a)
        gshape = shift(packet, -b)

        assert inner(eta, eta) == theta
        assert inner(residual, residual) == 1 - theta
        assert inner(packet, packet) == 1
        assert shift(residual, -n_phase) == residual_seed
        assert shift(gshape, b - a) == fshape
        assert shift(fshape, a) == packet
        assert shift(gshape, b) == packet
        assert set(fshape) == {-scale, 4 * scale}
        assert set(gshape) == {-3 * scale, 2 * scale}

        # On every fixed Fourier window below the escaping phase, the
        # packet measure is exactly Haar, while eta and residual split its
        # mass into theta and 1-theta.
        for power in range(-50, 51):
            expected_eta = theta if power == 0 else F(0)
            expected_residual = 1 - theta if power == 0 else F(0)
            expected_packet = F(1) if power == 0 else F(0)
            assert spectral_coefficient(eta, power) == expected_eta
            assert spectral_coefficient(residual, power) == expected_residual
            assert spectral_coefficient(packet, power) == expected_packet

        rows.append((packet, residual, fshape, gshape, n_phase))

    for first, second in combinations(rows, 2):
        assert inner(first[0], second[0]) == theta
        assert inner(first[1], second[1]) == 0

    # All residuals are orthogonal vectors but translates of one seed, so
    # their complete bilateral cyclic subspaces are the same.
    for _, residual, _, _, n_phase in rows:
        assert shift(residual, -n_phase) == residual_seed
        assert shift(residual_seed, n_phase) == residual


def check_many_finite_window_channels_same_cyclic_space() -> None:
    beta = F(5, 13)
    count, window = 12, 17
    exponents = [1000 * (k + 1) for k in range(count)]
    vectors = [{exponent: beta} for exponent in exponents]

    for i, j in combinations(range(count), 2):
        for power in range(-window, window + 1):
            assert inner(shift(vectors[i], power), vectors[j]) == 0

        # Nevertheless one (large) Koopman shift carries either vector to
        # the other, so this finite-window family has cyclic rank one.
        assert shift(vectors[i], exponents[j] - exponents[i]) == vectors[j]

    for vector in vectors:
        for power in range(-window, window + 1):
            expected = beta * beta if power == 0 else F(0)
            assert spectral_coefficient(vector, power) == expected


def u(values: tuple[F, ...], amount: int) -> tuple[F, ...]:
    size = len(values)
    return tuple(values[(index + amount) % size] for index in range(size))


def pointwise(*vectors: tuple[F, ...]) -> tuple[F, ...]:
    return tuple(
        product_value
        for product_value in (
            _product(values) for values in zip(*vectors)
        )
    )


def _product(values) -> F:
    answer = F(1)
    for value in values:
        answer *= value
    return answer


def average(values: tuple[F, ...]) -> F:
    return sum(values, F(0)) / len(values)


def finite_inner(first: tuple[F, ...], second: tuple[F, ...]) -> F:
    return average(pointwise(first, second))


def check_literal_aligned_coefficient() -> None:
    # Exact finite shadow of (3.4), with real readers.  No mixing claim is
    # made on this cyclic probability space.
    phi = tuple(F(value) for value in (-4, -1, 3, 2, 0, -3, 4, 1, -2))
    psi = tuple(F(value) for value in (2, -4, 1, 3, -1, 4, -3, -2, 0))
    assert average(phi) == average(psi) == 0

    n, d_i, d_j = 2, 4, 7
    f_i = pointwise(phi, u(psi, d_i))
    f_j = pointwise(phi, u(psi, d_j))
    lhs = finite_inner(u(f_i, n), f_j)
    rhs = average(pointwise(
        u(phi, n), phi, u(psi, n + d_i), u(psi, d_j)
    ))
    assert lhs == rhs


def check_pairwise_independence_does_not_release_three_blocks() -> None:
    # A=BC with B,C independent fair signs: every proper pair is product,
    # but the three-block top moment is one.
    moments = {
        "A": F(0), "B": F(0), "C": F(0),
        "AB": F(0), "AC": F(0), "BC": F(0),
        "ABC": F(0),
    }
    for b, c in product((-1, 1), repeat=2):
        a = b * c
        mass = F(1, 4)
        moments["A"] += mass * a
        moments["B"] += mass * b
        moments["C"] += mass * c
        moments["AB"] += mass * a * b
        moments["AC"] += mass * a * c
        moments["BC"] += mass * b * c
        moments["ABC"] += mass * a * b * c

    assert all(moments[key] == 0 for key in ("A", "B", "C", "AB", "AC", "BC"))
    assert moments["ABC"] == 1


def check_report_scope() -> None:
    text = REPORT.read_text(encoding="utf-8")
    required = (
        "Lemma 1.1 (arbitrarily many approximate cyclic channels)",
        "countably infinite `omega`-multiplicity",
        "Exact multiplicity-one model for the whole strict spectral split",
        "cyc(V,eta_0)=cyc(V,s_j)=H",
        "The two reroots are coordinate charts of one vector",
        "a special triple-mixing release",
        "G_R921-original-rank-and-spatialization",
        "countable Lebesgue multiplicity contradicts zero entropy;      FALSE",
        "counterexample to the theorem;                                NOT CLAIMED",
    )
    for token in required:
        assert token in text, token


def main() -> None:
    check_pins()
    check_simple_spectrum_strict_split()
    check_many_finite_window_channels_same_cyclic_space()
    check_literal_aligned_coefficient()
    check_pairwise_independence_does_not_release_three_blocks()
    check_report_scope()
    print("R-921 spectral multiplicity checks: PASS")
    print("Open: original-rank/spatialization descent, G_2, theorem")


if __name__ == "__main__":
    main()

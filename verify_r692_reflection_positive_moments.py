#!/usr/bin/env python3
"""Exact finite ledgers for R-692.

The checker uses only the Python standard library and exact rational
arithmetic.  It verifies:

* pure-top parity Fourier moments and the complementary-pair Gram blocks;
* the role/toggle matrix and all finite polynomial-square formulas;
* the honest conditional reflection square and its rho^2 top eigenvalue;
* tensor-replica moments and majority hardening formulas;
* the Bernoulli Hankel negative minor and positive block-Toeplitz completion;
* the canonical cross-row Schur completion;
* the homogeneous primitive Markov compiler for two consecutive rows;
* the soft quasigroup proper-marginal compiler;
* difference-disjoint Sidon/superlacunary row geometry; and
* the stationary torus-frequency pair/AP moment calculation.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb


SignTuple = tuple[int, ...]


def prod_sign(xs) -> int:
    out = 1
    for x in xs:
        out *= x
    return out


def parity_weight(x: SignTuple, rho: Fraction) -> Fraction:
    return Fraction(1, 2 ** len(x)) * (1 + rho * prod_sign(x))


def walsh(x: SignTuple, mask: int) -> int:
    return prod_sign(x[i] for i in range(len(x)) if (mask >> i) & 1)


def parity_moment(r: int, rho: Fraction, mask: int) -> Fraction:
    return sum(
        parity_weight(x, rho) * walsh(x, mask)
        for x in product((-1, 1), repeat=r)
    )


def check_parity_fourier_and_gram() -> None:
    for r in (3, 4, 5):
        full = (1 << r) - 1
        for rho in (Fraction(-1), Fraction(-2, 5), Fraction(0), Fraction(3, 7), Fraction(1)):
            weights = [parity_weight(x, rho) for x in product((-1, 1), repeat=r)]
            assert all(w >= 0 for w in weights)
            assert sum(weights) == 1
            for mask in range(1 << r):
                expected = Fraction(1) if mask == 0 else rho if mask == full else Fraction(0)
                assert parity_moment(r, rho, mask) == expected

            # Full Gram: diagonal one, complement rho, all other entries zero.
            for a in range(1 << r):
                for b in range(1 << r):
                    entry = parity_moment(r, rho, a ^ b)
                    expected = Fraction(1) if a == b else rho if (a ^ b) == full else Fraction(0)
                    assert entry == expected

            # Exact SOS decomposition, tested on deterministic integer coefficients.
            coeff = [((7 * a + 3) % 9) - 4 for a in range(1 << r)]
            direct = Fraction(0)
            for x in product((-1, 1), repeat=r):
                q = sum(coeff[a] * walsh(x, a) for a in range(1 << r))
                direct += parity_weight(x, rho) * q * q
            paired = Fraction(0)
            seen: set[int] = set()
            for a in range(1 << r):
                if a in seen:
                    continue
                ac = full ^ a
                seen.update((a, ac))
                paired += coeff[a] ** 2 + coeff[ac] ** 2 + 2 * rho * coeff[a] * coeff[ac]
            assert direct == paired
            assert direct >= 0


def check_role_toggle_matrix() -> None:
    for r in (3, 4, 6):
        full = (1 << r) - 1
        rho = Fraction(4, 9)
        a_masks = [1 << i for i in range(r)]
        b_masks = [full ^ (1 << i) for i in range(r)]
        masks = a_masks + b_masks
        for i, mi in enumerate(masks):
            for j, mj in enumerate(masks):
                got = parity_moment(r, rho, mi ^ mj)
                same_half = (i < r) == (j < r)
                if same_half:
                    expected = Fraction(int((i % r) == (j % r)))
                else:
                    expected = rho if (i % r) == (j % r) else Fraction(0)
                assert got == expected
        # Schur complement and the two scalar eigenvalues.
        assert 1 - rho * rho > 0
        assert 1 + rho > 0 and 1 - rho > 0


def conditional_arm_prob(arm: SignTuple, anchor: int, rho: Fraction) -> Fraction:
    return Fraction(1, 2 ** len(arm)) * (1 + rho * anchor * prod_sign(arm))


def check_conditional_reflection_square() -> None:
    arm_r = 3
    rho = Fraction(2, 5)
    arms = list(product((-1, 1), repeat=arm_r))
    joint: dict[tuple[SignTuple, SignTuple], Fraction] = defaultdict(Fraction)
    for anchor in (-1, 1):
        for y in arms:
            for z in arms:
                joint[(y, z)] += Fraction(1, 2) * conditional_arm_prob(y, anchor, rho) * conditional_arm_prob(z, anchor, rho)
    assert sum(joint.values()) == 1
    for y in arms:
        for z in arms:
            expected = Fraction(1, 2 ** (2 * arm_r)) * (1 + rho * rho * prod_sign(y) * prod_sign(z))
            assert joint[(y, z)] == expected

    full = (1 << arm_r) - 1
    for a in range(1 << arm_r):
        for b in range(1 << arm_r):
            corr = sum(p * walsh(y, a) * walsh(z, b) for (y, z), p in joint.items())
            expected = Fraction(1) if a == b == 0 else rho * rho if a == b == full else Fraction(0)
            assert corr == expected


def check_tensor_replicas_and_majority() -> None:
    r = 3
    rho = Fraction(1, 3)
    rows = list(product((-1, 1), repeat=r))
    # Two replicas: a Walsh word is nonzero exactly when each replica mask
    # is empty or full.
    full = (1 << r) - 1
    for mask0 in range(1 << r):
        for mask1 in range(1 << r):
            got = sum(
                parity_weight(x, rho)
                * parity_weight(y, rho)
                * walsh(x, mask0)
                * walsh(y, mask1)
                for x in rows
                for y in rows
            )
            expected = (Fraction(1) if mask0 == 0 else rho if mask0 == full else Fraction(0)) * (
                Fraction(1) if mask1 == 0 else rho if mask1 == full else Fraction(0)
            )
            assert got == expected

    # Exact odd-majority polynomial/probability formula.
    for k in (1, 3, 5, 7):
        p = (1 + rho) / 2
        expected = sum(
            Fraction(comb(k, j)) * p**j * (1 - p) ** (k - j) * (1 if j > k // 2 else -1)
            for j in range(k + 1)
        )
        direct = Fraction(0)
        for ys in product((-1, 1), repeat=k):
            qprob = Fraction(1)
            for y in ys:
                qprob *= (1 + rho * y) / 2
            direct += qprob * (1 if sum(ys) > 0 else -1)
        assert direct == expected
    assert Fraction(1, 3) < sum(
        Fraction(comb(7, j)) * ((1 + rho) / 2) ** j * ((1 - rho) / 2) ** (7 - j)
        * (1 if j > 3 else -1)
        for j in range(8)
    )


def check_hankel_and_toeplitz() -> None:
    lam = Fraction(3, 7)
    c0, c1, c2 = 1 + lam * lam, lam, Fraction(0)
    assert c0 * c2 - c1 * c1 == -lam * lam < 0

    # Constant 2 by 2 block spectral density: exact quadratic positivity.
    rho = Fraction(-3, 5)
    for a, b in product(range(-4, 5), repeat=2):
        q = a * a + b * b + 2 * rho * a * b
        assert q >= 0
    assert 1 - rho * rho > 0


def check_cross_row_schur_completion() -> None:
    rho = Fraction(2, 5)
    for k in (1, 2, 5, 11):
        # C=(1-rho^2)I+rho^2 J.  The constant Schur complement is
        # C-rho^2 J=(1-rho^2)I.
        for i in range(k):
            for j in range(k):
                c = (1 - rho * rho if i == j else 0) + rho * rho
                schur = c - rho * rho
                assert schur == (1 - rho * rho if i == j else 0)

        # Check the exact orthogonal-pack mean bound on a rational example.
        means = [Fraction(1, k + 1) for _ in range(k)]
        assert sum(x * x for x in means) <= 1


def transition_binary(old: SignTuple, z: int, d: tuple[int, ...], rho: Fraction) -> Fraction:
    # old has coordinates at times n-b,...,n-1; d contains target offsets
    # 0=d0<...<d_(r-1)=b.  Predictors are old[d_i], i<r-1.
    return Fraction(1, 2) * (1 + rho * z * prod_sign(old[d_i] for d_i in d[:-1]))


def check_homogeneous_markov_compiler() -> None:
    d = (0, 3, 7)
    b = d[-1]
    length = 2
    rho = Fraction(1, 3)

    # Uniform b-block stationarity by exact incoming sums.
    for new in product((-1, 1), repeat=b):
        incoming = Fraction(0)
        for oldest in (-1, 1):
            old = (oldest,) + new[:-1]
            incoming += Fraction(1, 2**b) * transition_binary(old, new[-1], d, rho)
        assert incoming == Fraction(1, 2**b)

    # Every de Bruijn edge is positive; appending a target word reaches it
    # in exactly b steps, proving P^b is entrywise positive.
    assert (1 - abs(rho)) / 2 > 0
    for start in product((-1, 1), repeat=b):
        for target in product((-1, 1), repeat=b):
            state = start
            path_prob = Fraction(1)
            for z in target:
                path_prob *= transition_binary(state, z, d, rho)
                state = state[1:] + (z,)
            assert state == target
            assert path_prob > 0

    # Joint law of two consecutive target rows is nu_rho tensor nu_rho.
    joint: dict[SignTuple, Fraction] = defaultdict(Fraction)
    for initial in product((-1, 1), repeat=b):
        for outputs in product((-1, 1), repeat=length):
            state = initial
            prob = Fraction(1, 2**b)
            for z in outputs:
                prob *= transition_binary(state, z, d, rho)
                state = state[1:] + (z,)
            row_bits: list[int] = []
            for q in range(length):
                row_bits.extend((initial[q + d[0]], initial[q + d[1]], outputs[q]))
            joint[tuple(row_bits)] += prob

    assert sum(joint.values()) == 1
    for row0 in product((-1, 1), repeat=3):
        for row1 in product((-1, 1), repeat=3):
            expected = parity_weight(row0, rho) * parity_weight(row1, rho)
            assert joint[row0 + row1] == expected


def quasigroup_row_weight(row: tuple[int, ...], q: int, epsilon: Fraction) -> Fraction:
    predictors, z = row[:-1], row[-1]
    target = sum(predictors) % q
    conditional = (1 - epsilon) / q + epsilon * int(z == target)
    return Fraction(1, q ** len(predictors)) * conditional


def marginal_distribution(dist: dict[tuple[int, ...], Fraction], keep: tuple[int, ...]):
    out: dict[tuple[int, ...], Fraction] = defaultdict(Fraction)
    for row, p in dist.items():
        out[tuple(row[i] for i in keep)] += p
    return out


def check_quasigroup_compiler() -> None:
    q = 3
    r = 4
    epsilon = Fraction(2, 5)
    dist = {
        row: quasigroup_row_weight(row, q, epsilon)
        for row in product(range(q), repeat=r)
    }
    assert sum(dist.values()) == 1
    for size in range(r):
        for keep in combinations(range(r), size):
            marginal = marginal_distribution(dist, keep)
            assert len(marginal) == q**size
            assert set(marginal.values()) == {Fraction(1, q**size)}

    # Incoming sum over the oldest predictor is one for every fixed output
    # and every choice of the other predictors (addition mod q is Latin).
    for others in product(range(q), repeat=r - 2):
        for z in range(q):
            total = Fraction(0)
            for oldest in range(q):
                target = (oldest + sum(others)) % q
                total += (1 - epsilon) / q + epsilon * int(z == target)
            assert total == 1


def positive_differences(shape: tuple[int, ...]) -> set[int]:
    return {b - a for a, b in combinations(shape, 2)}


def check_superlacunary_sidon_geometry() -> None:
    r = 4
    bases = (3, 100, 2_000_001)
    shapes = [tuple([0] + [b**j for j in range(1, r)]) for b in bases]
    spectra: list[set[int]] = []
    for shape in shapes:
        diffs = [b - a for a, b in combinations(shape, 2)]
        assert len(diffs) == comb(r, 2)
        assert len(set(diffs)) == len(diffs)
        spectra.append(set(diffs))
    for a, b in combinations(spectra, 2):
        assert a.isdisjoint(b)

    translations = (-37, 0, 19)
    tagged = [(m, q, {x + q for x in shape}) for m, shape in enumerate(shapes) for q in translations]
    for (m, q, left), (n, s, right) in combinations(tagged, 2):
        assert len(left & right) <= 1
        assert len(left ^ right) >= 2 * r - 2

    # Reflection of a powers shape has at most two overlaps in this sample.
    shape = set(shapes[0])
    for center_sum in range(-5, 40):
        reflected = {center_sum - x for x in shape}
        assert len(shape & reflected) <= 2

    # Fixed Walsh supports become disjoint once the role gap exceeds 2R.
    supports = ({-2, 0}, {-1, 2}, {0, 1}, {-2, 2})
    roles = (0, 20, 50, 90)
    translated = [{roles[i] + s for s in supports[i]} for i in range(r)]
    for a, b in combinations(translated, 2):
        assert a.isdisjoint(b)
    symmetric_difference: set[int] = set()
    for support in translated:
        symmetric_difference ^= support
    assert symmetric_difference


def torus_frequency_moment(times: tuple[int, ...]) -> Fraction:
    support = {-2: Fraction(1, 4), -1: Fraction(1, 4), 1: Fraction(1, 4), 2: Fraction(1, 4)}
    total = Fraction(0)
    for ks in product(support, repeat=len(times)):
        if sum(ks) != 0:
            continue
        if sum(n * k for n, k in zip(times, ks)) != 0:
            continue
        coeff = Fraction(1)
        for k in ks:
            coeff *= support[k]
        total += coeff
    return total


def check_stationary_torus_sign_stress() -> None:
    for n, m in ((0, 1), (-7, 11), (20, -3)):
        assert n != m
        assert torus_frequency_moment((n, m)) == 0
    for n in (1, 2, 7, 31):
        assert torus_frequency_moment((0, n, 2 * n)) == Fraction(1, 32)


def main() -> None:
    check_parity_fourier_and_gram()
    check_role_toggle_matrix()
    check_conditional_reflection_square()
    check_tensor_replicas_and_majority()
    check_hankel_and_toeplitz()
    check_cross_row_schur_completion()
    check_homogeneous_markov_compiler()
    check_quasigroup_compiler()
    check_superlacunary_sidon_geometry()
    check_stationary_torus_sign_stress()
    print("R-692 reflection-positive moment, compiler, and stress checks: PASS")


if __name__ == "__main__":
    main()

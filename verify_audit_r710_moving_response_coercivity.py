#!/usr/bin/env python3
"""Independent hostile checks for R-710.

This checker deliberately rebuilds the incidence matrix, Johnson
eigenvectors, SVD ledger, majority law, and the P/Q regression without
importing the primary checker.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, floor, pi, sqrt

import numpy as np


def fall(n: int, j: int) -> int:
    ans = 1
    for t in range(j):
        ans *= n - t
    return ans


def all_edges(n: int) -> tuple[tuple[int, int], ...]:
    return tuple(combinations(range(n), 2))


def disjoint(es: tuple[tuple[int, int], ...]) -> bool:
    vertices = tuple(x for e in es for x in e)
    return len(vertices) == len(set(vertices))


def claimed_data(r: int, n: int) -> tuple[int, int, int, int, int, int]:
    p = 2 * r - 2
    a = 4**r * fall(n - 2, p) // 2 ** (r - 1)
    b = 4**r * fall(n - 3, p) // 2 ** (r - 1)
    c = 4**r * fall(n - 4, p) // 2 ** (r - 1)
    l0 = 2**r * fall(n - 2, p) * (n - p) * (n - p - 1)
    l1 = (
        2 ** (r + 1)
        * p
        * (n - 3)
        * (n - p - 1)
        * fall(n - 4, p - 2)
    )
    l2 = 2 ** (r + 1) * p * (p - 1) * fall(n - 4, p - 2)
    return a, b, c, l0, l1, l2


def build_mask(r: int, n: int) -> tuple[np.ndarray, tuple[tuple[int, int], ...]]:
    """Rows are remote tuples and columns are target unordered edges."""
    es = all_edges(n)
    remote = tuple(t for t in product(es, repeat=r - 1) if disjoint(t))
    A = np.zeros((len(remote), len(es)), dtype=np.int64)
    for j, e0 in enumerate(es):
        for i, tail in enumerate(remote):
            if disjoint((e0,) + tail):
                A[i, j] = 2**r
    return A, es


def test_orientation_gram_and_spectrum() -> None:
    r, n = 3, 8
    A, es = build_mask(r, n)
    G = A.T @ A
    a, b, c, l0, l1, l2 = claimed_data(r, n)

    for i, e in enumerate(es):
        for j, f in enumerate(es):
            expected = a if e == f else b if set(e) & set(f) else c
            assert int(G[i, j]) == expected

    # One unordered tuple has exactly two orientations in every role.
    sample = ((0, 1), (2, 3), (4, 5))
    oriented = set()
    for flips in product((0, 1), repeat=r):
        oriented.add(
            tuple(e if bit == 0 else (e[1], e[0]) for e, bit in zip(sample, flips))
        )
    assert len(oriented) == 2**r

    # Test explicit vectors in each Johnson module, independently of a
    # numerical eigensolver.
    one = np.ones(len(es), dtype=np.int64)
    assert np.array_equal(G @ one, l0 * one)

    star = np.array(
        [(int(0 in e) - int(1 in e)) for e in es], dtype=np.int64
    )
    assert np.any(star)
    assert np.array_equal(G @ star, l1 * star)

    coeff = {(0, 1): 1, (0, 2): -1, (1, 3): -1, (2, 3): 1}
    cycle = np.array([coeff.get(e, 0) for e in es], dtype=np.int64)
    assert np.any(cycle)
    assert np.array_equal(G @ cycle, l2 * cycle)

    values = np.linalg.eigvalsh(G.astype(float))
    clusters = []
    for target in (l2, l1, l0):
        clusters.append(int(np.count_nonzero(np.isclose(values, target, rtol=1e-10))))
    assert clusters == [n * (n - 3) // 2, n - 1, 1]
    assert int(np.trace(G)) == 2**r * fall(n, 2 * r)


def nuclear_ratio(r: int, n: int) -> float:
    *_, l0, l1, l2 = claimed_data(r, n)
    return (
        sqrt(l0)
        + (n - 1) * sqrt(l1)
        + n * (n - 3) * sqrt(l2) / 2
    ) / n**r


def kappa(r: int) -> float:
    p = 2 * r - 2
    return (
        2 ** (r / 2)
        + sqrt(2 ** (r + 1) * p)
        + sqrt(2 ** (r + 1) * p * (p - 1)) / 2
    )


def test_nuclear_limit_and_svd_orientation() -> None:
    assert abs(kappa(5) - 58.21753034165343) < 1e-12
    for r in (3, 5, 7):
        assert abs(nuclear_ratio(r, 2_000_000) - kappa(r)) < 0.01

    # Directly test <B,A> = sum sigma <Bq,g> in the physical orientation.
    A, _ = build_mask(2, 6)
    A = A.astype(float)
    rng = np.random.default_rng(710)
    B = rng.normal(size=A.shape)
    B /= np.linalg.svd(B, compute_uv=False)[0]
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    z = np.array([np.vdot(U[:, j], B @ Vh[j, :].conj()) for j in range(len(s))])
    lhs = np.vdot(A, B)
    rhs = np.dot(s, z)
    assert abs(lhs - rhs) < 1e-9
    assert abs(lhs) <= s.sum() * np.max(np.abs(z)) + 1e-9
    assert np.max(np.abs(z)) <= 1 + 1e-12


def majority(x: tuple[int, ...]) -> int:
    return 1 if sum(x) > 0 else -1


def a_l(L: int) -> Fraction:
    return Fraction(comb(L - 1, (L - 1) // 2), 2 ** (L - 1))


def test_majority_and_flat_response() -> None:
    for L in (3, 5):
        cube = tuple(product((-1, 1), repeat=L))
        a = a_l(L)
        for j in range(L):
            assert Fraction(sum(majority(x) * x[j] for x in cube), len(cube)) == a
        assert Fraction(sum(abs(sum(x)) for x in cube), len(cube)) == L * a

        den = len(cube) ** 2
        ev2 = eav = eabs = eav2 = Fraction(0)
        for u in cube:
            for v in cube:
                flat = Fraction(sum(u) * sum(v), L)
                hard = majority(u) * majority(v)
                ev2 += flat * flat
                eav += hard * flat
                eabs += abs(flat)
                eav2 += hard * flat * flat
        ev2 /= den
        eav /= den
        eabs /= den
        eav2 /= den
        b = L * a * a
        assert (ev2, eav, eabs, eav2) == (1, b, b, 0)
        assert ev2 - 2 * eabs + 1 == 2 - 2 * b

    # The top-parity density is positive, normalized, and every strict role
    # marginal is the product law.  L=1 gives a complete finite exhaustion.
    r = 5
    role_states = tuple(product((-1, 1), repeat=2))
    atoms = tuple(product(role_states, repeat=r))
    weights = {}
    for atom in atoms:
        As = tuple(x[0] * x[1] for x in atom)
        density = 1 + np.prod(As)
        weights[atom] = Fraction(int(density), len(role_states) ** r)
    assert sum(weights.values()) == 1
    assert min(weights.values()) == 0 and max(weights.values()) > 0
    for keep_size in range(r):
        for keep in combinations(range(r), keep_size):
            marginal: defaultdict[tuple[tuple[int, int], ...], Fraction] = defaultdict(Fraction)
            for atom, mass in weights.items():
                marginal[tuple(atom[i] for i in keep)] += mass
            assert set(marginal.values()) == {Fraction(1, len(role_states) ** keep_size)}
    for atom, mass in weights.items():
        if mass:
            As = tuple(x[0] * x[1] for x in atom)
            assert As[0] == np.prod(As[1:])


def conditional_A(
    U: tuple[tuple[int, int], ...],
    V: tuple[tuple[int, int], ...],
    observed: frozenset[tuple[int, int]],
) -> dict[tuple[int, ...], Fraction]:
    cells = U + V
    positions = tuple(i for i, cell in enumerate(cells) if cell in observed)
    total: defaultdict[tuple[int, ...], int] = defaultdict(int)
    count: defaultdict[tuple[int, ...], int] = defaultdict(int)
    L = len(U)
    for bits in product((-1, 1), repeat=2 * L):
        key = tuple(bits[i] for i in positions)
        total[key] += majority(bits[:L]) * majority(bits[L:])
        count[key] += 1
    return {key: Fraction(total[key], count[key]) for key in count}


def test_faces_and_leakage() -> None:
    U = ((0, 0), (0, 1), (1, 0))
    V = ((2, 2), (2, 3), (3, 2))
    universe = frozenset(U + V)
    for axis in (0, 1):
        for label in range(5):
            face = frozenset(cell for cell in universe if cell[axis] == label)
            assert set(conditional_A(U, V, face).values()) == {Fraction(0)}
    pair = frozenset((U[0], V[0]))
    table = conditional_A(U, V, pair)
    a = a_l(3)
    assert table == {
        (x, y): a * a * x * y for x, y in product((-1, 1), repeat=2)
    }


def pq(r: int) -> tuple[tuple[tuple[int, int], ...], tuple[tuple[int, int], ...]]:
    P = tuple((2 * i, 2 * i + 1) for i in range(r))
    Q = tuple((2 * i + 1, (2 * i + 2) % (2 * r)) for i in range(r))
    return P, Q


def split(word: tuple[int, ...], matching: tuple[tuple[int, int], ...]) -> bool:
    return all(word[i] != word[j] for i, j in matching)


def test_pq_regression_and_repair() -> None:
    # Counterexample to the original k=floor(r/2) inference at even r:
    # actual address labels (not a coarse parity tag) split both matchings
    # but have the excluded all-two multiplicity.
    r = 6
    Ulabels = (0, 1, 2, 0, 1, 2)
    Vlabels = (3, 4, 5, 3, 4, 5)
    old_word = tuple(z for uv in zip(Ulabels, Vlabels) for z in uv)
    P, Q = pq(r)
    assert split(old_word, P) and split(old_word, Q)
    assert tuple(old_word.count(a) for a in range(r)) == (2,) * r

    # With k=floor((r-1)/2), every actual alternating U/V word omits at
    # least one address label and hence cannot be all-two.
    for r in range(5, 13):
        k = (r - 1) // 2
        assert 2 * k < r and k > 0
        U = tuple(range(k))
        V = tuple(range(k, 2 * k))
        word = tuple(z for i in range(r) for z in (U[i % k], V[(2 * i + 1) % k]))
        P, Q = pq(r)
        assert split(word, P) and split(word, Q)
        counts = tuple(word.count(a) for a in range(r))
        assert 0 in counts and counts != (2,) * r

        # The repaired response constant remains strictly positive.
        target = (4 * k * k / (pi * r * r)) ** r
        assert target > 0


def test_injective_count_and_rectangle_bound() -> None:
    # Direct orientation/count ledger for a small cross rectangle.
    L, r = 5, 3
    tuples = 0
    for us in product(range(L), repeat=r):
        if len(set(us)) != r:
            continue
        for vs in product(range(L), repeat=r):
            if len(set(vs)) == r:
                tuples += 2**r
    assert tuples == 2**r * fall(L, r) ** 2

    for r in range(5, 11):
        cap = floor(r * r / 4)
        for d in range(1, 5):
            for aa in product(range(1, r), repeat=d):
                bb = tuple(r - a for a in aa)
                pa = int(np.prod(aa))
                pb = int(np.prod(bb))
                assert min(pa, pb) ** 2 <= cap**d


def main() -> None:
    test_orientation_gram_and_spectrum()
    test_nuclear_limit_and_svd_orientation()
    test_majority_and_flat_response()
    test_faces_and_leakage()
    test_pq_regression_and_repair()
    test_injective_count_and_rectangle_bound()
    print("independent R710 hostile audit checker: PASS")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact checks for the hostile audit of R-693."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def incidence(n, edge):
    return tuple(int(j in edge) for j in range(n))


def tensor(a, b):
    return tuple(x & y for x in a for y in b)


def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def dot(a, b):
    return sum(x & y for x, y in zip(a, b)) % 2


# One-level even-parity completion and both injective matchings.
r = 5
n = 2 * r
P = ((0, 1), (2, 3), (4, 5), (6, 7), (8, 9))
Q = ((1, 2), (3, 4), (5, 6), (7, 8), (9, 0))


def labels(matching):
    out = [None] * n
    for j, edge in enumerate(matching):
        for v in edge:
            out[v] = j
    return tuple(out)


addresses = tuple(zip(labels(P), labels(Q)))
assert len(set(addresses)) == n

even = tuple(w for w in product((0, 1), repeat=n) if sum(w) % 2 == 0)
assert len(even) == 2 ** (n - 1)
for matching in (P, Q):
    for omitted in range(r):
        counts = Counter(
            tuple(
                w[v]
                for j, edge in enumerate(matching)
                if j != omitted
                for v in edge
            )
            for w in even
        )
        assert len(counts) == 2 ** 8
        assert set(counts.values()) == {2}
    for w in even:
        assert sum(w[a] ^ w[b] for a, b in matching) % 2 == 0


# The tensor-line lemma itself is correct at the audited small arities.
for arity in (3, 4, 5):
    vectors = {
        e: incidence(2 * arity, e)
        for e in combinations(range(2 * arity), 2)
    }
    for ea, a in vectors.items():
        for ec, c in vectors.items():
            assert (tensor(a, c) == tensor(c, a)) == (ea == ec)


# Exact local counterstress to the unstated Walsh-faithfulness inference.
# b is nonzero but chi_b is identically one on H=ker(b).
n0 = 6
a = incidence(n0, (0, 1))
c = incidence(n0, (2, 3))
b = xor(tensor(a, c), tensor(c, a))
assert sum(b) == 8
pivot = b.index(1)
kernel_basis = []
for j in range(n0 * n0):
    if j == pivot:
        continue
    v = [0] * (n0 * n0)
    v[j] = 1
    v[pivot] = b[j]
    v = tuple(v)
    assert dot(b, v) == 0
    kernel_basis.append(v)
assert len(kernel_basis) == n0 * n0 - 1
# Unique nonpivot coordinates make this basis independent; b itself is not
# zero and its character is 1 on every linear combination of the basis.
assert any(b)


# Correct the displayed arithmetic and verify that even the weaker bound
# used in the prose still proves violation after the tau_x upper bound.
exact_realignment_lower = Fraction(367, 100) - Fraction(1, 4000)
weaker_realignment_lower = Fraction(1467, 400)
assert exact_realignment_lower == Fraction(14679, 4000)
assert exact_realignment_lower > weaker_realignment_lower

# Exact radical upper bounds from the R-664 factorization.
assert 8_384 < 92**2
assert 12_176 < 111**2
assert 125_504 < 355**2
assert 1_396_716_544 < 37_400**2
assert 135_664 + 2 * 37_400 < 459**2
assert 19_915_450_624 < 141_200**2
assert 1_978_864 + 2 * 141_200 < 1_504**2
tau_upper = 6 * 92 + 5 * 111 + 4 * 355 + 4 * 459 + 1_504
assert tau_upper == 5_867 < 6_000
scale_lower = Fraction(3_125, 6_000)
assert scale_lower**2 * weaker_realignment_lower**2 > 1

# The quadratic eigenvalue factors certified in R-664 also lie above 91^2.
cutoff = 91**2
for trace, determinant in (
    (135_664, 1_396_716_544),
    (1_978_864, 19_915_450_624),
):
    assert 2 * cutoff < trace
    assert cutoff**2 - trace * cutoff + determinant > 0
for eigenvalue in (8_384, 12_176, 125_504):
    assert eigenvalue > cutoff


# Below-scope mask constants are exact finite facts.
assert 34 < 6**2
assert 2 * 6 + 8 < 27  # 2 sqrt(34)+8<27
assert 120 == 180 - 72 + 12
assert 18_096 < 135**2
assert 240 < 16**2
assert 135 + 5 * 16 < 256

print("hostile audit R-693 exact checks passed")

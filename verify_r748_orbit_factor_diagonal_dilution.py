#!/usr/bin/env python3
"""Exact finite checks and scope markers for R-748.

The checker separates the rank-one linear cyclic projection from nonlinear
orbit-label leakage, verifies the sharp word-orbit bound, audits the integer
lattice and finite proper-projection algebra behind the torus stresses, and
checks the nested digit and convex-offset ledgers.  It edits no files and
does not certify one-T graph provenance.
"""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, gcd
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "orbit_factor_diagonal_dilution_r748.md"


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [
        [sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt]
        for row in a
    ]


def matadd(a, b):
    return [[x + y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def matsub(a, b):
    return [[x - y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def identity(n):
    return [[Fraction(i == j) for j in range(n)] for i in range(n)]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Fraction(0))


def column(a, j):
    return [a[i][j] for i in range(len(a))]


def norm2(v):
    return sum((x * x for x in v), Fraction(0))


def matvec(a, v):
    return [sum((x * y for x, y in zip(row, v)), Fraction(0)) for row in a]


def phi_matrix(a):
    n = len(a)
    total = sum((sum(row, Fraction(0)) for row in a), Fraction(0)) / n
    diagonal = trace(a) / n
    return total - diagonal


def flat_projection(n):
    return [[Fraction(1, n) for _ in range(n)] for _ in range(n)]


def block_projection(sizes):
    """Projection onto vectors constant on each consecutive word orbit."""
    n = sum(sizes)
    answer = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    start = 0
    for size in sizes:
        for i in range(start, start + size):
            for j in range(start, start + size):
                answer[i][j] = Fraction(1, size)
        start += size
    return answer


def sample_partitions(n):
    candidates = [(n,), tuple(1 for _ in range(n))]
    if n >= 3:
        candidates.append((1, n - 1))
    if n >= 4:
        candidates.append((2, n - 2))
    if n >= 6:
        candidates.append((1, 2, n - 3))
    # Preserve order while removing accidental duplicates.
    return tuple(dict.fromkeys(candidates))


def check_cyclic_projection_and_nonlinear_leakage():
    for n in range(2, 18):
        p_cyc = flat_projection(n)
        assert matmul(p_cyc, p_cyc) == p_cyc
        assert transpose(p_cyc) == p_cyc
        assert trace(p_cyc) == 1
        ones = [Fraction(1) for _ in range(n)]
        assert matvec(p_cyc, ones) == ones

        # ||P_cyc e_w||^2=1/N and the averaged cyclic diagonal is 1/N.
        cyclic_diagonal = sum((norm2(column(p_cyc, w)) for w in range(n)), Fraction(0)) / n
        assert cyclic_diagonal == Fraction(1, n)

        for sizes in sample_partitions(n):
            r = block_projection(sizes)
            difference = matsub(r, p_cyc)
            assert matmul(r, r) == r
            assert transpose(r) == r
            assert matmul(r, p_cyc) == p_cyc
            assert matmul(p_cyc, r) == p_cyc
            assert matmul(difference, difference) == difference

            d_total = sum((norm2(column(r, w)) for w in range(n)), Fraction(0)) / n
            d_cyclic = cyclic_diagonal
            d_leak = sum((norm2(column(difference, w)) for w in range(n)), Fraction(0)) / n
            assert d_total == d_cyclic + d_leak
            assert d_total == Fraction(len(sizes), n)
            assert d_leak == Fraction(len(sizes) - 1, n)

        # The two endpoints are the desired cyclic rank one and maximal
        # nonlinear label recovery R=I.
        maximal = identity(n)
        maximal_leak = matsub(maximal, p_cyc)
        assert Fraction(trace(maximal), n) == 1
        assert Fraction(trace(maximal_leak), n) == Fraction(n - 1, n)


def check_word_orbit_bound_and_sharpness():
    for n in range(2, 18):
        for sizes in sample_partitions(n):
            r = block_projection(sizes)
            k = len(sizes)
            start = 0
            spent = Fraction(0)
            for size in sizes:
                # In the sharp model h_O=|O|^{-1} sum_(w in O)e_w.
                h = column(r, start)
                assert norm2(h) == Fraction(1, size)
                assert size * size * norm2(h) == size
                for w in range(start, start + size):
                    assert column(r, w) == h
                spent += size * norm2(h)
                start += size
            assert spent == k
            assert spent / n == Fraction(k, n)

        # A transitive action is exactly the flat cyclic projection.
        transitive = block_projection((n,))
        assert transitive == flat_projection(n)
        assert Fraction(trace(transitive), n) == Fraction(1, n)

    # If genuine depth-axis permutations acted on r-ary words, their orbit
    # count would be polynomial rather than r^d.  This checks only the count,
    # not the unlicensed physical automorphism claim.
    for r in range(2, 7):
        previous_ratio = None
        for d in range(1, 15):
            k = comb(d + r - 1, r - 1)
            n = r**d
            ratio = Fraction(k, n)
            assert k >= 1
            if previous_ratio is not None and d >= r:
                assert ratio < previous_ratio
            previous_ratio = ratio


def check_spectral_trace_endpoints():
    for n in range(2, 20):
        e = [Fraction(1) for _ in range(n)]
        rank_one = flat_projection(n)
        maximal = identity(n)
        for a, expected_trace in ((rank_one, 1), (maximal, n)):
            assert transpose(a) == a
            assert matmul(a, a) == a
            assert matvec(a, e) == e
            assert trace(a) == expected_trace
            assert trace(a) / n == Fraction(expected_trace, n)

        for sizes in sample_partitions(n):
            field_value = block_projection(sizes)
            assert matvec(field_value, e) == e
            assert trace(field_value) == len(sizes)
            assert Fraction(1, n) <= trace(field_value) / n <= 1


def in_integer_span(candidate, primitive):
    """Whether candidate belongs to Z*primitive when primitive[0]=1."""
    assert primitive[0] == 1
    multiplier = candidate[0]
    return all(x == multiplier * y for x, y in zip(candidate, primitive))


def check_torus_hyperplane_lattice_criteria():
    for n in range(3, 8):
        a = tuple(2**i for i in range(n))
        common_gcd = 0
        for value in a:
            common_gcd = gcd(common_gcd, value)
        assert common_gcd == 1  # primitive, hence the torus kernel is connected

        span_permutations = []
        for permuted in permutations(a):
            if in_integer_span(permuted, a):
                span_permutations.append(permuted)
            if permuted != a:
                # Nonmembership can also be witnessed by a nonzero 2x2
                # lattice minor, so the restricted character is nontrivial.
                minors = [
                    a[i] * permuted[j] - a[j] * permuted[i]
                    for i in range(n)
                    for j in range(i + 1, n)
                ]
                assert any(value != 0 for value in minors)
        assert span_permutations == [a]


def finite_hyperplane(p, coefficients):
    n = len(coefficients)
    return tuple(
        point
        for point in product(range(p), repeat=n)
        if sum(c * x for c, x in zip(coefficients, point)) % p == 0
    )


def check_finite_proper_projection_algebra():
    # Finite prime-field models verify the equal-fiber/surjective projection
    # algebra.  They are not used to claim that a second character kernel has
    # measure zero: in a finite group that intersection has positive mass.
    for p, n in ((5, 3), (5, 4), (7, 4)):
        coefficients = tuple(pow(2, i, p) for i in range(n))
        assert all(c % p != 0 for c in coefficients)
        hyperplane = finite_hyperplane(p, coefficients)
        assert len(hyperplane) == p ** (n - 1)

        for size in range(n):
            for retained in combinations(range(n), size):
                counts = {}
                for point in hyperplane:
                    key = tuple(point[i] for i in retained)
                    counts[key] = counts.get(key, 0) + 1
                assert len(counts) == p**size
                expected_fiber = p ** (n - size - 1)
                assert set(counts.values()) == {expected_fiber}

    # Two independent character equations over F_p meet in p^(N-2)
    # points, a positive 1/p fraction of the first hyperplane.  The zero-measure
    # conclusion in R-748 belongs specifically to the connected torus.
    p, n = 5, 4
    a = (1, 2, 4, 3)
    b = (1, 4, 2, 3)
    assert any((a[i] * b[j] - a[j] * b[i]) % p != 0 for i in range(n) for j in range(i + 1, n))
    h_a = finite_hyperplane(p, a)
    intersection = tuple(point for point in h_a if sum(c * x for c, x in zip(b, point)) % p == 0)
    assert len(intersection) == p ** (n - 2)
    assert Fraction(len(intersection), len(h_a)) == Fraction(1, p) > 0


DIGITS = (0, 1, 3)
BASE = 10


def digit_set(depth):
    values = {0}
    for level in range(depth):
        values = {value + digit * (BASE**level) for value in values for digit in DIGITS}
    return frozenset(values)


def affine_stabilizers(values):
    """All real affine endpoint candidates mapping a finite set to itself."""
    values = frozenset(values)
    low, high = min(values), max(values)
    assert high > low
    candidates = []
    # An increasing affine bijection fixes both endpoints; a decreasing one
    # swaps them.  These are the only two possible endpoint maps.
    for slope, offset in ((Fraction(1), Fraction(0)), (Fraction(-1), Fraction(low + high))):
        image = frozenset(slope * value + offset for value in values)
        if image == values:
            candidates.append((slope, offset))
    return tuple(candidates)


def check_nested_digit_recursion_and_affine_stabilizer():
    previous = None
    for depth in range(1, 6):
        current = digit_set(depth)
        assert len(current) == 3**depth
        assert 0 in current and 1 in current
        assert affine_stabilizers(current) == ((Fraction(1), Fraction(0)),)

        if previous is not None:
            assert previous <= current
            shift = BASE ** (depth - 1)
            blocks = [frozenset(value + digit * shift for value in previous) for digit in DIGITS]
            assert frozenset().union(*blocks) == current
            assert sum(len(block) for block in blocks) == len(current)
            assert all(blocks[i].isdisjoint(blocks[j]) for i in range(3) for j in range(i + 1, 3))

            # (A,B)->(A+c*10^(d-1)B,B) has determinant one, so every
            # translated top-digit block has the previous-depth Haar law.
            for digit in DIGITS:
                shear = ((1, digit * shift), (0, 1))
                determinant = shear[0][0] * shear[1][1] - shear[0][1] * shear[1][0]
                assert determinant == 1

        # Distinct word tracks use a nonzero determinant t-s and hence a
        # surjective torus homomorphism (not necessarily an automorphism).
        assert all(t - s != 0 for s, t in combinations(sorted(current), 2))
        previous = current


def check_convex_offset_gap_algebra():
    q2 = Fraction(1)
    rho = Fraction(3, 4)
    delta = q2 - rho

    def correlation(k):
        return rho ** abs(k)

    assert min(q2 - correlation(k) for k in range(-8, 9) if k != 0) == delta > 0

    for denominator in range(2, 30):
        mass = Fraction(1, denominator)
        weights = {0: 1 - mass, -1: mass / 2, 1: mass / 2}
        assert all(weight >= 0 for weight in weights.values())
        assert sum(weights.values(), Fraction(0)) == 1

        response = sum((weight * correlation(k) for k, weight in weights.items()), Fraction(0))
        gap = q2 - response
        assert gap >= delta * (1 - weights[0])
        assert gap == delta * mass  # sharp when all nonzero mass is at +/-1

        coefficient_l1_gap = abs(weights[0] - 1) + sum(
            weight for k, weight in weights.items() if k != 0
        )
        assert coefficient_l1_gap == 2 * (1 - weights[0])
        assert 1 - weights[0] <= gap / delta

        # Each fixed-offset persistent word Gram is scalar diagonal, and so
        # is every convex combination; its deleted flat functional is zero.
        nwords = 7
        gram = [[Fraction(response if i == j else 0) for j in range(nwords)] for i in range(nwords)]
        assert phi_matrix(gram) == 0


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required_literals = [
        "orbit-label leak",
        "A_d(zeta)e_N=e_N",
        "the full joint sigma-algebra",
        "D_N=||q||_2^2",
        "G_label OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "convex power average",
        "not a Rokhlin counterexample",
    ]
    for marker in required_literals:
        assert marker in text, marker

    required_patterns = [
        r"D_d\s*:=.*?\|\|R_dX_w\|\|_2\^2.*?\|\|q\|\|_2\^2/N_d.*?L_d\^\(nl\)",
        r"D_d\s*=\s*N_d\^\(-1\)int tr A_d",
        r"stationary and proper-product but\s+is not an off-diagonal cluster",
        r"implication stress, not a Rokhlin counterexample",
        r"Borel,\s+not\s+continuous",
        r"No full multiple-mixing theorem and no counterexample is proved",
    ]
    for pattern in required_patterns:
        assert re.search(pattern, text, flags=re.IGNORECASE | re.DOTALL), pattern

    forbidden_patterns = [
        r"G_label\s+(?:PROVED|CLOSED)",
        r"G_graph\+chron\s+(?:PROVED|CLOSED)",
        r"G_split\s+(?:PROVED|CLOSED)",
        r"q is continuous",
        r"finite-group kernel has (?:Haar )?measure zero",
        r"full-proper stationary stress is (?:an )?off-diagonal graph",
        r"R-748 proves (?:the )?multiple-mixing theorem",
        r"counterexample to (?:the )?Rokhlin problem",
    ]
    for pattern in forbidden_patterns:
        assert not re.search(pattern, text, flags=re.IGNORECASE), pattern


def main():
    check_cyclic_projection_and_nonlinear_leakage()
    check_word_orbit_bound_and_sharpness()
    check_spectral_trace_endpoints()
    check_torus_hyperplane_lattice_criteria()
    check_finite_proper_projection_algebra()
    check_nested_digit_recursion_and_affine_stabilizer()
    check_convex_offset_gap_algebra()
    check_report_scope()
    print("R-748 orbit-factor diagonal dilution audit: PASS")
    print("cyclic projection, nonlinear leakage and orbit bound: PASS")
    print("spectral trace and torus-hyperplane lattice ledgers: PASS")
    print("nested digit recursion and convex-offset gap: PASS")
    print("verdict: G_label, G_graph+chron and G_split remain OPEN")


if __name__ == "__main__":
    main()

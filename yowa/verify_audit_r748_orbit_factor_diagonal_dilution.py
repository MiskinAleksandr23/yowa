#!/usr/bin/env python3
"""Independent frozen hostile verifier for the R-748 package."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb, gcd
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "orbit_factor_diagonal_dilution_r748.md"
PRIMARY_CHECKER = ROOT / "verify_r748_orbit_factor_diagonal_dilution.py"
PRIMARY_MANIFEST = ROOT / "orbit_factor_diagonal_dilution_r748.sha256"
AUDIT = ROOT / "audit_r748_orbit_factor_diagonal_dilution.md"

EXPECTED = {
    PRIMARY: "dd5bf075871597a3dcfc88d2d1a3b30c7be914d0d45377de14e6a7c76e1e8391",
    PRIMARY_CHECKER: "9a8d28bf1e78f83efd4e206ecd6e3ab77cac4e17bc3f15a77c0519a1b41e07fc",
    PRIMARY_MANIFEST: "a40adb8aae8c523b8137924ed56114bbd4e3c68579a49f5b6944abbf67799312",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_package():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    subprocess.run(
        ["sha256sum", "-c", PRIMARY_MANIFEST.name],
        cwd=ROOT,
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run([sys.executable, str(PRIMARY_CHECKER)], cwd=ROOT, check=True)


def identity(n):
    return [[Fraction(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [
        [sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt]
        for row in a
    ]


def matvec(a, v):
    return [
        sum((x * y for x, y in zip(row, v)), Fraction(0)) for row in a
    ]


def matsub(a, b):
    return [[x - y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def matadd(a, b):
    return [[x + y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), Fraction(0))


def norm2(v):
    return sum((x * x for x in v), Fraction(0))


def column(a, j):
    return [a[i][j] for i in range(len(a))]


def flat_projection(n):
    return [[Fraction(1, n) for _ in range(n)] for _ in range(n)]


def block_projection(sizes):
    n = sum(sizes)
    answer = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    start = 0
    for size in sizes:
        for i in range(start, start + size):
            for j in range(start, start + size):
                answer[i][j] = Fraction(1, size)
        start += size
    return answer


def phi(a):
    """Flat Rayleigh coefficient minus normalized word diagonal."""
    n = len(a)
    flat = sum((sum(row, Fraction(0)) for row in a), Fraction(0)) / n
    return flat - trace(a) / n


def check_orbit_projection_leakage_and_trace():
    # Block conditional expectations model factors that retain the flat
    # generator and recover k nonlinear word labels.  They give exact
    # instances of P_cyc <= R and saturate the k/N symmetry ledger.
    for n in range(2, 25):
        p = flat_projection(n)
        one = [Fraction(1) for _ in range(n)]
        assert transpose(p) == p
        assert matmul(p, p) == p
        assert matvec(p, one) == one
        assert trace(p) == 1

        partitions = [(n,), tuple(1 for _ in range(n))]
        if n >= 3:
            partitions.append((1, n - 1))
        if n >= 5:
            partitions.append((2, 1, n - 3))

        for sizes in tuple(dict.fromkeys(partitions)):
            r = block_projection(sizes)
            leak = matsub(r, p)
            k = len(sizes)
            assert transpose(r) == r
            assert matmul(r, r) == r
            assert matmul(r, p) == p == matmul(p, r)
            assert matmul(leak, leak) == leak
            assert matmul(leak, p) == scale(Fraction(0), p)

            for q2 in (Fraction(1, 7), Fraction(3, 5), Fraction(1)):
                diagonal = q2 * sum(
                    (norm2(column(r, w)) for w in range(n)), Fraction(0)
                ) / n
                linear = q2 / n
                nonlinear = q2 * sum(
                    (norm2(column(leak, w)) for w in range(n)), Fraction(0)
                ) / n
                assert diagonal == linear + nonlinear
                assert diagonal == q2 * Fraction(k, n)
                assert phi(scale(q2, r)) == q2 - diagonal

        # Positive-contraction spectral fibers need not themselves be
        # projections after compression.  P+t(I-P) fixes the flat fiber and
        # realizes every trace between the rank-one and identity endpoints.
        complement = matsub(identity(n), p)
        for t in (Fraction(0), Fraction(1, 5), Fraction(2, 3), Fraction(1)):
            a = matadd(p, scale(t, complement))
            assert transpose(a) == a
            assert matvec(a, one) == one
            assert trace(a) == 1 + t * (n - 1)
            assert trace(a) / n == Fraction(1, n) + t * Fraction(n - 1, n)


def parity(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def check_factor_relative_proper_faces():
    # A finite latent-label square verifies the privacy calculation: each
    # conditional complete arm carries only a full parity perturbation.
    labels = (-1, 1)
    theta = Fraction(1, 2)
    for arity in range(2, 5):
        states = tuple(product((-1, 1), repeat=arity))
        kernel = {
            label: {
                x: Fraction(1, 2**arity) * (1 + label * theta * parity(x))
                for x in states
            }
            for label in labels
        }
        for label in labels:
            assert all(value >= 0 for value in kernel[label].values())
            assert sum(kernel[label].values(), Fraction(0)) == 1

        law = {
            (x, y): sum(
                (
                    Fraction(1, 2) * kernel[label][x] * kernel[label][y]
                    for label in labels
                ),
                Fraction(0),
            )
            for x in states
            for y in states
        }
        assert sum(law.values(), Fraction(0)) == 1

        # Checking every codimension-one role face suffices for all smaller
        # faces and keeps the exact enumeration transparent.
        for missing in range(2 * arity):
            kept = tuple(i for i in range(2 * arity) if i != missing)
            for values in product((-1, 1), repeat=len(kept)):
                fixed = dict(zip(kept, values))
                marginal = Fraction(0)
                for omitted in (-1, 1):
                    joined = tuple(
                        fixed[i] if i in fixed else omitted
                        for i in range(2 * arity)
                    )
                    marginal += law[(joined[:arity], joined[arity:])]
                assert marginal == Fraction(1, 2 ** (2 * arity - 1))

        full_correlation = sum(
            (
                probability * parity(x) * parity(y)
                for (x, y), probability in law.items()
            ),
            Fraction(0),
        )
        assert full_correlation == theta * theta > 0


def check_symmetry_count_and_sharpness():
    for n in range(2, 25):
        partitions = [(n,), tuple(1 for _ in range(n))]
        if n >= 4:
            partitions.append((1, 2, n - 3))
        for sizes in tuple(dict.fromkeys(partitions)):
            r = block_projection(sizes)
            spent = Fraction(0)
            start = 0
            for size in sizes:
                h = column(r, start)
                for w in range(start, start + size):
                    assert column(r, w) == h
                assert size * norm2(h) == 1
                spent += size * norm2(h)
                start += size
            assert spent == len(sizes)
            assert trace(r) / n == Fraction(len(sizes), n)

        # A transitive orbit is exactly the linear flat projection.
        assert block_projection((n,)) == flat_projection(n)

    # This is only the formal depth-axis orbit count, not a claim that those
    # automorphisms exist in the completed marked system.
    for alphabet in range(2, 7):
        ratios = [
            Fraction(comb(depth + alphabet - 1, alphabet - 1), alphabet**depth)
            for depth in range(1, 25)
        ]
        assert ratios[-1] < Fraction(1, 100)


def in_integer_span(candidate, primitive):
    assert primitive[0] == 1
    multiplier = candidate[0]
    return all(x == multiplier * y for x, y in zip(candidate, primitive))


def finite_hyperplane(prime, coefficients):
    return tuple(
        point
        for point in product(range(prime), repeat=len(coefficients))
        if sum(c * x for c, x in zip(coefficients, point)) % prime == 0
    )


def check_hyperplane_lattice_and_proper_projections():
    # Integer lattice audit for the connected torus and alternative labels.
    for n in range(3, 9):
        a = tuple(2**i for i in range(n))
        common = 0
        for value in a:
            common = gcd(common, value)
        assert common == 1

        accepted = []
        for permuted in permutations(a):
            if in_integer_span(permuted, a):
                accepted.append(permuted)
        assert accepted == [a]

        for i, j in combinations(range(n), 2):
            collision = tuple(
                int(index == i) - int(index == j) for index in range(n)
            )
            assert not in_integer_span(collision, a)

    # Prime-field models independently check equal fibers of every proper
    # projection.  They do not model the torus zero-measure assertion: a
    # second finite-group character kernel has positive relative mass.
    for prime, n in ((5, 3), (5, 4), (7, 3)):
        a = tuple(pow(2, i, prime) for i in range(n))
        assert all(value != 0 for value in a)
        h = finite_hyperplane(prime, a)
        assert len(h) == prime ** (n - 1)
        for retained_size in range(n):
            for retained in combinations(range(n), retained_size):
                fibers = {}
                for point in h:
                    key = tuple(point[index] for index in retained)
                    fibers[key] = fibers.get(key, 0) + 1
                assert len(fibers) == prime**retained_size
                assert set(fibers.values()) == {
                    prime ** (n - retained_size - 1)
                }

    # Unlike the connected-torus kernel in the proof, a second independent
    # finite character has positive relative mass.  This guards the a.e.
    # scope rather than pretending that finite enumeration proves nullity.
    prime = 5
    a = (1, 2, 4, 3)
    b = (1, 4, 2, 3)
    h_a = finite_hyperplane(prime, a)
    intersection = tuple(
        point
        for point in h_a
        if sum(c * x for c, x in zip(b, point)) % prime == 0
    )
    assert len(intersection) == prime ** (len(a) - 2)
    assert Fraction(len(intersection), len(h_a)) == Fraction(1, prime) > 0


DIGITS = (0, 1, 3)
BASE = 10


def digit_set(depth):
    values = {0}
    for level in range(depth):
        values = {
            value + digit * BASE**level
            for value in values
            for digit in DIGITS
        }
    return frozenset(values)


def check_coherent_digit_stress_and_decoder():
    previous = None
    for depth in range(1, 6):
        current = digit_set(depth)
        ordered = sorted(current)
        assert len(current) == 3**depth
        assert 0 in current and 1 in current

        # Any affine bijection of a finite real set is monotone.  Its endpoint
        # action leaves only identity or reflection; the missing digit 2
        # excludes reflection.
        low, high = ordered[0], ordered[-1]
        identity_image = frozenset(value for value in current)
        reflected_image = frozenset(low + high - value for value in current)
        assert identity_image == current
        assert reflected_image != current
        assert high - 1 not in current

        if previous is not None:
            shift = BASE ** (depth - 1)
            blocks = tuple(
                frozenset(value + digit * shift for value in previous)
                for digit in DIGITS
            )
            assert frozenset().union(*blocks) == current
            assert sum(map(len, blocks)) == len(current)
            assert all(
                blocks[i].isdisjoint(blocks[j])
                for i, j in combinations(range(len(blocks)), 2)
            )
            for digit in DIGITS:
                shear = ((1, digit * shift), (0, 1))
                determinant = (
                    shear[0][0] * shear[1][1]
                    - shear[0][1] * shear[1][0]
                )
                assert determinant == 1

        assert all(t - s != 0 for s, t in combinations(ordered, 2))
        previous = current

    # Brute-force the exact permutation coefficient dichotomy at the first
    # two depths.  Vanishing of every bracket in (6.4) permits only identity;
    # any other permutation forces a nonzero torsion equation.
    for depth in (1, 2):
        values = tuple(sorted(digit_set(depth)))
        index_zero = values.index(0)
        index_one = values.index(1)
        zero_bracket_permutations = []
        for image_tuple in permutations(values):
            pi = dict(zip(values, image_tuple))
            slope = pi[1] - pi[0]
            brackets = tuple(s * slope - (pi[s] - pi[0]) for s in values)
            if all(value == 0 for value in brackets):
                zero_bracket_permutations.append(image_tuple)
            assert image_tuple[index_zero] == pi[0]
            assert image_tuple[index_one] == pi[1]
        assert zero_bracket_permutations == [values]


def check_fixed_offsets_and_convex_gap():
    # The scalar word Gram of every fixed power, and hence every convex
    # combination of powers, is diagonal and has zero deleted functional.
    nwords = 9
    correlations = {
        k: Fraction(3, 4) ** abs(k) for k in range(-8, 9)
    }
    q2 = correlations[0]
    delta = min(q2 - value for k, value in correlations.items() if k != 0)
    assert delta == Fraction(1, 4) > 0

    for k, value in correlations.items():
        gram = scale(value, identity(nwords))
        assert phi(gram) == 0
        if k != 0:
            assert value < q2

    for denominator in range(2, 35):
        nonzero_mass = Fraction(1, denominator)
        weights = {
            0: 1 - nonzero_mass,
            -1: nonzero_mass / 3,
            2: 2 * nonzero_mass / 3,
        }
        assert sum(weights.values(), Fraction(0)) == 1
        response = sum(
            (weight * correlations[offset] for offset, weight in weights.items()),
            Fraction(0),
        )
        gap = q2 - response
        assert gap >= delta * (1 - weights[0])
        assert 2 * (1 - weights[0]) == 2 * nonzero_mass
        convex_gram = scale(response, identity(nwords))
        assert phi(convex_gram) == 0


def check_minimal_interleaved_algebra():
    # The minimal lemma needs only a fixed positive flat coefficient and an
    # o(1) upper bound on the averaged word diagonal.
    c0 = Fraction(1, 3)
    for n in range(4, 50):
        diagonal = Fraction(1, n)
        assert c0 - diagonal > 0
        stronger_response = Fraction(1) - Fraction(1, n)
        assert stronger_response >= c0


def check_audit_scope():
    text = AUDIT.read_text(encoding="utf-8")
    required = [
        "**ACCEPT.**",
        "K_d=C_d^*: H_remote -> H_anchor",
        "R_d=E(.|G_(d,orb))",
        "R_dv_d=v_d",
        "every proper arm-role marginal is product",
        "R_d is noncompact",
        "K_d^*R_dK_d is noncompact",
        "D_d:=N_d^(-1)sum_w ||R_dX_w||_2^2",
        "A_d(zeta)e_N=e_N",
        "D_d<=||q||_2^2 k_d/N_d",
        "q is Borel,\nnot continuous",
        "a^(N)=(1,2,4,...,2^(N-1))",
        "This zero-measure step uses the connected torus",
        "the family is not coherent\nin `N`",
        "Its\nlicensed conclusion is pairwise word independence, not all proper word\nmarginals",
        "delta:=inf_(k!=0)(||q||_2^2-c(k))>0",
        "Re<b_d,L_db_d> >= c_0>0",
        "G_label OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "R-748 -> full multiple-mixing theorem;               NOT PROVED",
        "R-748 -> Rokhlin counterexample;                      NOT PROVED",
        "The frozen primary files remain untouched.",
    ]
    for marker in required:
        assert marker in text, marker

    forbidden = [
        "G_label CLOSED",
        "G_graph+chron CLOSED",
        "G_split CLOSED",
        "R-748 proves the full multiple-mixing theorem",
        "R-748 gives a Rokhlin counterexample",
        "q is continuous",
        "every conceivable noncompact grouped higher-order mechanism is closed",
        "coherent nested stress has every proper word marginal product",
        "hyperplane family is coherent in N",
    ]
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_frozen_package()
    check_orbit_projection_leakage_and_trace()
    check_factor_relative_proper_faces()
    check_symmetry_count_and_sharpness()
    check_hyperplane_lattice_and_proper_projections()
    check_coherent_digit_stress_and_decoder()
    check_fixed_offsets_and_convex_gap()
    check_minimal_interleaved_algebra()
    check_audit_scope()
    print("R-748 independent frozen hostile audit: ACCEPT")
    print("frozen package, orbit CE and proper-face provenance: PASS")
    print("leakage decomposition, spectral trace and symmetry bound: PASS")
    print("full-proper and coherent pairwise stresses/scopes: PASS")
    print("finite/offset/convex no-gos and interleaved OPEN gates: PASS")


if __name__ == "__main__":
    main()

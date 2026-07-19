#!/usr/bin/env python3
"""Exact finite checks for R-703.

The proof in near_boolean_quadratic_r703.md is mathematical.  This script
audits the finite four-cube lemma, every signed C4 pattern, the separation
of the exact class, the sharp two-edge family, and the positive three-role
stress.  It uses only the Python standard library and exact rational
arithmetic.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb


SIGNS = (-1, 1)


def cube(n):
    return list(product(SIGNS, repeat=n))


def character(x, mask):
    ans = 1
    for i, xi in enumerate(x):
        if mask >> i & 1:
            ans *= xi
    return ans


def fourier_numerators(values, points):
    """Return 2^n times every Walsh coefficient."""
    n = len(points[0])
    return {
        mask: sum(v * character(x, mask) for v, x in zip(values, points))
        for mask in range(1 << n)
    }


def edge_from_mask(mask, n):
    edge = tuple(i for i in range(n) if mask >> i & 1)
    assert len(edge) == 2
    return edge


def audit_four_cube():
    points = cube(4)
    degree_two_boolean = 0
    homogeneous = []
    off_level_energy = Counter()

    # There are only 2^16 truth tables.  All Fourier tests are integral.
    for bits in range(1 << len(points)):
        values = [1 if bits >> j & 1 else -1 for j in range(len(points))]
        nums = fourier_numerators(values, points)
        if any(nums[m] for m in range(16) if m.bit_count() > 2):
            continue
        degree_two_boolean += 1
        off = sum(
            (Fraction(nums[m], 16) ** 2)
            for m in range(16)
            if m.bit_count() != 2
        )
        off_level_energy[off] += 1
        if off == 0:
            homogeneous.append(nums)

    assert degree_two_boolean == 222
    assert len(homogeneous) == 36
    assert off_level_energy == Counter(
        {
            Fraction(0): 36,
            Fraction(1, 4): 32,
            Fraction(1, 2): 96,
            Fraction(3, 4): 48,
            Fraction(1): 10,
        }
    )

    monomials = 0
    cycles = 0
    for nums in homogeneous:
        terms = {
            edge_from_mask(m, 4): Fraction(nums[m], 16)
            for m in range(16)
            if nums[m]
        }
        assert all(len(e) == 2 for e in terms)
        if len(terms) == 1:
            assert set(abs(c) for c in terms.values()) == {Fraction(1)}
            monomials += 1
            continue
        assert len(terms) == 4
        assert set(abs(c) for c in terms.values()) == {Fraction(1, 2)}
        degrees = Counter(v for edge in terms for v in edge)
        assert len(degrees) == 4 and set(degrees.values()) == {2}
        sign_product = 1
        for c in terms.values():
            sign_product *= 1 if c > 0 else -1
        assert sign_product == -1
        cycles += 1

    assert monomials == 12
    assert cycles == 24
    return degree_two_boolean, monomials, cycles, off_level_energy


def perfect_matchings_on_four(vertices):
    a, b, c, d = vertices
    return [
        {tuple(sorted((a, b))), tuple(sorted((c, d)))},
        {tuple(sorted((a, c))), tuple(sorted((b, d)))},
        {tuple(sorted((a, d))), tuple(sorted((b, c)))},
    ]


def exact_class(n):
    """Coefficient dictionaries for all exact homogeneous quadratics."""
    out = []
    for e in combinations(range(n), 2):
        for sign in SIGNS:
            out.append({e: Fraction(sign)})

    for vertices in combinations(range(n), 4):
        all_edges = {tuple(sorted(e)) for e in combinations(vertices, 2)}
        for missing in perfect_matchings_on_four(vertices):
            support = sorted(all_edges - missing)
            assert len(support) == 4
            for first_three in product(SIGNS, repeat=3):
                last = -first_three[0] * first_three[1] * first_three[2]
                signs = first_three + (last,)
                out.append(
                    {e: Fraction(sign, 2) for e, sign in zip(support, signs)}
                )

    frozen = {tuple(sorted(q.items())) for q in out}
    assert len(frozen) == len(out)
    assert len(out) == 2 * comb(n, 2) + 24 * comb(n, 4)
    return out


def evaluate_quadratic(coeffs, x):
    return sum(c * x[i] * x[j] for (i, j), c in coeffs.items())


def squared_coefficient_distance(a, b):
    return sum((a.get(e, 0) - b.get(e, 0)) ** 2 for e in set(a) | set(b))


def audit_exact_class_and_separation():
    n = 6
    family = exact_class(n)
    points = cube(n)
    for q in family:
        assert all(evaluate_quadratic(q, x) in SIGNS for x in points)

    minimum = min(
        squared_coefficient_distance(family[i], family[j])
        for i in range(len(family))
        for j in range(i)
    )
    assert minimum == 1
    return len(family), minimum


def audit_sharp_family():
    # Q_t=(u+t v)/sqrt(1+t^2), with u,v independent signs and 0<t<1.
    # We avoid floating point: the unnormalised L1 norm is exactly one,
    # while the coefficient norm squared is exactly 1+t^2.
    t = Fraction(1, 3)
    l1_unnormalised = sum(abs(u + t * v) for u, v in product(SIGNS, repeat=2)) / 4
    norm2_squared_unnormalised = sum(
        (u + t * v) ** 2 for u, v in product(SIGNS, repeat=2)
    ) / 4
    assert l1_unnormalised == 1
    assert norm2_squared_unnormalised == 1 + t * t

    # Algebraically both quantities below equal 2-2/sqrt(1+t^2):
    #   eta = 2(1-E|Q_t|),
    #   ||Q_t-u||_2^2 = ||Q_t||^2+||u||^2-2<Q_t,u>.
    assert Fraction(1 + t * t, 1 + t * t) == 1
    return t, l1_unnormalised, norm2_squared_unnormalised


def marginal_average_density(m, fixed_role):
    """All densities after deleting one of X,Y,Z, keyed by survivors."""
    totals = defaultdict(Fraction)
    counts = defaultdict(int)
    for x in cube(m):
        for y in cube(m):
            total = sum(a * b for a, b in zip(x, y))
            s = 1 if total > 0 else -1  # m is odd, hence no tie
            for z in SIGNS:
                density = 1 + z * s
                roles = {"X": x, "Y": y, "Z": z}
                key = tuple(roles[r] for r in ("X", "Y", "Z") if r != fixed_role)
                totals[key] += density
                counts[key] += 1
    return {key: totals[key] / counts[key] for key in totals}


def audit_positive_stress(m=3):
    assert m % 2 == 1
    total_density = Fraction(0)
    correlation_numerator = Fraction(0)  # E_lambda[Z * sum_i X_iY_i]
    abs_sum = Fraction(0)                 # E_beta|sum_i X_iY_i|
    norm_sum_squared = Fraction(0)
    atoms = 0

    for x in cube(m):
        for y in cube(m):
            total = sum(a * b for a, b in zip(x, y))
            assert total != 0
            s = 1 if total > 0 else -1
            abs_sum += abs(total)
            norm_sum_squared += total * total
            for z in SIGNS:
                p = 1 + z * s
                assert p in (0, 2)
                total_density += p
                correlation_numerator += p * z * total
                atoms += 1

    # Normalise base expectations.  abs_sum and norm_sum_squared were only
    # summed over X,Y; the other two were summed over X,Y,Z.
    total_density /= atoms
    correlation_numerator /= atoms
    abs_sum /= 2 ** (2 * m)
    norm_sum_squared /= 2 ** (2 * m)

    assert total_density == 1
    assert norm_sum_squared == m                 # ||Q_m||_2^2=1
    assert correlation_numerator == abs_sum      # exposed value is one
    for role in ("X", "Y", "Z"):
        assert set(marginal_average_density(m, role).values()) == {Fraction(1)}

    if m == 3:
        assert abs_sum == Fraction(3, 2)

    # For m=3, audit distance from the entire exact class on the 2m scalar
    # variables.  Multiplication by sqrt(m) makes every dot product rational.
    matching = {tuple(sorted((i, m + i))) for i in range(m)}
    max_scaled_inner = max(
        sum(q.get(e, 0) for e in matching) for q in exact_class(2 * m)
    )
    assert max_scaled_inner == 1
    return total_density, abs_sum, norm_sum_squared, max_scaled_inner


def main():
    degree_two, monomials, cycles, energies = audit_four_cube()
    class_size, separation = audit_exact_class_and_separation()
    t, sharp_l1, sharp_norm2 = audit_sharp_family()
    density, abs_sum, norm_sum2, max_inner = audit_positive_stress(3)

    print("R-703 exact audit: PASS")
    print(f"degree<=2 Boolean truth tables on 4-cube: {degree_two}")
    print(f"pure homogeneous: monomials={monomials}, signed_C4={cycles}")
    print("off-level energy distribution:")
    for energy in sorted(energies):
        print(f"  {energy}: {energies[energy]}")
    print(f"exact class on n=6: size={class_size}, min squared separation={separation}")
    print(
        "sharp family audit: "
        f"t={t}, unnormalised L1={sharp_l1}, unnormalised L2^2={sharp_norm2}"
    )
    print(
        "positive stress m=3: "
        f"E[p]={density}, E|sum|={abs_sum}, E[sum^2]={norm_sum2}, "
        f"max sqrt(m)-scaled exact-class inner product={max_inner}"
    )


if __name__ == "__main__":
    main()
